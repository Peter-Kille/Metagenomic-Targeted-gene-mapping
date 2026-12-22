#!/usr/bin/env python3
"""
prepare_db.py - check a gene FASTA and its taxonomy file, and write clean copies for mapping and counting.

Input
  --fasta      nucleotide FASTA (plain or .gz). The sequence ID is the header up to the first space.
  --taxonomy   optional table (tab- or comma-separated) with one line per sequence or per organism:
                 first column   sequence ID, or the organism name as it appears in the FASTA header
                 then either    one lineage column:   d__Bacteria;p__Pseudomonadota;...;s__Escherichia coli
                 or             one column per rank:  domain, phylum, class, order, family, genus, species
               A header line is optional for a lineage column and for 7 rank columns.
               With a header, a column called "gene" groups sequences of the same gene, and
               other column names are used as levels, in the order given (broadest first).
  --levels     use only these columns of the table as levels (comma-separated)

Output (PREFIX is given with --output)
  PREFIX.fasta            the sequences, with only the ID in the header
  PREFIX.annotation.tsv   gene_id, length, description, [gene,] one column per level
  PREFIX.report.txt       what was found, and anything to look at

Only the Python standard library is used.
"""
import argparse
import csv
import gzip
import hashlib
import re
import sys
from collections import Counter, defaultdict

STANDARD_RANKS = ["domain", "phylum", "class", "order", "family", "genus", "species"]
PREFIX_RANKS = {"d": "domain", "k": "kingdom", "p": "phylum", "c": "class", "o": "order",
                "f": "family", "g": "genus", "s": "species", "t": "strain"}
RANK_ORDER = ["domain", "kingdom", "phylum", "class", "order", "family", "genus", "species", "strain"]
ID_COLUMNS = {"id", "gene_id", "geneid", "seq_id", "seqid", "sequence_id", "sequence", "feature_id", "otu_id",
              "accession", "header", "name", "organism"}
GENE_COLUMNS = {"gene", "gene_name", "gene_symbol"}
LINEAGE_COLUMNS = {"lineage", "taxonomy", "taxon", "classification", "tax", "consensus_lineage"}
IGNORED_COLUMNS = {"taxid", "tax_id", "ncbi_taxid", "ncbi_tax_id", "length", "description", "confidence"}
EMPTY = {"", "na", "n/a", "nan", "none", "null", "-", "unclassified", "unknown", "unassigned"}
PREFIXED = re.compile(r"^(?:([a-z])__|D_(\d+)__)(.*)$")


def stop(message):
    sys.exit("[prepare_db] ERROR: " + message)


def open_text(path):
    with open(path, "rb") as fh:
        start = fh.read(4)
    if start[:4] == b"PK\x03\x04":
        stop("%s is an Excel file. Save it as tab-separated text (.tsv) or .csv first." % path)
    if start[:2] == b"\x1f\x8b":
        return gzip.open(path, "rt", encoding="utf-8-sig", errors="replace", newline=None)
    return open(path, "rt", encoding="utf-8-sig", errors="replace", newline=None)


def read_fasta(path):
    """Return a list of [id, description, sequence]."""
    records, chunks = [], []
    with open_text(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if records:
                    records[-1][2] = "".join(chunks)
                chunks = []
                words = line[1:].strip().split(None, 1)
                if not words:
                    stop("%s has a header line without a name." % path)
                records.append([words[0], words[1] if len(words) > 1 else "", ""])
            elif not records:
                stop("%s is not a FASTA file (the first line must start with '>')." % path)
            else:
                chunks.append(line.replace(" ", ""))
    if not records:
        stop("%s holds no sequences." % path)
    records[-1][2] = "".join(chunks)
    return records


def check_fasta(records, path):
    repeated = [name for name, n in Counter(r[0] for r in records).items() if n > 1]
    if repeated:
        stop("%d sequence ID(s) occur more than once in %s, for example: %s. The ID is the header up to the "
             "first space, and must be unique." % (len(repeated), path, ", ".join(repeated[:5])))
    empty = [r[0] for r in records if not r[2]]
    if empty:
        stop("%d sequence(s) are empty, for example: %s" % (len(empty), ", ".join(empty[:5])))
    for record in records:
        record[2] = record[2].upper().replace("U", "T").replace("-", "").replace(".", "")
        wrong = set(record[2]) - set("ACGTNRYSWKMBDHV")
        if wrong:
            stop("%s contains the letter(s) %s, which are not nucleotides. The pipeline needs gene (DNA) "
                 "sequences, not proteins." % (record[0], " ".join(sorted(wrong))))
        if not record[2]:
            stop("%s holds only gaps." % record[0])


def column_name(text):
    return re.sub(r"[^a-z0-9]+", "_", text.strip().lower()).strip("_")


def value(text):
    """Clean one taxon name; empty and 'unknown' style names become ''."""
    text = text.strip()
    match = PREFIXED.match(text)
    if match:
        text = match.group(3).strip()
    return "" if text.lower() in EMPTY else text


def read_table(path):
    with open_text(path) as fh:
        lines = [line.rstrip("\n") for line in fh if line.strip()]
    if not lines:
        stop("%s is empty." % path)
    if "\t" in lines[0]:
        rows = list(csv.reader(lines, delimiter="\t"))
    elif "," in lines[0]:
        rows = list(csv.reader(lines))
    else:
        rows = [line.split(None, 1) for line in lines]
    return [[cell.strip() for cell in row] for row in rows]


def parse_lineages(texts):
    """Turn lineage strings into ({level: name} per string, list of levels)."""
    split = [[part.strip() for part in text.strip().strip(";").split(";")] for text in texts]
    split = [[] if parts == [""] else parts for parts in split]
    parts_with_name = [part for parts in split for part in parts if part]
    prefixed = [PREFIXED.match(part) for part in parts_with_name]

    if parts_with_name and all(prefixed):
        if all(m.group(1) in PREFIX_RANKS for m in prefixed if m.group(1)):
            lineages, seen = [], set()
            for parts in split:
                lineage = {}
                for part in parts:
                    match = PREFIXED.match(part)
                    if not match:
                        continue
                    if match.group(1):
                        rank = PREFIX_RANKS[match.group(1)]
                    else:       # older SILVA style, D_0__ is the domain
                        rank = STANDARD_RANKS[min(int(match.group(2)), 6)]
                    lineage[rank] = value(part)
                    seen.add(rank)
                lineages.append(lineage)
            return lineages, [rank for rank in RANK_ORDER if rank in seen], None

    depth = max([len(parts) for parts in split] or [0])
    warning = None
    if depth == 7:
        levels = STANDARD_RANKS
    else:
        levels = ["level_%d" % (i + 1) for i in range(depth)]
        warning = ("The lineages have up to %d names and no rank prefixes (d__, p__, ...), so the ranks are not "
                   "known. The levels are called level_1 to level_%d." % (depth, depth))
    if len(set(len(parts) for parts in split if parts)) > 1:
        warning = ((warning + " ") if warning else "") + (
            "Not all lineages have the same number of names, so the same level can hold different ranks. "
            "Rank prefixes or one column per rank solve this.")
    return [dict(zip(levels, [value(part) for part in parts])) for parts in split], levels, warning


def read_taxonomy(path, fasta_ids, wanted_levels, notes):
    """Return ({key: (gene, {level: name})}, levels, has_gene)."""
    rows = read_table(path)
    names = [column_name(cell) for cell in rows[0]]
    known = set(STANDARD_RANKS) | set(RANK_ORDER) | {"superkingdom"} | GENE_COLUMNS | LINEAGE_COLUMNS | IGNORED_COLUMNS
    has_header = rows[0][0] not in fasta_ids and (names[0] in ID_COLUMNS or any(n in known for n in names[1:]))
    width = max(len(row) for row in rows)

    if has_header:
        rows = rows[1:]
    else:
        if width == 2:
            names = ["id", "lineage"]
        elif width == 8:
            names = ["id"] + STANDARD_RANKS
        else:
            stop("%s has %d columns and no header line, so the ranks are not known. Add a header line, for example: "
                 "id, gene, domain, phylum, class, order, family, genus, species" % (path, width))
        notes.append("The taxonomy file has no header line; its columns were read as: %s" % ", ".join(names))
    if not rows:
        stop("%s has a header line but no data." % path)
    rows = [row + [""] * (len(names) - len(row)) for row in rows]

    gene_column = next((i for i, n in enumerate(names) if i > 0 and n in GENE_COLUMNS), None)
    lineage_column = next((i for i, n in enumerate(names) if i > 0 and n in LINEAGE_COLUMNS), None)
    if wanted_levels:
        missing = [level for level in wanted_levels if level not in names]
        if missing:
            stop("%s has no column(s) called: %s" % (path, ", ".join(missing)))
        levels = wanted_levels
        lineages = [{n: value(row[i]) for i, n in enumerate(names) if n in levels} for row in rows]
    elif lineage_column is not None:
        lineages, levels, warning = parse_lineages([row[lineage_column] for row in rows])
        if warning:
            notes.append("WARNING: " + warning)
    else:
        columns = [i for i, n in enumerate(names) if i > 0 and n and i != gene_column and n not in IGNORED_COLUMNS]
        levels = [names[i] for i in columns]
        if len(set(levels)) != len(levels):
            stop("%s has two columns with the same name." % path)
        lineages = [{names[i]: value(row[i]) for i in columns} for row in rows]
    reserved = {"gene_id", "length", "description", "gene"} & set(levels)
    if reserved:
        stop("a level cannot be called %s, rename that column in %s" % (", ".join(sorted(reserved)), path))

    table, conflicts = {}, set()
    for row, lineage in zip(rows, lineages):
        entry = (row[gene_column] if gene_column is not None else "", lineage)
        if row[0] in table and table[row[0]] != entry:
            conflicts.add(row[0])
        table.setdefault(row[0], entry)
    if conflicts:
        stop("%d name(s) occur more than once in %s with different lineages, for example: %s"
             % (len(conflicts), path, ", ".join(sorted(conflicts)[:5])))
    return table, levels, gene_column is not None


def organism_key(text):
    return re.sub(r"[\s_]+", " ", text).strip().lower()


def match_sequences(records, table):
    """Find the taxonomy line of every sequence: by ID, else by the organism named in the header."""
    by_id = {key.split(None, 1)[0]: entry for key, entry in table.items() if key and " " not in key}
    by_header = dict(table)
    by_organism = {organism_key(key): entry for key, entry in table.items()}
    found, how = {}, Counter()
    for name, description, _ in records:
        entry = by_id.get(name)
        if entry is None:
            entry = by_header.get((name + " " + description).strip())
        if entry is not None:
            found[name] = entry
            how["sequence ID"] += 1
            continue
        # NCBI style [Escherichia coli], UniProt style OS=Escherichia coli OX=562, or a description
        # that starts with the organism name
        candidates = re.findall(r"\[(?:organism=)?([^\[\]]+)\]", description)[::-1]
        candidates += re.findall(r"OS=(.+?)(?= [A-Z]{2}=|$)", description)
        words = organism_key(description).split(" ")
        candidates += [" ".join(words[:n]) for n in range(min(len(words), 8), 0, -1)]
        entry = next((by_organism[organism_key(c)] for c in candidates if organism_key(c) in by_organism), None)
        if entry is not None:
            found[name] = entry
            how["organism name"] += 1
    return found, how


def fill_gaps(lineage, levels):
    """Name missing ranks after the last known one, so every level adds up to the same total."""
    filled, last = [], ""
    for level in levels:
        name = lineage.get(level, "")
        if name:
            last = name
            filled.append(name)
        else:
            filled.append("unclassified_" + last if last else "unclassified")
    return filled


def main():
    parser = argparse.ArgumentParser(description="Check a gene FASTA and its taxonomy file.")
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--taxonomy")
    parser.add_argument("--levels", help="comma-separated column names to use as levels")
    parser.add_argument("--output", required=True, help="prefix of the output files")
    args = parser.parse_args()

    records = read_fasta(args.fasta)
    check_fasta(records, args.fasta)
    notes = ["Sequences: %d" % len(records)]

    levels, has_gene, found = [], False, {}
    if args.taxonomy:
        wanted = [column_name(level) for level in args.levels.split(",")] if args.levels else None
        table, levels, has_gene = read_taxonomy(args.taxonomy, set(r[0] for r in records), wanted, notes)
        found, how = match_sequences(records, table)
        if not found:
            stop("none of the sequences in %s has a line in %s.\n  First sequence ID in the FASTA:      %s\n"
                 "  First name in the taxonomy file:     %s\nThe first column must hold the sequence ID, or the "
                 "organism name used in the FASTA headers."
                 % (args.fasta, args.taxonomy, records[0][0], next(iter(table))))
        notes.append("Levels: %s" % ", ".join((["gene"] if has_gene else []) + levels))
        for kind, n in how.items():
            notes.append("Sequences matched to the taxonomy by %s: %d" % (kind, n))
        unmatched = [r[0] for r in records if r[0] not in found]
        if unmatched:
            notes.append("WARNING: %d sequence(s) have no line in the taxonomy file and are counted as "
                         "'unclassified':" % len(unmatched))
            notes += ["  " + name for name in unmatched]

    # Identical sequences cannot be told apart by any aligner
    copies = defaultdict(list)
    for name, _, sequence in records:
        copies[hashlib.md5(sequence.encode()).hexdigest()].append(name)
    identical = [names for names in copies.values() if len(names) > 1]
    if identical:
        mixed = [names for names in identical
                 if len(set(tuple(fill_gaps(found.get(n, ("", {}))[1], levels)) for n in names)) > 1]
        notes.append("Note: %d sequence(s) are identical to another one. Their reads are divided between the copies."
                     % sum(len(names) for names in identical))
        if levels and mixed:
            notes.append("WARNING: %d group(s) of identical sequences have different lineages, so their reads cannot "
                         "be assigned reliably below the lineage they share:" % len(mixed))
            notes += ["  " + ", ".join(names) for names in mixed[:20]]
            if len(mixed) > 20:
                notes.append("  ... and %d more groups" % (len(mixed) - 20))

    with open(args.output + ".fasta", "w") as out:
        for name, _, sequence in records:
            out.write(">%s\n" % name)
            for i in range(0, len(sequence), 80):
                out.write(sequence[i:i + 80] + "\n")
    with open(args.output + ".annotation.tsv", "w") as out:
        out.write("\t".join(["gene_id", "length", "description"] + (["gene"] if has_gene else []) + levels) + "\n")
        for name, description, sequence in records:
            gene, lineage = found.get(name, ("", {}))
            row = [name, str(len(sequence)), description] + ([gene or "unnamed"] if has_gene else [])
            out.write("\t".join(cell.replace("\t", " ") for cell in row + fill_gaps(lineage, levels)) + "\n")
    with open(args.output + ".report.txt", "w") as out:
        out.write("\n".join(notes) + "\n")
    print("\n".join(notes[:40]))


if __name__ == "__main__":
    main()
