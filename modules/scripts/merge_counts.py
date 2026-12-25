#!/usr/bin/env python3
"""
merge_counts.py - combine the per-sample counts of one database into tables with one column per sample.

For each aligner (PREFIX is given with --output):
  PREFIX_<aligner>_gene_counts.tsv       read pairs per gene, with length and lineage
  PREFIX_<aligner>_<level>_counts.tsv    read pairs per level (class, mechanism, ... or phylum, ... species)
  PREFIX_<aligner>_gene_breadth.tsv      fraction of each gene covered by reads
  PREFIX_<aligner>_genus_frequency.tsv   reads per genus, added up from the coverage files, with the number of
                                         samples and genes in which the genus was found
  PREFIX_<aligner>_genus_frequency_percent.tsv   the same as a percentage of each sample's reads
  PREFIX_<aligner>_analytic_matrix.csv   gene counts in the format of the AMR++ Nextflow pipeline
  PREFIX_<aligner>_SNPconfirmed_*        the same after SNP verification (with --snp)
And for the database:
  PREFIX_mapping_summary.tsv             read pairs in, read pairs counted and genes found
  PREFIX_bwa_vs_kma.tsv                  the aligners side by side (with DIAMOND: PREFIX_bwa_vs_kma_vs_diamond.tsv), per level, name and sample

Only the Python standard library is used.
"""
import argparse
import csv
import os
from collections import Counter

from count_genes_taxa import SEPARATOR, level_name, read_annotation


def read_rows(path):
    with open(path) as fh:
        next(fh, None)
        for line in fh:
            if line.strip():
                yield line.rstrip("\n").split("\t")


def write_table(path, first_columns, rows, samples, counts):
    """rows: {key: [first cells]}; counts: {sample: {key: n}}. The largest total comes first."""
    order = sorted(rows, key=lambda key: (-sum(counts[s].get(key, 0) for s in samples), key))
    with open(path, "w") as out:
        out.write("\t".join(first_columns + samples) + "\n")
        for key in order:
            out.write("\t".join(rows[key] + [str(counts[s].get(key, 0)) for s in samples]) + "\n")


def write_counts(prefix, samples, annotation, columns, levels, genes, by_level):
    """Write the gene table, the AMR++ matrix and one table per level."""
    found = sorted(set(g for s in samples for g in genes[s]))
    first = [c for c in columns if c != "description"] + ["description"]
    write_table(prefix + "_gene_counts.tsv", first, {g: [annotation[g][c] for c in first] for g in found}, samples, genes)

    with open(prefix + "_analytic_matrix.csv", "w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(["gene_accession"] + samples)
        for g in found:
            writer.writerow([g] + [genes[s].get(g, 0) for s in samples])

    for level in by_level:
        names = set(n for s in samples for n in by_level[level][s])
        first = ["gene"] if level == "gene" else levels[:levels.index(level) + 1]
        write_table("%s_%s_counts.tsv" % (prefix, "genename" if level == "gene" else level), first,
                    {n: n.split(SEPARATOR) for n in names}, samples, by_level[level])


def write_frequency(prefix, samples, annotation, levels, level, reads):
    """Reads per genus (or another level) over all samples. reads: {sample: {gene: reads}} from the coverage files."""
    counts = {s: Counter() for s in samples}
    genes = {}
    for s in samples:
        for gene, n in reads[s].items():
            name = level_name(annotation[gene], levels, level)
            counts[s][name] += n
            genes.setdefault(name, set()).add(gene)

    totals = {s: sum(counts[s].values()) for s in samples}
    percent = {s: {name: 100.0 * n / totals[s] for name, n in counts[s].items()} for s in samples}
    all_reads = sum(totals.values())
    first = levels[:levels.index(level) + 1] + ["samples_found", "genes_found"]
    order = sorted(genes, key=lambda name: (-sum(counts[s][name] for s in samples), name))
    with open("%s_%s_frequency.tsv" % (prefix, level), "w") as out, \
            open("%s_%s_frequency_percent.tsv" % (prefix, level), "w") as out_percent:
        out.write("\t".join(first + ["total_reads"] + samples) + "\n")
        out_percent.write("\t".join(first + ["percent_of_all_reads"] + samples) + "\n")
        for name in order:
            total = sum(counts[s][name] for s in samples)
            start = name.split(SEPARATOR) + [str(sum(counts[s][name] > 0 for s in samples)), str(len(genes[name]))]
            out.write("\t".join(start + [str(total)] + [str(counts[s][name]) for s in samples]) + "\n")
            out_percent.write("\t".join(start + ["%.4f" % (100.0 * total / all_reads)]
                                        + ["%.4f" % percent[s].get(name, 0) for s in samples]) + "\n")


def main():
    parser = argparse.ArgumentParser(description="Combine per-sample counts into tables.")
    parser.add_argument("--samples", required=True, help="file with one sample name per line")
    parser.add_argument("--aligners", nargs="+", required=True)
    parser.add_argument("--counts", required=True, help="folder with <aligner>/<sample>.genes.tsv and so on")
    parser.add_argument("--pairs-dir", required=True, help="folder with <sample>.pairs")
    parser.add_argument("--annotation", required=True)
    parser.add_argument("--frequency-level", default="genus", help="level of the frequency table")
    parser.add_argument("--snp", action="store_true", help="also combine the SNP-verified counts")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    with open(args.samples) as fh:
        samples = fh.read().split()
    annotation, levels = read_annotation(args.annotation)
    columns = list(next(iter(annotation.values())))
    all_levels = (["gene"] if "gene" in columns else []) + levels

    summary, compare = [], {}
    for aligner in args.aligners:
        folder = os.path.join(args.counts, aligner)
        prefix = "%s_%s" % (args.output, aligner)
        genes, breadth, reads, fragments = {}, {}, {}, {}
        by_level = {level: {s: {} for s in samples} for level in all_levels}
        for s in samples:
            path = os.path.join(folder, s)
            genes[s] = {gene: int(n) for gene, n in read_rows(path + ".genes.tsv")}
            coverage = list(read_rows(path + ".coverage.tsv"))
            breadth[s] = {row[0]: row[3] for row in coverage}
            reads[s] = {row[0]: int(row[4]) for row in coverage}
            for level, name, n in read_rows(path + ".levels.tsv"):
                if level == "fragments":
                    fragments[s] = int(n)
                else:
                    by_level[level][s][name] = int(n)
            with open(os.path.join(args.pairs_dir, s + ".pairs")) as fh:
                pairs = int(float(fh.read()))
            percent = 100.0 * fragments[s] / pairs if pairs else 0
            summary.append([s, aligner, str(pairs), str(fragments[s]), "%.4f" % percent, str(len(genes[s]))])

        write_counts(prefix, samples, annotation, columns, levels, genes, by_level)
        # Not for DIAMOND: its coverage files name the best gene, also if a read does not support the genus
        if args.frequency_level in levels and aligner != "diamond":
            write_frequency(prefix, samples, annotation, levels, args.frequency_level, reads)
        with open(prefix + "_gene_breadth.tsv", "w") as out:
            out.write("\t".join(["gene_id"] + samples) + "\n")
            for g in sorted(set(g for s in samples for g in breadth[s])):
                out.write("\t".join([g] + [breadth[s].get(g, "0") for s in samples]) + "\n")
        for level, table in [("gene_id", genes)] + list(by_level.items()):
            for s in samples:
                for name, n in table[s].items():
                    label = "gene_name" if level == "gene" else level
                    compare.setdefault((label, name.replace(SEPARATOR, ";"), s), {})[aligner] = n

        if args.snp:
            confirmed = {}
            by_level = {level: {s: Counter() for s in samples} for level in all_levels}
            for s in samples:
                rows = read_rows(os.path.join(folder, "snp", s + ".snp_genes.tsv"))
                confirmed[s] = {row[0]: int(float(row[1])) for row in rows if float(row[1]) > 0}
                for g, n in confirmed[s].items():
                    for level in all_levels:
                        by_level[level][s][level_name(annotation[g], levels, level)] += n
            write_counts(prefix + "_SNPconfirmed", samples, annotation, columns, levels, confirmed, by_level)

    with open(args.output + "_mapping_summary.tsv", "w") as out:
        out.write("sample\taligner\tread_pairs_after_trimming\tread_pairs_counted\tpercent_counted\tgenes_found\n")
        for row in sorted(summary):
            out.write("\t".join(row) + "\n")
    if len(args.aligners) > 1:
        with open(args.output + "_" + "_vs_".join(args.aligners) + ".tsv", "w") as out:
            out.write("\t".join(["level", "name", "sample"] + args.aligners) + "\n")
            order = {level: i for i, level in enumerate(["gene_id", "gene_name"] + levels)}
            for key in sorted(compare, key=lambda k: (order[k[0]], k[1], k[2])):
                out.write("\t".join(list(key) + [str(compare[key].get(a, 0)) for a in args.aligners]) + "\n")


if __name__ == "__main__":
    main()
