#!/usr/bin/env python3
"""
count_genes_taxa.py - count the read pairs of one sample per gene and per level.

The BAM is read and filtered with the functions of alignment_analyzer.py from AMR++, so the gene
counts follow the same rules as AMR++: a read pair is one fragment and counts once.
If its two reads hit different genes:
  - and both genes belong to the same group (the MEGARes "group" level, or the "gene" column of a
    taxonomy file), only the better-matching gene gets the count
  - otherwise both genes get one count

Counts per level (class, mechanism, ... or domain, phylum, ... species):
  --level-counting sum        the sum of the gene counts, as is usual for MEGARes
  --level-counting fragment   every fragment counts once per taxon, also when it hits two genes of that taxon

Output (PREFIX is given with --output)
  PREFIX.genes.tsv      gene_id, count
  PREFIX.levels.tsv     level, name (the lineage down to that level, separated by ";;"), count
  PREFIX.coverage.tsv   gene_id, length, covered_bases, breadth, reads, reads_mapq0
"""
import argparse
import sys
from collections import Counter, defaultdict

SEPARATOR = ";;"


def read_annotation(path):
    """Return ({gene_id: {column: value}}, [levels])."""
    with open(path) as fh:
        columns = fh.readline().rstrip("\n").split("\t")
        rows = (line.rstrip("\n").split("\t") for line in fh)
        table = {row[0]: dict(zip(columns, row)) for row in rows}
    return table, [c for c in columns if c not in ("gene_id", "length", "description", "gene")]


def level_name(annotation, levels, level):
    """The lineage down to this level, so that two families with a genus of the same name stay apart."""
    if level == "gene":
        return annotation["gene"]
    return SEPARATOR.join(annotation[l] for l in levels[:levels.index(level) + 1])


def best_gene(entries_per_gene):
    """The gene this read matches best (entries are mapq, query coverage, matching query coverage)."""
    return min((-max(e[2] for e in entries), gene) for gene, entries in entries_per_gene.items())


def check_aligner(bam, aligner):
    """Stop if the BAM was made by another aligner than the folder it is in says."""
    programs = [line.get("PN", line.get("ID", "")).lower() for line in bam.header.to_dict().get("PG", [])]
    made_by = [name for name in ("bwa", "kma") if name in programs]
    print("BAM made by: %s (expected %s)" % (", ".join(made_by) or "not recorded", aligner))
    if made_by and made_by != [aligner]:
        sys.exit("ERROR: the BAM in the %s folder was made by %s" % (aligner, ", ".join(made_by)))


class ScoreFilter:
    """The BAM without the alignments that score below min_score (their AS tag).

    Both aligners give 1 point per matching base, so a score of 30 needs at least 30 matching bases.
    BWA normally leaves out alignments below 30, but not if both reads of a pair have one. Without this
    filter, pairs of which only about 20 bases match by chance are counted.
    """
    def __init__(self, bam, min_score):
        self.bam, self.min_score, self.dropped = bam, min_score, 0

    def get_reference_name(self, reference_id):
        return self.bam.get_reference_name(reference_id)

    def fetch(self, **options):
        for read in self.bam.fetch(**options):
            if not read.is_unmapped and read.has_tag("AS") and read.get_tag("AS") < self.min_score:
                self.dropped += 1
            else:
                yield read


def main():
    parser = argparse.ArgumentParser(description="Count read pairs per gene and per level.")
    parser.add_argument("--bam", required=True)
    parser.add_argument("--annotation", required=True)
    parser.add_argument("--aligner", choices=["bwa", "kma"], help="stop if the BAM was not made by this aligner")
    parser.add_argument("--analyzer-dir", required=True, help="folder with alignment_analyzer.py")
    parser.add_argument("--level-counting", choices=["sum", "fragment"], default="fragment")
    parser.add_argument("--min-identity", type=float, default=0)
    parser.add_argument("--min-query-coverage", type=float, default=0)
    parser.add_argument("--min-gene-fraction", type=float, default=0)
    parser.add_argument("--min-mapq", type=int, default=0)
    parser.add_argument("--min-score", type=int, default=0, help="minimum alignment score")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    sys.path.insert(0, args.analyzer_dir)
    import alignment_analyzer as aa

    annotation, levels = read_annotation(args.annotation)
    group_column = "group" if "group" in levels else "gene"

    bam = aa.open_alignment(args.bam)
    if args.aligner:
        check_aligner(bam, args.aligner)
    lengths = aa.get_reference_lengths(bam)
    if args.min_score > 0:
        bam = ScoreFilter(bam, args.min_score)
    result = aa.aggregate_per_read_and_alignment_counts(
        bam, min_mapq=args.min_mapq, min_query_coverage=args.min_query_coverage,
        cigar_aware_coverage=True, edge_aware_qcov=True, ref_lengths=lengths, min_identity=args.min_identity)
    per_read, covered = result[0], result[3]
    if args.min_score > 0:
        print("%d alignments left out with a score below %d" % (bam.dropped, args.min_score))
    breadth = aa.calculate_gene_fractions(covered, lengths)
    passing = aa.get_passing_genes(breadth, args.min_gene_fraction)

    # 1. The best gene of every read, and which reads belong to the same fragment
    fragments = defaultdict(list)
    reads, reads_mapq0 = Counter(), Counter()
    for read_id, info in per_read.items():
        hits = {g: e for g, e in info["primary_genes"].items() if passing is None or g in passing}
        if not hits:
            continue
        score, gene = best_gene(hits)
        fragment = read_id[:-2] if read_id.endswith(("/1", "/2")) else read_id
        fragments[fragment].append((score, gene))
        for g, entries in hits.items():
            reads[g] += len(entries)
            reads_mapq0[g] += sum(1 for e in entries if e[0] == 0)

    # 2. Count every fragment
    all_levels = (["gene"] if "gene" in next(iter(annotation.values())) else []) + levels
    gene_counts = Counter()
    level_counts = {level: Counter() for level in all_levels}
    for entries in fragments.values():
        genes = sorted(set(gene for _, gene in entries))
        if len(genes) == 2:
            groups = [annotation[g].get(group_column, "") for g in genes]
            if groups[0] == groups[1] and groups[0] not in ("", "unnamed", "unclassified"):
                genes = [min(entries)[1]]
        gene_counts.update(genes)
        for level in all_levels:
            names = [level_name(annotation[g], levels, level) for g in genes]
            level_counts[level].update(names if args.level_counting == "sum" else set(names))

    # 3. Write the tables
    with open(args.output + ".genes.tsv", "w") as out:
        out.write("gene_id\tcount\n")
        for gene, n in sorted(gene_counts.items()):
            out.write("%s\t%d\n" % (gene, n))
    with open(args.output + ".levels.tsv", "w") as out:
        out.write("level\tname\tcount\n")
        out.write("fragments\tall\t%d\n" % len(fragments))
        for level in all_levels:
            for name, n in sorted(level_counts[level].items()):
                out.write("%s\t%s\t%d\n" % (level, name, n))
    with open(args.output + ".coverage.tsv", "w") as out:
        out.write("gene_id\tlength\tcovered_bases\tbreadth\treads\treads_mapq0\n")
        for gene in sorted(reads):
            out.write("%s\t%d\t%d\t%.4f\t%d\t%d\n" % (gene, lengths[gene], len(covered[gene]), breadth[gene],
                                                     reads[gene], reads_mapq0[gene]))
    print("%d fragments on %d genes" % (len(fragments), len(gene_counts)))


if __name__ == "__main__":
    main()
