#!/usr/bin/env python3
"""
count_diamond.py - count the read pairs of one sample from its DIAMOND search, per gene and per level.

A read pair counts once. The scores of its two reads are added up per protein, and the pair belongs to the protein
with the highest total. It is counted for a gene of interest only if
  - no look-alike and no rpoB protein scores as high, and
  - at least one read matches that gene with enough identity over enough amino acids

Taxonomy: the pair gets a name at a level only if
  - all genes that score within 5% of the best one have the same name there, and
  - the match is similar enough for that level (--rank-identity). Levels without a limit only need the first rule
Below that, it is counted as unresolved_<last name>, so that every level adds up to the same total.

Output (PREFIX is given with --output): the same tables as count_genes_taxa.py
  PREFIX.genes.tsv      gene_id, count (the best-matching gene, which is not proof of the organism)
  PREFIX.levels.tsv     level, name (the lineage down to that level, separated by ";;"), count
  PREFIX.coverage.tsv   gene_id, length, covered_bases, breadth, reads, reads_mapq0 (reads that fit another gene as well)
  PREFIX.kinds.tsv      kind (GENE, LOOKALIKE, RPOB), gene name, read pairs

Only the Python standard library is used.
"""
import argparse
import gzip
from collections import Counter, defaultdict, namedtuple

from count_genes_taxa import SEPARATOR, read_annotation

NEAR_EQUAL = 0.95       # genes with at least this share of the best score count as equally good

Hit = namedtuple("Hit", "protein identity length score start end")


def read_hits(path):
    """Return {read pair: [hits of this read]}. Columns: see 4C-diamond_array.sh"""
    reads = defaultdict(list)
    with gzip.open(path, "rt") as fh:
        for line in fh:
            read, protein, identity, length, score, start, end = line.rstrip("\n").split("\t")
            pair = read[:-2] if read.endswith(("/1", "/2")) else read
            reads[pair].append(Hit(protein, float(identity), int(length), float(score), int(start), int(end)))
    return reads


def supported_lineage(genes, identity, annotation, levels, limits):
    """The names of all levels, as far down as the read supports them"""
    names, last, resolved = [], "", True
    for level in levels:
        found = {annotation[gene][level] for gene in genes}
        resolved = resolved and len(found) == 1 and identity >= limits.get(level, 0)
        if resolved:
            last = found.pop()
            names.append(last)
        else:
            names.append("unresolved_" + last if last else "unresolved")
    return names


def main():
    parser = argparse.ArgumentParser(description="Count read pairs from a DIAMOND search")
    parser.add_argument("--hits", nargs=2, required=True, help="DIAMOND tables of read 1 and read 2")
    parser.add_argument("--annotation", required=True)
    parser.add_argument("--min-identity", type=float, required=True, help="percent")
    parser.add_argument("--min-length", type=int, required=True, help="aligned amino acids")
    parser.add_argument("--rank-identity", default="", help="lowest identity per level, e.g. family:90,genus:95")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    annotation, levels = read_annotation(args.annotation)
    has_gene = "gene" in next(iter(annotation.values()))
    limits = {level: float(limit) for level, limit in (item.split(":") for item in args.rank_identity.split(",") if item)}
    mates = [read_hits(path) for path in args.hits]

    kinds, gene_counts, reads, ties = Counter(), Counter(), Counter(), Counter()
    level_counts = {level: Counter() for level in (["gene"] if has_gene else []) + levels}
    covered = defaultdict(set)
    for pair in sorted(set(mates[0]) | set(mates[1])):
        hits = [mate.get(pair, []) for mate in mates]

        # 1. Add up the scores of both reads, and find the best protein. A gene has to beat the others, not equal them
        scores = Counter()
        for read in hits:
            best_per_protein = {}
            for hit in read:
                best_per_protein[hit.protein] = max(hit.score, best_per_protein.get(hit.protein, 0))
            scores.update(best_per_protein)
        best = min(scores, key=lambda protein: (-scores[protein], protein.startswith("GENE|"), protein))
        kind, gene = best.split("|", 1)

        # 2. Is the match good enough?
        matches = [max((hit for hit in read if hit.protein == best), key=lambda hit: hit.score, default=None)
                   for read in hits]
        matches = [hit for hit in matches
                   if hit and hit.identity >= args.min_identity and hit.length >= args.min_length]
        if not matches:
            continue
        if kind != "GENE":
            kinds[kind, "all"] += 1
            continue

        # 3. Count it
        gene_name = annotation[gene]["gene"] if has_gene else "all"
        kinds[kind, gene_name] += 1
        gene_counts[gene] += 1
        near = [protein.split("|", 1)[1] for protein, score in scores.items()
                if protein.startswith("GENE|") and score >= NEAR_EQUAL * scores[best]]
        tied = sum(score == scores[best] for score in scores.values()) > 1
        for hit in matches:
            reads[gene] += 1
            ties[gene] += tied
            covered[gene].update(range(hit.start, hit.end + 1))
        identity = sum(hit.identity * hit.length for hit in matches) / sum(hit.length for hit in matches)
        lineage = supported_lineage(near, identity, annotation, levels, limits)
        if has_gene:
            level_counts["gene"][gene_name] += 1
        for number, level in enumerate(levels, 1):
            level_counts[level][SEPARATOR.join(lineage[:number])] += 1

    with open(args.output + ".genes.tsv", "w") as out:
        out.write("gene_id\tcount\n")
        for gene, n in sorted(gene_counts.items()):
            out.write("%s\t%d\n" % (gene, n))
    with open(args.output + ".levels.tsv", "w") as out:
        out.write("level\tname\tcount\n")
        out.write("fragments\tall\t%d\n" % sum(gene_counts.values()))
        for level, counts in level_counts.items():
            for name, n in sorted(counts.items()):
                out.write("%s\t%s\t%d\n" % (level, name, n))
    with open(args.output + ".coverage.tsv", "w") as out:
        out.write("gene_id\tlength\tcovered_bases\tbreadth\treads\treads_mapq0\n")
        for gene in sorted(reads):
            length = int(annotation[gene]["length"])
            bases = min(length, 3 * len(covered[gene]))
            out.write("%s\t%d\t%d\t%.4f\t%d\t%d\n" % (gene, length, bases, bases / length, reads[gene], ties[gene]))
    with open(args.output + ".kinds.tsv", "w") as out:
        out.write("kind\tgene\tread_pairs\n")
        for (kind, gene), n in sorted(kinds.items()):
            out.write("%s\t%s\t%d\n" % (kind, gene, n))
    print("Read pairs: %s" % ", ".join("%s %s: %d" % (kind, gene, n) for (kind, gene), n in sorted(kinds.items())))


if __name__ == "__main__":
    main()
