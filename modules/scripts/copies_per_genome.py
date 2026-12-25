#!/usr/bin/env python3
"""
copies_per_genome.py - express the DIAMOND counts of the genes of interest as copies per 100 bacterial genomes.

rpoB has one copy in nearly every bacterial genome, so
  copies per genome = (read pairs of the gene / its length) / (read pairs of rpoB / its length)
This corrects for sequencing depth, gene length and genome size, so samples and genes can be compared.

The 95% range shows how much a count can vary by chance (exact Poisson limits). The detection limit is the
abundance at which 3 read pairs are expected: a gene with a count of 0 is, with 95% confidence, rarer than that.

Only the Python standard library is used.
"""
import argparse
import math
import os

from merge_counts import read_rows


def poisson_at_most(count, mean):
    """Chance of finding this count or less"""
    if mean == 0:
        return 1.0
    return sum(math.exp(i * math.log(mean) - mean - math.lgamma(i + 1)) for i in range(count + 1))


def poisson_limits(count):
    """The exact 95% range of the mean, given one count"""
    def solve(function, target):        # function falls as the mean rises
        low, high = 0.0, count + 10 * math.sqrt(count + 1) + 10
        for _ in range(100):
            middle = (low + high) / 2
            low, high = (middle, high) if function(middle) > target else (low, middle)
        return low
    lower = solve(lambda mean: poisson_at_most(count - 1, mean), 0.975) if count else 0.0
    return lower, solve(lambda mean: poisson_at_most(count, mean), 0.025)


def main():
    parser = argparse.ArgumentParser(description="Copies per 100 genomes, from the DIAMOND counts and rpoB")
    parser.add_argument("--samples", required=True)
    parser.add_argument("--counts", required=True, help="folder with <sample>.kinds.tsv")
    parser.add_argument("--lengths", required=True, help="protein_lengths.tsv of prepare_proteins.py")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    lengths = {(kind, gene): int(length) for kind, gene, length in read_rows(args.lengths)}
    genes = sorted(gene for kind, gene in lengths if kind == "GENE")
    with open(args.samples) as fh:
        samples = fh.read().split()

    with open(args.output, "w") as out:
        out.write("\t".join(["sample", "gene", "read_pairs", "rpoB_read_pairs", "lookalike_read_pairs",
                             "copies_per_100_genomes", "lowest_95", "highest_95", "detection_limit", "note"]) + "\n")
        for sample in samples:
            counts = {(kind, gene): int(n) for kind, gene, n in
                      read_rows(os.path.join(args.counts, sample + ".kinds.tsv"))}
            rpob = counts.get(("RPOB", "all"), 0)
            for gene in genes:
                pairs = counts.get(("GENE", gene), 0)
                row = [sample, gene, str(pairs), str(rpob), str(counts.get(("LOOKALIKE", "all"), 0))]
                if rpob:
                    one_pair = 100.0 * lengths["RPOB", "all"] / lengths["GENE", gene] / rpob
                    low, high = poisson_limits(pairs)
                    row += ["%.3g" % (n * one_pair) for n in (pairs, low, high, 3)]
                else:
                    row += ["NA"] * 4
                note = "not found" if pairs == 0 else "too few reads to compare samples" if pairs < 10 else ""
                if rpob < 100:
                    note = "too few rpoB reads"
                out.write("\t".join(row + [note]) + "\n")


if __name__ == "__main__":
    main()
