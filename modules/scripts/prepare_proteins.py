#!/usr/bin/env python3
"""
prepare_proteins.py - check the protein files, and combine them into one FASTA for the DIAMOND database.

Three kinds of protein go into the database. A read belongs to the kind that it matches best:
  - the genes of interest. Every ID must also be in the nucleotide FASTA, which gives the gene and the lineage
  - look-alikes: related proteins that are not the gene. They keep reads of other enzymes from being counted
  - rpoB, a gene with one copy per bacterial genome, to express the counts as copies per genome

Output (PREFIX is given with --output)
  PREFIX.faa                the combined FASTA. IDs start with GENE|, LOOKALIKE| or RPOB|
  PREFIX.protein_lengths.tsv   kind, gene name, median length in amino acids

Only the Python standard library is used.
"""
import argparse
import statistics
import sys
from collections import defaultdict

from count_genes_taxa import read_annotation
from prepare_db import read_fasta


def stop(message):
    sys.exit("[prepare_proteins] ERROR: " + message)


def read_proteins(path):
    """Return {id: sequence}"""
    proteins = {}
    for name, _, sequence in read_fasta(path):
        sequence = sequence.upper().rstrip("*").replace("*", "X").replace("-", "")
        if name in proteins:
            stop("%s occurs more than once in %s" % (name, path))
        if not sequence:
            stop("%s in %s is empty" % (name, path))
        proteins[name] = sequence
    if all(set(sequence) <= set("ACGTUN") for sequence in proteins.values()):
        stop("%s holds nucleotide sequences. Proteins are needed here." % path)
    return proteins


def main():
    parser = argparse.ArgumentParser(description="Combine the proteins for the DIAMOND database")
    parser.add_argument("--proteins", required=True)
    parser.add_argument("--annotation", required=True, help="written by prepare_db.py")
    parser.add_argument("--lookalikes")
    parser.add_argument("--rpob", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    annotation, _ = read_annotation(args.annotation)
    genes = read_proteins(args.proteins)
    unknown = [name for name in genes if name not in annotation]
    if unknown:
        stop("%d of %d protein IDs are not in the nucleotide FASTA, for example: %s. Both files must come from the "
             "same GeneAndLineage run." % (len(unknown), len(genes), ", ".join(unknown[:3])))
    if len(genes) < len(annotation):
        print("WARNING: %d sequences of the nucleotide FASTA have no protein, so DIAMOND cannot find them"
              % (len(annotation) - len(genes)))
    lookalikes = read_proteins(args.lookalikes) if args.lookalikes else {}
    both = set(lookalikes) & set(genes)
    if both:
        stop("%d proteins are in both the gene and the look-alike file, for example: %s" % (len(both), min(both)))
    rpob = read_proteins(args.rpob)

    lengths = defaultdict(list)
    with open(args.output + ".faa", "w") as out:
        for kind, proteins in (("GENE", genes), ("LOOKALIKE", lookalikes), ("RPOB", rpob)):
            for name, sequence in proteins.items():
                out.write(">%s|%s\n%s\n" % (kind, name, sequence))
                gene = annotation[name].get("gene", "all") if kind == "GENE" else "all"
                lengths[kind, gene].append(len(sequence))
            print("%s: %d proteins" % (kind, len(proteins)))
    with open(args.output + ".protein_lengths.tsv", "w") as out:
        out.write("kind\tgene\tmedian_length\n")
        for (kind, gene), values in sorted(lengths.items()):
            out.write("%s\t%s\t%d\n" % (kind, gene, statistics.median(values)))


if __name__ == "__main__":
    main()
