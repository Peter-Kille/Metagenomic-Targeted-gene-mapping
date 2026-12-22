#!/usr/bin/env python3
"""
snp_read_guard.py
════════════════════════════════════════════════════════════════════════════════

Drop the few reads that make the AmrPlusPlus_SNP tool crash, so one read cannot
stop SNP verification for a whole sample.

SNP_Verification.py runs every read aligned to a SNP-confirmation gene through
its codon-mapping code, and any exception there aborts the whole sample. Its
codon mapping was written around bwa-style alignments; KMA alignments of noisy
reads occasionally have indel layouts (e.g. a short match followed by a long
deletion) that hit unhandled cases such as
    TypeError: unsupported operand type(s) for %: 'NoneType' and 'int'
in MappingQueryToReference.aaAlignment.

This script runs the tool's own per-read check (SNP_Verification_Processes.verify)
on every read aligned to a SNP-confirmation gene, catches any exception, and
writes a copy of the BAM without the reads that failed. The tool itself is not
changed. The dropped reads are listed in a TSV.

Run it from a folder holding the AmrPlusPlus_SNP files (SNP_Verification.py,
config.ini, SNP_Verification_Processes/, ...), as the runsnp step stages them.

Example
    python3 snp_read_guard.py -i sample.bam -o sample.guarded.bam \\
        --dropped sample.snp_dropped_reads.tsv -t 8
"""

import argparse
import configparser
import os
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor

import pysam


def load_tool(tool_dir):
    sys.path.insert(0, tool_dir)
    from SNP_Verification_Tools import Gene              # noqa: E402
    from SNP_Verification_Processes import verify        # noqa: E402
    from Bio import SeqIO                                 # noqa: E402
    return Gene, verify, SeqIO


def gene_info(tool_dir, config, SeqIO):
    """Same parsing of SNPinfo.fasta as SNP_Verification.parse_snp_info()."""
    fasta = config["SOURCE_FILES"]["SNP_INFO_FASTA"]
    if not os.path.isabs(fasta):
        fasta = os.path.join(tool_dir, fasta)
    info = {}
    for rec in SeqIO.parse(fasta, "fasta"):
        index = -1
        for _ in range(5):
            index = rec.name[index + 1:].find("|") + index + 1
        name = rec.name[:index]
        info[name + "|RequiresSNPConfirmation"] = [name, rec.seq, rec.name[index + 1:]]
    return info


def make_gene(Gene, gene_name, obj):
    """Same choice of Gene class as SNP_Verification.iterate()."""
    v = obj[2]
    if "Must:" in v:
        return (Gene.IntrinsicrRNA if "Nuc:" in v else Gene.IntrinsicProtein)(*obj)
    if "Hyper:" in v:
        return Gene.Hypersusceptible(*obj)
    if "FS-" in v:
        if "suppression" in v:
            return Gene.Suppressible(*obj)
        if "MEG_6142" in gene_name:
            return Gene.NormalProtein(*obj)
        return Gene.Frameshift(*obj)
    return (Gene.NormalrRNA if "Nuc:" in v else Gene.NormalProtein)(*obj)


def read_key(read):
    return (read.query_name, read.flag, read.reference_name, read.reference_start,
            read.cigarstring)


# Worker state, set once per process.
_W = {}


def _init(tool_dir, sorted_bam):
    Gene, verify, SeqIO = load_tool(tool_dir)
    config = configparser.ConfigParser()
    config.read(os.path.join(tool_dir, "config.ini"))
    _W.update(Gene=Gene, verify=verify, config=config, bam=sorted_bam,
              info=gene_info(tool_dir, config, SeqIO))


def check_gene(gene_name):
    """Return [(read key, error)] for reads of gene_name that crash the tool."""
    Gene, verify, config = _W["Gene"], _W["verify"], _W["config"]
    obj = _W["info"][gene_name]
    bad = []
    gene = make_gene(Gene, gene_name, obj)
    with pysam.AlignmentFile(_W["bam"], "rb") as bam:
        for read in bam.fetch(reference=gene_name):
            if read.cigarstring is None:
                continue
            try:
                verify(read, gene, config)
                gene.resetForNextRead()
            except Exception as e:  # noqa: BLE001 - any crash in the tool
                bad.append((read_key(read), "%s: %s" % (type(e).__name__, e)))
                gene = make_gene(Gene, gene_name, obj)   # state may be broken
    return bad


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("-i", "--input", required=True, help="Input BAM")
    ap.add_argument("-o", "--output", required=True, help="Output BAM without crashing reads")
    ap.add_argument("--dropped", required=True, help="TSV listing the dropped reads")
    ap.add_argument("--tool-dir", default=".", help="Folder with the AmrPlusPlus_SNP files")
    ap.add_argument("-t", "--threads", type=int, default=1)
    args = ap.parse_args()

    tool_dir = os.path.abspath(args.tool_dir)
    with tempfile.TemporaryDirectory(dir=".") as tmp:
        sorted_bam = os.path.join(tmp, "sorted.bam")
        pysam.sort("-@", str(args.threads), "-o", sorted_bam, args.input)
        pysam.index(sorted_bam)

        with pysam.AlignmentFile(sorted_bam, "rb") as bam:
            present = set(bam.references)

        _init(tool_dir, sorted_bam)
        genes = [g for g in _W["info"] if g in present]

        bad = []
        if genes:
            with ProcessPoolExecutor(max_workers=max(1, args.threads),
                                     initializer=_init,
                                     initargs=(tool_dir, sorted_bam)) as ex:
                for res in ex.map(check_gene, genes):
                    bad.extend(res)

    bad_keys = {k for k, _ in bad}
    with open(args.dropped, "w") as fh:
        fh.write("read\tflag\tgene\tpos\tcigar\terror\n")
        for (name, flag, ref, pos, cigar), err in bad:
            fh.write("%s\t%d\t%s\t%d\t%s\t%s\n" % (name, flag, ref, pos + 1, cigar, err))

    kept = dropped = 0
    with pysam.AlignmentFile(args.input, "rb") as src, \
            pysam.AlignmentFile(args.output, "wb", template=src) as dst:
        for read in src:
            if bad_keys and not read.is_unmapped and read_key(read) in bad_keys:
                dropped += 1
                continue
            dst.write(read)
            kept += 1

    sys.stderr.write("[snp_read_guard] checked %d SNP gene(s); dropped %d read(s) that "
                     "crash SNP verification, kept %d.\n" % (len(genes), dropped, kept))


if __name__ == "__main__":
    main()
