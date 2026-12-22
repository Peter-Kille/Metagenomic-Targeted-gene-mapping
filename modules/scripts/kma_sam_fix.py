#!/usr/bin/env python3
"""
kma_sam_fix.py
════════════════════════════════════════════════════════════════════════════════

Make KMA's SAM output (kma -sam) look like what the rest of AMR++ expects from
`bwa mem`, so the downstream samtools / alignment_analyzer.py / SNP steps work
unchanged:

  * QNAME   KMA keeps the whole FASTQ header line, including anything after the
            first space and any /1 /2 suffix, so the two mates of a pair end up
            with different names. The name is cut at the first whitespace and a
            trailing /1 or /2 is removed, the same as bwa does.
  * QUAL    KMA writes '*' for every read. Base qualities are restored from the
            input FASTQ files (reversed for reverse-strand records, and cut to
            the part of the read KMA kept if it trimmed the read).
  * @RG     An @RG header line and an RG:Z tag on every record are added, the
            equivalent of bwa mem -R.
  * CIGAR   Insertions at either end of an alignment become soft clips and
            deletions there are dropped, as bwa would write them; the SNP
            verification tool crashes on alignments that start with an indel.
  * Records where neither the read nor its mate hit any template are dropped
    (keep them with --keep-unmapped). They carry no AMR information.

The SAM is streamed twice rather than held in memory; only the names, bases
and qualities of reads that need restoring are kept.

Only the Python standard library is used, so this runs in any container that
has python3.

Example
    kma ... -sam 2> kma.log | gzip > sample.kma.sam.gz
    python3 kma_sam_fix.py --sam sample.kma.sam.gz --mode pe \\
        --fastq sample_R1.fastq.gz sample_R2.fastq.gz \\
        --rg-id sample --sample sample > sample.sam
"""

import argparse
import gzip
import re
import sys

_SUFFIX = re.compile(r"/[12]$")
_CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def open_text(path):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt")
    return open(path, "rt")


def clean_name(name):
    name = name.split(None, 1)[0] if name else name
    return _SUFFIX.sub("", name)


def trim_end_indels(f):
    """Turn insertions at either end of an alignment into soft clips, and drop
    deletions there (moving POS past a leading one).

    KMA can start or end an alignment with an indel (e.g. 2I3=1X...), which
    bwa never does: it soft-clips instead. The AmrPlusPlus_SNP tool crashes on
    such reads (TypeError in MappingQueryToReference.aaAlignment), so they are
    rewritten the way bwa would write them. NM/MD are recomputed afterwards by
    samtools calmd.
    """
    if f[5] == "*":
        return
    ops = [(int(n), op) for n, op in _CIGAR.findall(f[5])]
    if not ops:
        return

    def trim(ops):
        # ops are in alignment order; returns ops and reference bases removed
        lead_h = []
        while ops and ops[0][1] == "H":
            lead_h.append(ops.pop(0))
        clip, ref_shift = 0, 0
        while ops and ops[0][1] in "SID":
            n, op = ops.pop(0)
            if op in "SI":
                clip += n
            else:
                ref_shift += n
        if clip:
            ops.insert(0, (clip, "S"))
        return lead_h + ops, ref_shift

    new, lead_shift = trim(ops)
    rev, _ = trim(new[::-1])
    new = rev[::-1]
    if not any(op in "M=X" for _, op in new):
        return
    f[5] = "".join("%d%s" % (n, op) for n, op in new)
    if lead_shift and f[3] != "0":
        f[3] = str(int(f[3]) + lead_shift)


def keep_record(f, keep_unmapped):
    """Drop records where neither the read nor its mate hit any template."""
    return keep_unmapped or f[2] != "*" or f[6] not in ("*", "=")


def mate_of(flag):
    if flag & 0x40:
        return 1
    if flag & 0x80:
        return 2
    return 0


def revcomp(seq):
    return seq.translate(_COMP)[::-1]


def read_fastq(path):
    fh = open_text(path)
    try:
        while True:
            header = fh.readline()
            if not header:
                return
            seq = fh.readline().rstrip("\n\r")
            fh.readline()
            qual = fh.readline().rstrip("\n\r")
            yield clean_name(header[1:].rstrip("\n\r")), seq, qual
    finally:
        fh.close()


def fastq_records(mode, fastqs):
    """Yield (name, mate, seq, qual) in the mate numbering SAM flags use."""
    if mode == "pe":
        for mate, path in ((1, fastqs[0]), (2, fastqs[1])):
            for name, seq, qual in read_fastq(path):
                yield name, mate, seq, qual
    elif mode == "int":
        for path in fastqs:
            for i, (name, seq, qual) in enumerate(read_fastq(path)):
                yield name, 1 if i % 2 == 0 else 2, seq, qual
    else:
        for path in fastqs:
            for name, seq, qual in read_fastq(path):
                yield name, 0, seq, qual


def restore_qual(sam_seq, flag, fq_seq, fq_qual):
    """Return the FASTQ qualities that line up with sam_seq, or None.

    KMA's 0x10 flag does not always say which way round SEQ is written (for
    example it reverse-complements read 2 of a pair before mapping), so both
    orientations are tried, starting with the one the flag implies.
    """
    if len(fq_seq) != len(fq_qual):
        return None
    target = sam_seq.upper()
    fwd = (fq_seq.upper(), fq_qual)
    rev = (revcomp(fq_seq).upper(), fq_qual[::-1])
    for seq, qual in ((rev, fwd) if flag & 0x10 else (fwd, rev)):
        if seq == target:
            return qual
        pos = seq.find(target)
        if pos >= 0:
            return qual[pos:pos + len(target)]
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--sam", required=True, help="KMA SAM file, plain or gzipped (read twice)")
    ap.add_argument("--fastq", nargs="+", required=True, help="FASTQ file(s) given to KMA")
    ap.add_argument("--mode", choices=("pe", "se", "int"), required=True,
                    help="pe: --fastq R1 R2; se: single-end reads; int: interleaved pairs")
    ap.add_argument("--rg-id", default=None, help="Read group ID to add (with --sample)")
    ap.add_argument("--sample", default=None, help="Read group SM to add")
    ap.add_argument("-o", "--output", default="-", help="Output SAM (default stdout)")
    ap.add_argument("--keep-end-indels", dest="trim_end_indels", action="store_false",
                    help="Keep indels at alignment ends as KMA wrote them (by default they "
                         "are soft-clipped/dropped, as bwa would write them)")
    ap.add_argument("--trim-end-indels", dest="trim_end_indels", action="store_true",
                    help="Soft-clip/drop indels at alignment ends (default)")
    ap.set_defaults(trim_end_indels=True)
    ap.add_argument("--keep-unmapped", action="store_true",
                    help="Also keep records where neither the read nor its mate hit a "
                         "template (dropped by default; they carry no AMR information)")
    args = ap.parse_args()

    if args.mode == "pe" and len(args.fastq) != 2:
        ap.error("--mode pe needs exactly two --fastq files (R1 R2)")

    # Pass 1: collect the header and the names of reads that need qualities.
    # Records are streamed, not held in memory: a KMA SAM can hold tens of
    # millions of records for a large metagenome.
    header, wanted, n_records = [], set(), 0
    with open_text(args.sam) as fh:
        for line in fh:
            if line.startswith("@"):
                header.append(line)
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 11 or not keep_record(f, args.keep_unmapped):
                continue
            n_records += 1
            if f[10] == "*" and f[9] != "*":
                wanted.add(clean_name(f[0]))

    if not header:
        sys.stderr.write(
            "[kma_sam_fix] ERROR: %s has no SAM header, so KMA wrote no SAM output. "
            "Check the kma_map task's .command.err and *.kma.log for why KMA failed "
            "(for example it ran out of memory or time).\n" % args.sam)
        sys.exit(1)

    # Pass 2: pick those reads' sequence and qualities out of the FASTQ files.
    found = {}
    if wanted:
        for name, mate, seq, qual in fastq_records(args.mode, args.fastq):
            if name in wanted:
                # Names should be unique per mate, but keep every copy in case
                # they are not; the sequence decides which copy is the right one.
                found.setdefault(name, []).append((mate, seq, qual))
    del wanted

    # Pass 3: stream the SAM again and write the fixed copy.
    out = sys.stdout if args.output == "-" else open(args.output, "w")
    missing = 0
    try:
        rg = None
        if args.rg_id:
            rg = args.rg_id
            sm = args.sample or args.rg_id
            rg_line = "@RG\tID:%s\tSM:%s\n" % (rg, sm)
            # @RG goes after @HD/@SQ, before @PG.
            pg_at = next((i for i, h in enumerate(header) if h.startswith("@PG")), len(header))
            header = header[:pg_at] + [rg_line] + header[pg_at:]
        out.writelines(header)

        with open_text(args.sam) as fh:
            for line in fh:
                if line.startswith("@"):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 11 or not keep_record(f, args.keep_unmapped):
                    continue
                f[0] = clean_name(f[0])
                flag = int(f[1])
                if args.trim_end_indels and not flag & 0x4:
                    trim_end_indels(f)
                if f[10] == "*" and f[9] != "*":
                    qual = None
                    mate = mate_of(flag)
                    # Try the mate the flag names first, then any other copy of the read
                    # (KMA writes some pair members without the 0x40/0x80 flags).
                    candidates = sorted(found.get(f[0], ()), key=lambda c: c[0] != mate)
                    for _, fq_seq, fq_qual in candidates:
                        qual = restore_qual(f[9], flag, fq_seq, fq_qual)
                        if qual is not None:
                            break
                    if qual is not None:
                        f[10] = qual
                    else:
                        missing += 1
                if rg:
                    f = [x for x in f if not x.startswith("RG:Z:")] + ["RG:Z:" + rg]
                out.write("\t".join(f) + "\n")
    finally:
        if out is not sys.stdout:
            out.close()

    sys.stderr.write("[kma_sam_fix] %d record(s) written.\n" % n_records)
    if missing:
        sys.stderr.write("[kma_sam_fix] %d record(s) kept QUAL '*': read not found in "
                         "the FASTQ input or sequence did not match.\n" % missing)


if __name__ == "__main__":
    main()
