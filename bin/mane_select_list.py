#!/usr/bin/env python3
"""List the MANE Select transcripts of an Ensembl annotation, and
optionally its protein-coding transcripts.

Nirvana 3.25.1 marks MANE Select only on RefSeq transcript entries,
never on Ensembl ones, so the Nirvana reader takes the Ensembl MANE
Select transcripts from the annotation instead. Input: a GTF or GFF3
(plain or .gz) whose transcript lines carry the tag MANE_Select.
Output: one transcript ID with version per line, sorted.

--protein-coding-out also writes the transcripts the annotation types
protein_coding (GTF transcript_biotype or transcript_type, GFF3
biotype). Nirvana's own transcript type 'mRNA' is wider: it also covers
Ensembl's nonsense_mediated_decay, non_stop_decay and protein_coding_LoF
transcripts (counted on the TruPath cohort, 20 November 2026), so the
Nirvana reader uses this list to count the protein-coding transcripts a
record touches (Filter A reads that count).
"""
import argparse
import gzip
import re
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--annotation", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--protein-coding-out",
                        help="also write the transcripts typed "
                             "protein_coding to this file")
    args = parser.parse_args()
    opener = gzip.open if args.annotation.endswith(".gz") else open
    ids = set()
    coding = set()
    with opener(args.annotation, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in ("transcript", "mRNA"):
                continue
            a = f[8]
            mane = re.search(r'tag[ =]"?[^;]*MANE_Select', a)
            typed = re.search(r'(?:transcript_biotype|transcript_type) '
                              r'"protein_coding"|(?:^|;)biotype='
                              r'protein_coding(?:;|$)', a)
            if not mane and not typed:
                continue
            tid = transcript_id(a)
            if tid is None:
                continue
            if mane:
                ids.add(tid)
            if typed:
                coding.add(tid)
    if not ids:
        sys.exit("no transcript with the tag MANE_Select found")
    with open(args.out, "w") as out:
        for tid in sorted(ids):
            out.write(tid + "\n")
    sys.stderr.write("MANE Select transcripts: %d\n" % len(ids))
    if args.protein_coding_out:
        if not coding:
            sys.exit("no transcript typed protein_coding found")
        with open(args.protein_coding_out, "w") as out:
            for tid in sorted(coding):
                out.write(tid + "\n")
        sys.stderr.write("protein-coding transcripts: %d\n" % len(coding))


def transcript_id(a):
    """The transcript ID with version, from GTF or GFF3 attributes."""
    m = re.search(r'transcript_id "([^"]+)"', a)
    if m:
        tid = m.group(1)
        v = re.search(r'transcript_version "([^"]+)"', a)
        if v and "." not in tid:
            tid += "." + v.group(1)
        return tid
    m = re.search(r"(?:^|;)ID=([^;]+)", a)
    if not m:
        return None
    tid = m.group(1).split(":", 1)[-1]
    v = re.search(r"(?:^|;)version=([^;]+)", a)
    if v and "." not in tid:
        tid += "." + v.group(1)
    return tid


if __name__ == "__main__":
    main()
