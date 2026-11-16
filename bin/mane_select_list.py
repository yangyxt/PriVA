#!/usr/bin/env python3
"""List the MANE Select transcripts of an Ensembl annotation.

Nirvana 3.25.1 marks MANE Select only on RefSeq transcript entries,
never on Ensembl ones, so the Nirvana reader takes the Ensembl MANE
Select transcripts from the annotation instead. Input: a GTF or GFF3
(plain or .gz) whose transcript lines carry the tag MANE_Select.
Output: one transcript ID with version per line, sorted.
"""
import argparse
import gzip
import re
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--annotation", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    opener = gzip.open if args.annotation.endswith(".gz") else open
    ids = set()
    with opener(args.annotation, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in ("transcript", "mRNA"):
                continue
            a = f[8]
            if not re.search(r'tag[ =]"?[^;]*MANE_Select', a):
                continue
            m = re.search(r'transcript_id "([^"]+)"', a)
            if m:
                tid = m.group(1)
                v = re.search(r'transcript_version "([^"]+)"', a)
                if v and "." not in tid:
                    tid += "." + v.group(1)
            else:
                m = re.search(r"(?:^|;)ID=([^;]+)", a)
                if not m:
                    continue
                tid = m.group(1).split(":", 1)[-1]
                v = re.search(r"(?:^|;)version=([^;]+)", a)
                if v and "." not in tid:
                    tid += "." + v.group(1)
            ids.add(tid)
    if not ids:
        sys.exit("no transcript with the tag MANE_Select found")
    with open(args.out, "w") as out:
        for tid in sorted(ids):
            out.write(tid + "\n")
    sys.stderr.write("MANE Select transcripts: %d\n" % len(ids))


if __name__ == "__main__":
    main()
