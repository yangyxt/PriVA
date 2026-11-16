#!/usr/bin/env python3
"""Write PriVA's intolerant list as plain text, one domain per line.

Input: PriVA's all_intolerant_domains.<assembly>.pkl, a Python set of
'gene ID:source:domain ID' strings (written by PriVA's
scripts/am_pick_intolerant_domains.py; PriVA's runtime cache is a
conversion of this same file). Only load a file you trust: reading a
pickle can run code.
"""
import argparse
import gzip
import pickle
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--pickle", required=True)
    parser.add_argument("--out", required=True,
                        help="list to write (.txt.gz)")
    args = parser.parse_args()
    with open(args.pickle, "rb") as handle:
        domains = pickle.load(handle)
    if not isinstance(domains, (set, frozenset, list, tuple)):
        sys.exit("expected a set of strings, found "
                 + type(domains).__name__)
    lines = sorted(set(domains))
    for line in lines:
        if not isinstance(line, str) or line.count(":") < 2:
            sys.exit("unexpected entry: %r" % (line,))
    raw = open(args.out, "wb")
    out_gz = gzip.GzipFile(filename="", mode="wb", fileobj=raw,
                           mtime=0)
    out_gz.write(("\n".join(lines) + "\n").encode())
    out_gz.close()
    raw.close()
    sys.stderr.write("intolerant domains written: %d\n" % len(lines))


if __name__ == "__main__":
    main()
