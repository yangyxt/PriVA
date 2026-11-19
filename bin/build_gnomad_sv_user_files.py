#!/usr/bin/env python3
"""Turn gnomAD-SV v4.1 sites into AnnotSV user files, one per SV type.

Input: the gnomAD-SV v4.1 site table that AnnotSV's annotation bundle
ships (Users/GRCh38/SVincludedInFt/gnomad.v4.1.sv.non_neuro_controls.
sites.formatted.sorted.bed.sauv, one site per line) and its header file
(...sites.header.tsv.sauv), which names the 978 columns. Columns are found
by name, so a smaller file with the same names works too.

Output, in --out-dir, laid out as AnnotSV reads Users/GRCh38/:

  SVincludedInFt/<prefix>_DEL.formatted.sorted.bed   DEL and DEL:ME:*
  SVincludedInFt/<prefix>_DUP.formatted.sorted.bed   DUP
  SVincludedInFt/<prefix>_INV.formatted.sorted.bed   INV
  AnyOverlap/<prefix>_INS.formatted.sorted.bed       INS and INS:ME:*

each with its .header.tsv. Run with -overlap 80 -reciprocal 1, AnnotSV
reports for a record the sites of a file that share at least 80% of
both lengths. An insertion covers one base in AnnotSV, so overlap cannot
match insertions: each gnomAD insertion is written as a window of
--insertion-distance bases on both sides of its position instead, and
AnnotSV reports every window the record touches. collect_annotsv.py then
applies the same-allele rule (the revised TruVari rule of
history_matcher) to the reported sites.

AnnotSV removes repeated values column by column when several sites
match, which would break the line-up of separate columns. So each line
carries one annotation column holding every field of the site, joined
by '|':

  site|type|start|end|svlen|an|ac|af|homozygotes|grpmax_af|
  grpmax_group|grpmax_an|filter

start and end are the site's own BED coordinates (not the window).
grpmax_group is the ancestry group whose frequency equals GRPMAX_AF,
and grpmax_an its allele number. BND, CPX, CTX and CNV sites (CNV:
multi-allelic copy-number sites without one allele frequency) are left
out and counted.
"""
import argparse
import collections
import gzip
import math
import os
import sys

GROUPS = ["afr", "ami", "amr", "asj", "eas", "fin", "mid", "nfe", "rmi",
          "sas"]
FIELDS = ["name", "svtype", "SVLEN", "AN", "AC", "AF", "N_HOMALT",
          "GRPMAX_AF", "FILTER"]
MODE = {"DEL": "SVincludedInFt", "DUP": "SVincludedInFt",
        "INV": "SVincludedInFt", "INS": "AnyOverlap"}


def open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def group_of(svtype):
    for kind in ("DEL", "INS"):
        if svtype == kind or svtype.startswith(kind + ":"):
            return kind
    return svtype if svtype in ("DUP", "INV") else None


def clean(value):
    value = (value or "").strip()
    for bad in ("|", ";", "\t"):
        value = value.replace(bad, "_")
    return value or "."


def number(text):
    try:
        return float(text)
    except (TypeError, ValueError):
        return 0.0


def same_number(a, b):
    try:
        x, y = float(a), float(b)
    except ValueError:
        return False
    return math.isclose(x, y, rel_tol=1e-9, abs_tol=0.0)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--bed", required=True)
    parser.add_argument("--header", required=True)
    parser.add_argument("--prefix", default="gnomAD_SV_v4_1")
    parser.add_argument("--insertion-distance", type=int, default=500)
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--counts", required=True)
    args = parser.parse_args()
    with open_text(args.header) as handle:
        names = handle.readline().rstrip("\n").lstrip("#").split("\t")
    ix = {n: i for i, n in enumerate(names)}
    need = FIELDS + ["AF_%s" % g for g in GROUPS] + \
        ["AN_%s" % g for g in GROUPS]
    missing = [n for n in need if n not in ix]
    if missing:
        sys.exit("%s lacks column(s): %s" % (args.header, ", ".join(missing)))
    counts = collections.Counter()
    lines = collections.defaultdict(list)
    width = len(names)
    with open_text(args.bed) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != width:
                sys.exit("a line has %d columns, the header %d"
                         % (len(f), width))
            get = lambda n: f[ix[n]]
            kind = group_of(get("svtype"))
            if kind is None:
                counts["left_out:%s" % get("svtype")] += 1
                continue
            chrom = f[0][3:] if f[0].startswith("chr") else f[0]
            start, end = int(f[1]), int(f[2])
            grp, grp_an = ".", "."
            top = get("GRPMAX_AF")
            for g in GROUPS:
                if same_number(get("AF_%s" % g), top):
                    an = get("AN_%s" % g)
                    if grp == "." or number(an) > number(grp_an):
                        grp, grp_an = g, an
            counts["grpmax_group:%s" % ("found" if grp != "." else
                                        "not_found")] += 1
            packed = "|".join(clean(v) for v in [
                get("name"), get("svtype"), str(start), str(end),
                get("SVLEN"), get("AN"), get("AC"), get("AF"),
                get("N_HOMALT"), top, grp, grp_an, get("FILTER")])
            if kind == "INS":
                d = args.insertion_distance
                lo, hi = max(0, start - d - 1), start + d + 2
            else:
                lo, hi = start, end
            lines[kind].append((chrom, lo, hi, packed))
            counts["kept:%s" % kind] += 1
            counts["filter:%s:%s" % (kind, "PASS" if get("FILTER") ==
                                     "PASS" else "other")] += 1
    for kind, mode in MODE.items():
        folder = os.path.join(args.out_dir, mode)
        os.makedirs(folder, exist_ok=True)
        if not lines.get(kind):
            # AnnotSV warns on an empty user file and drops its header;
            # without a file the records of this type read not_assessed
            counts["no_sites:%s" % kind] += 1
            continue
        stem = os.path.join(folder, "%s_%s" % (args.prefix, kind))
        with open(stem + ".header.tsv", "w") as out:
            out.write("#chrom\tstart\tend\t%s_%s_sites\n"
                      % (args.prefix, kind))
        # AnnotSV sorts its own files with LC_ALL=C sort -k1,1 -k2,2n
        rows = sorted(lines.get(kind, []),
                      key=lambda r: (r[0].encode(), r[1], r[2]))
        with open(stem + ".formatted.sorted.bed", "w") as out:
            for chrom, lo, hi, packed in rows:
                out.write("%s\t%d\t%d\t%s\n" % (chrom, lo, hi, packed))
    with open(args.counts, "w") as out:
        out.write("item\tvalue\n")
        out.write("insertion_window_each_side\t%d\n" % args.insertion_distance)
        for k in sorted(counts):
            out.write("%s\t%d\n" % (k, counts[k]))


if __name__ == "__main__":
    main()
