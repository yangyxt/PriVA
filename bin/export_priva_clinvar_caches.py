#!/usr/bin/env python3
"""Write two flat tables from PriVA's ClinVar caches.

Inputs are PriVA's own pickles (ClinVar annotated with VEP; public
data): the amino-acid change cache, the splice change cache and the
exon cache. Only load files you trust: reading a pickle can run code.
The splice cache is large (1.2 GB on disk); give the task 24 GB.

Output 1, transcripts: one line per transcript and cache ('aa' or
'splice') holding a pathogenic or likely pathogenic record at two
stars or better. The test is that of PriVA's
summarize_clinvar_gene_pathogenicity.
Output 2, exons: transcript, exon key ('4/36'), then the median and
the largest population allele frequency of the pathogenic ClinVar
variants in that exon, and their number. PriVA's PVS1 reads the
median.

The exon table can be written alone: leave out --aa-pickle,
--splice-pickle and --out-transcripts.
"""
import argparse
import gzip
import pickle
import re
import sys

STARS = {"practice_guideline": 4, "reviewed_by_expert_panel": 3,
         "criteria_provided,_multiple_submitters,_no_conflicts": 2}


def qualifies(clnsig, revstat):
    tokens = {t.strip().lower()
              for t in re.split(r"[,/|;]", str(clnsig)) if t.strip()}
    if not ({"pathogenic", "likely_pathogenic"} & tokens):
        return False
    return STARS.get(revstat, 0) >= 2


def load(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rb") as handle:
        return pickle.load(handle)


def aa_qualifies(positions):
    for by_hgvsp in positions.values():
        for info in by_hgvsp.values():
            for sig, status in zip(info.get("CLNSIG", []),
                                   info.get("CLNREVSTAT", [])):
                if qualifies(sig, status):
                    return True
    return False


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--exon-af-pickle", required=True)
    parser.add_argument("--aa-pickle")
    parser.add_argument("--splice-pickle")
    parser.add_argument("--out-transcripts")
    parser.add_argument("--out-exon-af", required=True)
    args = parser.parse_args()
    given = [args.aa_pickle, args.splice_pickle, args.out_transcripts]
    if any(given) and not all(given):
        sys.exit("give --aa-pickle, --splice-pickle and "
                 "--out-transcripts together, or none of them")

    exons = load(args.exon_af_pickle)
    raw = open(args.out_exon_af, "wb")
    out = gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0)
    n_exons = 0
    for tx in sorted(exons):
        for key in sorted(exons[tx]):
            v = exons[tx][key]
            out.write(("%s\t%s\t%r\t%r\t%d\n" % (
                tx, key, float(v[0]), float(v[2]), len(v[4]))).encode())
            n_exons += 1
    out.close()
    raw.close()
    del exons
    if not any(given):
        sys.stderr.write("exon entries %d\n" % n_exons)
        return

    lines = set()
    data = load(args.aa_pickle)
    lines.update((tx, "aa") for tx, positions in data.items()
                 if aa_qualifies(positions))
    del data
    data = load(args.splice_pickle)
    lines.update(
        (tx, "splice") for tx, records in data.items()
        if any(qualifies(r.get("clinvar_sig"), r.get("clinvar_review"))
               for r in records))
    del data
    with open(args.out_transcripts, "w") as handle:
        for tx, source in sorted(lines):
            handle.write("%s\t%s\n" % (tx, source))
    sys.stderr.write("exon entries %d, transcript lines %d\n"
                     % (n_exons, len(lines)))


if __name__ == "__main__":
    main()
