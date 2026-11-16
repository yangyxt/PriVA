#!/usr/bin/env python3
"""Read pext over the coding bases each nmd_projector row affects.

pext (proportion expressed across transcripts, gnomAD) says how much
of a gene's expression includes a base. PriVA reads it through VEP at
the variant's own bases and keeps the largest value. For a structural
variant the bases that matter are the coding bases of the exons it
changes, so this script reads the pext files there.

Region of a row = coding bases of the transcript that lie
  (a) in the exons named by nmd_projector's exons_affected, or
  (b) inside the record's own span (pos to end).

Inputs: an nmd_projector table (columns record, variant_id, chrom,
pos, end, transcript_id, exons_affected), the annotation nmd_projector
used (GTF or GFF3, plain or .gz), the all-tissue mean pext bigWig and
any number of tissue bigWig files. Needs pyBigWig.
"""
import argparse
import collections
import gzip
import math
import os
import re
import sys

import pyBigWig

EMPTY = "."
BASE_COLUMNS = [
    "record", "variant_id", "transcript_id",
    "expression_lookup_status", "expression_region", "coding_bases",
    "bases_with_pext", "pext_mean_max", "pext_mean_average",
]


def open_text(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path)


def bare_chrom(name):
    name = name[3:] if name.lower().startswith("chr") else name
    return "MT" if name == "M" else name


def attributes(text):
    """Transcript ID and version from a GTF or GFF3 attribute field."""
    if "transcript_id \"" in text:
        tid = re.search(r'transcript_id "([^"]+)"', text).group(1)
        ver = re.search(r'transcript_version "([^"]+)"', text)
        tid, _, dotted = tid.partition(".")
        return tid, ver.group(1) if ver else dotted
    found = None
    for key in ("Parent=", "ID="):
        m = re.search(r"(?:^|;)" + key + r"([^;]+)", text)
        if m:
            found = m.group(1).split(",")[0]
            break
    if found is None:
        return None, ""
    found = found.split(":", 1)[-1]
    tid, _, dotted = found.partition(".")
    ver = re.search(r"(?:^|;)version=([^;]+)", text)
    return tid, ver.group(1) if ver else dotted


def load_annotation(path, wanted):
    """transcript -> chrom, strand, version, exons, coding segments."""
    models = {}
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in (
                    "exon", "CDS", "stop_codon", "transcript", "mRNA"):
                continue
            tid, version = attributes(f[8])
            if tid not in wanted:
                continue
            model = models.setdefault(tid, {
                "chrom": bare_chrom(f[0]), "strand": f[6],
                "version": "", "exons": [], "coding": []})
            if version and f[2] in ("exon", "transcript", "mRNA"):
                model["version"] = version
            span = (int(f[3]), int(f[4]))
            if f[2] == "exon":
                model["exons"].append(span)
            elif f[2] in ("CDS", "stop_codon"):
                model["coding"].append(span)
    for model in models.values():
        exons = sorted(set(model["exons"]))
        if model["strand"] == "-":
            exons.reverse()
        model["exons"] = exons          # transcript order, number 1 first
        model["coding"] = merge(model["coding"])
    return models


def merge(spans):
    out = []
    for a, b in sorted(spans):
        if out and a <= out[-1][1] + 1:
            out[-1] = (out[-1][0], max(out[-1][1], b))
        else:
            out.append((a, b))
    return out


def clip(spans, lo, hi):
    out = []
    for a, b in spans:
        x, y = max(a, lo), min(b, hi)
        if x <= y:
            out.append((x, y))
    return out


class Pext:
    def __init__(self, path):
        self.bw = pyBigWig.open(path)
        if self.bw is None or not self.bw.isBigWig():
            sys.exit("not a bigWig file: " + path)
        self.names = {bare_chrom(c): (c, n)
                      for c, n in self.bw.chroms().items()}

    def has(self, chrom):
        return chrom in self.names

    def values(self, chrom, spans):
        name, length = self.names[chrom]
        out = []
        for a, b in spans:
            a, b = max(a, 1), min(b, length)
            if a > b:
                continue
            out.extend(v for v in self.bw.values(name, a - 1, b)
                       if not math.isnan(v))
        return out


def number(x):
    return format(x, ".6g")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--nmd-table", required=True)
    parser.add_argument("--annotation", required=True)
    parser.add_argument("--pext-mean", required=True)
    parser.add_argument("--pext-tissue", action="append", default=[],
                        help="tissue bigWig; may be given repeatedly")
    parser.add_argument("--out", required=True)
    parser.add_argument("--counts", required=True)
    args = parser.parse_args()

    wanted = set()
    with open_text(args.nmd_table) as handle:
        header = handle.readline().rstrip("\n").split("\t")
        col = {name: i for i, name in enumerate(header)}
        for needed in ("record", "variant_id", "chrom", "pos", "end",
                       "transcript_id", "exons_affected"):
            if needed not in col:
                sys.exit("column missing in the nmd_projector table: "
                         + needed)
        for line in handle:
            f = line.rstrip("\n").split("\t")
            wanted.add(f[col["transcript_id"]].split(".")[0])
    models = load_annotation(args.annotation, wanted)

    mean = Pext(args.pext_mean)
    tissues = []
    for path in sorted(args.pext_tissue):
        name = os.path.basename(path)
        name = name[:-3] if name.endswith(".bw") else name
        tissues.append((re.sub(r"[^A-Za-z0-9_]", "_", name),
                        Pext(path)))
    columns = BASE_COLUMNS + ["pext_%s_max" % n for n, _ in tissues]

    status_count = collections.Counter()
    low = 0
    memo = {}
    with open_text(args.nmd_table) as handle, \
            open(args.out, "w") as out:
        handle.readline()
        out.write("\t".join(columns) + "\n")
        for line in handle:
            f = line.rstrip("\n").split("\t")

            def get(name):
                v = f[col[name]] if col[name] < len(f) else ""
                return "" if v == EMPTY else v
            row = {name: EMPTY for name in columns}
            row["record"] = get("record") or EMPTY
            row["variant_id"] = get("variant_id") or EMPTY
            full_id = get("transcript_id")
            row["transcript_id"] = full_id or EMPTY
            tid, _, version = full_id.partition(".")
            model = models.get(tid)
            status = "assessed"
            region = []
            if model is None or not model["exons"]:
                status = "transcript_not_in_annotation"
            elif (version and model["version"]
                  and version != model["version"]):
                status = "transcript_version_differs"
            else:
                from_exons = []
                affected = get("exons_affected")
                if affected:
                    m = re.fullmatch(r"(\d+)(?:-(\d+))?/(\d+)", affected)
                    if (m is None
                            or int(m.group(3)) != len(model["exons"])):
                        status = "exon_count_differs"
                    else:
                        first = int(m.group(1))
                        last = int(m.group(2) or first)
                        for a, b in model["exons"][first - 1:last]:
                            from_exons += clip(model["coding"], a, b)
                from_span = []
                try:
                    pos = int(get("pos"))
                    end = int(get("end") or pos)
                except ValueError:
                    pos = end = None
                if (pos is not None
                        and bare_chrom(get("chrom")) == model["chrom"]):
                    from_span = clip(model["coding"], min(pos, end),
                                     max(pos, end))
                if status == "assessed":
                    region = merge(from_exons + from_span)
                    if not region:
                        status = "no_coding_bases_affected"
                    elif not mean.has(model["chrom"]):
                        status = "chromosome_not_in_pext"
                    else:
                        row["expression_region"] = (
                            "both" if from_exons and from_span
                            else "affected_exons" if from_exons
                            else "record_span")
            if region:
                row["coding_bases"] = str(
                    sum(b - a + 1 for a, b in region))
            if status == "assessed":
                key = (model["chrom"], tuple(region))
                if key not in memo:
                    values = mean.values(model["chrom"], region)
                    per_tissue = []
                    for _, pext in tissues:
                        tv = (pext.values(model["chrom"], region)
                              if pext.has(model["chrom"]) else [])
                        per_tissue.append(max(tv) if tv else None)
                    memo[key] = (len(values),
                                 max(values) if values else None,
                                 (sum(values) / len(values))
                                 if values else None, per_tissue)
                n, largest, average, per_tissue = memo[key]
                row["bases_with_pext"] = str(n)
                if n == 0:
                    status = "no_pext_value"
                else:
                    row["pext_mean_max"] = number(largest)
                    row["pext_mean_average"] = number(average)
                    low += largest < 0.1
                for (name, _), v in zip(tissues, per_tissue):
                    if v is not None:
                        row["pext_%s_max" % name] = number(v)
            row["expression_lookup_status"] = status
            status_count[status] += 1
            out.write("\t".join(row[c] for c in columns) + "\n")

    with open(args.counts, "w") as out:
        out.write("item\tvalue\n")
        out.write("rows\t%d\n" % sum(status_count.values()))
        for status, n in sorted(status_count.items()):
            out.write("status:%s\t%d\n" % (status, n))
        out.write("assessed_rows_with_pext_mean_max_below_0.1\t%d\n"
                  % low)
        out.write("transcripts_read_from_annotation\t%d\n"
                  % len(models))
        out.write("tissue_files\t%d\n" % len(tissues))


if __name__ == "__main__":
    main()
