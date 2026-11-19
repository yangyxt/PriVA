#!/usr/bin/env python3
"""Write the Nirvana reader's record table as a sites-only VCF for AnnotSV.

One symbolic allele per record, ID = the record's variant_id, so AnnotSV's
output joins back by ID. Positions and types only; no bases, no genotypes.
AnnotSV refuses a VCF without FORMAT, so one placeholder sample column is
added (GT 0/1), as in the earlier AnnotSV runs on HGSC.

  deletion, copy_number_loss         <DEL>
  tandem_duplication, duplication,
  copy_number_gain                   <DUP>
  insertion, mobile_element_insertion <INS> with SVLEN
  inversion                          <INV>

Records under --min-size bases (and SNV, MNV, deletion-insertions and
breakends) are left out and counted: AnnotSV ranks only deletions and
duplications and treats a breakend as a single point.
"""
import argparse
import gzip
import sys

EMPTY = "."
ALT = {"deletion": "DEL", "copy_number_loss": "DEL",
       "tandem_duplication": "DUP", "duplication": "DUP",
       "copy_number_gain": "DUP", "insertion": "INS",
       "mobile_element_insertion": "INS", "inversion": "INV"}


def open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def to_int(text):
    try:
        return int(text)
    except (TypeError, ValueError):
        return None


def ci_pair(text):
    """Nirvana's interval text such as '-10,10' or '[-10, 10]'."""
    parts = [to_int(x.strip(" []")) for x in (text or "").split(",")]
    parts = [p for p in parts if p is not None]
    return "%d,%d" % (parts[0], parts[-1]) if len(parts) == 2 else None


def decide(get, f, min_size):
    """Whether one record goes to AnnotSV: (key, alt, pos, end, size).

    key is written:<type>, left_out:<type> (a type AnnotSV is not given)
    or left_out_under_min_size:<type>; alt is None unless written.
    collect_annotsv.py uses the same function to say why a record has no
    AnnotSV line.
    """
    vt = get(f, "variant_type")
    alt = ALT.get(vt)
    pos = to_int(get(f, "pos"))
    end = to_int(get(f, "end")) or pos
    size = to_int(get(f, "sv_length"))
    if size is None or size == 0:
        ref_len = to_int(get(f, "ref_length")) or 0
        alt_len = to_int(get(f, "alt_length")) or 0
        size = (alt_len - ref_len) if vt in ("insertion",
                "mobile_element_insertion") else ((end or 0) - (pos or 0))
    size = abs(size)
    if alt is None or pos is None:
        return "left_out:%s" % vt, None, pos, end, size
    if size < min_size and not vt.startswith("copy_number"):
        return "left_out_under_min_size:%s" % vt, None, pos, end, size
    return "written:%s" % vt, alt, pos, end, size


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--records", required=True)
    parser.add_argument("--min-size", type=int, default=50)
    parser.add_argument("--out", required=True)
    parser.add_argument("--counts", required=True)
    args = parser.parse_args()
    counts = {}
    rows = []
    with open_text(args.records) as handle:
        names = handle.readline().rstrip("\n").split("\t")
        ix = {n: i for i, n in enumerate(names)}
        for need in ("variant_id", "chrom", "pos", "end", "variant_type"):
            if need not in ix:
                sys.exit("%s lacks column %s" % (args.records, need))
        get = lambda f, n: f[ix[n]] if n in ix and ix[n] < len(f) else EMPTY
        for line in handle:
            f = line.rstrip("\n").split("\t")
            key, alt, pos, end, size = decide(get, f, args.min_size)
            if alt is not None:
                info = ["SVTYPE=%s" % alt]
                if alt == "INS":
                    info += ["END=%d" % pos, "SVLEN=%d" % size]
                else:
                    info += ["END=%d" % max(end, pos + 1),
                             "SVLEN=%d" % (-size if alt == "DEL" else size)]
                for col, tag in (("ci_pos", "CIPOS"), ("ci_end", "CIEND")):
                    pair = ci_pair(get(f, col))
                    if pair:
                        info.append("%s=%s" % (tag, pair))
                rows.append((get(f, "chrom"), pos, get(f, "variant_id"),
                             "<%s>" % alt, ";".join(info)))
            counts[key] = counts.get(key, 0) + 1
    with open(args.out, "w") as out:
        out.write("##fileformat=VCFv4.2\n")
        for a, d in (("DEL", "Deletion"), ("DUP", "Duplication"),
                     ("INS", "Insertion"), ("INV", "Inversion")):
            out.write('##ALT=<ID=%s,Description="%s">\n' % (a, d))
        for tag, num, typ, desc in (
                ("SVTYPE", "1", "String", "Type of structural variant"),
                ("END", "1", "Integer", "End position"),
                ("SVLEN", "A", "Integer", "Length of the event"),
                ("CIPOS", "2", "Integer", "Uncertainty around POS"),
                ("CIEND", "2", "Integer", "Uncertainty around END")):
            out.write('##INFO=<ID=%s,Number=%s,Type=%s,Description="%s">\n'
                      % (tag, num, typ, desc))
        out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description='
                  '"Placeholder genotype; AnnotSV needs a FORMAT column">\n')
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                  "SITES_ONLY\n")
        for chrom, pos, vid, alt, info in rows:
            out.write("%s\t%d\t%s\tN\t%s\t.\tPASS\t%s\tGT\t0/1\n"
                      % (chrom, pos, vid, alt, info))
    with open(args.counts, "w") as out:
        out.write("item\tvalue\n")
        for k in sorted(counts):
            out.write("%s\t%d\n" % (k, counts[k]))


if __name__ == "__main__":
    main()
