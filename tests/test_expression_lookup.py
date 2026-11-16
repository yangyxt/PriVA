#!/usr/bin/env python3
"""Tests of the expression lookup on made-up transcripts and pext.

Run: python3 -B tests/test_expression_lookup.py
     python3 -B tests/test_expression_lookup.py --write-fixture FOLDER
Needs pyBigWig (it writes the made-up bigWig files).
"""
import os
import struct
import subprocess
import sys
import tempfile
import unittest

import pyBigWig

BIN = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                   "..", "bin")


def f32(x):
    """The value a bigWig file keeps for x."""
    return struct.unpack("f", struct.pack("f", x))[0]


def gtf_line(chrom, kind, start, end, strand, tid, version):
    attrs = ('gene_id "G1"; transcript_id "%s"; '
             'transcript_version "%s";' % (tid, version))
    return "\t".join([chrom, "test", kind, str(start), str(end), ".",
                      strand, ".", attrs])


P, M, Q = "ENST00000000011", "ENST00000000012", "ENST00000000013"
# Chromosomes are written "7" in the annotation and "chr7" in the
# pext files and in some table rows, as with Ensembl and UCSC.
GTF = [
    # P, plus strand, three exons; coding 150-200, 300-400, 500-553.
    gtf_line("7", "transcript", 100, 600, "+", P, "1"),
    gtf_line("7", "exon", 100, 200, "+", P, "1"),
    gtf_line("7", "exon", 300, 400, "+", P, "1"),
    gtf_line("7", "exon", 500, 600, "+", P, "1"),
    gtf_line("7", "CDS", 150, 200, "+", P, "1"),
    gtf_line("7", "CDS", 300, 400, "+", P, "1"),
    gtf_line("7", "CDS", 500, 550, "+", P, "1"),
    gtf_line("7", "stop_codon", 551, 553, "+", P, "1"),
    # M, minus strand: exon 1 is the rightmost one.
    gtf_line("7", "transcript", 1000, 1500, "-", M, "1"),
    gtf_line("7", "exon", 1000, 1100, "-", M, "1"),
    gtf_line("7", "exon", 1200, 1300, "-", M, "1"),
    gtf_line("7", "exon", 1400, 1500, "-", M, "1"),
    gtf_line("7", "CDS", 1050, 1100, "-", M, "1"),
    gtf_line("7", "CDS", 1200, 1300, "-", M, "1"),
    gtf_line("7", "CDS", 1400, 1450, "-", M, "1"),
    # Q, on a chromosome the pext files do not have.
    gtf_line("9", "transcript", 100, 200, "+", Q, "1"),
    gtf_line("9", "exon", 100, 200, "+", Q, "1"),
    gtf_line("9", "CDS", 100, 200, "+", Q, "1"),
]
# (first base, last base, value), 1-based, on chr7.
MEAN_PEXT = [(150, 200, 0.2), (300, 350, 0.9), (351, 400, 0.5),
             (500, 520, 0.05), (1200, 1300, 0.8), (1400, 1450, 0.3)]
TISSUE_PEXT = [(300, 400, 0.1)]

HEADER = ["record", "variant_id", "chrom", "pos", "end",
          "transcript_id", "exons_affected"]
OUT_HEADER = [
    "record", "variant_id", "transcript_id",
    "expression_lookup_status", "expression_region", "coding_bases",
    "bases_with_pext", "pext_mean_max", "pext_mean_average",
    "pext_TissueA_max",
]


def g(x):
    return format(x, ".6g")


V2, V9, V5, V05, V3, V1 = (f32(x) for x in (0.2, 0.9, 0.5, 0.05, 0.3,
                                            0.1))
# Each case: the table row, then the expected columns after
# record, variant_id and transcript_id.
CASES = [
    # Whole exon 2 deleted: 51 bases at 0.9 and 50 at 0.5.
    (["1", "exon2_deleted", "chr7", "290", "410", P + ".1", "2/3"],
     ["assessed", "both", "101", "101", g(V9),
      g((51 * V9 + 50 * V5) / 101), g(V1)]),
    # Exons 2 and 3: the stop codon counts as coding; only bases
    # 500-520 of exon 3 have a value.
    (["2", "exons2_3_deleted", "7", "250", "700", P + ".1", "2-3/3"],
     ["assessed", "both", "155", "122", g(V9),
      g((51 * V9 + 50 * V5 + 21 * V05) / 122), g(V1)]),
    # Small change inside exon 1, no exon changed in structure.
    (["3", "small_change", "chr7", "160", "162", P + ".1", "."],
     ["assessed", "record_span", "3", "3", g(V2), g(V2), "."]),
    (["4", "intronic", "chr7", "220", "250", P + ".1", "."],
     ["no_coding_bases_affected", ".", ".", ".", ".", ".", "."]),
    # Exon 1 skipped by a lost splice site: the record lies in the
    # intron, the region is the exon's coding bases.
    (["5", "exon1_skipped", "chr7", "201", "202", P + ".1", "1/3"],
     ["assessed", "affected_exons", "51", "51", g(V2), g(V2), "."]),
    # Minus strand: exon 1 is 1400-1500, coding 1400-1450.
    (["6", "minus_exon1", "chr7", "1390", "1510", M + ".1", "1/3"],
     ["assessed", "both", "51", "51", g(V3), g(V3), "."]),
    # Minus strand exon 3 (1000-1100): coding bases without a value.
    (["7", "minus_exon3", "chr7", "990", "1110", M + ".1", "3/3"],
     ["no_pext_value", "both", "51", "0", ".", ".", "."]),
    (["8", "unknown_transcript", "chr7", "160", "162",
      "ENST00000000099.1", "."],
     ["transcript_not_in_annotation", ".", ".", ".", ".", ".", "."]),
    (["9", "other_exon_count", "chr7", "290", "410", P + ".1", "2/5"],
     ["exon_count_differs", ".", ".", ".", ".", ".", "."]),
    (["10", "other_version", "chr7", "290", "410", P + ".2", "2/3"],
     ["transcript_version_differs", ".", ".", ".", ".", ".", "."]),
    (["11", "no_pext_chromosome", "chr9", "120", "130", Q + ".1", "."],
     ["chromosome_not_in_pext", ".", "11", ".", ".", ".", "."]),
    # A low value: below PriVA's 0.1 cutoff.
    (["12", "low_expression", "chr7", "505", "510", P + ".1", "."],
     ["assessed", "record_span", "6", "6", g(V05), g(V05), "."]),
]


def expected_table():
    lines = ["\t".join(OUT_HEADER)]
    for row, rest in CASES:
        lines.append("\t".join([row[0], row[1], row[5]] + rest))
    return "\n".join(lines) + "\n"


def write_bigwig(path, entries):
    bw = pyBigWig.open(path, "w")
    bw.addHeader([("chr7", 10000)])
    entries = sorted(entries)
    bw.addEntries(["chr7"] * len(entries),
                  [a - 1 for a, _, _ in entries],
                  ends=[b for _, b, _ in entries],
                  values=[float(v) for _, _, v in entries])
    bw.close()


def write_fixture(folder):
    os.makedirs(os.path.join(folder, "tissues"))
    with open(os.path.join(folder, "Test.gtf"), "w") as out:
        out.write("\n".join(GTF) + "\n")
    write_bigwig(os.path.join(folder, "mean.bw"), MEAN_PEXT)
    write_bigwig(os.path.join(folder, "tissues", "TissueA.bw"),
                 TISSUE_PEXT)
    with open(os.path.join(folder, "Test_Rows.tsv"), "w") as out:
        out.write("\t".join(HEADER) + "\n")
        for row, _ in CASES:
            out.write("\t".join(row) + "\n")
    with open(os.path.join(folder, "expected_expression.tsv"),
              "w") as out:
        out.write(expected_table())


class ExpressionLookupTests(unittest.TestCase):
    def test_lookup(self):
        with tempfile.TemporaryDirectory() as tmp:
            fix = os.path.join(tmp, "fixture")
            write_fixture(fix)
            out = os.path.join(tmp, "out.tsv")
            counts = os.path.join(tmp, "counts.tsv")
            subprocess.run([
                sys.executable, "-B",
                os.path.join(BIN, "expression_lookup.py"),
                "--nmd-table", os.path.join(fix, "Test_Rows.tsv"),
                "--annotation", os.path.join(fix, "Test.gtf"),
                "--pext-mean", os.path.join(fix, "mean.bw"),
                "--pext-tissue",
                os.path.join(fix, "tissues", "TissueA.bw"),
                "--out", out, "--counts", counts], check=True)
            with open(out) as handle:
                got = handle.read()
            want = expected_table()
            for a, b in zip(got.splitlines(), want.splitlines()):
                self.assertEqual(a.split("\t"), b.split("\t"))
            self.assertEqual(got, want)
            with open(counts) as handle:
                c = dict(l.rstrip("\n").split("\t") for l in handle)
            self.assertEqual(c["rows"], "12")
            self.assertEqual(c["status:assessed"], "6")
            self.assertEqual(
                c["assessed_rows_with_pext_mean_max_below_0.1"], "1")


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--write-fixture":
        write_fixture(sys.argv[2])
    else:
        unittest.main()
