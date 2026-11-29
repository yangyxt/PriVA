#!/usr/bin/env python3
"""Tests of the join on small made-up tables.

Run: python3 -B tests/test_join_concepts.py
     python3 -B tests/test_join_concepts.py --write-fixture FOLDER
"""
import gzip
import os
import subprocess
import sys
import tempfile
import unittest

# the Rust program of the steps (privasv on PATH, or its path)
JUDGE = os.environ.get("VARIANT_JUDGE", "privasv")
NMD_HEADER = [
    "record", "variant_id", "chrom", "pos", "end", "notation",
    "variant_class", "precision", "breakpoint_window_reaches_exon",
    "transcript_id", "gene_name", "strand", "structure_method",
    "exons_affected", "exons_affected_count",
    "exons_skipped_splice_site", "ref_exon_count", "stop_exon",
    "start_codon", "ref_protein_length",
    "alt_protein_length", "protein_position",
    "protein_truncated_fraction", "frame", "stop_status", "decay",
    "decay_rule", "note",
    # nmd_projector 0.5.0: the start codon search and the stop codon
    "start_search", "rescue_start_aa", "scan_first_atg",
    "atgs_before_rescue", "rescue_kozak", "stop_codon"]
T1, T2 = "ENST00000000011.1", "ENST00000000041.3"
NMD = [
    ["1", "DEL_1", "chr7", "1000", "1009", "written_out", "deletion",
     "precise", ".", T1, "GENEA", "+", "liftoff", "2/3", "1", ".",
     "3", "ref_exon_2(message_exon_2_of_3)",
     "kept", "403", "60", "50/403", "0.878", "frameshift", "new",
     "expected", "stop_over_50_bases_before_last_junction", ".",
     ".", ".", ".", ".", ".", "new"],
    ["2", "DUP_1", "chr7", "5000", "9000", "symbolic",
     "tandem_duplication", "imprecise", "no", T2, "GENED", "-", ".",
     ".", ".", ".", "5", ".", ".", "200", ".", ".", ".", ".", ".",
     "not_applicable", ".", "whole transcript duplicated"]
    + ["."] * 6,
    # A transcript beside an imprecise record: Nirvana has no row.
    ["2", "DUP_1", "chr7", "5000", "9000", "symbolic",
     "tandem_duplication", "imprecise", "yes", T1, "GENEA", "+", ".",
     ".", ".", ".", "3", ".", ".", "403", ".", ".", ".", ".", ".",
     "not_assessed", ".", "window reaches an exon"] + ["."] * 6,
]
# The protein change Ensembl VEP writes (bin/vep_protein_change.sh; privasv
# 0.13.0): DEL_1 on T1's own version is copied only when Nirvana writes none
# (privasv 0.14.0); DUP_1 on T2 names another version (4, the row's is 3)
# and is not; DUP_1 on T1 has no VEP row; BND_1 has no nmd_projector row.
VEP_HEADER = [
    "variant_id", "transcript_id", "hgvsc", "hgvsp", "consequence",
    "protein_position", "symbol", "nmd", "chrom", "pos", "end", "notation",
    "written_out_as"]
VEP = [
    ["DEL_1", "ENST00000000011", "ENST00000000011.1:c.148_157del",
     "ENSP00000000011.1:p.Lys50AsnfsTer11", "frameshift_variant",
     "50-53/403", "GENEA", ".", "chr7", "1000", ".", "written_out", "."],
    ["DUP_1", "ENST00000000041", "ENST00000000041.4:c.1_600dup",
     "ENSP00000000041.4:p.Met1_Leu200dup", "inframe_insertion",
     "1-200/200", "GENED", ".", "chr7", "5000", "9000", "symbolic", "DUP"],
    ["BND_1", "ENST00000000051", "ENST00000000051.1:c.1-5del", ".",
     "intron_variant", ".", "GENEE", ".", "chr9", "300", ".", "written_out",
     "."],
]
NIRVANA_HEADER = [
    "variant_id", "chrom", "pos", "end", "variant_type",
    "transcript_id", "gene_id", "gene_name", "biotype", "source",
    "consequence", "impact", "exons", "introns", "cdna_position",
    "cds_position", "protein_position", "hgvsc", "hgvsp",
    "protein_id", "is_canonical", "is_mane_select",
    "complete_overlap", "gene_fusion_count", "gene_fusion_in_frame"]
# Nirvana writes DEL_1's protein change itself (in brackets): it is taken
# first, in VEP's form, over VEP's row (privasv 0.14.0)
NIRVANA = [
    ["DEL_1", "chr7", "1000", "1009", "deletion", T1, "ENSG1", "GENEA",
     "mRNA", "Ensembl", "frameshift_variant", "high", "2/3", ".", "x",
     "y", "50-53/403", "c", "ENSP00000000011.1:p.(Lys50AsnfsTer11)", "ENSP1",
     "yes", "yes", "no", "0", "."],
    ["DUP_1", "chr7", "5000", "9000", "tandem_duplication", T2,
     "ENSG4", "GENED", "mRNA", "Ensembl", "transcript_amplification",
     "modifier", ".", ".", ".", ".", ".", ".", ".", "ENSP4", "yes",
     "yes", "yes", "0", "."],
    # A Nirvana row with no nmd_projector row: counted, not written.
    ["BND_1", "chr9", "300", "300", "translocation",
     "ENST00000000051.1", "ENSG5", "GENEE", "mRNA", "Ensembl",
     "transcript_variant", "modifier", ".", "3/9", ".", ".", ".", ".",
     ".", ".", "no", "yes", "no", "2", "yes"],
]
DOMAIN_HEADER = [
    "record", "variant_id", "transcript_id", "gene_id", "lost_stretch",
    "lost_stretch_kind", "domain_lookup_status", "domains_hit_count",
    "domains_hit", "intolerant_domains_hit_count",
    "intolerant_domains_hit", "second_check_domains_hit_count",
    "second_check_domains_hit", "functional_domain_hit",
    "interpro_entries_hit", "transcript_intolerant_domain_count"]
DOMAIN = [
    ["1", "DEL_1", T1, "ENSG1", "50-403", "to_end", "assessed", "1",
     "Pfam:PF1=100/100", "0", ".", "1", "Pfam:PF1=100/100", "yes",
     "IPR1", "0"],
    ["2", "DUP_1", T2, "ENSG4", ".", ".", "no_lost_stretch"]
    + ["."] * 9,
    ["2", "DUP_1", T1, "ENSG1", ".", ".", "no_lost_stretch"]
    + ["."] * 9,
]
EXPRESSION_HEADER = [
    "record", "variant_id", "transcript_id",
    "expression_lookup_status", "expression_region", "coding_bases",
    "bases_with_pext", "pext_mean_max", "pext_mean_average",
    "pext_TissueA_max"]
EXPRESSION = [
    ["1", "DEL_1", T1, "assessed", "both", "101", "101", "0.9", "0.7",
     "0.1"],
    ["2", "DUP_1", T2, "assessed", "record_span", "600", "597", "0.5",
     "0.4", "."],
    ["2", "DUP_1", T1, "no_coding_bases_affected"] + ["."] * 6,
]
OUT_HEADER = (
    NMD_HEADER[:12] + ["nirvana_row", "nirvana_consequence",
                       "nirvana_impact", "nirvana_exons",
                       "nirvana_introns", "nirvana_protein_position",
                       "nirvana_is_canonical",
                       "nirvana_complete_overlap",
                       "nirvana_gene_fusion_count",
                       "nirvana_gene_fusion_in_frame"]
    + ["structure_method", "decay", "decay_rule", "frame",
       "stop_status", "stop_codon", "start_codon", "start_search",
       "rescue_start_aa", "scan_first_atg", "atgs_before_rescue",
       "rescue_kozak", "ref_protein_length",
       "alt_protein_length", "protein_position",
       "protein_truncated_fraction", "exons_affected",
       "exons_affected_count", "exons_skipped_splice_site",
       "ref_exon_count", "stop_exon",
       "hgvsp", "hgvsp_consequence", "hgvsp_position",
       "hgvsp_source"]
    + DOMAIN_HEADER[3:] + EXPRESSION_HEADER[3:] + ["note"])
OUT = [
    NMD[0][:12] + ["yes", "frameshift_variant", "high", "2/3", ".",
                   "50-53/403", "yes", "no", "0", "."]
    + ["liftoff", "expected",
       "stop_over_50_bases_before_last_junction", "frameshift", "new",
       "new", "kept", ".", ".", ".", ".", ".",
       "403", "60", "50/403", "0.878", "2/3", "1", ".", "3",
       "ref_exon_2(message_exon_2_of_3)",
       "ENSP00000000011.1:p.Lys50AsnfsTer11", "frameshift_variant",
       "50-53/403", "nirvana"]
    + DOMAIN[0][3:] + EXPRESSION[0][3:] + ["."],
    NMD[1][:12] + ["yes", "transcript_amplification", "modifier", ".",
                   ".", ".", "yes", "yes", "0", "."]
    + [".", "not_applicable", ".", ".", "."] + ["."] * 7
    + ["200", ".", ".", ".", ".", ".", ".", "5", "."] + ["."] * 4
    + DOMAIN[1][3:] + EXPRESSION[1][3:]
    + ["whole transcript duplicated"],
    NMD[2][:12] + ["no"] + ["."] * 9
    + [".", "not_assessed", ".", ".", "."] + ["."] * 7
    + ["403", ".", ".", ".", ".", ".", ".", "3", "."] + ["."] * 4
    + DOMAIN[2][3:] + EXPRESSION[2][3:] + ["window reaches an exon"],
]


def text(header, rows):
    return "\n".join("\t".join(r) for r in [header] + rows) + "\n"


def write_fixture(folder, domain=DOMAIN, nirvana=NIRVANA, vep=VEP):
    os.makedirs(folder)
    with open(os.path.join(folder, "Join_Test.tsv"), "w") as out:
        out.write(text(NMD_HEADER, NMD))
    with gzip.open(os.path.join(folder, "Join_Test_Nirvana_Rows.tsv.gz"),
                   "wt") as out:
        out.write(text(NIRVANA_HEADER, nirvana))
    with open(os.path.join(folder, "Join_Test_Domain_Lookup.tsv"),
              "w") as out:
        out.write(text(DOMAIN_HEADER, domain))
    with open(os.path.join(folder, "Join_Test_Expression_Lookup.tsv"),
              "w") as out:
        out.write(text(EXPRESSION_HEADER, EXPRESSION))
    with open(os.path.join(folder, "Join_Test_VEP_Protein_Change.tsv"),
              "w") as out:
        out.write(text(VEP_HEADER, vep))
    with open(os.path.join(folder, "expected_concepts.tsv"), "w") as out:
        out.write(text(OUT_HEADER, OUT))


def run(folder, out, change=True):
    extra = ["--protein-change",
             os.path.join(folder, "Join_Test_VEP_Protein_Change.tsv")] \
        if change else []
    return subprocess.run([
        JUDGE, "join-concepts", "--nmd-table", os.path.join(folder, "Join_Test.tsv"),
        "--nirvana-rows",
        os.path.join(folder, "Join_Test_Nirvana_Rows.tsv.gz"),
        "--domain-lookup",
        os.path.join(folder, "Join_Test_Domain_Lookup.tsv"),
        "--expression-lookup",
        os.path.join(folder, "Join_Test_Expression_Lookup.tsv"),
        "--out", out, "--counts", out + ".counts"] + extra,
        capture_output=True, text=True)


class JoinTests(unittest.TestCase):
    def test_join(self):
        with tempfile.TemporaryDirectory() as tmp:
            fix = os.path.join(tmp, "fixture")
            write_fixture(fix)
            out = os.path.join(tmp, "out.tsv")
            result = run(fix, out)
            self.assertEqual(result.returncode, 0, result.stderr)
            with open(out) as handle:
                got = [l.rstrip("\n").split("\t") for l in handle]
            self.assertEqual(got[0], OUT_HEADER)
            for a, b in zip(got[1:], OUT):
                self.assertEqual(a, b)
            self.assertEqual(len(got), 4)
            with open(out + ".counts") as handle:
                c = dict(l.rstrip("\n").split("\t") for l in handle)
            self.assertEqual(c["rows"], "3")
            self.assertEqual(c["nirvana_row:yes"], "2")
            self.assertEqual(c["nirvana_row:no"], "1")
            self.assertEqual(
                c["nirvana_rows_without_an_nmd_projector_row"], "1")
            self.assertEqual(
                c["decay_and_functional_domain_hit:expected,yes"], "1")
            # the protein change: Nirvana's own once (DEL_1, over VEP's
            # row); VEP's names another version once; no VEP row once; the
            # BND_1 row is read and not used
            self.assertEqual(c["protein_change:from_nirvana"], "1")
            self.assertNotIn("protein_change:from_vep", c)
            self.assertEqual(c["protein_change:other_transcript_version"],
                             "1")
            self.assertEqual(c["protein_change:no_vep_row"], "1")
            self.assertEqual(c["protein_change_rows_read"], "3")

    def test_vep_when_nirvana_writes_none(self):
        # Nirvana writes no HGVSp for DEL_1: VEP's row of the same
        # transcript version is copied, its source 'vep'
        no_hgvsp = [NIRVANA[0][:18] + ["."] + NIRVANA[0][19:]] + NIRVANA[1:]
        with tempfile.TemporaryDirectory() as tmp:
            fix = os.path.join(tmp, "fixture")
            write_fixture(fix, nirvana=no_hgvsp)
            out = os.path.join(tmp, "out.tsv")
            result = run(fix, out)
            self.assertEqual(result.returncode, 0, result.stderr)
            with open(out) as handle:
                got = [l.rstrip("\n").split("\t") for l in handle]
            at = got[0].index("hgvsp")
            self.assertEqual(got[1][at:at + 4],
                             ["ENSP00000000011.1:p.Lys50AsnfsTer11",
                              "frameshift_variant", "50-53/403", "vep"])
            with open(out + ".counts") as handle:
                c = dict(l.rstrip("\n").split("\t") for l in handle)
            self.assertEqual(c["protein_change:from_vep"], "1")
            self.assertNotIn("protein_change:from_nirvana", c)

    def test_vep_row_without_a_protein_change(self):
        # VEP writes a row of the row's own transcript version but no HGVSp
        # (DUP_1 on T1, a 5' UTR change): all four columns are '.', counted
        # apart, so neither PS1 nor PM5 can read VEP's consequence alone
        utr = VEP + [["DUP_1", "ENST00000000011",
                      "ENST00000000011.1:c.-20_-5dup", ".",
                      "5_prime_UTR_variant", ".", "GENEA", ".", "chr7",
                      "5000", "9000", "symbolic", "DUP"]]
        with tempfile.TemporaryDirectory() as tmp:
            fix = os.path.join(tmp, "fixture")
            write_fixture(fix, vep=utr)
            out = os.path.join(tmp, "out.tsv")
            result = run(fix, out)
            self.assertEqual(result.returncode, 0, result.stderr)
            with open(out) as handle:
                got = [l.rstrip("\n").split("\t") for l in handle]
            at = got[0].index("hgvsp")
            self.assertEqual(got[3][at:at + 4], ["."] * 4)
            with open(out + ".counts") as handle:
                c = dict(l.rstrip("\n").split("\t") for l in handle)
            self.assertEqual(c["protein_change:vep_writes_none"], "1")
            self.assertNotIn("protein_change:no_vep_row", c)
            self.assertNotIn("protein_change:from_vep", c)

    def test_without_a_protein_change_table(self):
        # without --protein-change only Nirvana's own protein change is
        # written; the other rows are '.'
        with tempfile.TemporaryDirectory() as tmp:
            fix = os.path.join(tmp, "fixture")
            write_fixture(fix)
            out = os.path.join(tmp, "out.tsv")
            result = run(fix, out, change=False)
            self.assertEqual(result.returncode, 0, result.stderr)
            with open(out) as handle:
                got = [l.rstrip("\n").split("\t") for l in handle]
            at = got[0].index("hgvsp")
            self.assertEqual([r[at:at + 4] for r in got[1:]],
                             [OUT[0][at:at + 4]] + [["."] * 4] * 2)
            with open(out + ".counts") as handle:
                c = dict(l.rstrip("\n").split("\t") for l in handle)
            self.assertEqual(c["protein_change:from_nirvana"], "1")
            self.assertEqual(c["protein_change:no_table"], "2")

    def test_rows_out_of_step_stop_the_join(self):
        with tempfile.TemporaryDirectory() as tmp:
            fix = os.path.join(tmp, "fixture")
            write_fixture(fix, domain=[DOMAIN[1], DOMAIN[0], DOMAIN[2]])
            result = run(fix, os.path.join(tmp, "out.tsv"))
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("does not belong to the same row",
                          result.stderr)

    def test_missing_lookup_row_stops_the_join(self):
        with tempfile.TemporaryDirectory() as tmp:
            fix = os.path.join(tmp, "fixture")
            write_fixture(fix, domain=DOMAIN[:2])
            result = run(fix, os.path.join(tmp, "out.tsv"))
            self.assertNotEqual(result.returncode, 0)


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--write-fixture":
        write_fixture(sys.argv[2])
    else:
        unittest.main()
