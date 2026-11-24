#!/usr/bin/env python3
"""Tests of the criteria matching on a made-up concept table.

Run: python3 -B tests/test_acmg_criteria.py
     python3 -B tests/test_acmg_criteria.py --write-fixture FOLDER
Each case names the branch of PriVA's rule it enters.
"""
import gzip
import os
import subprocess
import sys
import tempfile
import unittest

# the Rust program of the steps (privasv on PATH, or its path)
JUDGE = os.environ.get("VARIANT_JUDGE", "privasv")
COLUMNS = ["record", "variant_id", "variant_class", "chrom", "pos", "end",
           "transcript_id", "gene_name", "decay", "frame",
           "stop_status", "start_codon", "ref_protein_length",
           "alt_protein_length", "protein_position", "exons_affected",
           "ref_exon_count", "stop_exon", "functional_domain_hit",
           "domains_hit", "note"]
OPEN, CLOSED, RARE_NO = ("ENST00000000001.1", "ENST00000000002.1",
                         "ENST00000000003.1")
GATE = [
    ["transcript_id", "gene_id", "gene_name", "hpo_lof_history",
     "clinvar_pathogenic_gene", "loeuf", "mean_alphamissense",
     "clingen_hi_score", "non_lof_gene", "gate_sources",
     "non_lof_blocked", "lof_mechanism"],
    ["ENST00000000001", "ENSG1", "OPENGENE", "yes", "no", "0.2", ".",
     "3", "no", "hpo,loeuf,clingen_hi", "no", "yes"],
    ["ENST00000000002", "ENSG2", "CLOSEDGENE", "no", "no", "1.5", ".",
     ".", "no", ".", "no", "no"],
    ["ENST00000000003", "ENSG3", "COMMONGENE", "no", "yes", ".", ".",
     ".", "no", "clinvar", "no", "yes"],
]
# transcript, exon key, median, max, n: in COMMONGENE the pathogenic
# variants of exons 3 and 4 are common, so those exons do not count.
EXON_AF = [["ENST00000000003", "3/4", "0.02", "0.03", "2"],
           ["ENST00000000003", "4/4", "0.05", "0.05", "1"],
           ["ENST00000000001", "2/9", "0.0001", "0.0002", "3"]]
REPEATS = [["chr5", "999", "1100"], ["chr5", "5000", "5010"]]
# PriVA's PM1 regions: a hotspot at residues 104 to 110 of CLOSEDGENE.
PM1_REGIONS = [["transcript_id", "source", "aa_start", "aa_end"],
               ["ENST00000000002", "hcseeker", "104", "110"]]


def case(name, expect, **over):
    row = {"record": "1", "variant_id": name, "variant_class": "deletion",
           "chrom": "chr5",
           "pos": "100", "end": "400", "transcript_id": OPEN,
           "gene_name": "OPENGENE", "decay": "not_applicable",
           "frame": ".", "stop_status": ".", "start_codon": "kept",
           "ref_protein_length": "1000", "alt_protein_length": ".",
           "protein_position": ".", "exons_affected": ".",
           "ref_exon_count": "9", "stop_exon": ".",
           "functional_domain_hit": "no", "domains_hit": ".",
           "note": "."}
    row.update(over)
    return row, expect


def trunc(**over):
    base = {"decay": "escapes", "frame": "frameshift",
            "stop_status": "new", "alt_protein_length": "120",
            "protein_position": "100/1000", "exons_affected": "8/9",
            "stop_exon": "ref_exon_9(message_exon_9_of_9)"}
    base.update(over)
    return base


def inframe(**over):
    base = {"frame": "in_frame", "stop_status": "normal",
            "alt_protein_length": "900",
            "protein_position": "100-250/1000",
            "exons_affected": "4-5/9"}
    base.update(over)
    return base


# expect: (effect_class, pvs1_label, pm4, bp3, criteria_basis)
CASES = [
    case("stop_decay_expected",
         ("truncation", "PVS1", "0", "0", "complete"),
         **trunc(decay="expected")),
    case("escapes_domain_lost",
         ("truncation", "PVS1_Strong", "0", "0", "complete"),
         **trunc(functional_domain_hit="yes")),
    case("escapes_ten_percent",
         ("truncation", "PVS1_Strong", "0", "0", "complete"),
         **trunc()),
    case("escapes_under_ten_percent",
         ("truncation", "PVS1_Moderate", "0", "0", "complete"),
         **trunc(protein_position="950/1000")),
    # Exons 3 to 4 of COMMONGENE: no exon is rare, PVS1 fails and
    # the length change gives PM4.
    case("escapes_exons_common",
         ("truncation", "not_met", "2", "0", "complete"),
         **trunc(transcript_id=RARE_NO, exons_affected="3/4",
                 ref_exon_count="4")),
    # From exon 2: exon 2 has no entry, which counts as rare.
    case("escapes_one_exon_rare",
         ("truncation", "PVS1_Strong", "0", "0", "complete"),
         **trunc(transcript_id=RARE_NO, exons_affected="2/4",
                 ref_exon_count="4")),
    # No structural exon change: the exon comes from stop_exon.
    case("escapes_exon_from_stop",
         ("truncation", "not_met", "2", "0", "complete"),
         **trunc(transcript_id=RARE_NO, exons_affected=".",
                 ref_exon_count="4",
                 stop_exon="ref_exon_4(message_exon_4_of_4)")),
    case("gate_closed_escapes",
         ("truncation", "not_met", "2", "0", "complete"),
         **trunc(transcript_id=CLOSED)),
    case("gate_closed_decay_expected",
         ("truncation", "not_met", "0", "0", "complete"),
         **trunc(transcript_id=CLOSED, decay="expected")),
    case("escapes_domain_not_assessed",
         ("truncation", "PVS1_Moderate", "0", "0", "lower_bound"),
         **trunc(protein_position="950/1000",
                 functional_domain_hit=".")),
    case("escapes_domain_not_assessed_already_strong",
         ("truncation", "PVS1_Strong", "0", "0", "complete"),
         **trunc(functional_domain_hit=".")),
    case("inframe_large_domain",
         ("in_frame_deletion", "PVS1_Strong", "0", "0", "complete"),
         **inframe(functional_domain_hit="yes")),
    case("inframe_large_ten_percent",
         ("in_frame_deletion", "PVS1_Strong", "0", "0", "complete"),
         **inframe(exons_affected="4/9")),
    case("inframe_large_under_ten_percent",
         ("in_frame_deletion", "PVS1_Moderate", "0", "0", "complete"),
         **inframe(protein_position="100-120/1000")),
    case("inframe_small",
         ("in_frame_deletion", "not_met", "2", "0", "complete"),
         **inframe(pos="100", end="108", exons_affected="4/9",
                   protein_position="100-102/1000")),
    case("inframe_small_in_repeat",
         ("in_frame_deletion", "not_met", "0", "1", "complete"),
         **inframe(pos="1001", end="1009", exons_affected="4/9",
                   protein_position="100-102/1000")),
    # One base beyond the repeat region: not contained.
    case("inframe_small_repeat_edge",
         ("in_frame_deletion", "not_met", "2", "0", "complete"),
         **inframe(pos="1093", end="1101", exons_affected="4/9",
                   protein_position="100-102/1000")),
    case("insertion_in_repeat_functional",
         ("in_frame_insertion", "not_met", "2", "0", "complete"),
         **inframe(pos="1001", end="1001", exons_affected="4/9",
                   alt_protein_length="1010",
                   protein_position="100-101/1000",
                   functional_domain_hit="yes")),
    case("inframe_low_complexity",
         ("in_frame_deletion", "not_met", "0", "1", "complete"),
         **inframe(pos="100", end="108", exons_affected="4/9",
                   protein_position="100-102/1000",
                   domains_hit="Low_complexity_(Seg):seg=3/10")),
    case("inframe_gate_closed",
         ("in_frame_deletion", "not_met", "2", "0", "complete"),
         **inframe(transcript_id=CLOSED)),
    # The exon's own key is in the cache and not rare.
    case("inframe_exon_common",
         ("in_frame_deletion", "not_met", "2", "0", "complete"),
         **inframe(transcript_id=RARE_NO, exons_affected="4/4",
                   ref_exon_count="4")),
    case("inframe_domain_not_assessed",
         ("in_frame_deletion", "PVS1_Strong", "0", "0", "lower_bound"),
         **inframe(functional_domain_hit=".")),
    case("stop_lost", ("stop_lost", "not_met", "2", "0", "complete"),
         frame="in_frame_stop_lost", stop_status="none",
         alt_protein_length="1040"),
    case("no_change_frame",
         ("no_protein_change", "not_met", "0", "0", "complete"),
         frame="no_protein_change", stop_status="normal"),
    case("no_change_note",
         ("no_protein_change", "not_met", "0", "0", "complete"),
         note="no exon or canonical splice-site change: deleting x"),
    case("whole_duplicated",
         ("no_protein_change", "not_met", "0", "0", "complete"),
         note="whole transcript duplicated: the exon structure of "
              "each copy is intact"),
    case("same_length",
         ("in_frame_same_length", "not_met", "0", "0", "complete"),
         frame="in_frame", stop_status="normal",
         alt_protein_length="1000", protein_position="5-6/1000"),
    case("whole_deleted",
         ("whole_transcript_deleted", "not_assessed", ".", ".",
          "not_assessed"), note="whole transcript deleted"),
    case("start_lost",
         ("start_codon_lost", "not_assessed", ".", ".",
          "not_assessed"), start_codon="lost",
         note="start codon changed"),
    case("nmd_not_assessed",
         ("not_assessed", "not_assessed", ".", ".", "not_assessed"),
         decay="not_assessed", note="breakend"),
    case("no_stop_left",
         ("no_stop_codon_left", "not_assessed", ".", ".",
          "not_assessed"), frame="in_frame", stop_status="none",
         alt_protein_length="700"),
    # PM1: a functional domain or a PM1 region changed, PVS1 not met.
    case("pm1_gate_closed_domain",
         ("truncation", "not_met", "2", "0", "complete"),
         **trunc(transcript_id=CLOSED, functional_domain_hit="yes")),
    case("pm1_hotspot_inframe_small",
         ("in_frame_deletion", "not_met", "2", "0", "complete"),
         **inframe(transcript_id=CLOSED, pos="100", end="120",
                   protein_position="100-106/1000", exons_affected="4/9",
                   alt_protein_length="993")),
    case("pm1_duplication_not_eligible",
         ("truncation", "not_met", "2", "0", "complete"),
         **trunc(transcript_id=CLOSED, functional_domain_hit="yes",
                 variant_class="tandem_duplication")),
    case("unknown_situation",
         ("other", "not_assessed", ".", ".", "not_assessed"),
         note="something new"),
    case("transcript_without_gate",
         ("truncation", "not_assessed", ".", ".", "not_assessed"),
         **trunc(transcript_id="ENST00000000099.1")),
]


def write_fixture(folder):
    os.makedirs(folder)
    with open(os.path.join(folder, "Made_Up_Concepts.tsv"), "w") as out:
        out.write("\t".join(COLUMNS) + "\n")
        for row, _ in CASES:
            out.write("\t".join(row[c] for c in COLUMNS) + "\n")
    with open(os.path.join(folder, "gate.tsv"), "w") as out:
        out.write("\n".join("\t".join(r) for r in GATE) + "\n")
    with gzip.open(os.path.join(folder, "exon_af.tsv.gz"), "wt") as out:
        out.write("\n".join("\t".join(r) for r in EXON_AF) + "\n")
    with gzip.open(os.path.join(folder, "repeats.bed.gz"), "wt") as out:
        out.write("\n".join("\t".join(r) for r in REPEATS) + "\n")
    with gzip.open(os.path.join(folder, "pm1_regions.tsv.gz"), "wt") as out:
        out.write("\n".join("\t".join(r) for r in PM1_REGIONS) + "\n")


def run(folder, out):
    return subprocess.run([
        JUDGE, "acmg-criteria", "--concepts", os.path.join(folder, "Made_Up_Concepts.tsv"),
        "--gene-gate", os.path.join(folder, "gate.tsv"),
        "--exon-af", os.path.join(folder, "exon_af.tsv.gz"),
        "--repeats", os.path.join(folder, "repeats.bed.gz"),
        "--pm1-regions", os.path.join(folder, "pm1_regions.tsv.gz"),
        "--out", out, "--counts", out + ".counts"],
        capture_output=True, text=True)


class CriteriaTests(unittest.TestCase):
    def test_every_case(self):
        with tempfile.TemporaryDirectory() as tmp:
            fix = os.path.join(tmp, "fixture")
            write_fixture(fix)
            out = os.path.join(tmp, "out.tsv")
            result = run(fix, out)
            self.assertEqual(result.returncode, 0, result.stderr)
            with open(out) as handle:
                rows = [l.rstrip("\n").split("\t") for l in handle]
            col = {n: i for i, n in enumerate(rows[0])}
            self.assertEqual(len(rows) - 1, len(CASES))
            for got, (row, expect) in zip(rows[1:], CASES):
                self.assertEqual(
                    (got[col["effect_class"]], got[col["pvs1_label"]],
                     got[col["pm4"]], got[col["bp3"]],
                     got[col["criteria_basis"]]),
                    expect, row["variant_id"])
            by_name = {r[col["variant_id"]]: r for r in rows[1:]}
            # PriVA's fraction: 1 - position / length for a truncation,
            # span / length otherwise.
            self.assertEqual(by_name["escapes_ten_percent"][
                col["priva_truncate_fraction"]], "0.9000")
            self.assertEqual(by_name["inframe_large_ten_percent"][
                col["priva_truncate_fraction"]], "0.1510")
            self.assertEqual(by_name["escapes_exons_common"][
                col["exon_rare_pathogenic"]], "no")
            self.assertEqual(by_name["inframe_small_in_repeat"][
                col["in_repeat_region"]], "yes")
            self.assertEqual(by_name["inframe_small_repeat_edge"][
                col["in_repeat_region"]], "no")
            self.assertEqual(by_name["stop_decay_expected"][
                col["gate_sources"]], "hpo,loeuf,clingen_hi")
            # PM1 (user, 24 November 2026)
            pm1 = {n: (r[col["pm1"]], r[col["pm1_reason"]])
                   for n, r in by_name.items()}
            # the truncation at residue 100 changes everything from
            # there on, the hotspot at 104 to 110 included
            self.assertEqual(pm1["pm1_gate_closed_domain"], (
                "2", "functional domain and mutational hotspot changed; "
                "gene without loss-of-function history"))
            self.assertEqual(pm1["pm1_hotspot_inframe_small"], (
                "2", "mutational hotspot changed; gene without "
                "loss-of-function history"))
            self.assertEqual(pm1["pm1_duplication_not_eligible"][0], "0")
            self.assertEqual(pm1["stop_decay_expected"],
                             ("0", "PVS1 met"))
            self.assertEqual(pm1["gate_closed_escapes"][0], "2")
            self.assertEqual(pm1["escapes_exons_common"], (
                "0", "no functional domain or PM1 region changed"))
            self.assertEqual(pm1["transcript_without_gate"][0], ".")

    def test_missing_column_stops(self):
        with tempfile.TemporaryDirectory() as tmp:
            fix = os.path.join(tmp, "fixture")
            write_fixture(fix)
            path = os.path.join(fix, "Made_Up_Concepts.tsv")
            with open(path) as handle:
                lines = handle.read().replace("\tstop_exon\t",
                                              "\tother\t")
            with open(path, "w") as handle:
                handle.write(lines)
            result = run(fix, os.path.join(tmp, "out.tsv"))
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("stop_exon", result.stderr)


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--write-fixture":
        write_fixture(sys.argv[2])
    else:
        unittest.main()
