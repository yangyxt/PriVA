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
# stop_codon and the start search columns are nmd_projector's from 0.5.0
COLUMNS = ["record", "variant_id", "variant_class", "chrom", "pos", "end",
           "transcript_id", "gene_name", "decay", "frame",
           "stop_status", "stop_codon", "start_codon", "start_search",
           "rescue_start_aa", "scan_first_atg", "ref_protein_length",
           "alt_protein_length", "protein_position", "exons_affected",
           "ref_exon_count", "stop_exon", "functional_domain_hit",
           "domains_hit", "nirvana_row", "nirvana_consequence", "note"]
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
           "frame": ".", "stop_status": ".", "stop_codon": ".",
           "start_codon": "kept", "start_search": ".",
           "rescue_start_aa": ".", "scan_first_atg": ".",
           "nirvana_row": "yes", "nirvana_consequence": ".",
           "ref_protein_length": "1000", "alt_protein_length": ".",
           "protein_position": ".", "exons_affected": ".",
           "ref_exon_count": "9", "stop_exon": ".",
           "functional_domain_hit": "no", "domains_hit": ".",
           "note": "."}
    row.update(over)
    return row, expect


def trunc(**over):
    base = {"decay": "escapes", "frame": "frameshift",
            "stop_status": "new", "stop_codon": "new",
            "alt_protein_length": "120",
            "protein_position": "100/1000", "exons_affected": "8/9",
            "stop_exon": "ref_exon_9(message_exon_9_of_9)"}
    base.update(over)
    return base


def inframe(**over):
    base = {"frame": "in_frame", "stop_status": "normal",
            "stop_codon": "kept", "alt_protein_length": "900",
            "protein_position": "100-250/1000",
            "exons_affected": "4-5/9"}
    base.update(over)
    return base


def start(**over):
    """A lost start codon with the ATG of residue 35 as the other start:
    the protein is the reference one without its 34 front residues."""
    base = inframe(start_codon="lost", start_search="in_frame_atg",
                   rescue_start_aa="35", scan_first_atg="out_of_frame",
                   alt_protein_length="966",
                   protein_position="1-34/1000", exons_affected="1/9",
                   nirvana_consequence="start_lost&5_prime_UTR_variant")
    base.update(over)
    return base


# expect: (situation, pvs1_label, pm4, bp3, criteria_basis). The situation
# is the row's place in the tree, tree_decay/tree_frame/tree_length, or
# its message_state when no changed protein was built.
NEW_STOP = "escapes/frameshift/truncation"
SHORTER = "no_new_stop/in_frame/truncation"
LONGER = "no_new_stop/in_frame/elongation"
CASES = [
    case("stop_decay_expected",
         ("expected/frameshift/truncation", "PVS1", "0", "0", "complete"),
         **trunc(decay="expected")),
    case("escapes_domain_lost",
         (NEW_STOP, "PVS1_Strong", "0", "0", "complete"),
         **trunc(functional_domain_hit="yes")),
    case("escapes_ten_percent",
         (NEW_STOP, "PVS1_Strong", "0", "0", "complete"),
         **trunc()),
    case("escapes_under_ten_percent",
         (NEW_STOP, "PVS1_Moderate", "0", "0", "complete"),
         **trunc(protein_position="950/1000")),
    # Exons 3 to 4 of COMMONGENE: no exon is rare, PVS1 fails and
    # the length change gives PM4.
    case("escapes_exons_common",
         (NEW_STOP, "not_met", "2", "0", "complete"),
         **trunc(transcript_id=RARE_NO, exons_affected="3/4",
                 ref_exon_count="4")),
    # From exon 2: exon 2 has no entry, which counts as rare.
    case("escapes_one_exon_rare",
         (NEW_STOP, "PVS1_Strong", "0", "0", "complete"),
         **trunc(transcript_id=RARE_NO, exons_affected="2/4",
                 ref_exon_count="4")),
    # No structural exon change: the exon comes from stop_exon.
    case("escapes_exon_from_stop",
         (NEW_STOP, "not_met", "2", "0", "complete"),
         **trunc(transcript_id=RARE_NO, exons_affected=".",
                 ref_exon_count="4",
                 stop_exon="ref_exon_4(message_exon_4_of_4)")),
    case("gate_closed_escapes",
         (NEW_STOP, "not_met", "2", "0", "complete"),
         **trunc(transcript_id=CLOSED)),
    case("gate_closed_decay_expected",
         ("expected/frameshift/truncation", "not_met", "0", "0",
          "complete"),
         **trunc(transcript_id=CLOSED, decay="expected")),
    case("escapes_domain_not_assessed",
         (NEW_STOP, "PVS1_Moderate", "0", "0", "lower_bound"),
         **trunc(protein_position="950/1000",
                 functional_domain_hit=".")),
    case("escapes_domain_not_assessed_already_strong",
         (NEW_STOP, "PVS1_Strong", "0", "0", "complete"),
         **trunc(functional_domain_hit=".")),
    case("inframe_large_domain",
         (SHORTER, "PVS1_Strong", "0", "0", "complete"),
         **inframe(functional_domain_hit="yes")),
    case("inframe_large_ten_percent",
         (SHORTER, "PVS1_Strong", "0", "0", "complete"),
         **inframe(exons_affected="4/9")),
    case("inframe_large_under_ten_percent",
         (SHORTER, "PVS1_Moderate", "0", "0", "complete"),
         **inframe(protein_position="100-120/1000")),
    case("inframe_small",
         (SHORTER, "not_met", "2", "0", "complete"),
         **inframe(pos="100", end="108", exons_affected="4/9",
                   protein_position="100-102/1000")),
    case("inframe_small_in_repeat",
         (SHORTER, "not_met", "0", "1", "complete"),
         **inframe(pos="1001", end="1009", exons_affected="4/9",
                   protein_position="100-102/1000")),
    # One base beyond the repeat region: not contained.
    case("inframe_small_repeat_edge",
         (SHORTER, "not_met", "2", "0", "complete"),
         **inframe(pos="1093", end="1101", exons_affected="4/9",
                   protein_position="100-102/1000")),
    case("insertion_in_repeat_functional",
         (LONGER, "not_met", "2", "0", "complete"),
         **inframe(pos="1001", end="1001", exons_affected="4/9",
                   alt_protein_length="1010",
                   protein_position="100-101/1000",
                   functional_domain_hit="yes")),
    case("inframe_low_complexity",
         (SHORTER, "not_met", "0", "1", "complete"),
         **inframe(pos="100", end="108", exons_affected="4/9",
                   protein_position="100-102/1000",
                   domains_hit="Low_complexity_(Seg):seg=3/10")),
    case("inframe_gate_closed",
         (SHORTER, "not_met", "2", "0", "complete"),
         **inframe(transcript_id=CLOSED)),
    # The exon's own key is in the cache and not rare.
    case("inframe_exon_common",
         (SHORTER, "not_met", "2", "0", "complete"),
         **inframe(transcript_id=RARE_NO, exons_affected="4/4",
                   ref_exon_count="4")),
    case("inframe_domain_not_assessed",
         (SHORTER, "PVS1_Strong", "0", "0", "lower_bound"),
         **inframe(functional_domain_hit=".")),
    case("stop_lost", (LONGER, "not_met", "2", "0", "complete"),
         frame="in_frame_stop_lost", stop_status="none",
         alt_protein_length="1040"),
    case("no_change_frame",
         ("unchanged", "not_met", "0", "0", "complete"),
         frame="no_protein_change", stop_status="normal"),
    case("no_change_note",
         ("unchanged", "not_met", "0", "0", "complete"),
         note="no exon or canonical splice-site change: deleting x"),
    case("whole_duplicated",
         ("unchanged", "not_met", "0", "0", "complete"),
         note="whole transcript duplicated: the exon structure of "
              "each copy is intact"),
    case("same_length",
         ("no_new_stop/in_frame/substitution", "not_met", "0", "0", "complete"),
         frame="in_frame", stop_status="normal",
         alt_protein_length="1000", protein_position="5-6/1000"),
    case("whole_deleted",
         ("whole_transcript_deleted", "not_assessed", ".", ".",
          "not_assessed"), note="whole transcript deleted"),
    case("start_lost",
         ("not_assessed", "not_assessed", ".", ".",
          "not_assessed"), start_codon="lost",
         note="start codon changed"),
    case("nmd_not_assessed",
         ("not_assessed", "not_assessed", ".", ".", "not_assessed"),
         decay="not_assessed", note="breakend"),
    case("no_stop_left",
         (SHORTER, "not_assessed", ".", ".",
          "not_assessed"), frame="in_frame", stop_status="none",
         stop_codon="none", alt_protein_length="700"),
    # PM1: a functional domain or a PM1 region changed, PVS1 not met.
    case("pm1_gate_closed_domain",
         (NEW_STOP, "not_met", "2", "0", "complete"),
         **trunc(transcript_id=CLOSED, functional_domain_hit="yes")),
    case("pm1_hotspot_inframe_small",
         (SHORTER, "not_met", "2", "0", "complete"),
         **inframe(transcript_id=CLOSED, pos="100", end="120",
                   protein_position="100-106/1000", exons_affected="4/9",
                   alt_protein_length="993")),
    case("pm1_duplication_not_eligible",
         (NEW_STOP, "not_met", "2", "0", "complete"),
         **trunc(transcript_id=CLOSED, functional_domain_hit="yes",
                 variant_class="tandem_duplication")),
    case("unknown_situation",
         ("not_recognised", "not_assessed", ".", ".", "not_assessed"),
         note="something new"),
    case("transcript_without_gate",
         (NEW_STOP, "not_assessed", ".", ".", "not_assessed"),
         **trunc(transcript_id="ENST00000000099.1")),
    # A frameshift whose new stop comes after the reference stop: the
    # same rungs, and level 3 shows the longer protein.
    case("frameshift_longer_protein",
         ("escapes/frameshift/elongation", "PVS1_Strong", "0", "0",
          "complete"), **trunc(alt_protein_length="1100")),
    # A lost start codon (nmd_projector 0.5.0), PriVA's start-loss rule:
    # 34 of 1000 residues lost and no functional domain: supporting.
    case("start_lost_other_atg",
         (SHORTER, "PVS1_Supporting", "0", "0", "complete"), **start()),
    case("start_lost_domain",
         (SHORTER, "PVS1_Moderate", "0", "0", "complete"),
         **start(functional_domain_hit="yes")),
    case("start_lost_over_ten_percent",
         (SHORTER, "PVS1_Moderate", "0", "0", "complete"),
         **start(rescue_start_aa="202", alt_protein_length="799",
                 protein_position="1-201/1000")),
    case("start_lost_over_ten_percent_and_domain",
         (SHORTER, "PVS1_Strong", "0", "0", "complete"),
         **start(rescue_start_aa="202", alt_protein_length="799",
                 protein_position="1-201/1000",
                 functional_domain_hit="yes")),
    case("start_lost_gate_closed",
         (SHORTER, "not_met", "0", "0", "complete"),
         **start(transcript_id=CLOSED)),
    # The record lies in a repeat: no BP3 and no PM4, the start rule
    # alone decides.
    case("start_lost_in_repeat",
         (SHORTER, "PVS1_Supporting", "0", "0", "complete"),
         **start(pos="1001", end="1009")),
    case("start_lost_domain_not_assessed",
         (SHORTER, "PVS1_Supporting", "0", "0", "lower_bound"),
         **start(functional_domain_hit=".")),
    case("start_lost_no_other_atg",
         ("no_protein", "PVS1", "0", "0", "complete"),
         start_codon="lost", start_search="none",
         scan_first_atg="out_of_frame", exons_affected="1/9"),
    case("start_lost_no_other_atg_gate_closed",
         ("no_protein", "not_met", "0", "0", "complete"),
         start_codon="lost_by_exon_skipping", start_search="none",
         transcript_id=CLOSED),
    # The stop codon is read through to a later stop: nmd_projector
    # calls it a new stop that escapes decay; PM4 only.
    case("stop_read_through",
         ("escapes/in_frame/elongation", "not_met", "2", "0", "complete"),
         decay="escapes", frame="in_frame_new_stop", stop_status="new",
         stop_codon="read_through", alt_protein_length="1008",
         stop_exon="ref_exon_9(message_exon_9_of_9)",
         nirvana_consequence="stop_lost"),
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
                place = got[col["message_state"]]
                if place == "changed":
                    place = "/".join(got[col[c]] for c in (
                        "tree_decay", "tree_frame", "tree_length"))
                self.assertEqual(
                    (place, got[col["pvs1_label"]],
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
                col["exon_rare_downstream"]], "no")
            # level 5: the start codon and the stop codon, beside
            # Nirvana's own terms
            state = {n: (r[col["start_codon_state"]],
                         r[col["stop_codon_state"]],
                         r[col["nirvana_start_lost"]],
                         r[col["nirvana_stop_lost"]])
                     for n, r in by_name.items()}
            self.assertEqual(state["start_lost_other_atg"],
                             ("lost_in_frame_atg", "kept", "yes", "no"))
            # no protein, and no consequence text in the Nirvana entry
            self.assertEqual(state["start_lost_no_other_atg"],
                             ("lost_no_atg", ".", ".", "."))
            self.assertEqual(state["start_lost"][0], "lost_not_searched")
            self.assertEqual(state["stop_read_through"],
                             ("kept", "read_through", "no", "yes"))
            self.assertEqual(state["stop_lost"][1], "none_in_frame")
            self.assertEqual(state["no_stop_left"][1], "none")
            self.assertEqual(by_name["start_lost_other_atg"][
                col["priva_truncate_fraction"]], "0.0340")
            self.assertEqual(by_name["start_lost_other_atg"][
                col["rescue_start_aa"]], "35")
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
