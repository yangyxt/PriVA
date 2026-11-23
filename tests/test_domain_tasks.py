#!/usr/bin/env python3
"""Tests of the domain tasks on a made-up gene. No real data.

Run: python3 -B tests/test_domain_tasks.py
     python3 -B tests/test_domain_tasks.py --write-fixture FOLDER
The second form writes the made-up inputs and the expected lookup
table, for the Nextflow run in Run_Tests.sh.
"""
import csv
import gzip
import json
import os
import subprocess
import sys
import tempfile
import unittest

from cache_lines import write_lines, write_stand_in

# the Rust program of the steps (variant_judge on PATH, or its path)
JUDGE = os.environ.get("VARIANT_JUDGE", "variant_judge")
N = "\\N"


def pad(values, width):
    return list(values) + [N] * (width - len(values))


def core_tables():
    """Made-up Ensembl core tables: one gene, two transcripts."""
    gene = pad(["1"], 17)
    gene[12] = "ENSG00000000001"

    def transcript(key, stable, version):
        row = pad([key, "1"], 17)
        row[13], row[14] = stable, version
        return row

    def translation(key, t_key, stable):
        row = pad([key, t_key], 10)
        row[6], row[7] = stable, "1"
        return row

    def feature(key, tl_key, start, end, hit, analysis):
        return pad([key, tl_key, start, end, "1", "10", hit,
                    analysis], 15)

    return {
        "gene": [gene],
        "transcript": [
            transcript("11", "ENST00000000001", "2"),
            transcript("12", "ENST00000000002", "1"),
        ],
        "translation": [
            translation("21", "11", "ENSP00000000001"),
            translation("22", "12", "ENSP00000000002"),
        ],
        "attrib_type": [["4", "MANE_Select", "MANE Select", N],
                        ["5", "other", "Other", N]],
        "transcript_attrib": [["11", "4", "NM_000001.1"],
                              ["12", "5", "x"]],
        "analysis": [
            pad(["1", N, "pfam"], 14), pad(["2", N, "smart"], 14),
            pad(["3", N, "seg"], 14), pad(["4", N, "tmhmm"], 14),
            pad(["5", N, "ncoils"], 14),
            pad(["6", N, "sifts_import"], 14),
        ],
        # Display labels with spaces: the label rule turns them
        # into underscores.
        "analysis_description": [
            ["1", N, "Pfam", "1", N], ["2", N, "SMART", "1", N],
            ["3", N, "Low complexity (Seg)", "1", N],
            ["4", N, "Transmembrane helices", "1", N],
            ["5", N, "Coiled-coils (Ncoils)", "1", N],
            ["6", N, "PDB-ENSP mappings", "1", N],
        ],
        "interpro": [["IPR000001", "PF00001"],
                     ["IPR000002", "SM00001"]],
        "protein_feature": [
            # Transcript 1: a domain in two copies with a gap.
            feature("31", "21", "10", "50", "PF00001", "1"),
            feature("32", "21", "110", "150", "PF00001", "1"),
            feature("33", "21", "200", "260", "SM00001", "2"),
            feature("34", "21", "5", "8", "seg", "3"),
            feature("35", "21", "270", "290", "TMhelix", "4"),
            feature("36", "21", "60", "80", "Coil", "5"),
            feature("37", "21", "1", "300", "1abc.A", "6"),
            feature("38", "22", "20", "40", "PF00001", "1"),
            feature("39", "22", "150", "170", "Coil", "5"),
        ],
    }


INTOLERANT = ["ENSG00000000001:Pfam:PF00001",
              "ENSG00000000001:Transmembrane_helices:TMhelix"]

# Made-up copies of the three files in PriVA's data/InterPro.
NORM_MAP = {
    "database_name_mappings": {"vep_to_interpro": {
        "comment": "x", "Pfam": "PFAM", "SMART": "SMART",
        "PANTHER": "PANTHER", "Gene3D": "CATHGENE3D"}},
    "accession_id_normalization": {"vep_to_interpro_key": {
        "__default__": {"rule_type": "identity"},
        "PANTHER": {"rule_type": "regex_capture",
                    "pattern": "^(PTHR\\d+)", "group": 1},
        "Gene3D": {"rule_type": "prefix_add", "prefix": "G3DSA:"}}},
}


def entry(ipr, kind, name, go=None):
    return (ipr, kind, name, name, go if go is not None else [], "")


INTERPRO_MAPPING = {
    ("PFAM", "PF00001"): [entry("IPR000001", "Domain", "Kringle")],
    ("SMART", "SM00001"): [entry("IPR000002", "Family", "Plain thing")],
    # Not in the curated table: the later rules decide.
    ("PFAM", "PF00010"): [entry("IPR000010", "Family",
                                "Protein kinase")],
    ("PFAM", "PF00011"): [entry("IPR000011", "PTM", "Plain thing")],
    ("PFAM", "PF00012"): [entry("IPR000012", "Family", "Plain thing",
                                [("GO:1", "molecular_function", "x")])],
    ("PFAM", "PF00013"): [entry("IPR000013", "Family", "Plain thing",
                                [["GO:1", "molecular_function", "x"]])],
    ("PFAM", "PF00014"): [entry("IPR000014", "Family", "Plain thing")],
    ("PANTHER", "PTHR123"): [entry("IPR000001", "Domain", "Kringle")],
    ("CATHGENE3D", "G3DSA:1.10.10.10"): [
        entry("IPR000002", "Family", "Plain thing")],
}
CURATED = [["IPR_ID"] + ["x"] * 7 + ["Functionality_Assessment"],
           ["IPR000001"] + ["x"] * 7 + ["yes"],
           ["IPR000002"] + ["x"] * 7 + ["no"]]
EXPECTED_JUDGEMENT = [
    ["label", "judgement", "reason", "interpro_entries"],
    ["Coiled-coils_(Ncoils):Coil", "functional", "predicted_feature",
     "."],
    ["Low_complexity_(Seg):seg", "missing", "source_not_mapped", "."],
    ["Pfam:PF00001", "functional", "curated_yes", "IPR000001"],
    ["SMART:SM00001", "unknown", "curated_no", "IPR000002"],
    ["Transmembrane_helices:TMhelix", "functional",
     "predicted_feature", "."],
]

NMD_HEADER = ["record", "variant_id", "transcript_id",
              "ref_protein_length", "alt_protein_length",
              "protein_position", "protein_truncated_fraction",
              "stop_status"]
T1, T2, G = "ENST00000000001.2", "ENST00000000002.1", "ENSG00000000001"
PF = "Pfam:PF00001"
TM = "Transmembrane_helices:TMhelix"
COIL = "Coiled-coils_(Ncoils):Coil"
# Each case: the nmd_projector row, then the expected lookup row
# after record, variant_id and transcript_id.
CASES = [
    # Range in the gap between the two copies: the repeated domain
    # is not hit, only the coiled coil that ends at residue 80. The
    # coil passes the second check, but a range counts the list only.
    (["1", "gap_between_copies", T1, "300", "300", "80-100/300",
      "0.070", "normal"],
     [G, "80-100", "range", "assessed", "1", COIL + "=1/21", "0",
      ".", "1", COIL + "=1/21", "no", ".", "2"]),
    # New stop at residue 120: everything from 120 on is lost.
    (["2", "new_stop", T1, "300", "119", "120/300", "0.603", "new"],
     [G, "120-300", "to_end", "assessed", "3",
      PF + "=31/82;SMART:SM00001=61/61;" + TM + "=21/21", "2",
      PF + "=31/82;" + TM + "=21/21", "2",
      PF + "=31/82;" + TM + "=21/21", "yes",
      "IPR000001;IPR000002", "2"]),
    # The same text with the original stop kept: one residue.
    (["3", "one_residue", T1, "300", "300", "120/300", "0.003",
      "normal"],
     [G, "120-120", "range", "assessed", "1", PF + "=1/82", "1",
      PF + "=1/82", "1", PF + "=1/82", "yes", "IPR000001", "2"]),
    # New residues between 30 and 31, inside the first copy.
    (["4", "insertion_inside", T1, "300", "305", "30-31/300", "0.000",
      "normal"],
     [G, "30-31", "insertion_point", "assessed", "1", PF + "=0/82",
      "1", PF + "=0/82", "1", PF + "=0/82", "yes", "IPR000001",
      "2"]),
    # New residues between 50 and 51: at the copy's edge, no hit.
    (["5", "insertion_at_edge", T1, "300", "302", "50-51/300",
      "0.000", "normal"],
     [G, "50-51", "insertion_point", "assessed", "0", ".", "0", ".",
      "0", ".", "no", ".", "2"]),
    (["6", "protein_unchanged", T1, "300", "300", ".", "0.000",
      "normal"],
     [G, ".", ".", "no_lost_stretch"] + ["."] * 9),
    (["7", "unknown_transcript", "ENST00000000009.1", "100", "4",
      "5/100", "0.960", "new"],
     [".", "5-100", "to_end", "transcript_without_spans"]
     + ["."] * 9),
    (["8", "other_version", "ENST00000000001.3", "300", "119",
      "120/300", "0.603", "new"],
     [G, "120-300", "to_end", "transcript_version_differs"]
     + ["."] * 9),
    # Second transcript of the gene: the list is keyed by gene.
    (["9", "second_transcript", T2, "200", "184", "10-25/200",
      "0.080", "normal"],
     [G, "10-25", "range", "assessed", "1", PF + "=6/21", "1",
      PF + "=6/21", "1", PF + "=6/21", "yes", "IPR000001", "1"]),
    (["10", "bad_position", T1, "300", "300", "250-400/300", "0.5",
      "normal"],
     [G, ".", ".", "unreadable_protein_position"] + ["."] * 9),
    (["11", "short_protein", T1, "250", "4", "5/250", "0.984", "new"],
     [G, "5-250", "to_end", "span_beyond_protein_length"]
     + ["."] * 9),
    # Two residues changed, fraction rounds to 0, length unchanged:
    # a range, not an insertion.
    (["12", "two_residues", T1, "300", "300", "6-7/300", "0.000",
      "normal"],
     [G, "6-7", "range", "assessed", "1",
      "Low_complexity_(Seg):seg=2/4", "0", ".", "0", ".", "no", ".",
      "2"]),
    # New stop that removes only a coiled coil, which is not on the
    # list: functional through the second check alone.
    (["13", "second_check_only", T2, "200", "144", "145/200", "0.280",
      "new"],
     [G, "145-200", "to_end", "assessed", "1", COIL + "=21/21", "0",
      ".", "1", COIL + "=21/21", "yes", ".", "1"]),
]
LOOKUP_HEADER = [
    "record", "variant_id", "transcript_id", "gene_id",
    "lost_stretch", "lost_stretch_kind", "domain_lookup_status",
    "domains_hit_count", "domains_hit",
    "intolerant_domains_hit_count", "intolerant_domains_hit",
    "second_check_domains_hit_count", "second_check_domains_hit",
    "functional_domain_hit", "interpro_entries_hit",
    "transcript_intolerant_domain_count",
]


def expected_lookup():
    lines = ["\t".join(LOOKUP_HEADER)]
    for row, rest in CASES:
        lines.append("\t".join(row[:3] + rest))
    return "\n".join(lines) + "\n"


def write_fixture(folder):
    tables = os.path.join(folder, "core_tables")
    os.makedirs(tables)
    sums = []
    for name, table_rows in core_tables().items():
        path = os.path.join(tables, name + ".txt.gz")
        with gzip.open(path, "wt") as out:
            for row in table_rows:
                out.write("\t".join(row) + "\n")
        result = subprocess.run(["sum", path], check=True,
                                capture_output=True, text=True)
        checksum, blocks = result.stdout.split()[:2]
        sums.append("%s %s %s.txt.gz" % (checksum, blocks, name))
    with open(os.path.join(tables, "CHECKSUMS"), "w") as out:
        out.write("\n".join(sums) + "\n")
    write_lines(os.path.join(folder, "intolerant.rkyv"),
                set(INTOLERANT))
    write_stand_in(os.path.join(folder, "stand_in_bin"))
    interpro = os.path.join(folder, "interpro")
    os.makedirs(interpro)
    with open(os.path.join(interpro, "InterPro_domain_norm_map.json"),
              "w") as out:
        json.dump(NORM_MAP, out)
    write_lines(os.path.join(interpro, "Interpro_entry_mapping.v1.rkyv"),
                INTERPRO_MAPPING)
    with gzip.open(os.path.join(
            interpro, "curated_InterPro_func_domains.tsv.gz"), "wt",
            encoding="utf-8", newline="") as out:
        csv.writer(out, delimiter="\t").writerows(CURATED)
    with open(os.path.join(folder, "Test_NMD.tsv"), "w") as out:
        out.write("\t".join(NMD_HEADER) + "\n")
        for row, _ in CASES:
            out.write("\t".join(row) + "\n")
    with open(os.path.join(folder, "expected_lookup.tsv"), "w") as out:
        out.write(expected_lookup())


def run(step, *args):
    subprocess.run([JUDGE, step] + list(args), check=True)


def judge_domains(fixture, spans, out):
    interpro = os.path.join(fixture, "interpro")
    run("domain-function", "--spans", spans, "--norm-map",
        os.path.join(interpro, "InterPro_domain_norm_map.json"),
        "--interpro-lines",
        os.path.join(interpro, "Interpro_entry_mapping.v1.rkyv"),
        "--curated",
        os.path.join(interpro, "curated_InterPro_func_domains.tsv.gz"),
        "--out", out, "--counts", out + ".counts")


class DomainTaskTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.dir = cls.tmp.name
        write_fixture(os.path.join(cls.dir, "fixture"))
        cls.fix = os.path.join(cls.dir, "fixture")
        cls.spans = os.path.join(cls.dir, "spans.tsv.gz")
        cls.counts = os.path.join(cls.dir, "spans_counts.tsv")
        run("domain-spans", "--tables",
            os.path.join(cls.fix, "core_tables"), "--out", cls.spans,
            "--counts", cls.counts)
        cls.list = os.path.join(cls.dir, "intolerant.txt.gz")
        run("priva-intolerant-list", "--lines",
            os.path.join(cls.fix, "intolerant.rkyv"), "--out", cls.list)
        cls.judgement = os.path.join(cls.dir, "judgement.tsv.gz")
        judge_domains(cls.fix, cls.spans, cls.judgement)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_span_table(self):
        with gzip.open(self.spans, "rt") as handle:
            lines = [l.rstrip("\n").split("\t") for l in handle]
        self.assertEqual(lines[0][0], "transcript_id")
        body = lines[1:]
        # Eight spans kept; the structure mapping is dropped.
        self.assertEqual(len(body), 8)
        self.assertNotIn("PDB-ENSP_mappings", {r[4] for r in body})
        copies = [r for r in body if r[0] == "ENST00000000001"
                  and r[5] == "PF00001"]
        self.assertEqual([(r[6], r[7]) for r in copies],
                         [("10", "50"), ("110", "150")])
        self.assertEqual(copies[0][1:4], ["2", "ENSG00000000001",
                                          "ENSP00000000001.1"])
        self.assertEqual(copies[0][8], "IPR000001")
        self.assertEqual({r[10] for r in body
                          if r[0] == "ENST00000000001"}, {"1"})
        self.assertEqual({r[10] for r in body
                          if r[0] == "ENST00000000002"}, {"0"})
        self.assertIn("Coiled-coils_(Ncoils)", {r[4] for r in body})

    def test_span_counts(self):
        with open(self.counts) as handle:
            counts = dict(l.rstrip("\n").split("\t") for l in handle)
        self.assertEqual(counts["spans_written"], "8")
        self.assertEqual(counts["spans_dropped_by_source"], "1")
        self.assertEqual(counts["mane_select_with_a_span"], "1")
        self.assertEqual(len(counts["sha256:gene.txt.gz"]), 64)

    def test_same_input_same_bytes(self):
        again = os.path.join(self.dir, "spans_again.tsv.gz")
        run("domain-spans", "--tables",
            os.path.join(self.fix, "core_tables"), "--out", again,
            "--counts", os.path.join(self.dir, "c2.tsv"))
        with open(self.spans, "rb") as a, open(again, "rb") as b:
            self.assertEqual(a.read(), b.read())

    def test_intolerant_list(self):
        with gzip.open(self.list, "rt") as handle:
            self.assertEqual(handle.read().split(), sorted(INTOLERANT))

    def test_judgement_table(self):
        with gzip.open(self.judgement, "rt") as handle:
            got = [l.rstrip("\n").split("\t") for l in handle]
        self.assertEqual(got, EXPECTED_JUDGEMENT)

    def test_judgement_rules(self):
        labels = ["Pfam:PF00010", "Pfam:PF00011", "Pfam:PF00012",
                  "Pfam:PF00013", "Pfam:PF00014", "PANTHER:PTHR123:SF4",
                  "Gene3D:1.10.10.10", "PANTHER:XYZ", "Pfam:PF00404",
                  "Phobius:TRANSMEMBRANE",
                  "Cleavage_site_(Signalp):SignalP-TM"]
        spans = os.path.join(self.dir, "labels.tsv")
        with open(spans, "w") as out:
            out.write("source\tdomain_id\n")
            for label in labels:
                out.write("\t".join(label.split(":", 1)) + "\n")
        table = os.path.join(self.dir, "labels_judged.tsv.gz")
        judge_domains(self.fix, spans, table)
        with gzip.open(table, "rt") as handle:
            rows = [l.rstrip("\n").split("\t") for l in handle]
        self.assertEqual(len(rows) - 1, len(labels))
        found = {r[0]: (r[1], r[2]) for r in rows[1:]}

        def judge(label):
            return found[label]
        # Entries outside the curated table: name, type, GO rules.
        self.assertEqual(judge("Pfam:PF00010"), ("functional", "name"))
        self.assertEqual(judge("Pfam:PF00011"),
                         ("functional", "entry_type"))
        # PriVA accepts a GO term only when it is a list.
        self.assertEqual(judge("Pfam:PF00012"),
                         ("unknown", "no_evidence"))
        self.assertEqual(judge("Pfam:PF00013"),
                         ("functional", "go_term"))
        self.assertEqual(judge("Pfam:PF00014"),
                         ("unknown", "no_evidence"))
        # ID translation: subfamily suffix cut, prefix added.
        self.assertEqual(judge("PANTHER:PTHR123:SF4"),
                         ("functional", "curated_yes"))
        self.assertEqual(judge("Gene3D:1.10.10.10"),
                         ("unknown", "curated_no"))
        self.assertEqual(judge("PANTHER:XYZ"),
                         ("missing", "no_interpro_entry"))
        self.assertEqual(judge("Pfam:PF00404"),
                         ("missing", "no_interpro_entry"))
        self.assertEqual(judge("Phobius:TRANSMEMBRANE"),
                         ("missing", "source_not_mapped"))
        self.assertEqual(judge("Cleavage_site_(Signalp):SignalP-TM"),
                         ("functional", "predicted_feature"))

    def test_lookup(self):
        out = os.path.join(self.dir, "lookup.tsv")
        counts = os.path.join(self.dir, "lookup_counts.tsv")
        run("domain-lookup", "--nmd-table",
            os.path.join(self.fix, "Test_NMD.tsv"), "--spans",
            self.spans, "--intolerant", self.list, "--judgement",
            self.judgement, "--out", out, "--counts", counts)
        with open(out) as handle:
            got = handle.read()
        want = expected_lookup()
        for g, w in zip(got.splitlines(), want.splitlines()):
            self.assertEqual(g.split("\t"), w.split("\t"))
        self.assertEqual(got, want)
        with open(counts) as handle:
            c = dict(l.rstrip("\n").split("\t") for l in handle)
        self.assertEqual(c["rows"], "13")
        self.assertEqual(c["status:assessed"], "8")
        self.assertEqual(
            c["assessed_rows_with_an_intolerant_domain_hit"], "4")
        self.assertEqual(
            c["assessed_rows_with_a_second_check_hit"], "6")
        self.assertEqual(
            c["assessed_rows_with_functional_domain_hit"], "5")


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--write-fixture":
        write_fixture(sys.argv[2])
    else:
        unittest.main()
