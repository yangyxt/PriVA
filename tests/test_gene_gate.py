#!/usr/bin/env python3
"""Tests of the ClinVar cache export and the gene gate on made-up data.

Run: python3 -B tests/test_gene_gate.py
     python3 -B tests/test_gene_gate.py --write-fixture FOLDER
The fixture folder holds a 'data' folder laid out like the data
folder of PriVA's repository.
"""
import csv
import gzip
import json
import os
import pickle
import subprocess
import sys
import tempfile
import unittest

BIN = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                   "..", "bin")
TWO_STARS = "criteria_provided,_multiple_submitters,_no_conflicts"
ONE_STAR = "criteria_provided,_single_submitter"
# Seven genes, one transcript each: ENST0000000000N in gene GENEN.
GENES = "ABCDEFG"


def tid(letter):
    return "ENST%011d" % (GENES.index(letter) + 1)


def gtf():
    lines = []
    for letter in GENES:
        lines.append("\t".join([
            "1", "test", "transcript", "1", "100", ".", "+", ".",
            'gene_id "ENSG%s"; gene_name "GENE%s"; transcript_id "%s"; '
            'transcript_version "1";' % (letter, letter, tid(letter))]))
    return "\n".join(lines) + "\n"


AA = {
    # Pathogenic at two stars: qualifies.
    tid("C"): {"5/100": {"p.x": {"CLNSIG": ["Pathogenic"],
                                 "CLNREVSTAT": [TWO_STARS]}}},
    # One star only, and a conflicting record: neither qualifies.
    tid("E"): {"5/100": {"p.x": {
        "CLNSIG": ["Pathogenic",
                   "Conflicting_classifications_of_pathogenicity"],
        "CLNREVSTAT": [ONE_STAR, TWO_STARS]}}},
}
SPLICE = {
    tid("D"): [{"clinvar_sig": "Likely_pathogenic/Pathogenic",
                "clinvar_review": "reviewed_by_expert_panel"}],
    tid("E"): [{"clinvar_sig": "Benign",
                "clinvar_review": "practice_guideline"}],
    # A transcript the annotation does not have.
    "ENST00000009999": [{"clinvar_sig": "Pathogenic",
                         "clinvar_review": "practice_guideline"}],
}
EXONS = {tid("A"): {"2/9": (0.001, 0.002, 0.004, 0.0, (0.0, 0.004)),
                    "1/9": (0.02, 0.02, 0.02, 0.02, (0.02,))}}
EXPECTED_TRANSCRIPTS = [[tid("C"), "aa"], [tid("D"), "splice"],
                        ["ENST00000009999", "splice"]]
EXPECTED_EXONS = [[tid("A"), "1/9", "0.02", "0.02", "1"],
                  [tid("A"), "2/9", "0.001", "0.004", "2"]]


def hpo_cache():
    def condition(decision, basis, source="G2P", confidence=""):
        return {"priva_scope": {"decision": decision},
                "pathogenic_mechanisms": {"LOF": {"evidence": [{
                    "assertion_basis": basis, "source": source,
                    "mechanism_confidence": confidence}]}}}
    return {"_meta": {}, "genes": {
        "GENEA": {"conditions": {"c1": condition("include", "curated")}},
        # Deduced only, out of scope, weak ClinGen call: no history.
        "GENEB": {"conditions": {
            "c1": condition("include", "deduced"),
            "c2": condition("exclude", "curated"),
            "c3": condition("include", "curated",
                            "ClinGen_haploinsufficiency",
                            "little_evidence")}},
        "GENED": {"conditions": {"c1": condition(
            "include", "curated", "ClinGen_haploinsufficiency",
            "sufficient_evidence")}},
    }}


def write_fixture(folder):
    data = os.path.join(folder, "data")
    for sub in ("loeuf", "alphamissense", "clingen", "patho_mechanism"):
        os.makedirs(os.path.join(data, sub))
    with open(os.path.join(folder, "Gate.gtf"), "w") as out:
        out.write(gtf())
    for name, obj in (("aa.pkl", AA), ("splice.pkl", SPLICE),
                      ("exons.pkl", EXONS)):
        with open(os.path.join(folder, name), "wb") as out:
            pickle.dump(obj, out)
    with gzip.open(os.path.join(
            data, "loeuf", "loeuf_dataset_hg38.tsv.gz"), "wt") as out:
        out.write("#gene\ttranscript\toe_lof_upper\n"
                  "GENEB\t%s\t0.2\nGENEE\t%s\t0.35\nGENEF\t%s\tNA\n"
                  % (tid("B"), tid("E"), tid("F")))
    with open(os.path.join(data, "alphamissense",
                           "alphamissense_mean_score.tsv"), "w") as out:
        out.write("gene\ttranscript\tmean_am_pathogenicity\n"
                  "GENEF\t%s\t0.7\nGENEE\t%s\t0.6\n"
                  % (tid("F"), tid("E")))
    with open(os.path.join(data, "clingen",
                           "gene_dosage_sensitivity.hg38.tsv"),
              "w") as out:
        out.write("#Gene Symbol\tGene ID\tHaploinsufficiency Score\n"
                  "GENED\t1\t3\nGENEG\t2\t30\nGENEE\t3\t1\n"
                  "GENEC\t4\t\n")
    with gzip.open(os.path.join(
            data, "patho_mechanism",
            "gene_nonlof_mechanism_curated_assertions.json.gz"),
            "wt") as out:
        json.dump({"HGNC:1": {"symbol": "GENEC"},
                   "HGNC:2": {"symbol": "GENED"},
                   "HGNC:3": {"symbol": "GENEA"}}, out)
    with gzip.open(os.path.join(
            data, "patho_mechanism",
            "hpo_condition_mechanism_cache.json.gz"), "wt") as out:
        json.dump(hpo_cache(), out)


# gene: (sources, blocked, open)
EXPECTED_GATE = {
    "GENEA": ("hpo", "no", "yes"),            # listed non-LoF, but hpo
    "GENEB": ("loeuf", "no", "yes"),
    "GENEC": ("clinvar", "yes", "no"),        # non-LoF list blocks it
    "GENED": ("hpo,clinvar,clingen_hi", "no", "yes"),
    "GENEE": (".", "no", "no"),               # 0.35 and 0.6 are not met
    "GENEF": ("alphamissense", "no", "yes"),
    "GENEG": ("clingen_recessive", "no", "yes"),
}


def run(script, *args):
    return subprocess.run(
        [sys.executable, "-B", os.path.join(BIN, script)] + list(args),
        capture_output=True, text=True)


class GateTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.fix = os.path.join(cls.tmp.name, "fixture")
        write_fixture(cls.fix)
        cls.transcripts = os.path.join(cls.tmp.name, "tx.tsv")
        cls.exons = os.path.join(cls.tmp.name, "exons.tsv.gz")
        r = run("export_priva_clinvar_caches.py",
                "--exon-af-pickle", os.path.join(cls.fix, "exons.pkl"),
                "--aa-pickle", os.path.join(cls.fix, "aa.pkl"),
                "--splice-pickle", os.path.join(cls.fix, "splice.pkl"),
                "--out-transcripts", cls.transcripts,
                "--out-exon-af", cls.exons)
        assert r.returncode == 0, r.stderr

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_export(self):
        with open(self.transcripts) as handle:
            got = [l.rstrip("\n").split("\t") for l in handle]
        self.assertEqual(got, sorted(EXPECTED_TRANSCRIPTS))
        with gzip.open(self.exons, "rt") as handle:
            got = [l.rstrip("\n").split("\t") for l in handle]
        self.assertEqual(got, EXPECTED_EXONS)

    def test_export_exons_alone(self):
        out = os.path.join(self.tmp.name, "exons_alone.tsv.gz")
        r = run("export_priva_clinvar_caches.py", "--exon-af-pickle",
                os.path.join(self.fix, "exons.pkl"),
                "--out-exon-af", out)
        self.assertEqual(r.returncode, 0, r.stderr)
        with open(out, "rb") as a, open(self.exons, "rb") as b:
            self.assertEqual(a.read(), b.read())
        r = run("export_priva_clinvar_caches.py", "--exon-af-pickle",
                os.path.join(self.fix, "exons.pkl"),
                "--aa-pickle", os.path.join(self.fix, "aa.pkl"),
                "--out-exon-af", out)
        self.assertNotEqual(r.returncode, 0)

    def test_gate(self):
        data = os.path.join(self.fix, "data")
        out = os.path.join(self.tmp.name, "gate.tsv")
        m = os.path.join(data, "patho_mechanism")
        r = run("build_gene_gate.py",
                "--annotation", os.path.join(self.fix, "Gate.gtf"),
                "--clinvar-transcripts", self.transcripts,
                "--loeuf", os.path.join(
                    data, "loeuf", "loeuf_dataset_hg38.tsv.gz"),
                "--alphamissense-mean", os.path.join(
                    data, "alphamissense",
                    "alphamissense_mean_score.tsv"),
                "--clingen-dosage", os.path.join(
                    data, "clingen",
                    "gene_dosage_sensitivity.hg38.tsv"),
                "--nonlof-json", os.path.join(
                    m, "gene_nonlof_mechanism_curated_assertions"
                       ".json.gz"),
                "--hpo-cache", os.path.join(
                    m, "hpo_condition_mechanism_cache.json.gz"),
                "--out", out, "--counts", out + ".counts")
        self.assertEqual(r.returncode, 0, r.stderr)
        with open(out) as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(len(rows), 7)
        for row in rows:
            self.assertEqual(
                (row["gate_sources"], row["non_lof_blocked"],
                 row["lof_mechanism"]),
                EXPECTED_GATE[row["gene_name"]], row["gene_name"])
        by = {r["gene_name"]: r for r in rows}
        self.assertEqual(by["GENEB"]["loeuf"], "0.2")
        self.assertEqual(by["GENEF"]["loeuf"], ".")
        self.assertEqual(by["GENED"]["clingen_hi_score"], "3")
        self.assertEqual(by["GENEC"]["clingen_hi_score"], ".")
        with open(out + ".counts") as handle:
            c = dict(l.rstrip("\n").split("\t") for l in handle)
        self.assertEqual(c["genes_with_open_gate"], "5")
        self.assertEqual(c["clinvar_transcripts_not_in_annotation"], "1")
        self.assertEqual(c["hpo_genes_with_lof_history"], "2")


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--write-fixture":
        write_fixture(sys.argv[2])
    else:
        unittest.main()
