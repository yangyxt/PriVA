#!/usr/bin/env python3
"""Tests of the ClinVar cache tables and the gene gate on made-up data.

Run: python3 -B tests/test_gene_gate.py
     python3 -B tests/test_gene_gate.py --write-fixture FOLDER
The fixture folder holds a 'data' folder laid out like the data
folder of PriVA's repository.
"""
import csv
import gzip
import json
import os
import subprocess
import sys
import tempfile
import unittest

from cache_lines import write_lines

# the Rust program of the steps (privasv on PATH, or its path)
JUDGE = os.environ.get("VARIANT_JUDGE", "privasv")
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
    return {"_meta": {"schema_version": "1.2"}, "genes": {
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


HGNC_NAME = "hgnc_non_alt_loci_set_sha256_890b18743cc8.tsv"


def write_fixture(folder):
    data = os.path.join(folder, "data")
    for sub in ("loeuf", "alphamissense", "clingen", "patho_mechanism", "hgnc"):
        os.makedirs(os.path.join(data, sub))
    # PriVA's HGNC table: the hub's symbol resolution before the condition cache is read
    with open(os.path.join(data, "hgnc", HGNC_NAME), "w") as out:
        out.write("hgnc_id\tsymbol\tprev_symbol\n" + "".join(
            "HGNC:%d\tGENE%s\t\n" % (i, c) for i, c in enumerate("ABCDEFG", 1)))
    with open(os.path.join(folder, "Gate.gtf"), "w") as out:
        out.write(gtf())
    for name, obj in (("aa.rkyv", AA), ("splice.rkyv", SPLICE),
                      ("exons.rkyv", EXONS)):
        write_lines(os.path.join(folder, name), obj)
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


def run(step, *args):
    return subprocess.run([JUDGE, step] + list(args),
                          capture_output=True, text=True)


class GateTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.fix = os.path.join(cls.tmp.name, "fixture")
        write_fixture(cls.fix)
        cls.transcripts = os.path.join(cls.tmp.name, "tx.tsv")
        cls.exons = os.path.join(cls.tmp.name, "exons.tsv.gz")
        r = run("priva-clinvar-exons", "--lines",
                os.path.join(cls.fix, "exons.rkyv"), "--out", cls.exons)
        assert r.returncode == 0, r.stderr
        lines = []
        for source in ("aa", "splice"):
            out = os.path.join(cls.tmp.name, source + ".tsv")
            r = run("priva-clinvar-transcripts", "--source", source,
                    "--lines", os.path.join(cls.fix, source + ".rkyv"),
                    "--out", out)
            assert r.returncode == 0, r.stderr
            with open(out) as handle:
                lines += handle.readlines()
        with open(cls.transcripts, "w") as out:
            out.writelines(sorted(lines))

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

    def test_lines_that_are_not_an_export_stop(self):
        bad = os.path.join(self.tmp.name, "bad.rkyv")
        with open(bad, "w") as out:
            out.write('{"not": "a tagged line"}\n')
        r = run("priva-clinvar-exons", "--lines", bad, "--out",
                os.path.join(self.tmp.name, "bad.tsv.gz"))
        self.assertNotEqual(r.returncode, 0)

    def test_gate(self):
        data = os.path.join(self.fix, "data")
        out = os.path.join(self.tmp.name, "gate.tsv")
        m = os.path.join(data, "patho_mechanism")
        r = run("gene-gate",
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
                "--hgnc-table", os.path.join(data, "hgnc", HGNC_NAME),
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
