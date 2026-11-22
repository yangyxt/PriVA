#!/usr/bin/env python3
"""Tests of the Nirvana reader on a made-up Nirvana JSON file.

Run: python3 -B tests/test_nirvana_reader.py
     python3 -B tests/test_nirvana_reader.py --write-fixture FOLDER
The made-up file follows the layout of Illumina Connected
Annotations 3.25.1: a header line ending in "positions":[, one
position object per line, a genes section, a closing line.
"""
import gzip
import json
import os
import subprocess
import sys
import tempfile
import unittest

BIN = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                   "..", "bin")
HEADER = {
    "annotator": "Illumina Connected Annotations 3.25.1",
    "creationTime": "2026-01-01 00:00:00", "genomeAssembly": "GRCh38",
    "schemaVersion": 6,
    "dataSources": [{"name": "Ensembl", "version": "115"},
                    {"name": "ClinVar", "version": "20260928"}],
    "samples": ["made_up_person_1", "made_up_person_2"],
}


def tx(tid, source="Ensembl", biotype="mRNA", terms=(), **more):
    entry = {"transcript": tid, "source": source, "bioType": biotype,
             "consequence": list(terms), "impact": "modifier",
             "geneId": "ENSG00000000101", "hgnc": "GENEA"}
    entry.update(more)
    return entry


# Nirvana 3.25.1 marks MANE Select on RefSeq entries only, so the
# Ensembl MANE Select transcripts come from the annotation.
def gtf_transcript(tid, version, mane, biotype="protein_coding"):
    attrs = 'gene_id "G"; transcript_id "%s"; transcript_version "%s"; ' \
        'transcript_biotype "%s";' % (tid, version, biotype)
    if mane:
        attrs += ' tag "basic"; tag "MANE_Select";'
    return "\t".join(["7", "test", "transcript", "1", "100", ".", "+",
                      ".", attrs])


GTF = [
    gtf_transcript("ENST00000000011", "1", True),
    gtf_transcript("ENST00000000012", "1", False),
    # Nirvana calls this one 'mRNA'; Ensembl types it otherwise
    gtf_transcript("ENST00000000013", "1", False,
                   "nonsense_mediated_decay"),
    gtf_transcript("ENST00000000031", "2", True),
    gtf_transcript("ENST00000000041", "3", True),
    gtf_transcript("ENST00000000051", "1", True),
    "\t".join(["7", "test", "exon", "1", "100", ".", "+", ".",
               'transcript_id "ENST00000000099"; tag "MANE_Select";']),
]
MANE_LIST = ["ENST00000000011.1", "ENST00000000031.2",
             "ENST00000000041.3", "ENST00000000051.1"]
CODING_LIST = ["ENST00000000011.1", "ENST00000000012.1",
               "ENST00000000031.2", "ENST00000000041.3",
               "ENST00000000051.1"]

SAMPLES = [{"genotype": "0/1"}, {"genotype": "0/0"}]
POSITIONS = [
    # A written-out deletion with five transcript entries.
    {"chromosome": "chr7", "position": 1000, "id": "DEL_1",
     "refAllele": "ACGTACGTAC", "altAlleles": ["A"], "quality": 500,
     "filters": ["PASS"], "svLength": 9, "ciPos": [0, 5],
     "samples": SAMPLES,
     "variants": [{
         "vid": "7-1000-ACGTACGTAC-A", "chromosome": "chr7",
         "begin": 1001, "end": 1009, "variantType": "deletion",
         "transcripts": [
             tx("ENST00000000011.1",
                terms=["frameshift_variant", "splice_region_variant"],
                impact="high", exons="2/3", cdnaPos="300-309/2000",
                cdsPos="150-159/1212", proteinPos="50-53/403",
                hgvsc="ENST00000000011.1:c.150_159del",
                hgvsp="ENSP00000000011.1:p.(Gly50fs)",
                proteinId="ENSP00000000011.1", isCanonical=True),
             tx("NM_000001.1", source="RefSeq",
                terms=["frameshift_variant"], isManeSelect=True),
             tx("ENST00000000021.1", biotype="lncRNA",
                terms=["intron_variant",
                       "non_coding_transcript_variant"],
                isCanonical=True),
             tx("ENST00000000031.2", terms=["upstream_gene_variant"],
                isCanonical=True,
                geneId="ENSG00000000103", hgnc="GENEC"),
             tx("ENST00000000012.1", terms=["intron_variant"],
                introns="1/2"),
             tx("ENST00000000013.1", terms=["intron_variant"],
                introns="1/4"),
         ]}]},
    # A symbolic tandem duplication covering a whole transcript.
    {"chromosome": "chr7", "position": 5000, "id": "DUP_1",
     "svEnd": 9000, "refAllele": "N", "altAlleles": ["<DUP:TANDEM>"],
     "quality": 30, "filters": ["MinQUAL", "MLFail"],
     "svLength": 4000, "ciPos": [-10, 10], "ciEnd": [-20, 20],
     "samples": [{"genotype": "1|1"}, {"genotype": "./."}],
     "variants": [{
         "vid": "7-5000-9000-DUP", "begin": 5001, "end": 9000,
         "variantType": "tandem_duplication",
         "isStructuralVariant": True,
         "transcripts": [
             tx("ENST00000000041.3",
                terms=["transcript_amplification"], isCanonical=True,
                completeOverlap=True,
                geneId="ENSG00000000104", hgnc="GENED",
                proteinId="ENSP00000000041.2")]}]},
    # A breakend with two gene fusions, one in frame.
    {"chromosome": "chr9", "position": 300, "id": "BND_1",
     "refAllele": "G", "altAlleles": ["G]chr12:777]"], "quality": 80,
     "filters": ["PASS"], "breakendEventId": "EVT1",
     "samples": [{"genotype": "0/0"}, {"isEmpty": True}],
     "variants": [{
         "vid": "9-300-G-G]chr12:777]", "begin": 300, "end": 300,
         "variantType": "translocation", "isStructuralVariant": True,
         "transcripts": [
             tx("ENST00000000051.1",
                terms=["transcript_variant",
                       "unidirectional_gene_fusion"],
                introns="3/9",
                geneId="ENSG00000000105", hgnc="GENEE",
                geneFusions=[{"transcript": "ENST00000000061.1",
                              "inFrame": True},
                             {"transcript": "ENST00000000062.1"}])]}]},
    # A record with no transcript at all.
    {"chromosome": "chr1", "position": 50, "id": "INS_1",
     "refAllele": "T", "altAlleles": ["T" + "A" * 60], "quality": 999,
     "filters": ["PASS"], "svLength": 60, "samples": SAMPLES,
     "variants": [{"vid": "1-50-T-ins", "begin": 51, "end": 50,
                   "variantType": "insertion"}]},
]
GENES = [
    {"name": "GENEA", "ensemblGeneId": "ENSG00000000101", "hgncId": 5,
     "ncbiGeneId": "99",
     "gnomAD": {"pLi": 0.99, "loeuf": 0.12, "misZ": 3.1, "synZ": 0.2,
                "transcriptId": "ENST00000000011"},
     "clingenDosageSensitivityMap": {
         "haploinsufficiency": "sufficient evidence",
         "triplosensitivity": "no evidence"},
     "clingenGeneValidity": [{"classification": "limited"},
                             {"classification": "definitive"}],
     "omim": [{"mimNumber": 123456}]},
    {"name": "GENEB"},
]

RECORDS = [
    ["variant_id", "chrom", "pos", "end", "variant_type", "sv_length",
     "ref_length", "alt_length", "alt_symbol", "quality", "filters",
     "ci_pos", "ci_end", "breakend_event_id", "transcripts_total",
     "transcripts_kept", "mate_chrom", "mate_pos",
     "cohort_people_called", "cohort_people_with_record",
     "protein_coding_transcripts"],
    # protein-coding: ENST11 and ENST12; not the RefSeq entry, the
    # lncRNA, ENST31 (upstream only) or ENST13 (nonsense-mediated decay)
    ["DEL_1", "chr7", "1000", "1009", "deletion", "9", "10", "1", ".",
     "500", "PASS", "0,5", ".", ".", "6", "1", ".", ".", "2", "1",
     "2"],
    ["DUP_1", "chr7", "5000", "9000", "tandem_duplication", "4000",
     "1", "12", "<DUP:TANDEM>", "30", "MinQUAL;MLFail", "-10,10",
     "-20,20", ".", "1", "1", ".", ".", "1", "1", "1"],
    ["BND_1", "chr9", "300", "300", "translocation", ".", "1", "12",
     ".", "80", "PASS", ".", ".", "EVT1", "1", "1", "chr12", "777",
     "1", "0", "1"],
    ["INS_1", "chr1", "50", "50", "insertion", "60", "1", "61", ".",
     "999", "PASS", ".", ".", ".", "0", "0", ".", ".", "2", "1", "0"],
]
RECORDS_WITHOUT_LIST = [RECORDS[0]] + [r[:-1] + ["."] for r in RECORDS[1:]]
ROW_HEADER = [
    "variant_id", "chrom", "pos", "end", "variant_type",
    "transcript_id", "gene_id", "gene_name", "biotype", "source",
    "consequence", "impact", "exons", "introns", "cdna_position",
    "cds_position", "protein_position", "hgvsc", "hgvsp",
    "protein_id", "is_canonical", "is_mane_select",
    "complete_overlap", "gene_fusion_count", "gene_fusion_in_frame"]
DEL_KEY = ["DEL_1", "chr7", "1000", "1009", "deletion"]
ROW_DEL_MANE = DEL_KEY + [
    "ENST00000000011.1", "ENSG00000000101", "GENEA", "mRNA",
    "Ensembl", "frameshift_variant&splice_region_variant", "high",
    "2/3", ".", "300-309/2000", "150-159/1212", "50-53/403",
    "ENST00000000011.1:c.150_159del", "ENSP00000000011.1:p.(Gly50fs)",
    "ENSP00000000011.1", "yes", "yes", "no", "0", "."]
ROW_DEL_OTHER = DEL_KEY + [
    "ENST00000000012.1", "ENSG00000000101", "GENEA", "mRNA",
    "Ensembl", "intron_variant", "modifier", ".", "1/2", ".", ".",
    ".", ".", ".", ".", "no", "no", "no", "0", "."]
ROW_DEL_NMD = DEL_KEY + [
    "ENST00000000013.1", "ENSG00000000101", "GENEA", "mRNA",
    "Ensembl", "intron_variant", "modifier", ".", "1/4", ".", ".",
    ".", ".", ".", ".", "no", "no", "no", "0", "."]
ROW_DUP = ["DUP_1", "chr7", "5000", "9000", "tandem_duplication",
           "ENST00000000041.3", "ENSG00000000104", "GENED", "mRNA",
           "Ensembl", "transcript_amplification", "modifier", ".",
           ".", ".", ".", ".", ".", ".", "ENSP00000000041.2", "yes",
           "yes", "yes", "0", "."]
ROW_BND = ["BND_1", "chr9", "300", "300", "translocation",
           "ENST00000000051.1", "ENSG00000000105", "GENEE", "mRNA",
           "Ensembl", "transcript_variant&unidirectional_gene_fusion",
           "modifier", ".", "3/9", ".", ".", ".", ".", ".", ".", "no",
           "yes", "no", "2", "yes"]
ROWS_MANE = [ROW_HEADER, ROW_DEL_MANE, ROW_DUP, ROW_BND]
ROWS_ALL = [ROW_HEADER, ROW_DEL_MANE, ROW_DEL_OTHER, ROW_DEL_NMD,
            ROW_DUP, ROW_BND]
GENE_TABLE = [
    ["gene_name", "ensembl_gene_id", "hgnc_id", "ncbi_gene_id",
     "gnomad_pli", "gnomad_loeuf", "gnomad_mis_z", "gnomad_syn_z",
     "clingen_haploinsufficiency", "clingen_triplosensitivity",
     "clingen_gene_validity", "omim_mim_numbers"],
    ["GENEA", "ENSG00000000101", "5", "99", "0.99", "0.12", "3.1",
     "0.2", "sufficient evidence", "no evidence",
     "definitive,limited", "123456"],
    ["GENEB"] + ["."] * 11,
]
TRANSCRIPTS_MANE = ["ENST00000000011.1", "ENST00000000041.3",
                    "ENST00000000051.1"]


def write_json(path, header=HEADER, positions=POSITIONS):
    def dump(obj):
        return json.dumps(obj, separators=(",", ":"))
    lines = ['{"header":' + dump(header) + ',"positions":[']
    lines += [dump(p) + ("," if i < len(positions) - 1 else "")
              for i, p in enumerate(positions)]
    lines.append('],"genes":[')
    lines += [dump(g) + ("," if i < len(GENES) - 1 else "")
              for i, g in enumerate(GENES)]
    lines.append("]}")
    with gzip.open(path, "wt", encoding="utf-8") as out:
        out.write("\n".join(lines) + "\n")


def table_text(rows):
    return "\n".join("\t".join(r) for r in rows) + "\n"


def write_fixture(folder):
    os.makedirs(folder)
    write_json(os.path.join(folder, "Made_Up.json.gz"))
    with open(os.path.join(folder, "Made_Up.gtf"), "w") as out:
        out.write("\n".join(GTF) + "\n")
    with open(os.path.join(folder, "expected_rows.tsv"), "w") as out:
        out.write(table_text(ROWS_MANE))
    with open(os.path.join(folder, "expected_records.tsv"), "w") as out:
        out.write(table_text(RECORDS))


def read_gz(path):
    with gzip.open(path, "rt") as handle:
        return [l.rstrip("\n").split("\t") for l in handle]


def read_plain(path):
    with open(path) as handle:
        return [l.rstrip("\n").split("\t") for l in handle]


def make_list(gtf, out, coding_out=None):
    more = ["--protein-coding-out", coding_out] if coding_out else []
    return subprocess.run(
        [sys.executable, "-B",
         os.path.join(BIN, "mane_select_list.py"), "--annotation", gtf,
         "--out", out] + more, capture_output=True, text=True)


def run(json_path, stem, *more):
    return subprocess.run(
        [sys.executable, "-B", os.path.join(BIN, "nirvana_reader.py"),
         "--json", json_path, "--stem", stem] + list(more),
        capture_output=True, text=True)


class NirvanaReaderTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.dir = cls.tmp.name
        cls.json = os.path.join(cls.dir, "Made_Up.json.gz")
        write_json(cls.json)
        gtf = os.path.join(cls.dir, "Made_Up.gtf")
        with open(gtf, "w") as out:
            out.write("\n".join(GTF) + "\n")
        cls.mane = os.path.join(cls.dir, "mane.txt")
        cls.coding = os.path.join(cls.dir, "coding.txt")
        result = make_list(gtf, cls.mane, cls.coding)
        assert result.returncode == 0, result.stderr
        cls.stem = os.path.join(cls.dir, "Made_Up")
        result = run(cls.json, cls.stem, "--mane-select-ids", cls.mane,
                     "--protein-coding-ids", cls.coding)
        assert result.returncode == 0, result.stderr

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_mane_select_list(self):
        with open(self.mane) as handle:
            self.assertEqual(handle.read().split(), MANE_LIST)

    def test_protein_coding_list(self):
        with open(self.coding) as handle:
            self.assertEqual(handle.read().split(), CODING_LIST)

    def test_records_without_the_protein_coding_list(self):
        stem = os.path.join(self.dir, "No_Coding")
        result = run(self.json, stem, "--mane-select-ids", self.mane)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(read_gz(stem + "_Nirvana_Records.tsv.gz"),
                         RECORDS_WITHOUT_LIST)

    def test_mane_select_needs_a_list(self):
        result = run(self.json, os.path.join(self.dir, "No_List"))
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("--mane-select-ids", result.stderr)

    def test_records(self):
        self.assertEqual(
            read_gz(self.stem + "_Nirvana_Records.tsv.gz"), RECORDS)

    def test_rows_mane_select(self):
        self.assertEqual(
            read_gz(self.stem + "_Nirvana_Rows.tsv.gz"), ROWS_MANE)

    def test_transcript_list(self):
        with open(self.stem + "_Transcripts.txt") as handle:
            self.assertEqual(handle.read().split(), TRANSCRIPTS_MANE)

    def test_genes(self):
        self.assertEqual(read_plain(self.stem + "_Nirvana_Genes.tsv"),
                         GENE_TABLE)

    def test_counts_and_no_sample_names(self):
        with open(self.stem + "_Nirvana_Reader_Counts.tsv") as handle:
            content = handle.read()
        self.assertNotIn("made_up_person", content)
        c = dict(l.split("\t") for l in content.splitlines())
        self.assertEqual(c["header:samples"], "2")
        self.assertEqual(c["header:annotator"],
                         "Illumina Connected Annotations 3.25.1")
        self.assertEqual(c["data_source:Ensembl"], "115")
        self.assertEqual(c["records"], "4")
        self.assertEqual(c["rows_written"], "3")
        self.assertEqual(c["records_with_a_row"], "3")
        self.assertEqual(c["transcript_entries"], "8")
        self.assertEqual(c["dropped:other_source"], "1")
        self.assertEqual(c["dropped:other_biotype"], "1")
        self.assertEqual(c["dropped:not_mane_select"], "2")
        self.assertEqual(c["records_with_protein_coding_overlap"], "3")
        self.assertEqual(c["setting:protein_coding_ids"], "5")
        self.assertEqual(c["dropped:beside_the_record"], "1")
        self.assertEqual(c["genes"], "2")
        self.assertEqual(c["variant_type:translocation"], "1")
        self.assertEqual(c["consequence:frameshift_variant"], "1")

    def test_all_transcripts(self):
        stem = os.path.join(self.dir, "All")
        result = run(self.json, stem, "--transcript-set", "all",
                     "--mane-select-ids", self.mane)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(read_gz(stem + "_Nirvana_Rows.tsv.gz"),
                         ROWS_ALL)

    def test_same_input_same_bytes(self):
        stem = os.path.join(self.dir, "Again")
        self.assertEqual(run(self.json, stem, "--mane-select-ids",
                             self.mane, "--protein-coding-ids",
                             self.coding).returncode, 0)
        for name in ("_Nirvana_Rows.tsv.gz", "_Nirvana_Records.tsv.gz"):
            with open(self.stem + name, "rb") as a, \
                    open(stem + name, "rb") as b:
                self.assertEqual(a.read(), b.read())

    def test_two_alternate_alleles_stop_the_reader(self):
        bad = [dict(POSITIONS[0], altAlleles=["A", "AC"])]
        path = os.path.join(self.dir, "Two_Alts.json.gz")
        write_json(path, positions=bad)
        result = run(path, os.path.join(self.dir, "Two_Alts"),
                     "--mane-select-ids", self.mane)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("alternate alleles", result.stderr)

    def test_other_annotator_version_stops_the_reader(self):
        path = os.path.join(self.dir, "Other.json.gz")
        write_json(path, header=dict(
            HEADER, annotator="Illumina Connected Annotations 3.27.0"))
        stem = os.path.join(self.dir, "Other")
        result = run(path, stem, "--mane-select-ids", self.mane)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("annotator", result.stderr)
        self.assertEqual(
            run(path, stem, "--mane-select-ids", self.mane,
                "--annotator-prefix", "any").returncode, 0)


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--write-fixture":
        write_fixture(sys.argv[2])
    else:
        unittest.main()
