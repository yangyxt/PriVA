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

# the Rust program of the steps (privasv on PATH, or its path)
JUDGE = os.environ.get("VARIANT_JUDGE", "privasv")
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

SAMPLES = [{"genotype": "0/1", "genotypeQuality": 50},
           {"genotype": "0/0"}]


def clinvar(accession, version, kind, classification, review, **more):
    entry = {"accession": accession, "version": version,
             "variantType": kind, "recordType": "classified",
             "dateLastUpdated": "2026-09-01",
             "classifications": {"germlineClassification": {
                 "classification": classification,
                 "reviewStatus": review,
                 "dateLastEvaluated": "2025-01-02",
                 "pubMedIds": ["1"],
                 "conditions": [{"type": "Disease", "traits": [
                     {"id": "1", "name": {"value": "Made-up disease"}},
                     {"id": "2", "name": {"value": "Other, type 2"}}]}]}},
             "rcvs": [{"accession": "RCV000000001"}]}
    entry.update(more)
    return entry


# One gnomAD-SV site, listed by two records; and one whose values
# differ between the two listings.
SITE_DUP = {"variantId": "gnomAD-SV_DUP_1", "chromosome": "7",
            "begin": 5001, "end": 9100,
            "variantType": "tandem_duplication", "allAf": 0.02,
            "allAn": 126000, "allAc": 2520, "allHc": 30,
            "afrAf": 0.05, "afrAn": 33000, "afrAc": 1650, "afrHc": 25,
            "othAf": 0, "othAn": 1500, "othAc": 0, "othHc": 0,
            "femaleAf": 0.02, "femaleAn": 65000, "femaleAc": 1300,
            "femaleHc": 14, "failedFilter": True}
SITE_DEL = {"variantId": "gnomAD-SV_DEL_9", "chromosome": "7",
            "begin": 100, "end": 20000, "variantType": "deletion",
            "allAf": 1e-05, "allAn": 100000, "allAc": 1, "allHc": 0}
POSITIONS = [
    # A written-out deletion with five transcript entries.
    {"chromosome": "chr7", "position": 1000, "id": "DEL_1",
     "refAllele": "ACGTACGTAC", "altAlleles": ["A"], "quality": 500,
     "filters": ["PASS"], "svLength": 9, "ciPos": [0, 5],
     "cytogeneticBand": "7p22.3", "samples": SAMPLES,
     "variants": [{
         "vid": "7-1000-ACGTACGTAC-A", "chromosome": "chr7",
         "begin": 1001, "end": 1009, "variantType": "deletion",
         "hgvsg": "NC_000007.14:g.1001_1009del",
         "inLowComplexityRegion": True, "dbsnp": ["rs11", "rs22"],
         "regulatoryRegions": [
             {"id": "ENSR1", "type": "promoter",
              "consequence": ["regulatory_region_variant"]},
             {"id": "ENSR2", "type": "enhancer",
              "consequence": ["regulatory_region_variant",
                              "regulatory_region_ablation"]},
             {"id": "ENSR3", "type": "enhancer",
              "consequence": ["regulatory_region_variant"]}],
         "gnomad": {"coverage": 30, "allAf": 0.001, "allAn": 152000,
                    "allAc": 152, "allHc": 1, "afrAf": 0.002,
                    "afrAn": 41000, "afrAc": 82, "afrHc": 1,
                    "remainingAf": 0, "remainingAn": 2000,
                    "remainingAc": 0, "remainingHc": 0,
                    "maleAf": 0.001, "maleAn": 74000, "maleAc": 74,
                    "maleHc": 0, "failedFilter": True},
         "gnomad-exome": {"coverage": 40, "allAf": 0.0005,
                          "allAn": 1400000, "allAc": 700, "allHc": 0},
         "topmed": {"allAf": 0.002, "allAn": 125568, "allAc": 251,
                    "allHc": 2, "failedFilter": True},
         "oneKg": {"allAf": 0.01, "allAn": 5008, "allAc": 50,
                   "eurAf": 0.02, "eurAn": 1006, "eurAc": 20,
                   "ancestralAllele": "A"},
         "clinvar": [
             clinvar("VCV000000011", "2", "deletion", "Likely benign",
                     "criteria provided, multiple submitters, "
                     "no conflicts", isAlleleSpecific=True,
                     refAllele="CGTACGTAC", altAllele="-"),
             clinvar("VCV000000012", "1", "SNV", "Pathogenic",
                     "no assertion criteria provided",
                     refAllele="C", altAllele="T")],
         "spliceAI": [
             {"geneId": "ENSG00000000101", "donorLossScore0": 0.83,
              "donorLossDistance0": -12, "acceptorGainScore0": 0.06,
              "acceptorGainDistance0": 40},
             {"geneId": "ENSG00000000103", "donorGainScore0": 0.1,
              "donorGainDistance0": 7}],
         "cosmic": [{"id": "COSV1", "numSamples": 2}],
         "transcripts": [
             tx("ENST00000000011.1",
                terms=["frameshift_variant", "splice_region_variant"],
                impact="high", exons="2/3", cdnaPos="300-309/2000",
                cdsPos="150-159/1212", proteinPos="50-53/403",
                hgvsc="ENST00000000011.1:c.150_159del",
                hgvsp="ENSP00000000011.1:p.(Gly50fs)",
                proteinId="ENSP00000000011.1", isCanonical=True,
                isJunctionPreserving=True, codons="aCGt/at",
                aminoAcidConservation={"scores": [0.5, 1]}),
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
     "cytogeneticBand": "7p22.3",
     "samples": [{"genotype": "1|1"}, {"genotype": "./."}],
     "gnomad": [dict(SITE_DUP, reciprocalOverlap=0.97561,
                     annotationOverlap=0.97561),
                dict(SITE_DEL, reciprocalOverlap=0.20101,
                     annotationOverlap=0.20101)],
     "gnomad-cnv": [{"variantId": "variant_is_chr7_1_DUP",
                     "chromosome": "7", "begin": 4000, "end": 9500,
                     "variantType": "copy_number_gain",
                     "allSf": 0.0004, "nfeSf": 0.0006,
                     "reciprocalOverlap": 0.72727,
                     "annotationOverlap": 0.72727}],
     "oneKg": [{"id": "esv1", "chromosome": "7", "begin": 5001,
                "end": 9000, "variantType": "copy_number_gain",
                "allAf": 0.3, "allAn": 5008, "allAc": 1502,
                "eurAf": 0.25, "reciprocalOverlap": 1,
                "annotationOverlap": 1},
               # a copy number variation: a gain or a loss
               {"id": "esv2", "chromosome": "7", "begin": 5001,
                "end": 8000, "variantType": "copy_number_variation",
                "allAf": 0.1, "allAn": 5008, "allAc": 501,
                "reciprocalOverlap": 0.75, "annotationOverlap": 1}],
     "decipher": [{"chromosome": "7", "begin": 4500, "end": 9900,
                   "numDeletions": 0, "deletionFrequency": 0,
                   "numDuplications": 3,
                   "duplicationFrequency": 0.075, "sampleSize": 40,
                   "reciprocalOverlap": 0.74074,
                   "annotationOverlap": 0.74074}],
     "clinvar": [clinvar("VCV000000021", "4", "copy_number_gain",
                         "Pathogenic",
                         "criteria provided, single submitter",
                         chromosome="7", begin=1, end=90000,
                         reciprocalOverlap=0.04444,
                         annotationOverlap=0.04444),
                 # inside the record, of its type: kept
                 clinvar("VCV000000022", "1", "copy_number_gain",
                         "Likely pathogenic", "reviewed by expert panel",
                         chromosome="7", begin=6000, end=6400,
                         reciprocalOverlap=0.10025, annotationOverlap=1),
                 # inside the record, of another type: dropped
                 clinvar("VCV000000023", "1", "copy_number_loss",
                         "Pathogenic",
                         "criteria provided, single submitter",
                         chromosome="7", begin=6000, end=6400,
                         reciprocalOverlap=0.10025,
                         annotationOverlap=1)],
     "clinvar-preview": [{"accession": "VCV000000021"}],
     "clingen": [{"id": "nsv1", "chromosome": "7", "begin": 5500,
                  "end": 8000, "variantType": "copy_number_gain",
                  "clinicalInterpretation": "likely benign",
                  "observedGains": 2, "validated": True,
                  "phenotypes": ["Made-up finding", "Second|one"],
                  "phenotypeIds": ["HP:1"],
                  "reciprocalOverlap": 0.62525,
                  "annotationOverlap": 1}],
     "clingenDosageSensitivityMap": [
         {"chromosome": "7", "begin": 6000, "end": 7000,
          "haploinsufficiency": "dosage sensitivity unlikely",
          "triplosensitivity": "Not yet evaluated",
          "reciprocalOverlap": 0.25025, "annotationOverlap": 1}],
     "variants": [{
         "vid": "7-5000-9000-DUP", "begin": 5001, "end": 9000,
         "variantType": "tandem_duplication",
         "isStructuralVariant": True,
         "fusionCatcher": [{
             "genes": {"first": {"hgnc": "GENED", "isOncogene": True},
                       "second": {"hgnc": "GENEX"},
                       "isReadthrough": True},
             "germlineSources": ["Healthy", "Made-up Body Map"],
             "somaticSources": ["Made-up DB"]}],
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
     # a breakend gets no overlap shares, so its listed entries are
     # dropped; the second site comes back with another frequency
     "gnomad": [SITE_DUP, dict(SITE_DEL, allAf=2e-05)],
     "mitomap": [{"chromosome": "MT", "begin": 5, "end": 50,
                  "variantType": "deletion"}],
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
                              "inFrame": True, "hgnc": "GENEZ"},
                             {"transcript": "ENST00000000063.1",
                              "inFrame": True, "hgnc": "GENEY"},
                             {"transcript": "ENST00000000062.1",
                              "hgnc": "GENEW"}])]}]},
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
                "pRec": 0.009, "pNull": 1e-06,
                "transcriptId": "ENST00000000011"},
     "clingenDosageSensitivityMap": {
         "haploinsufficiency": "sufficient evidence",
         "triplosensitivity": "no evidence"},
     "clingenGeneValidity": [
         {"classification": "limited", "diseaseId": "MONDO:1",
          "disease": "made-up; disease", "inheritance": "X-linked",
          "classificationDate": "2020-01-01"},
         {"classification": "definitive"}],
     "omim": [{"mimNumber": 123456, "description": "long text",
               "phenotypes": [
                   {"mimNumber": 600001, "phenotype": "Made-up, 1",
                    "inheritances": ["Autosomal recessive",
                                     "Autosomal dominant"],
                    "mapping": "molecular basis known"},
                   {"phenotype": "Second|phenotype",
                    "inheritances": ["Autosomal dominant"]}]}],
     "cosmic": {"roleInCancer": ["TSG", "fusion"], "tier": 1},
     "madeUpKey": 1},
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
    "complete_overlap", "gene_fusion_count", "gene_fusion_in_frame",
    "is_junction_preserving", "amino_acid_conservation",
    "gene_fusion_in_frame_partners"]
DEL_KEY = ["DEL_1", "chr7", "1000", "1009", "deletion"]
ROW_DEL_MANE = DEL_KEY + [
    "ENST00000000011.1", "ENSG00000000101", "GENEA", "mRNA",
    "Ensembl", "frameshift_variant&splice_region_variant", "high",
    "2/3", ".", "300-309/2000", "150-159/1212", "50-53/403",
    "ENST00000000011.1:c.150_159del", "ENSP00000000011.1:p.(Gly50fs)",
    "ENSP00000000011.1", "yes", "yes", "no", "0", ".", "yes", "0.5,1",
    "."]
ROW_DEL_OTHER = DEL_KEY + [
    "ENST00000000012.1", "ENSG00000000101", "GENEA", "mRNA",
    "Ensembl", "intron_variant", "modifier", ".", "1/2", ".", ".",
    ".", ".", ".", ".", "no", "no", "no", "0", ".", "no", ".", "."]
ROW_DEL_NMD = DEL_KEY + [
    "ENST00000000013.1", "ENSG00000000101", "GENEA", "mRNA",
    "Ensembl", "intron_variant", "modifier", ".", "1/4", ".", ".",
    ".", ".", ".", ".", "no", "no", "no", "0", ".", "no", ".", "."]
ROW_DUP = ["DUP_1", "chr7", "5000", "9000", "tandem_duplication",
           "ENST00000000041.3", "ENSG00000000104", "GENED", "mRNA",
           "Ensembl", "transcript_amplification", "modifier", ".",
           ".", ".", ".", ".", ".", ".", "ENSP00000000041.2", "yes",
           "yes", "yes", "0", ".", "no", ".", "."]
ROW_BND = ["BND_1", "chr9", "300", "300", "translocation",
           "ENST00000000051.1", "ENSG00000000105", "GENEE", "mRNA",
           "Ensembl", "transcript_variant&unidirectional_gene_fusion",
           "modifier", ".", "3/9", ".", ".", ".", ".", ".", ".", "no",
           "yes", "no", "3", "yes", "no", ".", "GENEY,GENEZ"]
ROWS_MANE = [ROW_HEADER, ROW_DEL_MANE, ROW_DUP, ROW_BND]
ROWS_ALL = [ROW_HEADER, ROW_DEL_MANE, ROW_DEL_OTHER, ROW_DEL_NMD,
            ROW_DUP, ROW_BND]
GENE_TABLE = [
    ["gene_name", "ensembl_gene_id", "hgnc_id", "ncbi_gene_id",
     "gnomad_pli", "gnomad_loeuf", "gnomad_mis_z", "gnomad_syn_z",
     "clingen_haploinsufficiency", "clingen_triplosensitivity",
     "clingen_gene_validity", "omim_mim_numbers", "gnomad_p_rec",
     "gnomad_p_null", "gnomad_constraint_transcript",
     "clingen_validity_details", "omim_phenotypes",
     "omim_inheritances", "cosmic_role_in_cancer"],
    ["GENEA", "ENSG00000000101", "5", "99", "0.99", "0.12", "3.1",
     "0.2", "sufficient evidence", "no evidence",
     "definitive,limited", "123456", "0.009", "1e-06",
     "ENST00000000011",
     "MONDO:1|made-up/ disease|limited|X-linked|2020-01-01;"
     ".|.|definitive|.|.",
     "600001|Made-up, 1|Autosomal recessive,Autosomal dominant|"
     "molecular basis known;.|Second/phenotype|Autosomal dominant|.",
     "Autosomal dominant,Autosomal recessive", "TSG,fusion"],
    ["GENEB"] + ["."] * 18,
]
TRANSCRIPTS_MANE = ["ENST00000000011.1", "ENST00000000041.3",
                    "ENST00000000051.1"]


def rows(header, text):
    """A table from lines of fields parted by ' ; ' (written short)."""
    table = [header]
    for line in text.strip().split("\n"):
        table.append([f.strip() for f in line.split(" ; ")])
        assert len(table[-1]) == len(header), line
    return table


KEYS = {"DEL_1": DEL_KEY,
        "DUP_1": ["DUP_1", "chr7", "5000", "9000", "tandem_duplication"],
        "BND_1": ["BND_1", "chr9", "300", "300", "translocation"],
        "INS_1": ["INS_1", "chr1", "50", "50", "insertion"]}
EVIDENCE_HEADER = [
    "variant_id", "chrom", "pos", "end", "variant_type",
    "annotated_as", "cytogenetic_band", "in_low_complexity_region",
    "dbsnp_ids", "regulatory_regions", "regulatory_region_types",
    "regulatory_consequences", "promoter_ids"] + [
    "gnomad_%s_%s" % (kind, c) for kind in ("genome", "exome")
    for c in ("af", "an", "ac", "hom", "failed_filter", "coverage",
              "groups", "sexes")] + [
    "topmed_af", "topmed_an", "topmed_ac", "topmed_hom",
    "topmed_failed_filter", "onekg_af", "onekg_an", "onekg_ac",
    "onekg_groups", "spliceai_genes", "spliceai_max_score", "spliceai",
    "known_fusions", "known_fusion_details", "clinvar_entries",
    "clinvar_same_allele_entries", "clingen_entries",
    "clingen_dosage_entries", "decipher_entries", "gnomad_sv_entries",
    "gnomad_cnv_entries", "onekg_sv_entries", "mitomap_entries"]
NOTHING = ["."] * 25 + ["0", ".", "."]
EVIDENCE = [
    EVIDENCE_HEADER,
    # the small-variant route: the values of the record's own allele
    DEL_KEY + [
        "small_variant", "7p22.3", "yes", "rs11,rs22", "3",
        "enhancer:2,promoter:1",
        "regulatory_region_ablation:1,regulatory_region_variant:3",
        "ENSR1", "0.001", "152000", "152", "1", "yes", "30",
        "afr=0.002/41000/82/1;remaining=0/2000/0/0",
        "male=0.001/74000/74/0",
        "0.0005", "1400000", "700", "0", "no", "40", ".", ".",
        "0.002", "125568", "251", "2", "yes",
        "0.01", "5008", "50", "eur=0.02/1006/20/.",
        "2", "0.83",
        "ENSG00000000101|acceptor_gain=0.06@40|donor_loss=0.83@-12;"
        "ENSG00000000103|donor_gain=0.1@7",
        "0", ".", "2", "1", "0", "0", "0", "0", "0", "0", "0"],
    # the structural-variant route: how many listed entries are kept
    KEYS["DUP_1"] + ["structural_variant", "7p22.3", "no", ".", "0",
                     ".", ".", "."] + NOTHING + [
        "1", "GENED>GENEX|germline=Healthy,Made-up Body Map|"
        "somatic=Made-up DB|readthrough|first_is_oncogene",
        "1", ".", "1", "1", "1", "1", "1", "2", "0"],
    KEYS["BND_1"] + ["structural_variant", ".", "no", ".", "0", ".",
                     ".", "."] + NOTHING + [
        "0", ".", "0", ".", "0", "0", "0", "0", "0", "0", "0"],
    KEYS["INS_1"] + ["small_variant", ".", "no", ".", "0", ".",
                     ".", "."] + NOTHING + [
        "0", ".", "0", ".", "0", "0", "0", "0", "0", "0", "0"],
]
LINK_HEADER = ["variant_id", "chrom", "pos", "end", "variant_type",
               "source", "entry_id", "mutual_overlap", "entry_share",
               "allele_specific", "type_match", "relation"]
# Kept links. Of DUP_1's three ClinVar entries one is kept; its gnomAD-SV
# deletion is dropped (another type); the breakend keeps none.
LINKS = [LINK_HEADER] + [
    KEYS[record] + more for record, more in [
        ("DEL_1", ["clinvar", "VCV000000011.2", ".", ".", "yes", ".",
                   "same_position"]),
        ("DEL_1", ["clinvar", "VCV000000012.1", ".", ".", "no", ".",
                   "same_position"]),
        ("DUP_1", ["clinvar", "VCV000000022.1", "0.10025", "1", ".",
                   "same", "entry_inside_record"]),
        ("DUP_1", ["clingen", "nsv1", "0.62525", "1", ".", "same",
                   "overlap"]),
        ("DUP_1", ["clingen_dosage", "7:6000-7000", "0.25025", "1", ".",
                   "no_type", "entry_inside_record"]),
        ("DUP_1", ["decipher", "7:4500-9900", "0.74074", "0.74074", ".",
                   "no_type", "overlap"]),
        ("DUP_1", ["gnomad_sv", "gnomAD-SV_DUP_1", "0.97561",
                   "0.97561", ".", "same", "overlap"]),
        ("DUP_1", ["gnomad_cnv", "variant_is_chr7_1_DUP", "0.72727",
                   "0.72727", ".", "same", "overlap"]),
        ("DUP_1", ["onekg_sv", "esv1", "1", "1", ".", "same",
                   "overlap"]),
        ("DUP_1", ["onekg_sv", "esv2", "0.75", "1", ".",
                   "either_direction", "overlap"])]]
ENTRY_HEADER = [
    "source", "entry_id", "entry_type", "chrom", "begin", "end",
    "classification", "review_status", "stars", "date_last_evaluated",
    "last_updated", "conditions", "frequency_unit", "frequency",
    "number", "count", "homozygotes", "failed_filter", "groups",
    "sexes", "observed_gains", "observed_losses", "validated",
    "haploinsufficiency", "triplosensitivity", "deletion_frequency",
    "deletions", "duplication_frequency", "duplications"]
NAMES = "Made-up disease|Other, type 2"
# each entry of a kept link, once
ENTRIES = rows(ENTRY_HEADER, """
clinvar ; VCV000000011.2 ; deletion ; . ; . ; . ; Likely benign ; criteria provided, multiple submitters, no conflicts ; 2 ; 2025-01-02 ; 2026-09-01 ; %(n)s ; . ; . ; . ; . ; . ; . ; . ; . ; . ; . ; . ; . ; . ; . ; . ; . ; .
clinvar ; VCV000000012.1 ; SNV ; . ; . ; . ; Pathogenic ; no assertion criteria provided ; 0 ; 2025-01-02 ; 2026-09-01 ; %(n)s ; . ; . ; . ; . ; . ; . ; . ; . ; . ; . ; . ; . ; . ; . ; . ; . ; .
clinvar ; VCV000000022.1 ; copy_number_gain ; 7 ; 6000 ; 6400 ; Likely pathogenic ; reviewed by expert panel ; 3 ; 2025-01-02 ; 2026-09-01 ; %(n)s ; . ; . ; . ; . ; . ; . ; . ; . ; . ; . ; . ; . ; . ; . ; . ; . ; .
clingen ; nsv1 ; copy_number_gain ; 7 ; 5500 ; 8000 ; likely benign ; . ; . ; . ; . ; Made-up finding|Second/one ; . ; . ; . ; . ; . ; . ; . ; . ; 2 ; . ; yes ; . ; . ; . ; . ; . ; .
clingen_dosage ; 7:6000-7000 ; . ; 7 ; 6000 ; 7000 ; . ; . ; . ; . ; . ; . ; . ; . ; . ; . ; . ; . ; . ; . ; . ; . ; . ; dosage sensitivity unlikely ; Not yet evaluated ; . ; . ; . ; .
decipher ; 7:4500-9900 ; . ; 7 ; 4500 ; 9900 ; . ; . ; . ; . ; . ; . ; people ; . ; 40 ; . ; . ; . ; . ; . ; . ; . ; . ; . ; . ; 0 ; 0 ; 0.075 ; 3
gnomad_sv ; gnomAD-SV_DUP_1 ; tandem_duplication ; 7 ; 5001 ; 9100 ; . ; . ; . ; . ; . ; . ; alleles ; 0.02 ; 126000 ; 2520 ; 30 ; yes ; afr=0.05/33000/1650/25;oth=0/1500/0/0 ; female=0.02/65000/1300/14 ; . ; . ; . ; . ; . ; . ; . ; . ; .
gnomad_cnv ; variant_is_chr7_1_DUP ; copy_number_gain ; 7 ; 4000 ; 9500 ; . ; . ; . ; . ; . ; . ; people ; 0.0004 ; . ; . ; . ; no ; nfe=0.0006/././. ; . ; . ; . ; . ; . ; . ; . ; . ; . ; .
onekg_sv ; esv1 ; copy_number_gain ; 7 ; 5001 ; 9000 ; . ; . ; . ; . ; . ; . ; alleles ; 0.3 ; 5008 ; 1502 ; . ; . ; eur=0.25/././. ; . ; . ; . ; . ; . ; . ; . ; . ; . ; .
onekg_sv ; esv2 ; copy_number_variation ; 7 ; 5001 ; 8000 ; . ; . ; . ; . ; . ; . ; alleles ; 0.1 ; 5008 ; 501 ; . ; . ; . ; . ; . ; . ; . ; . ; . ; . ; . ; . ; .
""" % {"n": NAMES})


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
        [JUDGE, "transcript-lists", "--annotation", gtf, "--out", out]
        + more, capture_output=True, text=True)


def run(json_path, stem, *more):
    return subprocess.run(
        [JUDGE, "nirvana-reader", "--json", json_path, "--stem", stem]
        + list(more), capture_output=True, text=True)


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

    def test_evidence(self):
        self.assertEqual(
            read_gz(self.stem + "_Nirvana_Evidence.tsv.gz"), EVIDENCE)

    def test_evidence_links(self):
        self.assertEqual(
            read_gz(self.stem + "_Nirvana_Evidence_Links.tsv.gz"), LINKS)

    def test_evidence_entries(self):
        self.assertEqual(
            read_gz(self.stem + "_Nirvana_Evidence_Entries.tsv.gz"),
            ENTRIES)

    def test_what_is_read_and_what_is_left_out(self):
        with open(self.stem + "_Nirvana_Reader_Counts.tsv") as handle:
            c = dict(l.rstrip("\n").split("\t") for l in handle)
        for name, n in {
                # listed by Nirvana, kept, and dropped by reason
                "evidence_listed:gnomad_sv": "4",
                "evidence_links:gnomad_sv": "1",
                "evidence_entries:gnomad_sv": "1",
                "evidence_records:gnomad_sv": "1",
                "evidence_dropped:gnomad_sv:other_type": "1",
                "evidence_dropped:gnomad_sv:no_overlap_value": "2",
                "evidence_listed:clinvar": "5",
                "evidence_links:clinvar": "3",
                "evidence_records:clinvar": "2",
                "evidence_dropped:clinvar:low_overlap": "1",
                "evidence_dropped:clinvar:other_type": "1",
                "evidence_dropped:mitomap:no_overlap_value": "1",
                "setting:min_mutual_overlap": "0.5",
                "evidence_records:gnomad_genome": "1",
                "evidence_records:gnomad_exome": "1",
                "evidence_records:topmed": "1",
                "evidence_records:onekg": "1",
                "evidence_records:spliceai": "1",
                # every key the reader does not read is counted
                "left_out:variants.cosmic": "1",
                "left_out:clinvar-preview": "1",
                "left_out:variants.vid": "4",
                "left_out:variants.hgvsg": "1",
                "left_out:variants.transcripts.codons": "1",
                "left_out:samples.genotypeQuality": "2",
                "left_out:variants.oneKg.ancestralAllele": "1",
                "left_out:genes.madeUpKey": "1",
                "left_out_of_entries:clinvar.rcvs": "3",
                "left_out_of_entries:clinvar.refAllele": "2",
                "left_out_of_entries:clingen.phenotypeIds": "1"}.items():
            self.assertEqual(c.get(name), n, name)
        self.assertNotIn("evidence_same_id_other_values:gnomad_sv", c)
        # the IDs of regulatory regions are read since nmd_projector 0.9.0
        self.assertNotIn("left_out:variants.regulatoryRegions.id", c)

    def test_every_listed_link_on_request(self):
        stem = os.path.join(self.dir, "Every_Link")
        result = run(self.json, stem, "--mane-select-ids", self.mane,
                     "--evidence-links", "all")
        self.assertEqual(result.returncode, 0, result.stderr)
        links = read_gz(stem + "_Nirvana_Evidence_Links.tsv.gz")
        # 5 ClinVar, 4 gnomAD-SV, 2 from 1000 Genomes, 5 single ones
        self.assertEqual(len(links) - 1, 16)
        self.assertEqual(sum(l[-1] == "unrelated" for l in links), 6)
        # the site that came back with another frequency: version 2
        self.assertIn(KEYS["BND_1"] + ["gnomad_sv", "gnomAD-SV_DEL_9#2",
                                       ".", ".", ".", "other",
                                       "unrelated"], links)
        with open(stem + "_Nirvana_Reader_Counts.tsv") as handle:
            c = dict(l.rstrip("\n").split("\t") for l in handle)
        self.assertEqual(c["evidence_same_id_other_values:gnomad_sv"], "1")
        self.assertEqual(c["evidence_links:gnomad_sv"], "4")

    def test_the_overlap_cutoff_is_an_argument(self):
        stem = os.path.join(self.dir, "Cutoff")
        result = run(self.json, stem, "--mane-select-ids", self.mane,
                     "--min-mutual-overlap", "0.8")
        self.assertEqual(result.returncode, 0, result.stderr)
        kept = [l[5:7] for l in read_gz(
            stem + "_Nirvana_Evidence_Links.tsv.gz")[1:] if l[0] == "DUP_1"]
        # at 0.8 the frequency entries at 0.73 to 0.75 go; the ClinGen
        # entry at 0.63 stays, because it lies inside the record
        self.assertEqual(kept, [["clinvar", "VCV000000022.1"],
                                ["clingen", "nsv1"],
                                ["clingen_dosage", "7:6000-7000"],
                                ["gnomad_sv", "gnomAD-SV_DUP_1"],
                                ["onekg_sv", "esv1"]])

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
        for name in ("_Nirvana_Rows.tsv.gz", "_Nirvana_Records.tsv.gz",
                     "_Nirvana_Evidence.tsv.gz",
                     "_Nirvana_Evidence_Links.tsv.gz",
                     "_Nirvana_Evidence_Entries.tsv.gz"):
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
