#!/usr/bin/env python3
"""Made-up inputs and checks for the six history_matcher actions.

--write-fixture DIR  writes a VEP-annotated ClinVar VCF, a concept
                     table, a ClinVar summary-table excerpt, a record
                     table, DGAP breakpoints with ClinVar submissions, a
                     small reference FASTA and an nmd_projector table of
                     ClinVar records
--check OUTDIR       checks the Nextflow outputs made from them
"""
import argparse
import csv
import gzip
import os
import sys

CSQ = ("Allele|Consequence|IMPACT|SYMBOL|Gene|Feature_type|Feature|"
       "BIOTYPE|Protein_position|NMD")
P2 = "CLNSIG=Pathogenic;CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts"
P1 = "CLNSIG=Likely_pathogenic;CLNREVSTAT=criteria_provided,_single_submitter"
B1 = "CLNSIG=Benign;CLNREVSTAT=criteria_provided,_single_submitter"
TX = "ENST00000000001.2"   # the concept table has version .1


def csq(consequence, protein, nmd=""):
    return ("T|%s|HIGH|GENEA|ENSG1|Transcript|%s|protein_coding|%s|%s"
            % (consequence, TX, protein, nmd))


VCF_RECORDS = [
    # inside DEL_A (1000-2000), decay expected
    ("chr1", 1500, "V1", "A", "AT", P2, csq("frameshift_variant", "60-61")),
    # inside DEL_A and DEL_B, escaping truncation at residue 380
    ("chr1", 1800, "V2", "C", "T", P1,
     csq("stop_gained", "380", "NMD_escaping_variant")),
    # decay expected but outside both deletions
    ("chr1", 5000, "V3", "G", "GA", P2, csq("frameshift_variant", "200-201")),
    # missense: not a truncation, never in the cache
    ("chr1", 1600, "V4", "G", "A", P2, csq("missense_variant", "90")),
    # benign, inside DEL_A and DEL_B: kept, every classification is
    # matched
    ("chr1", 1700, "V5", "G", "GA", B1, csq("frameshift_variant", "110-111")),
    # escaping truncation inside DEL_B but before its lost stretch
    ("chr1", 1750, "V6", "C", "T", P2,
     csq("stop_gained", "300", "NMD_escaping_variant")),
]

CONCEPT_COLUMNS = ["record", "variant_id", "chrom", "pos", "end",
                   "transcript_id", "gene_name", "nirvana_consequence",
                   "note", "start_codon", "decay", "frame", "stop_status",
                   "ref_protein_length", "alt_protein_length",
                   "lost_stretch"]
CONCEPTS = [
    ["1", "DEL_A", "chr1", "1000", "2000", "ENST00000000001.1", "GENEA",
     "frameshift_variant", ".", "kept", "expected", "frameshift", "new",
     "403", "70", "60-403"],
    ["2", "DEL_B", "chr1", "1700", "1900", "ENST00000000001.1", "GENEA",
     "inframe_deletion", ".", "kept", "escapes", "frameshift", "new",
     "403", "350", "350-403"],
    ["3", "DUP_C", "chr1", "1000", "1300", "ENST00000000001.1", "GENEA",
     "inframe_insertion", ".", "kept", ".", "in_frame", "normal",
     "403", "403", "."],
]

SUMMARY_COLUMNS = ["#AlleleID", "Type", "ClinicalSignificance",
                   "ReviewStatus", "Assembly", "Chromosome", "Start",
                   "Stop", "VariationID", "PositionVCF",
                   "ReferenceAlleleVCF", "AlternateAlleleVCF"]
SUMMARY = [
    ["1", "Deletion", "Pathogenic",
     "criteria provided, single submitter", "GRCh38", "1", "10001",
     "12000", "101", "10000", "na", "na"],
    ["2", "copy number loss", "Pathogenic",
     "no assertion criteria provided", "GRCh38", "1", "5000",
     "900000", "102", "-1", "na", "na"],
    ["3", "Duplication", "Likely pathogenic",
     "criteria provided, single submitter", "GRCh38", "1", "30001",
     "30300", "103", "30000", "na", "na"],
    # same record on GRCh37: ignored
    ["4", "Deletion", "Pathogenic",
     "criteria provided, single submitter", "GRCh37", "1", "10001",
     "12000", "104", "10000", "na", "na"],
    # a small deletion: below 50 bases, not in the cache
    ["5", "Deletion", "Pathogenic",
     "criteria provided, single submitter", "GRCh38", "1", "10101",
     "10110", "105", "10100", "na", "na"],
]

# protein-change-cache (29 November 2026, PS1 and PM5): reviewed ClinVar
# classifications, and nmd_projector 0.10.0 rows with the protein change
# written as VEP writes it.
REVIEWED_SUMMARY = [
    ["11", "Deletion", "Pathogenic",
     "criteria provided, multiple submitters, no conflicts", "GRCh38", "1",
     "40001", "48000", "201", "40000", "na", "na"],
    # likely pathogenic needs three stars: left out
    ["12", "Deletion", "Likely pathogenic",
     "criteria provided, multiple submitters, no conflicts", "GRCh38", "1",
     "50001", "58000", "202", "50000", "na", "na"],
    ["13", "copy number loss", "Pathogenic/Likely pathogenic",
     "reviewed by expert panel", "GRCh38", "1", "60001", "68000", "203",
     "-1", "na", "na"],
    # one star: left out
    ["14", "Deletion", "Pathogenic", "criteria provided, single submitter",
     "GRCh38", "1", "70001", "78000", "204", "70000", "na", "na"],
]
PROTEIN_COLUMNS = ["record", "variant_id", "chrom", "pos", "end", "notation",
                   "transcript_id", "gene_name", "decay", "hgvsp",
                   "hgvsp_consequence", "hgvsp_position", "note"]
PROTEIN_ROWS = [
    ["1", "201", "chr1", "40000", "48000", "<DEL>", "ENST00000000001.1",
     "GENEA", "not_applicable", "p.Gly165_Lys267del", "inframe_deletion",
     "165-267/403", "."],
    # a change with no certain HGVS form: left out
    ["1", "201", "chr1", "40000", "48000", "<DEL>", "ENST00000000002.1",
     "GENEB", "escapes", ".", "stop_gained", "30/200", "."],
    # no protein change: not counted
    ["1", "201", "chr1", "40000", "48000", "<DEL>", "ENST00000000003.1",
     "GENEC", "not_applicable", ".", ".", ".", "."],
    ["2", "202", "chr1", "50000", "58000", "<DEL>", "ENST00000000001.1",
     "GENEA", "not_applicable", "p.Arg55_Leu70delinsSer",
     "inframe_deletion", "55-70/403", "."],
    ["3", "203", "chr1", "60000", "68000", "<DEL>", "ENST00000000001.1",
     "GENEA", "escapes", "p.Tyr27CysfsTer44", "frameshift_variant",
     "27/403", "."],
    ["4", "204", "chr1", "70000", "78000", "<DEL>", "ENST00000000001.1",
     "GENEA", "not_applicable", "p.Met1?", "start_lost", "1/403", "."],
    # not in the summary table: left out
    ["5", "205", "chr1", "80000", "88000", "<DEL>", "ENST00000000001.1",
     "GENEA", "not_applicable", "p.Lys10del", "inframe_deletion",
     "10/403", "."],
]

RECORD_COLUMNS = ["variant_id", "chrom", "pos", "end", "variant_type",
                  "sv_length", "ref_length", "alt_length", "ci_pos",
                  "mate_chrom", "mate_pos"]
RECORDS = [
    # same deletion as 101 one base off; inside the copy-number loss 102
    ["DEL_X", "chr1", "10000", "11999", "deletion", "-1999", "2000",
     "1", ".", ".", "."],
    # tandem duplication of 103 written as an insertion
    ["INS_Y", "chr1", "30300", "30300", "insertion", "300", "1",
     "301", ".", ".", "."],
    # small: not handled
    ["SNV_Z", "chr1", "20000", "20000", "SNV", ".", "1", "1", ".", ".",
     "."],
    # the DGAP junction chr1:500,000 to chr2:700,000, 50 and 20 bases off
    ["BND_J", "chr1", "500050", "500050", "translocation", ".", "1",
     "12", ".", "chr2", "700020"],
    # one end near it, the other end far away
    ["BND_K", "chr1", "500100", "500100", "translocation", ".", "1",
     "12", ".", "chr5", "100"],
    # inside the DGAP copy-number loss chr1:600,000-650,000
    ["DEL_W", "chr1", "609999", "620000", "deletion", "-10001",
     "10002", "1", ".", ".", "."],
]

GVF = """##gff-version 3
##genome-build NCBI GRCh38
NC_000001.11\tdbVar\tinterchromosomal_translocation\t500000\t500000\t.\t.\t.\tID=1;Name=nssv1;parent=nsv1;Dbxref=URL:x,ClinVar:SCV000000001;sample_name=DGAP900;phenotype=not_reported
NC_000002.12\tdbVar\tinterchromosomal_translocation\t700000\t700000\t.\t.\t.\tID=2;Name=nssv1;parent=nsv1;Dbxref=URL:x,ClinVar:SCV000000001;sample_name=DGAP900;phenotype=not_reported
NC_000001.11\tdbVar\tcopy_number_loss\t600000\t600000\t.\t.\t.\tID=3;Name=nssv2;parent=nsv1;Dbxref=URL:x,ClinVar:SCV000000001;sample_name=DGAP900;phenotype=not_reported
NC_000001.11\tdbVar\tcopy_number_loss\t650000\t650000\t.\t.\t.\tID=4;Name=nssv2;parent=nsv1;Dbxref=URL:x,ClinVar:SCV000000001;sample_name=DGAP900;phenotype=not_reported
NT_187556.1\tdbVar\tinversion\t100\t100\t.\t.\t.\tID=5;Name=nssv3;parent=nsv2;Dbxref=URL:x,ClinVar:SCV000000002;sample_name=DGAP901;phenotype=not_reported
"""
SUBMISSIONS = """#VariationID:   description line that also starts with the name
#VariationID\tClinicalSignificance\tDateLastEvaluated\tDescription\tSubmittedPhenotypeInfo\tReportedPhenotypeInfo\tReviewStatus\tCollectionMethod\tOriginCounts\tSubmitter\tSCV\tSubmittedGeneSymbol
900\tPathogenic\t-\t-\t-\t-\tcriteria provided, single submitter\t-\t-\tLab\tSCV000000001.1\t-
901\tUncertain significance\t-\t-\t-\t-\tcriteria provided, single submitter\t-\t-\tLab\tSCV000000002.1\t-
"""
# a ClinVar VCF that already holds record 101 (left out of the large
# records)
CLINVAR_VCF = """##fileformat=VCFv4.1
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
1\t10000\t101\tA\tT\t.\t.\t.
"""
CONTIG = "ACGTTGCA" * 5000      # chr1 of the made-up reference: 40,000 bases
# nmd_projector rows for ClinVar records: 101 (in the allele cache),
# 999 (not in it)
NMD_COLUMNS = ["record", "variant_id", "chrom", "pos", "end",
               "transcript_id", "gene_name", "decay", "decay_rule",
               "frame", "stop_status", "start_codon",
               "ref_protein_length", "alt_protein_length",
               "protein_position", "note"]
NMD_ROWS = [
    ["1", "101", "chr1", "1100", "1900", "ENST00000000001.2", "GENEA",
     "expected", "stop_over_50_bases_before_last_junction",
     "frameshift", "new", "kept", "403", "80", "80/403", "."],
    ["2", "999", "chr1", "1200", "1300", "ENST00000000001.2", "GENEA",
     "expected", "stop_over_50_bases_before_last_junction",
     "frameshift", "new", "kept", "403", "90", "90/403", "."],
]


def write_fixture(d):
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "ClinVar_VEP.vcf"), "w") as out:
        out.write("##fileformat=VCFv4.1\n")
        out.write('##INFO=<ID=CSQ,Number=.,Type=String,Description='
                  '"Consequence annotations from Ensembl VEP. Format: %s">\n'
                  % CSQ)
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for c, p, i, r, a, info, ann in VCF_RECORDS:
            out.write("%s\t%d\t%s\t%s\t%s\t.\t.\t%s;CSQ=%s\n"
                      % (c, p, i, r, a, info, ann))
    with open(os.path.join(d, "Made_Up_Concepts.tsv"), "w") as out:
        out.write("\t".join(CONCEPT_COLUMNS) + "\n")
        for row in CONCEPTS:
            out.write("\t".join(row) + "\n")
    with gzip.open(os.path.join(d, "variant_summary.txt.gz"), "wt") as out:
        out.write("\t".join(SUMMARY_COLUMNS) + "\n")
        for row in SUMMARY:
            out.write("\t".join(row) + "\n")
    with open(os.path.join(d, "Made_Up_Nirvana_Records.tsv"), "w") as out:
        out.write("\t".join(RECORD_COLUMNS) + "\n")
        for row in RECORDS:
            out.write("\t".join(row) + "\n")
    with gzip.open(os.path.join(d, "dgap.gvf.gz"), "wt") as out:
        out.write(GVF)
    with open(os.path.join(d, "submission_summary.txt"), "w") as out:
        out.write(SUBMISSIONS)
    with open(os.path.join(d, "clinvar.vcf"), "w") as out:
        out.write(CLINVAR_VCF)
    with open(os.path.join(d, "reference.fa"), "w") as out:
        out.write(">chr1\n")
        for i in range(0, len(CONTIG), 60):
            out.write(CONTIG[i:i + 60] + "\n")
    with open(os.path.join(d, "reference.fa.fai"), "w") as out:
        out.write("chr1\t%d\t6\t60\t61\n" % len(CONTIG))
    with open(os.path.join(d, "ClinVar_Large_NMD_Projector.tsv"), "w") as out:
        out.write("\t".join(NMD_COLUMNS) + "\n")
        for row in NMD_ROWS:
            out.write("\t".join(row) + "\n")
    with gzip.open(os.path.join(d, "variant_summary_reviewed.txt.gz"),
                   "wt") as out:
        out.write("\t".join(SUMMARY_COLUMNS) + "\n")
        for row in REVIEWED_SUMMARY:
            out.write("\t".join(row) + "\n")
    with open(os.path.join(d, "ClinVar_Large_NMD_Projector_0_10_0.tsv"),
              "w") as out:
        out.write("\t".join(PROTEIN_COLUMNS) + "\n")
        for row in PROTEIN_ROWS:
            out.write("\t".join(row) + "\n")


def rows(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def check(outdir):
    cache = rows(os.path.join(outdir, "History_Effect_Cache_Test.tsv.gz"))
    assert sorted(r["variation_id"] for r in cache) == [
        "V1", "V2", "V3", "V5", "V6"], cache
    assert {r["effect"] for r in cache} == {"decay_expected", "decay_escaped"}
    got = {(r["variant_id"], r["history_variation_id"], r["relation"])
           for r in rows(os.path.join(
               outdir, "Made_Up_Concepts_History_Effect_Matches.tsv.gz"))}
    assert got == {
        ("DEL_A", "V1", "decay_entry_inside_record"),
        ("DEL_A", "V2", "smaller_truncation_inside_record"),
        ("DEL_A", "V6", "smaller_truncation_inside_record"),
        # the benign decay entry inside DEL_A; under the escaping DEL_B a
        # decay entry is a larger truncation, so no match there
        ("DEL_A", "V5", "decay_entry_inside_record"),
        ("DEL_B", "V2", "smaller_truncation_inside_record"),
        # from the nmd_projector table of large ClinVar records
        ("DEL_A", "101", "decay_entry_inside_record"),
    }, got
    # protein-change-cache: the confident pathogenic records in the
    # columns of PriVA's PM5 index, with the VariationID
    changes = rows(os.path.join(
        outdir, "ClinVar_Large_Records_Protein_Changes_Test.tsv.gz"))
    assert [(r["clinvar_id"], r["transcript"], r["hgvsp"], r["nmd"],
             r["clnsig"], r["clnrevstat"], r["hgvsc"], r["alt"])
            for r in changes] == [
        ("201", "ENST00000000001", "p.Gly165_Lys267del", "", "Pathogenic",
         "criteria_provided,_multiple_submitters,_no_conflicts",
         "ENST00000000001.1:", "<DEL>"),
        ("203", "ENST00000000001", "p.Tyr27CysfsTer44",
         "NMD_escaping_variant", "Pathogenic/Likely_pathogenic",
         "reviewed_by_expert_panel", "ENST00000000001.1:", "<DEL>")], changes
    counted = dict(l.rstrip("\n").split("\t") for l in open(os.path.join(
        outdir, "ClinVar_Large_Records_Protein_Changes_Test_Counts.tsv")))
    assert (counted["rows_written"], counted["left_out_without_hgvsp"],
            counted["left_out_not_confident_pathogenic"],
            counted["left_out_not_in_the_summary_table"]) == \
        ("2", "1", "2", "1"), counted
    projected = rows(os.path.join(
        outdir, "History_Projected_Effect_Cache_Test.tsv.gz"))
    assert [r["variation_id"] for r in projected] == ["101"], projected
    large = [l.rstrip("\n").split("\t") for l in open(os.path.join(
        outdir, "ClinVar_Large_Records_Test.vcf")) if not l.startswith("#")]
    # 101 is in the ClinVar VCF, 102 runs past the end of chr1, 104 is
    # GRCh37 and 105 is under 50 bases: only 103 is left
    assert [(r[0], r[1], r[2], r[3], r[4]) for r in large] == [
        ("chr1", "30000", "103", CONTIG[29999], "<DUP:TANDEM>")], large
    assert "SVTYPE=DUP;END=30300;SVLEN=300;CLINVAR_TYPE=Duplication" == \
        large[0][7], large
    summary = {r["variant_id"]: r for r in rows(os.path.join(
        outdir, "Made_Up_Concepts_History_Effect_Summary.tsv"))}
    assert summary["DUP_C"]["history_status"] == "effect_not_in_scope"
    assert summary["DEL_A"]["best_pathogenic_stars"] == "2"
    assert (summary["DEL_A"]["entries"], summary["DEL_A"]["pathogenic_entries"],
            summary["DEL_A"]["benign_entries"]) == ("5", "4", "1"), summary["DEL_A"]
    assert summary["DEL_A"]["best_benign_stars"] == "1"
    alleles = rows(os.path.join(outdir, "History_Allele_Cache_Test.tsv.gz"))
    assert sorted(r["variation_id"] for r in alleles) == [
        "101", "102", "103", "nssv1", "nssv2"], alleles
    dgap = {r["variation_id"]: r for r in alleles if r["source"] == "DGAP"}
    assert dgap["nssv1"]["entry_class"] == "junction"
    assert dgap["nssv1"]["points"] == "1:500000;2:700000"
    assert dgap["nssv1"]["clinvar_group"] == "pathogenic_or_likely"
    assert dgap["nssv2"]["entry_class"] == "copy_number_loss"
    assert (dgap["nssv2"]["start"], dgap["nssv2"]["end"]) == ("600000", "650000")
    got = {(r["variant_id"], r["history_variation_id"], r["relation"])
           for r in rows(os.path.join(
               outdir, "Made_Up_History_Allele_Matches.tsv.gz"))}
    assert got == {
        ("DEL_X", "101", "same_variant"),
        ("DEL_X", "102", "record_inside_larger_entry"),
        ("INS_Y", "103", "insertion_matches_duplication"),
        ("BND_J", "nssv1", "same_junction"),
        ("BND_K", "nssv1", "one_end_near"),
        ("DEL_W", "nssv2", "record_inside_larger_entry"),
        ("DEL_W", "102", "record_inside_larger_entry"),
    }, got
    notes = {(r["variant_id"], r["history_variation_id"]): r["note"]
             for r in rows(os.path.join(
                 outdir, "Made_Up_History_Allele_Matches.tsv.gz"))}
    assert notes[("BND_J", "nssv1")] == "case_level_classification"
    assert notes[("DEL_W", "nssv2")] == "case_level_classification"
    summary = {r["variant_id"]: r for r in rows(os.path.join(
        outdir, "Made_Up_History_Allele_Summary.tsv"))}
    assert summary["SNV_Z"]["history_status"] == "class_not_handled"
    assert summary["DEL_X"]["best_pathogenic_relation"] == "same_variant"
    assert summary["DEL_X"]["benign_entries"] == "0"
    assert summary["SNV_Z"]["entries"] == "0"
    print("history_matcher outputs: OK")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--write-fixture")
    parser.add_argument("--check")
    args = parser.parse_args()
    if args.write_fixture:
        write_fixture(args.write_fixture)
    elif args.check:
        check(args.check)
    else:
        sys.exit("give --write-fixture DIR or --check OUTDIR")


if __name__ == "__main__":
    main()
