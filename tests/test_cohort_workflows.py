#!/usr/bin/env python3
"""Made-up inputs and expected results of the cohort workflows.

Three families (a trio, a quartet with an affected mother, a singleton
affected woman), eight SV records, four CNV records over two chromosome
files, and two repeat loci in eight per-person files. Each record is
built to hit one rule:

  SV1  de novo deletion in a dominant gene, absent from gnomAD-SV:
       kept everywhere, PVS1 + PS2 + PM2, pathogenic
  SV2  deletion inherited from the unaffected father, gnomAD-SV AF 5%:
       dropped by the frequency filter (common_in_gnomad_sv)
  SV3  deletion homozygous in the unaffected sister: dropped by Filter B
  SV4  insertion outside every protein-coding transcript: Filter A
  SV5  breakend with its mate in a gene, singleton: kept, not assessed
       by gnomAD-SV, uncertain
  SV6  deletion carried only by an unaffected father: Filter B
  SV7  deletion in all three families: dropped as recurrent_in_cohort
  SV8  chrX duplication, hemizygous male proband, affected carrier
       mother: MATERNAL, PM4 + PM2, uncertain
  SV9  deletion whose only carrier call failed its own filter
       (TP_FILTER): read as missing, kept by no family
  CNV1 de novo loss: AnnotSV 1.00 + 5A 0.45 = 1.45, pathogenic
  CNV2 gain from the affected mother: AnnotSV -1.00 + 5D 0 = benign
  CNV3 loss with copy number 0 in the unaffected sister: Filter B
  CNV4 chrX loss, hemizygous male, carrier affected mother: 1.00
  CNV5 loss whose carrier has GT but no CN (as in merged files): GT
       decides, singleton, 1.00 + 5F 0, pathogenic
  HTT  40 repeats in the trio's proband (dominant): pathogenic; 30 in
       the singleton: uncertain (intermediate)
  FMR1 60 repeats in the quartet's proband: between ranges, uncertain

Use: --write-fixture DIR, then --check-sv / --check-cnv / --check-tr
OUTDIR after the workflows ran.
"""
import csv
import gzip
import json
import os
import sys

PEOPLE = [  # family, person, father, mother, sex, affected
    ("FAM1", "F1_1", "F1_3", "F1_2", "2", "2"),
    ("FAM1", "F1_2", "0", "0", "2", "1"),
    ("FAM1", "F1_3", "0", "0", "1", "1"),
    ("FAM2", "F2_1", "F2_3", "F2_2", "1", "2"),
    ("FAM2", "F2_2", "0", "0", "2", "2"),
    ("FAM2", "F2_3", "0", "0", "1", "1"),
    ("FAM2", "F2_4", "F2_3", "F2_2", "2", "1"),
    ("FAM3", "F3_1", "0", "0", "2", "2"),
]
NAMES = [p[1] for p in PEOPLE]


def gts(**carriers):
    """Genotypes in sample order; everyone else 0/0 (0 for males on X)."""
    return [carriers.get(n, "0/0") for n in NAMES]


SV = [  # id, chrom, pos, alt, info, genotypes
    ("SV1", "chr1", 1500, "<DEL>", "SVTYPE=DEL;END=2500", gts(F1_1="0/1")),
    ("SV2", "chr1", 3000, "<DEL>", "SVTYPE=DEL;END=3500", gts(F1_1="0/1", F1_3="0/1")),
    ("SV3", "chr1", 4000, "<DEL>", "SVTYPE=DEL;END=4200", gts(F2_1="0/1", F2_4="1/1")),
    ("SV4", "chr1", 50000, "<INS>", "SVTYPE=INS;END=50001;SVLEN=300", gts(F1_1="0/1")),
    ("SV5", "chr1", 2000, "N[chrX:150000[", "SVTYPE=BND", gts(F3_1="0/1")),
    ("SV6", "chr1", 4500, "<DEL>", "SVTYPE=DEL;END=4800", gts(F2_3="0/1")),
    ("SV7", "chr1", 1200, "<DEL>", "SVTYPE=DEL;END=1300", gts(F1_1="0/1", F2_1="0/1", F3_1="0/1")),
    ("SV8", "chrX", 120000, "<DUP>", "SVTYPE=DUP;END=130000",
     gts(F1_3="0", F2_1="1", F2_2="0/1", F2_3="0")),
    # the proband's call failed its own filter: not a carrier
    ("SV9", "chr1", 2600, "<DEL>", "SVTYPE=DEL;END=2700", gts(F1_1="0/1:MinQUAL")),
]
CNV = [  # id, chrom, pos, alt, end, copy numbers (everyone else normal)
    ("CNV1", "chr1", 1000, "<DEL>", 4000, {"F1_1": 1}),
    ("CNV2", "chr1", 2000, "<DUP>", 3000, {"F2_1": 3, "F2_2": 3}),
    ("CNV3", "chr1", 4500, "<DEL>", 4900, {"F2_1": 1, "F2_4": 0}),
    ("CNV4", "chrX", 150000, "<DEL>", 160000, {"F2_1": 0, "F2_2": 1}),
    # as in merged cohort files: the carrier has GT but no CN
    ("CNV5", "chr1", 2500, "<DEL>", 2800, {"F3_1": "GT_only"}),
]
TR_COUNTS = {  # person: (HTT, FMR1)
    "F1_1": ("18/40", "30/31"), "F1_2": ("17/20", "29/30"), "F1_3": ("18/19", "30"),
    "F2_1": ("19/20", "60"), "F2_2": ("18/22", "31/32"), "F2_3": ("20/21", "29"),
    "F2_4": ("19/22", "30/32"), "F3_1": ("20/30", "28/30"),
}
GTF = [
    ("1", 1000, 5000, "G1", "T1", "GENEA", "protein_coding"),
    ("1", 20000, 30000, "G2", "T2", "GENEB", "lncRNA"),
    ("X", 100000, 200000, "G3", "T3", "GENEX", "protein_coding"),
]
HEADER = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##contig=<ID=chrX,length=156040895>
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type">
##INFO=<ID=END,Number=1,Type=Integer,Description="End">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length">
"""


def write_fixture(d):
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "Made_Up_Cohort.ped"), "w") as o:
        o.write("#FamilyID\tIndividualID\tPaternalID\tMaternalID\tSex\tPhenotype\n")
        for p in PEOPLE:
            o.write("\t".join(p) + "\n")
    with open(os.path.join(d, "Made_Up.gtf"), "w") as o:
        for c, s, e, g, t, n, b in GTF:
            o.write("%s\tens\ttranscript\t%d\t%d\t.\t+\t.\tgene_id \"%s\"; transcript_id \"%s\"; "
                    "gene_name \"%s\"; transcript_biotype \"%s\";\n" % (c, s, e, g, t, n, b))
    with open(os.path.join(d, "Made_Up_SV.vcf"), "w") as o:
        o.write(HEADER + '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                '##FORMAT=<ID=TP_FILTER,Number=1,Type=String,Description="Own FILTER">\n')
        o.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(NAMES) + "\n")
        for i, c, p, a, info, g in SV:
            cells = [x if ":" in x else x + (":PASS" if "1" in x else ":.") for x in g]
            o.write("\t".join([c, str(p), i, "N", a, ".", "PASS", info, "GT:TP_FILTER"] + cells) + "\n")
    with open(os.path.join(d, "Made_Up_Population.tsv"), "w") as o:
        o.write("variant_id\tgnomad_sv_status\tgnomad_sv_af\tgnomad_sv_an\tgnomad_sv_grpmax_af\t"
                "gnomad_sv_grpmax_an\tgnomad_sv_homozygotes\n")
        o.write("SV1\tno_match\t.\t.\t.\t.\t.\n")
        o.write("SV2\tmatched\t0.05\t100000\t0.06\t20000\t100\n")
        o.write("SV7\tmatched\t0.001\t100000\t0.002\t20000\t0\n")
        o.write("SV8\tno_match\t.\t.\t.\t.\t.\n")
    with open(os.path.join(d, "Made_Up_Criteria.tsv"), "w") as o:
        o.write("variant_id\ttranscript_id\tgene_name\tpvs1\tpvs1_label\tpm4\tbp3\n")
        o.write("SV1\tT1\tGENEA\t4\tPVS1\t0\t0\n")
        o.write("SV2\tT1\tGENEA\t4\tPVS1\t0\t0\n")
        o.write("SV8\tT3\tGENEX\t0\tnot_applicable\t2\t0\n")
    cache = {"_meta": {}, "genes": {
        "GENEA": {"conditions": {"C1": {"inheritance": {"modes": ["autosomal_dominant"]},
                                        "penetrance": {"statuses": []},
                                        "priva_scope": {"decision": "include"}}}},
        "GENEX": {"conditions": {"C2": {"inheritance": {"modes": ["x_linked_recessive"]},
                                        "penetrance": {"statuses": []},
                                        "priva_scope": {"decision": "include"}}}}}}
    with gzip.open(os.path.join(d, "Made_Up_Condition_Cache.json.gz"), "wt") as o:
        json.dump(cache, o)
    sex = {p[1]: p[4] for p in PEOPLE}
    for chrom in ("chr1", "chrX"):
        with gzip.open(os.path.join(d, "Made_Up_CNV_%s.vcf.gz" % chrom), "wt") as o:
            o.write(HEADER + '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                    '##FORMAT=<ID=CN,Number=1,Type=Integer,Description="Copy number">\n')
            o.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(NAMES) + "\n")
            for i, c, p, a, e, cn in CNV:
                if c != chrom:
                    continue
                cells = []
                for n in NAMES:
                    normal = 1 if (c == "chrX" and sex[n] == "1") else 2
                    v = cn.get(n, normal)
                    if v == "GT_only":
                        cells.append("0/1:.")
                    else:
                        cells.append("%s:%d" % ("./." if v != normal else "0/0", v))
                o.write("\t".join([c, str(p), i, "N", a, ".", "PASS",
                                   "SVTYPE=%s;END=%d" % (a.strip("<>"), e), "GT:CN"] + cells) + "\n")
    for n, (htt, fmr1) in TR_COUNTS.items():
        with gzip.open(os.path.join(d, "Made_Up_TR_%s.repeats.vcf.gz" % n), "wt") as o:
            o.write('##fileformat=VCFv4.1\n##contig=<ID=chr4,length=190214555>\n'
                    '##contig=<ID=chrX,length=156040895>\n'
                    '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
                    '##INFO=<ID=REPID,Number=1,Type=String,Description="Repeat id">\n'
                    '##INFO=<ID=RU,Number=1,Type=String,Description="Repeat unit">\n'
                    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                    '##FORMAT=<ID=REPCN,Number=1,Type=String,Description="Repeat counts">\n')
            o.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t%s\n" % n)
            o.write("chr4\t3074877\t.\tC\t.\t.\tPASS\tEND=3074940;REPID=HTT;RU=CAG\tGT:REPCN\t./.:%s\n" % htt)
            o.write("chrX\t147912051\t.\tC\t.\t.\tPASS\tEND=147912110;REPID=FMR1;RU=CGG\tGT:REPCN\t./.:%s\n" % fmr1)
    loci = [
        dict(id="HD_HTT", gene="HTT", chrom="chr4", start_hg38=3074876, stop_hg38=3074940, motif_len=3,
             benign_max=26, intermediate_min=27, intermediate_max=35, pathogenic_min=36,
             inheritance=["AD"], disease="Huntington disease"),
        dict(id="FXS_FMR1", gene="FMR1", chrom="chrX", start_hg38=147912050, stop_hg38=147912110,
             motif_len=3, benign_max=44, intermediate_min=45, intermediate_max=54, pathogenic_min=200,
             inheritance=["XD"], disease="Fragile X syndrome"),
    ]
    for l in loci:
        motif = "CAG" if l["gene"] == "HTT" else "CGG"
        l["reference_motif_reference_orientation"] = [motif]
        l["pathogenic_motif_reference_orientation"] = [motif]
    with open(os.path.join(d, "Made_Up_STRchive_Loci.json"), "w") as o:
        json.dump(loci, o)
    write_stix_stand_in(d)
    write_stix_truth(d)


STIX_STAND_IN = r"""#!/usr/bin/env python3
# Stand-in for stix -f -v in the tests. SV8 has evidence in half of 100
# samples: 30 with 1 read, 20 with 4 (common at 1 read, not at 5). The
# truth-check sites T1 and T2 have 4 samples. Every other record has no
# evidence (breakends are never sent).
import sys
a = sys.argv[1:]
vcf = a[a.index("-f") + 1]
SV8 = ["R%d|1" % i for i in range(30)] + ["R%d|4" % i for i in range(30, 50)]
DEPTH = {"SV8": (100, SV8), "T1": (4, ["S1|6"]),
         "T2": (4, ["S1|5", "S2|3", "S3|7", "S4|1"])}
for line in open(vcf):
    if line.startswith("##"):
        sys.stdout.write(line)
        continue
    if line.startswith("#"):
        for k in ("STIX_ZERO", "STIX_ONE", "STIX_ONE_MIN_READS"):
            sys.stdout.write('##INFO=<ID=%s,Number=1,Type=Integer,Description="x">\n' % k)
        sys.stdout.write('##INFO=<ID=STIX_SAMPLE_DEPTH,Number=.,Type=String,Description="x">\n')
        sys.stdout.write(line)
        continue
    f = line.rstrip("\n").split("\t")
    n, d = DEPTH.get(f[2], (100, []))
    f[7] += ";STIX_ZERO=%d;STIX_ONE=%d;STIX_ONE_MIN_READS=1" % (n - len(d), len(d))
    if d:
        f[7] += ";STIX_SAMPLE_DEPTH=" + ",".join(d)
    sys.stdout.write("\t".join(f) + "\n")
"""


def write_stix_truth(d):
    """Made-up truth check: 4 indexed samples; T1 rare (AF 0.001) in S1,
    T2 common (AF 0.2) in S1-S3, T3 a breakend (not checked)."""
    with open(os.path.join(d, "stix_truth_samples.tsv"), "w") as o:
        o.write("Sample\tPopulation\tSuper_Population\tAlt_File\tCram_Url\n")
        for n in ("S1", "S2", "S3", "S4"):
            o.write("%s\tPOP\tSUP\t%s.bed.gz\tnone\n" % (n, n))
    with open(os.path.join(d, "stix_truth.vcf"), "w") as o:
        o.write('##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n'
                '##FILTER=<ID=PASS,Description="All filters passed">\n'
                '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="x">\n'
                '##INFO=<ID=END,Number=1,Type=Integer,Description="x">\n'
                '##INFO=<ID=AF,Number=A,Type=Float,Description="x">\n'
                '##FORMAT=<ID=GT,Number=1,Type=String,Description="x">\n'
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\tS4\tS5\n")
        o.write("chr1\t1000\tT1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2000;AF=0.001\tGT\t0/1\t0/0\t0/0\t0/0\t1/1\n")
        o.write("chr1\t5000\tT2\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=5800;AF=0.2\tGT\t0/1\t0/1\t1/1\t0/0\t0/0\n")
        o.write("chr1\t9000\tT3\tN\tN[chr2:100[\t.\tPASS\tSVTYPE=BND;AF=0.5\tGT\t0/1\t0/0\t0/0\t0/0\t0/0\n")


def write_stix_stand_in(d):
    os.makedirs(os.path.join(d, "stand_in_bin"), exist_ok=True)
    os.makedirs(os.path.join(d, "stix_index"), exist_ok=True)
    open(os.path.join(d, "stix_index", "made_up"), "w").close()
    os.makedirs(os.path.join(d, "beds"), exist_ok=True)
    open(os.path.join(d, "beds", "made_up.bed.gz"), "w").close()
    open(os.path.join(d, "stix_samples.ped.db"), "w").close()
    tool = os.path.join(d, "stand_in_bin", "stix")
    with open(tool, "w") as o:
        o.write(STIX_STAND_IN)
    os.chmod(tool, 0o755)


def table(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as h:
        return list(csv.DictReader(h, delimiter="\t"))


def counts(path):
    return {r["count"]: r["value"] for r in table(path)}


def check_sv(out):
    a = counts(os.path.join(out, "Made_Up_SV_Filter_A_Counts.tsv"))
    assert a["records_read"] == "9" and a["dropped"] == "1", a
    b = counts(os.path.join(out, "Made_Up_SV_Filter_B_Counts.tsv"))
    assert b["kept_records"] == "5", b
    assert b["dropped_no_affected_carrier"] == "1" and b["dropped_unaffected_hom_or_hemi"] == "1", b
    assert b["carrier_calls_failed_filter_read_as_missing"] == "1", b
    f = counts(os.path.join(out, "Made_Up_SV_Frequency_Counts.tsv"))
    assert f["kept"] == "3" and f["dropped:common_in_gnomad_sv"] == "1", f
    assert f["dropped:recurrent_in_cohort"] == "1", f
    rows = {(r["variant_id"], r["family"]): r for r in table(os.path.join(out, "Made_Up_SV_SV_Class.tsv"))}
    assert set(rows) == {("SV1", "FAM1"), ("SV5", "FAM3"), ("SV8", "FAM2")}, rows.keys()
    sv1 = rows[("SV1", "FAM1")]
    assert sv1["class"] == "Pathogenic" and sv1["source"] == "DENOVO", sv1
    assert set(sv1["criteria"].split(";")) == {"PVS1", "PS2", "PM2"}, sv1["criteria"]
    assert rows[("SV5", "FAM3")]["class"] == "Uncertain significance"
    sv8 = rows[("SV8", "FAM2")]
    assert sv8["source"] == "MATERNAL" and sv8["criteria"] == "PM2;PM4", sv8
    assert sv8["class"] == "Uncertain significance", sv8
    print("sv_workflow: expected filters, criteria and classes")


def check_sv_stix(out):
    f = counts(os.path.join(out, "Made_Up_SV_Frequency_Counts.tsv"))
    assert f["stix_records_in_file"] != "0", f
    assert "stix_insertions_not_used" in f, f
    assert f.get("dropped:common_in_stix") == "1", f
    rows = {(r["variant_id"], r["family"]) for r in table(os.path.join(out, "Made_Up_SV_SV_Class.tsv"))}
    assert rows == {("SV1", "FAM1"), ("SV5", "FAM3")}, rows
    print("sv_workflow with STIX: the duplication common in STIX was dropped")


def check_sv_stix_reads(out):
    f = counts(os.path.join(out, "Made_Up_SV_Frequency_Counts.tsv"))
    assert f["stix_min_reads"] == "5" and "dropped:common_in_stix" not in f, f
    rows = {(r["variant_id"], r["family"]) for r in table(os.path.join(out, "Made_Up_SV_SV_Class.tsv"))}
    assert ("SV8", "FAM2") in rows, rows
    print("sv_workflow with STIX at 5 reads: the duplication is no longer common")


def check_stix_truth(out):
    rows = {(r["sv_type"], r["size_class"], r["min_reads"]): r
            for r in table(os.path.join(out, "Made_Up_Truth_STIX_Check.tsv"))}
    one, two = rows[("all", "all", "1")], rows[("all", "all", "2")]
    assert (one["sites"], one["carrier_calls"], one["carrier_calls_with_evidence"]) == ("2", "4", "4"), one
    assert (one["noncarrier_calls"], one["noncarrier_calls_with_evidence"]) == ("4", "1"), one
    assert two["noncarrier_calls_with_evidence"] == "0", two
    assert (two["truth_common_called_common"], two["truth_rare_called_common"]) == ("1", "1"), two
    assert ("DEL", "500-4999", "1") in rows, rows.keys()
    c = counts(os.path.join(out, "Made_Up_Truth_STIX_Check_Counts.tsv"))
    assert c["truth_records_read"] == "2" and c["truth_samples"] == "4", c
    print("stix_check: expected evidence and frequency-rule counts")


def check_cnv(out):
    rows = {r["variant_id"]: r for r in table(os.path.join(out, "TruPath_127_CNV_Cohort_CNV_Class.tsv"))}
    assert set(rows) == {"CNV1", "CNV2", "CNV4", "CNV5"}, rows.keys()
    assert rows["CNV5"]["class"] == "Pathogenic", rows["CNV5"]
    assert (rows["CNV1"]["section5_categories"], rows["CNV1"]["total_points"], rows["CNV1"]["class"]) == \
        ("5A", "1.45", "Pathogenic"), rows["CNV1"]
    assert (rows["CNV2"]["section5_categories"], rows["CNV2"]["class"]) == ("5D", "Benign"), rows["CNV2"]
    assert rows["CNV4"]["class"] == "Pathogenic", rows["CNV4"]
    b = counts(os.path.join(out, "TruPath_127_CNV_Cohort_Filter_B_Counts.tsv"))
    assert b["dropped_unaffected_hom_or_hemi"] == "1", b
    print("cnv_workflow: expected section 5 points and classes")


def check_tr(out):
    rows = {(r["gene"], r["family"]): r for r in table(os.path.join(out, "TruPath_127_TR_Cohort_TR_Class.tsv"))}
    assert rows[("HTT", "FAM1")]["class"] == "Pathogenic", rows
    assert rows[("HTT", "FAM3")]["class"] == "Uncertain significance", rows
    assert rows[("FMR1", "FAM2")]["proband_allele_status"] == "between_ranges", rows
    assert len(rows) == 3, rows.keys()
    print("tr_workflow: expected STRchive classes")


def main():
    a = sys.argv[1:]
    if a[:1] == ["--write-fixture"]:
        write_fixture(a[1])
    elif a[:1] == ["--check-sv"]:
        check_sv(a[1])
    elif a[:1] == ["--check-sv-stix"]:
        check_sv_stix(a[1])
    elif a[:1] == ["--check-sv-stix-reads"]:
        check_sv_stix_reads(a[1])
    elif a[:1] == ["--check-stix-truth"]:
        check_stix_truth(a[1])
    elif a[:1] == ["--check-cnv"]:
        check_cnv(a[1])
    elif a[:1] == ["--check-tr"]:
        check_tr(a[1])
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
