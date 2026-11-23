#!/usr/bin/env python3
"""Made-up inputs and checks for the AnnotSV steps.

--write-fixture DIR  writes a record table, a made-up gnomAD-SV site table
                     in the layout of AnnotSV's bundle (its columns found
                     by name), and a stand-in AnnotSV (a small Python
                     script in DIR/annotsv_env/bin that answers with
                     AnnotSV's output columns and reads user files as
                     AnnotSV does: -overlap and -reciprocal for
                     SVincludedInFt, any overlap for AnyOverlap), so the
                     Nextflow tasks run without the real AnnotSV and its
                     annotations
--check OUTDIR       checks the Nextflow outputs made from them
(no option)          unit checks: the VCF writer, the gnomAD user files,
                     the collector, and the joins of the collected table
                     into join-concepts and acmg-criteria
"""
import argparse
import csv
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
# the Rust program of the steps (variant_judge on PATH, or its path)
JUDGE = os.environ.get("VARIANT_JUDGE", "variant_judge")

RECORD_COLUMNS = ["variant_id", "chrom", "pos", "end", "variant_type",
                  "sv_length", "ref_length", "alt_length", "ci_pos",
                  "ci_end", "mate_chrom", "mate_pos",
                  "cohort_people_called", "cohort_people_with_record"]
RECORDS = [
    ["DEL_1", "chr1", "1000", "3000", "deletion", "-2000", "2001", "1",
     "-10,10", ".", ".", ".", "127", "12"],
    ["DUP_1", "chr1", "5000", "9000", "tandem_duplication", "4000", "1",
     "12", ".", ".", ".", ".", "127", "3"],
    ["INS_1", "chr1", "12000", "12000", "insertion", "300", "1", "301",
     ".", ".", ".", ".", "126", "1"],
    ["INV_1", "chr1", "20000", "30000", "inversion", "10000", "1", "12",
     ".", ".", ".", ".", "127", "0"],
    ["BND_1", "chr1", "40000", "40000", "translocation", ".", "1", "12",
     ".", ".", "chr2", "100", "127", "2"],
    ["DEL_SMALL", "chr1", "50000", "50010", "deletion", "-10", "11", "1",
     ".", ".", ".", ".", "127", "40"],
    ["SNV_1", "chr1", "60000", "60000", "SNV", ".", "1", "1", ".", ".",
     ".", ".", "127", "5"],
    # a gnomAD site matches, but gnomAD filtered it
    ["DEL_2", "chr1", "70000", "71000", "deletion", "-1000", "1001", "1",
     ".", ".", ".", ".", "127", "1"],
    # overlap passes AnnotSV's 80%, sizes differ by 15%: not the same
    ["DEL_3", "chr1", "80000", "82000", "deletion", "-2000", "2001", "1",
     ".", ".", ".", ".", "127", "1"],
    # a gnomAD insertion 400 bases away, inserted length 120 against 300
    ["INS_2", "chr1", "90000", "90000", "insertion", "300", "1", "301",
     ".", ".", ".", ".", "127", "1"],
]
GROUPS = ["afr", "ami", "amr", "asj", "eas", "fin", "mid", "nfe", "rmi",
          "sas"]
GNOMAD_HEADER = ["#chrom", "start", "end", "name", "svtype", "samples",
                 "SVLEN", "AN", "AC", "AF", "N_HOMALT", "GRPMAX_AF"] + \
    ["AF_%s" % g for g in GROUPS] + ["AN_%s" % g for g in GROUPS] + \
    ["FILTER"]


def site(chrom, start, end, name, svtype, svlen, an, ac, af, hom, top,
         group, group_an, flt):
    afs = ["0.001"] * len(GROUPS)
    ans = ["60"] * len(GROUPS)
    if group:
        afs[GROUPS.index(group)] = top
        ans[GROUPS.index(group)] = group_an
    return [chrom, start, end, name, svtype, "", svlen, an, ac, af, hom,
            top] + afs + ans + [flt]


GNOMAD = [
    site("1", "999", "3010", "gnomAD_DEL_A", "DEL", "2010", "1000", "300",
         "0.3", "40", "0.5", "nfe", "400", "PASS"),
    site("1", "4999", "9000", "gnomAD_DEL_E", "DEL", "4000", "1000", "2",
         "0.002", "0", "0.004", "afr", "500", "PASS"),
    site("1", "69999", "71000", "gnomAD_DEL_B", "DEL:ME:LINE1", "1000",
         "900", "9", "0.01", "0", "0.02", "afr", "100", "HIGH_NCR"),
    site("1", "79999", "82350", "gnomAD_DEL_C", "DEL", "2350", "1000",
         "10", "0.01", "0", "0.02", "eas", "50", "PASS"),
    site("1", "4999", "9050", "gnomAD_DUP_D", "DUP", "4050", "1200", "12",
         "0.01", "1", "0.03", "sas", "70", "PASS"),
    site("1", "12199", "12220", "gnomAD_INS_F", "INS", "290", "1000", "50",
         "0.05", "2", "0.08", "amr", "90", "PASS"),
    site("1", "12099", "12105", "gnomAD_INS_G", "INS:ME:ALU", "100",
         "1000", "5", "0.005", "0", "0.01", "fin", "30", "PASS"),
    site("1", "90399", "90420", "gnomAD_INS_H", "INS", "120", "1000", "1",
         "0.001", "0", "NA", None, None, "PASS"),
    site("2", "500", "900", "gnomAD_INV_I", "INV", "400", "1000", "3",
         "0.003", "0", "0.006", "mid", "20", "PASS"),
    site("1", "100", "101", "gnomAD_BND_J", "BND", "-1", "1000", "1",
         "0.001", "0", "0.002", "afr", "20", "UNRESOLVED"),
    site("1", "300", "400", "gnomAD_CPX_K", "CPX", "100", "1000", "1",
         "0.001", "0", "0.002", "afr", "20", "PASS"),
    site("1", "500", "600", "gnomAD_CNV_L", "CNV", "100", "1000", ".",
         "NA", ".", "NA", None, None, "PASS"),
]

STAND_IN = r'''#!/usr/bin/env python3
"""Stand-in for AnnotSV in the tests: AnnotSV's output columns, canned
scoring and history per SV type, and the user files read as AnnotSV reads
them (Users/GRCh38/SVincludedInFt with -overlap and -reciprocal,
AnyOverlap with any overlap; an insertion covers POS to POS+1)."""
import glob
import os
import sys

args = dict(zip(sys.argv[1::2], sys.argv[2::2]))
ann = args.get("-annotationsDir", "")
overlap = float(args.get("-overlap", "100"))
reciprocal = args.get("-reciprocal", "0") == "1"
users = []
for mode in ("SVincludedInFt", "AnyOverlap"):
    pattern = os.path.join(ann, "Annotations_Human", "Users", "GRCh38",
                           mode, "*.formatted.sorted.bed")
    for path in sorted(glob.glob(pattern)):
        head = open(path[:-len(".formatted.sorted.bed")] + ".header.tsv")
        cols = head.readline().rstrip("\n").split("\t")[3:]
        rows = [l.rstrip("\n").split("\t") for l in open(path) if l.strip()]
        users.append((mode, cols, rows))
CANNED = {
    "DEL": dict(P_loss_source="HI3:ISCA-1;CLN:12345", P_snvindel_nb="3",
                ACMG_class="5", AnnotSV_ranking_score="1.0",
                AnnotSV_ranking_criteria="1A (cf Gene_count, RE_gene, "
                "+0.00);2A (cf P_loss_source, +1.00)"),
    "DUP": dict(B_gain_source="gnomAD:DUP_1", B_gain_AFmax="0.2",
                ACMG_class="1", AnnotSV_ranking_score="-1.0",
                AnnotSV_ranking_criteria="2F/4O (cf B_gain_source, -1.00)"),
    "INS": dict(P_ins_source="CLN:999"),
    "INV": dict(B_inv_source="DGV:1"),
}
BASE = ["AnnotSV_ID", "SV_chrom", "SV_start", "SV_end", "SV_length",
        "SV_type", "ID", "Annotation_mode", "Gene_name", "Gene_count",
        "P_gain_source", "P_loss_source", "P_ins_source", "po_P_gain_source",
        "po_P_gain_percent", "po_P_loss_source", "po_P_loss_percent",
        "P_snvindel_nb", "P_snvindel_phen", "B_gain_source", "B_gain_AFmax",
        "B_loss_source", "B_loss_AFmax", "B_ins_source", "B_ins_AFmax",
        "B_inv_source", "B_inv_AFmax", "ACMG_class", "AnnotSV_ranking_score",
        "AnnotSV_ranking_criteria"]
names = BASE + [c for _, cols, _ in users for c in cols]
with open(args["-outputFile"], "w") as out:
    out.write("\t".join(names) + "\n")
    for line in open(args["-SVinputFile"]):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        info = dict(x.split("=", 1) for x in f[7].split(";") if "=" in x)
        t, pos, end = info["SVTYPE"], int(f[1]), int(info["END"])
        end = end if end > pos else pos + 1
        chrom = f[0][3:] if f[0].startswith("chr") else f[0]
        length = str(abs(int(info.get("SVLEN", end - pos))))
        common = dict(AnnotSV_ID="%s_%d_%s_1" % (chrom, pos, t),
                      SV_chrom=chrom, SV_start=str(pos), SV_end=str(end),
                      SV_length=length, SV_type=t, ID=f[2],
                      Gene_name="GENEA", Gene_count="1")
        row = dict.fromkeys(names, "")
        row.update(common, Annotation_mode="full", ACMG_class="NA")
        row.update(CANNED.get(t, {}))
        for mode, cols, rows in users:
            values = [[] for _ in cols]
            for r in rows:
                s, e = int(r[1]), int(r[2])
                ov = min(end, e) - max(pos, s)
                if r[0] != chrom or ov <= 0:
                    continue
                if mode == "SVincludedInFt":
                    if ov * 100.0 / (end - pos) < overlap:
                        continue
                    if reciprocal and ov * 100.0 / (e - s) < overlap:
                        continue
                for i, v in enumerate(r[3:]):
                    if v not in values[i]:
                        values[i].append(v)
            for c, v in zip(cols, values):
                row[c] = ";".join(v)
        out.write("\t".join(row[n] for n in names) + "\n")
        split = dict.fromkeys(names, "")
        split.update(common, Annotation_mode="split")
        out.write("\t".join(split[n] for n in names) + "\n")
'''


def write_fixture(d):
    env = os.path.join(d, "annotsv_env")
    os.makedirs(os.path.join(env, "bin"), exist_ok=True)
    # one bundle folder, so the private annotations folder links something
    os.makedirs(os.path.join(env, "share", "AnnotSV", "Annotations_Human",
                             "Genes"), exist_ok=True)
    with open(os.path.join(d, "Made_Up_Nirvana_Records.tsv"), "w") as out:
        out.write("\t".join(RECORD_COLUMNS) + "\n")
        for row in RECORDS:
            out.write("\t".join(row) + "\n")
    with open(os.path.join(d, "gnomad_sites.header.tsv"), "w") as out:
        out.write("\t".join(GNOMAD_HEADER) + "\n")
    with open(os.path.join(d, "gnomad_sites.bed"), "w") as out:
        for row in GNOMAD:
            out.write("\t".join(row) + "\n")
    tool = os.path.join(env, "bin", "AnnotSV")
    with open(tool, "w") as out:
        out.write(STAND_IN)
    os.chmod(tool, 0o755)


def rows(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def bed(path):
    return [l.rstrip("\n").split("\t") for l in open(path)]


def check_user_files(d, counts):
    prefix = "gnomAD_SV_v4_1"
    dele = os.path.join(d, "SVincludedInFt", prefix + "_DEL")
    assert open(dele + ".header.tsv").read() == \
        "#chrom\tstart\tend\t%s_DEL_sites\n" % prefix
    got = bed(dele + ".formatted.sorted.bed")
    assert [r[3].split("|")[0] for r in got] == [
        "gnomAD_DEL_A", "gnomAD_DEL_E", "gnomAD_DEL_B", "gnomAD_DEL_C"], got
    assert got[0] == ["1", "999", "3010", "gnomAD_DEL_A|DEL|999|3010|2010|"
                      "1000|300|0.3|40|0.5|nfe|400|PASS"], got[0]
    assert got[2][3].split("|")[1] == "DEL:ME:LINE1"
    ins = bed(os.path.join(d, "AnyOverlap", prefix +
                           "_INS.formatted.sorted.bed"))
    # windows of 500 bases (and one more) on both sides of the position
    assert [r[:3] for r in ins] == [["1", "11598", "12601"],
                                    ["1", "11698", "12701"],
                                    ["1", "89898", "90901"]], ins
    assert ins[1][3].split("|")[2:4] == ["12199", "12220"], ins[1]
    assert ins[2][3].endswith("|NA|.|.|PASS"), ins[2]
    for kind in ("DUP", "INV"):
        assert os.path.exists(os.path.join(
            d, "SVincludedInFt", "%s_%s.formatted.sorted.bed"
            % (prefix, kind)))
    c = {r["item"]: r["value"] for r in counts}
    assert (c["kept:DEL"], c["kept:DUP"], c["kept:INS"], c["kept:INV"]) \
        == ("4", "1", "3", "1"), c
    assert c["left_out:BND"] == c["left_out:CPX"] == c["left_out:CNV"] \
        == "1", c
    assert c["filter:DEL:other"] == "1", c


def check_collected(collected, vcf_counts):
    got = {r["variant_id"]: r for r in collected}
    assert list(got) == [r[0] for r in RECORDS], list(got)
    d = got["DEL_1"]
    assert (d["annotsv_acmg_class"], d["annotsv_ranking_score"]) == \
        ("5", "1.0"), d
    assert d["annotsv_2a_basis"] == "clingen_curated;clinvar_variant", d
    assert d["annotsv_pathogenic_inside_count"] == "2", d
    assert d["annotsv_pathogenic_small_variants_inside"] == "3", d
    u = got["DUP_1"]
    assert u["annotsv_acmg_class"] == "1" and \
        u["annotsv_benign_containing_sources"] == "gnomAD:DUP_1" and \
        u["annotsv_benign_containing_af_max"] == "0.2", u
    assert u["annotsv_2a_basis"] == ".", u
    assert got["INS_1"]["annotsv_pathogenic_inside_sources"] == "CLN:999"
    assert got["INV_1"]["annotsv_acmg_class"] == "NA"
    assert got["INV_1"]["annotsv_benign_containing_sources"] == "DGV:1"
    # population: the same-allele site and its numbers
    want = {
        "DEL_1": ("matched", "gnomAD_DEL_A", "0.995", ".", "0.995", "0.3",
                  "1000", "40", "0.5", "nfe", "400", "1", "1"),
        "DUP_1": ("matched", "gnomAD_DUP_D", "0.9877", ".", "0.9877",
                  "0.01", "1200", "1", "0.03", "sas", "70", "1", "1"),
        "INS_1": ("matched", "gnomAD_INS_F", ".", "200", "0.9667", "0.05",
                  "1000", "2", "0.08", "amr", "90", "1", "2"),
        "DEL_2": ("matched_filtered_only", "gnomAD_DEL_B", "1", ".", "1",
                  "0.01", "900", "0", "0.02", "afr", "100", "1", "1"),
        "DEL_3": ("no_match",) + (".",) * 10 + ("0", "1"),
        "INS_2": ("no_match",) + (".",) * 10 + ("0", "1"),
        "INV_1": ("no_match",) + (".",) * 10 + ("0", "0"),
    }
    cols = ["gnomad_sv_status", "gnomad_sv_site", "gnomad_sv_overlap",
            "gnomad_sv_distance", "gnomad_sv_size_similarity",
            "gnomad_sv_af", "gnomad_sv_an", "gnomad_sv_homozygotes",
            "gnomad_sv_grpmax_af", "gnomad_sv_grpmax_group",
            "gnomad_sv_grpmax_an", "gnomad_sv_same_allele_sites",
            "gnomad_sv_candidate_sites"]
    for vid, values in want.items():
        assert tuple(got[vid][c] for c in cols) == values, \
            (vid, [got[vid][c] for c in cols])
        assert got[vid]["annotsv_status"] == "annotated"
        assert got[vid]["gnomad_sv_candidates_cut"] == "no"
    assert got["DEL_2"]["gnomad_sv_filter"] == "HIGH_NCR"
    assert got["DEL_2"]["gnomad_sv_site_type"] == "DEL:ME:LINE1"
    for vid, status in (("BND_1", "not_sent_type"),
                        ("SNV_1", "not_sent_type"),
                        ("DEL_SMALL", "not_sent_under_min_size")):
        r = got[vid]
        assert (r["annotsv_status"], r["gnomad_sv_status"]) == \
            (status, "not_assessed"), r
        assert r["annotsv_acmg_class"] == r["gnomad_sv_af"] == ".", r
    assert (got["DEL_1"]["cohort_people_called"],
            got["DEL_1"]["cohort_people_with_record"]) == ("127", "12")
    assert got["BND_1"]["cohort_people_with_record"] == "2"
    c = {r["item"]: r["value"] for r in vcf_counts}
    assert c["written:deletion"] == "3" and \
        c["left_out_under_min_size:deletion"] == "1", c
    assert c["left_out:translocation"] == "1" and c["left_out:SNV"] == "1"


def check(outdir):
    vcf = [l.rstrip("\n").split("\t") for l in open(os.path.join(
        outdir, "Made_Up_AnnotSV_Input.vcf")) if not l.startswith("#")]
    assert [(r[2], r[4]) for r in vcf] == [
        ("DEL_1", "<DEL>"), ("DUP_1", "<DUP>"), ("INS_1", "<INS>"),
        ("INV_1", "<INV>"), ("DEL_2", "<DEL>"), ("DEL_3", "<DEL>"),
        ("INS_2", "<INS>")], vcf
    assert vcf[0][7] == "SVTYPE=DEL;END=3000;SVLEN=-2000;CIPOS=-10,10", vcf[0]
    assert vcf[2][7] == "SVTYPE=INS;END=12000;SVLEN=300", vcf[2]
    assert all(r[8:] == ["GT", "0/1"] for r in vcf)
    check_user_files(os.path.join(outdir, "gnomAD_SV_User_Files"), rows(
        os.path.join(outdir, "gnomAD_SV_User_Files_Counts.tsv")))
    check_collected(
        rows(os.path.join(outdir, "Made_Up_AnnotSV_Collected.tsv")),
        rows(os.path.join(outdir, "Made_Up_AnnotSV_Input_Counts.tsv")))
    print("AnnotSV outputs: OK")


def run(*cmd):
    subprocess.run([sys.executable, "-B"] + list(cmd), check=True,
                   stdout=subprocess.DEVNULL)


def step(*cmd):
    subprocess.run([JUDGE] + list(cmd), check=True,
                   stdout=subprocess.DEVNULL)


def check_joins(tmp, coll):
    names = open(coll).readline().rstrip("\n").split("\t")

    def one_row(path, vid, **values):
        with open(path, "w") as out:
            out.write("\t".join(names) + "\n")
            vals = dict(zip(names, ["."] * len(names)))
            vals.update(variant_id=vid, **values)
            out.write("\t".join(vals[n] for n in names) + "\n")

    picked = dict(annotsv_acmg_class="4", annotsv_ranking_score="0.95",
                  annotsv_ranking_criteria="2A (cf P_loss_source)",
                  annotsv_2a_basis="clingen_curated",
                  annotsv_status="annotated", gnomad_sv_status="matched",
                  gnomad_sv_af="0.07", gnomad_sv_grpmax_an="400",
                  cohort_people_with_record="9")
    # the criteria table
    crit = os.path.join(tmp, "criteria")
    run(os.path.join(HERE, "test_acmg_criteria.py"), "--write-fixture",
        crit)
    concepts = os.path.join(crit, "Made_Up_Concepts.tsv")
    first = rows(concepts)[0]["variant_id"]
    mine = os.path.join(tmp, "one.tsv")
    one_row(mine, first, **picked)
    base = ["acmg-criteria", "--concepts", concepts,
            "--gene-gate", os.path.join(crit, "gate.tsv"),
            "--exon-af", os.path.join(crit, "exon_af.tsv.gz"),
            "--repeats", os.path.join(crit, "repeats.bed.gz")]
    plain, joined = os.path.join(tmp, "p.tsv"), os.path.join(tmp, "j.tsv")
    step(*(base + ["--out", plain, "--counts", plain + ".c"]))
    step(*(base + ["--annotsv", mine, "--out", joined, "--counts",
                   joined + ".c"]))
    p, j = rows(plain), rows(joined)
    assert len(p) == len(j)
    for a, b in zip(p, j):
        assert all(a[k] == b[k] for k in a), "criteria changed"
        mine_row = b["variant_id"] == first
        for k in ("annotsv_acmg_class", "gnomad_sv_status", "gnomad_sv_af",
                  "gnomad_sv_grpmax_an", "cohort_people_with_record"):
            assert b[k] == (picked[k] if mine_row else "."), (k, b)
    # the concept table
    join = os.path.join(tmp, "join")
    run(os.path.join(HERE, "test_join_concepts.py"), "--write-fixture",
        join)
    nmd = os.path.join(join, "Join_Test.tsv")
    vid = rows(nmd)[0]["variant_id"]
    one_row(mine, vid, **picked)
    base = ["join-concepts", "--nmd-table", nmd,
            "--nirvana-rows",
            os.path.join(join, "Join_Test_Nirvana_Rows.tsv.gz"),
            "--domain-lookup",
            os.path.join(join, "Join_Test_Domain_Lookup.tsv"),
            "--expression-lookup",
            os.path.join(join, "Join_Test_Expression_Lookup.tsv")]
    step(*(base + ["--out", plain, "--counts", plain + ".c"]))
    step(*(base + ["--annotsv", mine, "--out", joined, "--counts",
                   joined + ".c"]))
    p, j = rows(plain), rows(joined)
    assert len(p) == len(j) and list(j[0])[-1] == "note"
    for a, b in zip(p, j):
        assert all(a[k] == b[k] for k in a), "concepts changed"
        assert b["gnomad_sv_af"] == ("0.07" if b["variant_id"] == vid
                                     else "."), b
    c = {r["item"]: r["value"] for r in rows(joined + ".c")}
    assert "population:matched" in c, c


def unit():
    with tempfile.TemporaryDirectory() as tmp:
        write_fixture(tmp)
        rec = os.path.join(tmp, "Made_Up_Nirvana_Records.tsv")
        vcf, vcounts = os.path.join(tmp, "in.vcf"), os.path.join(tmp, "c.tsv")
        step("annotsv-input", "--records", rec, "--out", vcf, "--counts",
             vcounts)
        ann = os.path.join(tmp, "ann")
        users = os.path.join(ann, "Annotations_Human", "Users", "GRCh38")
        ucounts = os.path.join(tmp, "u.tsv")
        step("gnomad-sv-files", "--bed",
             os.path.join(tmp, "gnomad_sites.bed"), "--header",
             os.path.join(tmp, "gnomad_sites.header.tsv"), "--out-dir",
             users, "--counts", ucounts)
        check_user_files(users, rows(ucounts))
        table = os.path.join(tmp, "annotsv.tsv")
        subprocess.run([os.path.join(tmp, "annotsv_env", "bin", "AnnotSV"),
                        "-SVinputFile", vcf, "-outputFile", table,
                        "-annotationsDir", ann, "-overlap", "80",
                        "-reciprocal", "1"], check=True)
        coll = os.path.join(tmp, "collected.tsv")
        step("annotsv-collect", "--annotsv", table, "--records", rec,
             "--out", coll, "--counts", os.path.join(tmp, "cc.tsv"))
        check_collected(rows(coll), rows(vcounts))
        # without --records, and without the user files: AnnotSV's records
        # only, population not assessed
        bare = os.path.join(tmp, "bare.tsv")
        subprocess.run([os.path.join(tmp, "annotsv_env", "bin", "AnnotSV"),
                        "-SVinputFile", vcf, "-outputFile", bare],
                       check=True)
        coll2 = os.path.join(tmp, "collected2.tsv")
        step("annotsv-collect", "--annotsv", bare, "--out", coll2,
             "--counts", os.path.join(tmp, "cc2.tsv"))
        got = rows(coll2)
        assert len(got) == 7 and all(
            r["gnomad_sv_status"] == "not_assessed" and
            r["annotsv_status"] == "annotated" and
            r["cohort_people_called"] == "." for r in got), got[0]
        check_joins(tmp, coll)
    print("AnnotSV unit checks: OK")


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
        unit()


if __name__ == "__main__":
    main()
