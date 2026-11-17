#!/usr/bin/env python3
"""Made-up inputs and checks for the AnnotSV steps.

--write-fixture DIR  writes a record table and a stand-in AnnotSV (a small
                     shell script in DIR/annotsv_env/bin that answers with
                     AnnotSV's output columns), so the Nextflow tasks can be
                     run without the real AnnotSV and its annotations
--check OUTDIR       checks the Nextflow outputs made from them
(no option)          unit checks: the VCF writer, the collector, and the
                     join of the collected table into acmg_criteria.py
"""
import argparse
import csv
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(os.path.dirname(HERE), "bin")

RECORD_COLUMNS = ["variant_id", "chrom", "pos", "end", "variant_type",
                  "sv_length", "ref_length", "alt_length", "ci_pos",
                  "ci_end", "mate_chrom", "mate_pos"]
RECORDS = [
    ["DEL_1", "chr1", "1000", "3000", "deletion", "-2000", "2001", "1",
     "-10,10", ".", ".", "."],
    ["DUP_1", "chr1", "5000", "9000", "tandem_duplication", "4000", "1",
     "12", ".", ".", ".", "."],
    ["INS_1", "chr1", "12000", "12000", "insertion", "300", "1", "301",
     ".", ".", ".", "."],
    ["INV_1", "chr1", "20000", "30000", "inversion", "10000", "1", "12",
     ".", ".", ".", "."],
    ["BND_1", "chr1", "40000", "40000", "translocation", ".", "1", "12",
     ".", ".", "chr2", "100"],
    ["DEL_SMALL", "chr1", "50000", "50010", "deletion", "-10", "11", "1",
     ".", ".", ".", "."],
    ["SNV_1", "chr1", "60000", "60000", "SNV", ".", "1", "1", ".", ".",
     ".", "."],
]
# What the stand-in AnnotSV answers for each SV type (AnnotSV's columns).
STAND_IN = r'''#!/usr/bin/env bash
set -euo pipefail
while [ $# -gt 0 ]; do
    case "$1" in
        -SVinputFile) in="$2"; shift 2 ;;
        -outputFile) out="$2"; shift 2 ;;
        *) shift ;;
    esac
done
awk -F'\t' -v OFS='\t' '
BEGIN {
    print "AnnotSV_ID","SV_chrom","SV_start","SV_end","SV_length","SV_type","ID","Annotation_mode","Gene_name","Gene_count","P_gain_source","P_loss_source","P_ins_source","po_P_gain_source","po_P_gain_percent","po_P_loss_source","po_P_loss_percent","P_snvindel_nb","P_snvindel_phen","B_gain_source","B_gain_AFmax","B_loss_source","B_loss_AFmax","B_ins_source","B_ins_AFmax","B_inv_source","B_inv_AFmax","ACMG_class","AnnotSV_ranking_score","AnnotSV_ranking_criteria"
}
/^#/ { next }
{
    match($8, /SVTYPE=[A-Z]+/); t = substr($8, RSTART + 7, RLENGTH - 7)
    pg=""; pl=""; pi=""; snv=""; bg=""; bga=""; bi=""; cls="NA"; sc=""; cr=""
    if (t == "DEL") { pl="HI3:ISCA-1;CLN:12345"; snv="3"; cls="5"; sc="1.0"; cr="1A (cf Gene_count, RE_gene, +0.00);2A (cf P_loss_source, +1.00)" }
    if (t == "DUP") { bg="gnomAD:DUP_1"; bga="0.2"; cls="1"; sc="-1.0"; cr="2F/4O (cf B_gain_source, -1.00)" }
    if (t == "INS") { pi="CLN:999" }
    if (t == "INV") { bi="DGV:1" }
    id = $1 "_" $2 "_" t "_1"
    print id,$1,$2,"0","0",t,$3,"full","GENEA","1",pg,pl,pi,"","","","",snv,"",bg,bga,"","","","",bi,"",cls,sc,cr
    print id,$1,$2,"0","0",t,$3,"split","GENEA","1","","","","","","","","","","","","","","","","","","","",""
}' "$in" > "$out"
'''


def write_fixture(d):
    os.makedirs(os.path.join(d, "annotsv_env", "bin"), exist_ok=True)
    os.makedirs(os.path.join(d, "annotsv_env", "share", "AnnotSV"),
                exist_ok=True)
    with open(os.path.join(d, "Made_Up_Nirvana_Records.tsv"), "w") as out:
        out.write("\t".join(RECORD_COLUMNS) + "\n")
        for row in RECORDS:
            out.write("\t".join(row) + "\n")
    tool = os.path.join(d, "annotsv_env", "bin", "AnnotSV")
    with open(tool, "w") as out:
        out.write(STAND_IN)
    os.chmod(tool, 0o755)


def rows(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def check_collected(collected, vcf_counts):
    got = {r["variant_id"]: r for r in collected}
    assert sorted(got) == ["DEL_1", "DUP_1", "INS_1", "INV_1"], sorted(got)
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
    c = {r["item"]: r["value"] for r in vcf_counts}
    assert c["written:deletion"] == "1" and \
        c["left_out_under_min_size:deletion"] == "1", c
    assert c["left_out:translocation"] == "1" and c["left_out:SNV"] == "1"


def check(outdir):
    vcf = [l.rstrip("\n").split("\t") for l in open(os.path.join(
        outdir, "Made_Up_AnnotSV_Input.vcf")) if not l.startswith("#")]
    assert [(r[2], r[4]) for r in vcf] == [
        ("DEL_1", "<DEL>"), ("DUP_1", "<DUP>"), ("INS_1", "<INS>"),
        ("INV_1", "<INV>")], vcf
    assert vcf[0][7] == "SVTYPE=DEL;END=3000;SVLEN=-2000;CIPOS=-10,10", vcf[0]
    assert vcf[2][7] == "SVTYPE=INS;END=12000;SVLEN=300", vcf[2]
    assert all(r[8:] == ["GT", "0/1"] for r in vcf)
    check_collected(
        rows(os.path.join(outdir, "Made_Up_AnnotSV_Collected.tsv")),
        rows(os.path.join(outdir, "Made_Up_AnnotSV_Input_Counts.tsv")))
    print("AnnotSV outputs: OK")


def unit():
    with tempfile.TemporaryDirectory() as tmp:
        write_fixture(tmp)
        rec = os.path.join(tmp, "Made_Up_Nirvana_Records.tsv")
        vcf, vcounts = os.path.join(tmp, "in.vcf"), os.path.join(tmp, "c.tsv")
        subprocess.run([sys.executable, os.path.join(BIN,
                        "records_to_annotsv_vcf.py"), "--records", rec,
                        "--out", vcf, "--counts", vcounts], check=True)
        table = os.path.join(tmp, "annotsv.tsv")
        subprocess.run([os.path.join(tmp, "annotsv_env", "bin", "AnnotSV"),
                        "-SVinputFile", vcf, "-outputFile", table],
                       check=True)
        coll = os.path.join(tmp, "collected.tsv")
        subprocess.run([sys.executable, os.path.join(BIN,
                        "collect_annotsv.py"), "--annotsv", table, "--out",
                        coll, "--counts", os.path.join(tmp, "cc.tsv")],
                       check=True)
        check_collected(rows(coll), rows(vcounts))
        # join into the criteria table: the made-up criteria fixture
        crit = os.path.join(tmp, "criteria")
        subprocess.run([sys.executable, "-B", os.path.join(
            HERE, "test_acmg_criteria.py"), "--write-fixture", crit],
            check=True, stdout=subprocess.DEVNULL)
        concepts = os.path.join(crit, "Made_Up_Concepts.tsv")
        first = rows(concepts)[0]["variant_id"]
        mine = os.path.join(tmp, "one.tsv")
        names = open(coll).readline().rstrip("\n").split("\t")
        with open(mine, "w") as out:
            out.write("\t".join(names) + "\n")
            vals = dict(zip(names, ["."] * len(names)))
            vals.update(variant_id=first, annotsv_acmg_class="4",
                        annotsv_ranking_score="0.95",
                        annotsv_ranking_criteria="2A (cf P_loss_source)",
                        annotsv_2a_basis="clingen_curated")
            out.write("\t".join(vals[n] for n in names) + "\n")
        base = [sys.executable, os.path.join(BIN, "acmg_criteria.py"),
                "--concepts", concepts,
                "--gene-gate", os.path.join(crit, "gate.tsv"),
                "--exon-af", os.path.join(crit, "exon_af.tsv.gz"),
                "--repeats", os.path.join(crit, "repeats.bed.gz")]
        plain, joined = os.path.join(tmp, "p.tsv"), os.path.join(tmp, "j.tsv")
        subprocess.run(base + ["--out", plain, "--counts", plain + ".c"],
                       check=True)
        subprocess.run(base + ["--annotsv", mine, "--out", joined,
                               "--counts", joined + ".c"], check=True)
        p, j = rows(plain), rows(joined)
        assert len(p) == len(j)
        for a, b in zip(p, j):
            assert all(a[k] == b[k] for k in a), "criteria changed"
            want = "4" if b["variant_id"] == first else "."
            assert b["annotsv_acmg_class"] == want, b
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
