#!/usr/bin/env python3
"""Collect AnnotSV's per-record results: copy-number scoring and history.

Reads AnnotSV's output table (full-mode lines, one per record; the VCF ID
column carries our variant_id) and writes one row per record:

  scoring             AnnotSV's ACMG class, ranking score and criteria
                      (ClinGen/ACMG copy-number points, deletions and
                      duplications only), and what triggered criterion 2A
  history by allele   pathogenic entries wholly inside the record (P_*),
                      pathogenic entries partly overlapped (po_P_*, with
                      the share covered), benign entries wholly containing
                      the record (B_*, with their highest allele frequency)
  history by impact   pathogenic ClinVar small variants inside the record
                      (P_snvindel_nb, P_snvindel_phen)

AnnotSV awards 2A whenever any pathogenic loss (or gain) entry lies wholly
inside the record. Its sources are ClinGen's curated regions and genes
(HI3, TS3), ClinVar variants (CLN, and dbVar copies of ClinVar), and OMIM
disease-gene spans (morbid). `annotsv_2a_basis` names the kinds present,
because the ClinGen/ACMG guideline means curated regions only.
"""
import argparse
import sys

EMPTY = "."
KIND = {"HI3": "clingen_curated", "TS3": "clingen_curated",
        "CLN": "clinvar_variant", "dbVar": "clinvar_variant",
        "morbid": "omim_disease_gene"}
OWN = {"DEL": "loss", "DUP": "gain", "INS": "ins", "INV": "inv"}
PASS = ["SV_type", "Gene_name", "Gene_count", "ACMG_class",
        "AnnotSV_ranking_score", "AnnotSV_ranking_criteria",
        "P_snvindel_nb", "P_snvindel_phen"]
OUT = ["variant_id", "annotsv_sv_type", "annotsv_genes",
       "annotsv_gene_count", "annotsv_acmg_class",
       "annotsv_ranking_score", "annotsv_ranking_criteria",
       "annotsv_2a_basis",
       "annotsv_pathogenic_inside_sources",
       "annotsv_pathogenic_inside_count",
       "annotsv_pathogenic_partial_sources",
       "annotsv_pathogenic_partial_percent",
       "annotsv_benign_containing_sources",
       "annotsv_benign_containing_af_max",
       "annotsv_pathogenic_small_variants_inside",
       "annotsv_pathogenic_small_variant_phenotypes"]


def kinds(sources):
    found = set()
    for s in sources.split(";"):
        s = s.strip()
        if s:
            found.add(KIND.get(s.split(":")[0], "other"))
    return ";".join(sorted(found)) or EMPTY


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--annotsv", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--counts", required=True)
    args = parser.parse_args()
    counts = {}
    seen = set()
    with open(args.annotsv) as handle, open(args.out, "w") as out:
        names = handle.readline().rstrip("\n").split("\t")
        ix = {n: i for i, n in enumerate(names)}
        for need in ["ID", "Annotation_mode"] + PASS:
            if need not in ix:
                sys.exit("%s lacks column %s" % (args.annotsv, need))
        out.write("\t".join(OUT) + "\n")
        for line in handle:
            f = line.rstrip("\n").split("\t")
            g = lambda n: (f[ix[n]] if n in ix and ix[n] < len(f) else "") \
                or EMPTY
            if g("Annotation_mode") != "full":
                continue
            vid = g("ID")
            if vid in seen:
                sys.exit("record %s has two full-mode lines" % vid)
            seen.add(vid)
            own = OWN.get(g("SV_type"), "")
            p_src = g("P_%s_source" % own) if own != "inv" else EMPTY
            po_src = g("po_P_%s_source" % own) if own in ("loss", "gain") \
                else EMPTY
            po_pct = g("po_P_%s_percent" % own) if own in ("loss", "gain") \
                else EMPTY
            b_src = g("B_%s_source" % own) if own else EMPTY
            b_af = g("B_%s_AFmax" % own) if own else EMPTY
            crit = g("AnnotSV_ranking_criteria")
            basis = kinds(p_src) if "2A" in crit and p_src != EMPTY \
                else EMPTY
            n_inside = 0 if p_src == EMPTY else len(
                [s for s in p_src.split(";") if s.strip()])
            out.write("\t".join([
                vid, g("SV_type"), g("Gene_name"), g("Gene_count"),
                g("ACMG_class"), g("AnnotSV_ranking_score"), crit, basis,
                p_src, str(n_inside), po_src, po_pct, b_src, b_af,
                g("P_snvindel_nb"), g("P_snvindel_phen")]) + "\n")
            for k in ("rows", "class:%s" % g("ACMG_class"),
                      "2a_basis:%s" % basis):
                counts[k] = counts.get(k, 0) + 1
            if n_inside:
                counts["with_pathogenic_inside"] = \
                    counts.get("with_pathogenic_inside", 0) + 1
    with open(args.counts, "w") as out:
        out.write("item\tvalue\n")
        for k in sorted(counts):
            out.write("%s\t%d\n" % (k, counts[k]))


if __name__ == "__main__":
    main()
