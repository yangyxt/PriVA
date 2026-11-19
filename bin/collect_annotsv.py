#!/usr/bin/env python3
"""Collect AnnotSV's per-record results: scoring, history, population.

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
  population          the benign layer (the B_* columns above: entries of
                      1% or more, the -benignAF default, wholly containing
                      the record), and the gnomAD-SV v4.1 sites AnnotSV
                      reports through the user files of
                      build_gnomad_sv_user_files.py, judged here with the
                      same-allele rule of history_matcher (the revised
                      TruVari rule): same type; deletions, duplications and
                      inversions share at least --min-overlap of the longer
                      length and their lengths are within
                      --min-size-similarity (shorter / longer); insertions
                      lie within --insertion-distance bases and their
                      inserted lengths are within --min-size-similarity.
                      The best same-allele site gives the frequency, allele
                      count and number, homozygote count, and the highest
                      ancestry-group frequency with that group's allele
                      number; a site gnomAD itself filtered counts only
                      when no PASS site matches (matched_filtered_only).

gnomad_sv_status: matched, matched_filtered_only, no_match, or
not_assessed (the record was not sent to AnnotSV, the gnomAD user files
were not given, or AnnotSV cut the candidate list at 50 sites and none
of the kept ones matched; gnomad_sv_candidates_cut says which).

With --records (the Nirvana reader's record table) every record gets a
row, in that table's order. Records not sent to AnnotSV (breakends and
other types, records under --min-size bases: the rule of
records_to_annotsv_vcf.py) say so in annotsv_status. The table's cohort
columns are carried over.

AnnotSV awards 2A whenever any pathogenic loss (or gain) entry lies wholly
inside the record. Its sources are ClinGen's curated regions and genes
(HI3, TS3), ClinVar variants (CLN, and dbVar copies of ClinVar), and OMIM
disease-gene spans (morbid). `annotsv_2a_basis` names the kinds present,
because the ClinGen/ACMG guideline means curated regions only.
"""
import argparse
import collections
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from records_to_annotsv_vcf import decide, open_text  # noqa: E402

EMPTY = "."
KIND = {"HI3": "clingen_curated", "TS3": "clingen_curated",
        "CLN": "clinvar_variant", "dbVar": "clinvar_variant",
        "morbid": "omim_disease_gene"}
OWN = {"DEL": "loss", "DUP": "gain", "INS": "ins", "INV": "inv"}
PASS = ["SV_type", "Gene_name", "Gene_count", "ACMG_class",
        "AnnotSV_ranking_score", "AnnotSV_ranking_criteria",
        "P_snvindel_nb", "P_snvindel_phen"]
SCORING_AND_HISTORY = [
    "annotsv_sv_type", "annotsv_genes", "annotsv_gene_count",
    "annotsv_acmg_class", "annotsv_ranking_score",
    "annotsv_ranking_criteria", "annotsv_2a_basis",
    "annotsv_pathogenic_inside_sources", "annotsv_pathogenic_inside_count",
    "annotsv_pathogenic_partial_sources",
    "annotsv_pathogenic_partial_percent",
    "annotsv_benign_containing_sources", "annotsv_benign_containing_af_max",
    "annotsv_pathogenic_small_variants_inside",
    "annotsv_pathogenic_small_variant_phenotypes"]
GNOMAD = [
    "gnomad_sv_status", "gnomad_sv_site", "gnomad_sv_site_type",
    "gnomad_sv_filter", "gnomad_sv_overlap", "gnomad_sv_distance",
    "gnomad_sv_size_similarity", "gnomad_sv_af", "gnomad_sv_ac",
    "gnomad_sv_an", "gnomad_sv_homozygotes", "gnomad_sv_grpmax_af",
    "gnomad_sv_grpmax_group", "gnomad_sv_grpmax_an",
    "gnomad_sv_same_allele_sites", "gnomad_sv_candidate_sites",
    "gnomad_sv_candidates_cut"]
COHORT = ["cohort_people_called", "cohort_people_with_record"]
OUT = ["variant_id"] + SCORING_AND_HISTORY + ["annotsv_status"] + GNOMAD \
    + COHORT
SITE = ["site", "type", "start", "end", "svlen", "an", "ac", "af",
        "homozygotes", "grpmax_af", "grpmax_group", "grpmax_an", "filter"]
NOT_SENT = {"left_out": "not_sent_type",
            "left_out_under_min_size": "not_sent_under_min_size",
            "written": "missing_from_annotsv_output"}


def kinds(sources):
    found = set()
    for s in sources.split(";"):
        s = s.strip()
        if s:
            found.add(KIND.get(s.split(":")[0], "other"))
    return ";".join(sorted(found)) or EMPTY


def to_int(text):
    try:
        return int(float(text))
    except (TypeError, ValueError):
        return None


def number(text):
    try:
        return float(text)
    except (TypeError, ValueError):
        return 0.0


def fmt(value):
    return EMPTY if value is None else ("%.4f" % value).rstrip("0") \
        .rstrip(".") if isinstance(value, float) else str(value)


def parse_sites(text):
    """The packed sites of one AnnotSV user column, and whether AnnotSV
    cut the list (it keeps 51 values and adds '...')."""
    sites, cut = [], False
    for part in (text or "").split(";"):
        part = part.strip()
        if not part or part == EMPTY:
            continue
        if part == "...":
            cut = True
            continue
        values = part.split("|")
        if len(values) != len(SITE):
            sys.exit("a gnomAD site has %d fields, expected %d: %s"
                     % (len(values), len(SITE), part[:80]))
        sites.append(dict(zip(SITE, values)))
    return sites, cut


def judge(sv, q_start, q_end, q_len, site, rule):
    """(same allele?, mutual overlap, insertion distance, size similarity).

    Record and site in one convention: the site's BED start + 1 is its VCF
    position, compared with AnnotSV's SV_start (the record's VCF POS).
    """
    s = (to_int(site["start"]) or 0) + 1
    e = to_int(site["end"]) or s
    if sv == "INS":
        d = abs(q_start - s)
        e_len = abs(to_int(site["svlen"]) or 0)
        if e_len == 0 or q_len == 0:
            # an unknown length never resembles a known one (TruVari)
            return False, None, d, None
        r = min(q_len, e_len) / max(q_len, e_len)
        return d <= rule.insertion_distance and \
            r >= rule.min_size_similarity, None, d, r
    ov = max(0, min(q_end, e) - max(q_start, s))
    ql, el = max(q_end - q_start, 1), max(e - s, 1)
    mutual = ov / max(ql, el)
    r = min(ql, el) / max(ql, el)
    return mutual >= rule.min_overlap and \
        r >= rule.min_size_similarity, mutual, None, r


def gnomad_columns(sv, g, ix, prefix, rule, counts):
    column = "%s_%s_sites" % (prefix, sv)
    if column not in ix:
        counts["gnomad_sv_columns_absent"] += 1
        return ["not_assessed"] + [EMPTY] * (len(GNOMAD) - 1)
    sites, cut = parse_sites(g(column))
    q_start = to_int(g("SV_start")) or 0
    q_end = to_int(g("SV_end")) or q_start
    q_len = abs(to_int(g("SV_length")) or 0)
    judged = []
    for site in sites:
        same, ov, d, r = judge(sv, q_start, q_end, q_len, site, rule)
        if same:
            judged.append((site, ov, d, r))
    if judged:
        site, ov, d, r = max(judged, key=lambda x: (
            x[0]["filter"] == "PASS",
            x[1] if x[1] is not None else -(x[2] or 0),
            x[3] or 0.0, number(x[0]["af"])))
        status = "matched" if site["filter"] == "PASS" \
            else "matched_filtered_only"
        values = [status, site["site"], site["type"], site["filter"],
                  fmt(ov), fmt(d), fmt(r), site["af"], site["ac"],
                  site["an"], site["homozygotes"], site["grpmax_af"],
                  site["grpmax_group"], site["grpmax_an"]]
    else:
        status = "not_assessed" if cut else "no_match"
        values = [status] + [EMPTY] * 13
    counts["gnomad_sv_status:%s:%s" % (sv, status)] += 1
    if cut:
        counts["gnomad_sv_candidates_cut:%s" % sv] += 1
    return values + [str(len(judged)), str(len(sites)),
                     "yes" if cut else "no"]


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--annotsv", required=True)
    parser.add_argument("--records",
                        help="Nirvana reader record table: a row for every "
                        "record, and the cohort columns")
    parser.add_argument("--min-size", type=int, default=50,
                        help="as given to records_to_annotsv_vcf.py")
    parser.add_argument("--gnomad-prefix", default="gnomAD_SV_v4_1")
    parser.add_argument("--min-overlap", type=float, default=0.8)
    parser.add_argument("--min-size-similarity", type=float, default=0.95)
    parser.add_argument("--insertion-distance", type=int, default=500)
    parser.add_argument("--out", required=True)
    parser.add_argument("--counts", required=True)
    rule = parser.parse_args()
    args = rule
    counts = collections.Counter()
    annotated = collections.OrderedDict()
    with open_text(args.annotsv) as handle:
        names = handle.readline().rstrip("\n").split("\t")
        ix = {n: i for i, n in enumerate(names)}
        for need in ["ID", "Annotation_mode"] + PASS:
            if need not in ix:
                sys.exit("%s lacks column %s" % (args.annotsv, need))
        for line in handle:
            f = line.rstrip("\n").split("\t")
            g = lambda n: (f[ix[n]] if n in ix and ix[n] < len(f) else "") \
                or EMPTY
            if g("Annotation_mode") != "full":
                continue
            vid = g("ID")
            if vid in annotated:
                sys.exit("record %s has two full-mode lines" % vid)
            sv = g("SV_type")
            own = OWN.get(sv, "")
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
            gnomad = gnomad_columns(sv, g, ix, args.gnomad_prefix, rule,
                                    counts) if own else \
                ["not_assessed"] + [EMPTY] * (len(GNOMAD) - 1)
            annotated[vid] = [
                g("SV_type"), g("Gene_name"), g("Gene_count"),
                g("ACMG_class"), g("AnnotSV_ranking_score"), crit, basis,
                p_src, str(n_inside), po_src, po_pct, b_src, b_af,
                g("P_snvindel_nb"), g("P_snvindel_phen"), "annotated"] \
                + gnomad
            for k in ("rows", "class:%s" % g("ACMG_class"),
                      "2a_basis:%s" % basis,
                      "benign_entry:%s:%s" % (sv, "yes" if b_src != EMPTY
                                              else "no")):
                counts[k] += 1
            if n_inside:
                counts["with_pathogenic_inside"] += 1
    with open(args.out, "w") as out:
        out.write("\t".join(OUT) + "\n")
        if args.records:
            with open_text(args.records) as handle:
                rnames = handle.readline().rstrip("\n").split("\t")
                rix = {n: i for i, n in enumerate(rnames)}
                get = lambda f, n: f[rix[n]] if n in rix and \
                    rix[n] < len(f) else EMPTY
                for line in handle:
                    f = line.rstrip("\n").split("\t")
                    vid = get(f, "variant_id")
                    cohort = [get(f, n) for n in COHORT]
                    values = annotated.pop(vid, None)
                    if values is None:
                        key = decide(get, f, args.min_size)[0]
                        status = NOT_SENT[key.split(":")[0]]
                        values = [EMPTY] * len(SCORING_AND_HISTORY) + \
                            [status, "not_assessed"] + \
                            [EMPTY] * (len(GNOMAD) - 1)
                    counts["annotsv_status:%s" % values[
                        len(SCORING_AND_HISTORY)]] += 1
                    out.write("\t".join([vid] + values + cohort) + "\n")
            if annotated:
                counts["annotsv_lines_not_in_records"] += len(annotated)
        for vid, values in annotated.items():
            if not args.records:
                counts["annotsv_status:annotated"] += 1
            out.write("\t".join([vid] + values + [EMPTY, EMPTY]) + "\n")
    with open(args.counts, "w") as out:
        out.write("item\tvalue\n")
        for k in sorted(counts):
            out.write("%s\t%d\n" % (k, counts[k]))


if __name__ == "__main__":
    main()
