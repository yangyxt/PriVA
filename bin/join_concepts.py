#!/usr/bin/env python3
"""Join the concept columns into one row per record and transcript.

The nmd_projector table is the base: every one of its rows gives one
output row, in the same order. Joined to it:
  - the domain lookup and the expression lookup, which hold one row
    per nmd_projector row in the same order (checked line by line on
    record, variant_id and transcript_id);
  - the Nirvana reader's rows, by variant_id, chrom, pos and
    transcript_id. nmd_projector rows Nirvana does not list keep
    nirvana_row = no;
  - with --annotsv, the population frequency columns of the record from
    collect_annotsv.py (by variant_id): annotsv_status, AnnotSV's benign
    entries, the gnomAD-SV v4.1 same-allele site and the TruPath cohort
    counts. Records the table lacks get '.' and are counted.
"""
import argparse
import collections
import gzip
import sys

EMPTY = "."
KEY = ["record", "variant_id", "transcript_id"]
IDENTITY = ["record", "variant_id", "chrom", "pos", "end", "notation",
            "variant_class", "precision",
            "breakpoint_window_reaches_exon", "transcript_id",
            "gene_name", "strand"]
NMD_CONCEPTS = [
    "structure_method", "decay", "decay_rule", "frame", "stop_status",
    "start_codon", "ref_protein_length", "alt_protein_length",
    "protein_position", "protein_truncated_fraction",
    "exons_affected", "exons_affected_count",
    "exons_skipped_splice_site", "ref_exon_count", "stop_exon",
]
POPULATION_COLUMNS = [
    "annotsv_status", "annotsv_benign_containing_sources",
    "annotsv_benign_containing_af_max",
    "gnomad_sv_status", "gnomad_sv_site", "gnomad_sv_site_type",
    "gnomad_sv_filter", "gnomad_sv_overlap", "gnomad_sv_distance",
    "gnomad_sv_size_similarity", "gnomad_sv_af", "gnomad_sv_ac",
    "gnomad_sv_an", "gnomad_sv_homozygotes", "gnomad_sv_grpmax_af",
    "gnomad_sv_grpmax_group", "gnomad_sv_grpmax_an",
    "gnomad_sv_same_allele_sites", "gnomad_sv_candidate_sites",
    "gnomad_sv_candidates_cut",
    "cohort_people_called", "cohort_people_with_record"]
NIRVANA = ["consequence", "impact", "exons", "introns",
           "protein_position", "is_canonical", "complete_overlap",
           "gene_fusion_count", "gene_fusion_in_frame"]


def open_text(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path)


def header_of(handle, path, needed):
    names = handle.readline().rstrip("\n").split("\t")
    index = {n: i for i, n in enumerate(names)}
    missing = [n for n in needed if n not in index]
    if missing:
        sys.exit("%s lacks column(s): %s" % (path, ", ".join(missing)))
    return names, index


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--nmd-table", required=True)
    parser.add_argument("--nirvana-rows", required=True)
    parser.add_argument("--domain-lookup", required=True)
    parser.add_argument("--expression-lookup", required=True)
    parser.add_argument("--annotsv", help="collect_annotsv.py table")
    parser.add_argument("--out", required=True)
    parser.add_argument("--counts", required=True)
    args = parser.parse_args()

    # Keys of the base table, so only matching Nirvana rows are held.
    wanted = set()
    with open_text(args.nmd_table) as handle:
        _, col = header_of(handle, args.nmd_table,
                           IDENTITY + NMD_CONCEPTS + ["note"])
        for line in handle:
            f = line.rstrip("\n").split("\t")
            wanted.add((f[col["variant_id"]], f[col["chrom"]],
                        f[col["pos"]], f[col["transcript_id"]]))

    nirvana = {}
    nirvana_total = nirvana_unmatched = nirvana_repeated = 0
    with open_text(args.nirvana_rows) as handle:
        _, ncol = header_of(handle, args.nirvana_rows,
                            ["variant_id", "chrom", "pos",
                             "transcript_id"] + NIRVANA)
        for line in handle:
            f = line.rstrip("\n").split("\t")
            nirvana_total += 1
            key = (f[ncol["variant_id"]], f[ncol["chrom"]],
                   f[ncol["pos"]], f[ncol["transcript_id"]])
            if key not in wanted:
                nirvana_unmatched += 1
                continue
            if key in nirvana:
                nirvana_repeated += 1
                continue
            nirvana[key] = [f[ncol[n]] for n in NIRVANA]
    if nirvana_repeated:
        sys.exit("%d Nirvana rows repeat a key; the join needs the "
                 "key to be unique" % nirvana_repeated)

    population = {}
    if args.annotsv:
        with open_text(args.annotsv) as handle:
            _, acol = header_of(handle, args.annotsv,
                                ["variant_id"] + POPULATION_COLUMNS)
            for line in handle:
                f = line.rstrip("\n").split("\t")
                population[f[acol["variant_id"]]] = [
                    f[acol[n]] for n in POPULATION_COLUMNS]
    pop_names = POPULATION_COLUMNS if args.annotsv else []

    counts = collections.Counter()
    with open_text(args.nmd_table) as nmd, \
            open_text(args.domain_lookup) as dom, \
            open_text(args.expression_lookup) as exp, \
            open(args.out, "w") as out:
        _, col = header_of(nmd, args.nmd_table, IDENTITY)
        dom_names, dcol = header_of(dom, args.domain_lookup,
                                    KEY + ["domain_lookup_status"])
        exp_names, ecol = header_of(exp, args.expression_lookup,
                                    KEY + ["expression_lookup_status"])
        dom_extra = [n for n in dom_names if n not in KEY]
        exp_extra = [n for n in exp_names if n not in KEY]
        out.write("\t".join(
            IDENTITY + ["nirvana_row"]
            + ["nirvana_" + n for n in NIRVANA] + NMD_CONCEPTS
            + dom_extra + exp_extra + pop_names + ["note"]) + "\n")
        number = 1
        for line in nmd:
            number += 1
            f = line.rstrip("\n").split("\t")
            d = dom.readline().rstrip("\n").split("\t")
            e = exp.readline().rstrip("\n").split("\t")
            key3 = [f[col[n]] for n in KEY]
            for name, other, ocol in (("domain lookup", d, dcol),
                                      ("expression lookup", e, ecol)):
                if len(other) < 3 or \
                        [other[ocol[n]] for n in KEY] != key3:
                    sys.exit("line %d of the %s does not belong to "
                             "the same row as the nmd_projector "
                             "table" % (number, name))
            key = (f[col["variant_id"]], f[col["chrom"]],
                   f[col["pos"]], f[col["transcript_id"]])
            listed = nirvana.get(key)
            pop = []
            if args.annotsv:
                pop = population.get(f[col["variant_id"]])
                counts["population:" + (pop[POPULATION_COLUMNS.index(
                    "gnomad_sv_status")] if pop else "no_annotsv_row")] += 1
                pop = pop or [EMPTY] * len(POPULATION_COLUMNS)
            out.write("\t".join(
                [f[col[n]] for n in IDENTITY]
                + (["yes"] + listed if listed
                   else ["no"] + [EMPTY] * len(NIRVANA))
                + [f[col[n]] for n in NMD_CONCEPTS]
                + [d[dcol[n]] for n in dom_extra]
                + [e[ecol[n]] for n in exp_extra]
                + pop + [f[col["note"]]]) + "\n")
            counts["rows"] += 1
            counts["nirvana_row:" + ("yes" if listed else "no")] += 1
            counts["decay:" + f[col["decay"]]] += 1
            counts["domain_lookup_status:"
                   + d[dcol["domain_lookup_status"]]] += 1
            counts["expression_lookup_status:"
                   + e[ecol["expression_lookup_status"]]] += 1
            if "functional_domain_hit" in dcol:
                counts["decay_and_functional_domain_hit:%s,%s" % (
                    f[col["decay"]],
                    d[dcol["functional_domain_hit"]])] += 1
        if dom.readline() or exp.readline():
            sys.exit("a lookup table has more rows than the "
                     "nmd_projector table")

    with open(args.counts, "w") as out:
        out.write("item\tvalue\n")
        for name in sorted(counts):
            out.write("%s\t%d\n" % (name, counts[name]))
        out.write("nirvana_rows_read\t%d\n" % nirvana_total)
        out.write("nirvana_rows_without_an_nmd_projector_row\t%d\n"
                  % nirvana_unmatched)


if __name__ == "__main__":
    main()
