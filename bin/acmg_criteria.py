#!/usr/bin/env python3
"""Match ACMG criteria PVS1, PM4 and BP3 from the concept table.

The rules follow PriVA (scripts/acmg_pvs1_null_variant.py,
PVS1_criteria and span_functional_domains;
scripts/acmg_pm4_bp3_protein_length.py; scripts/acmg_consequence.py,
truncate_fraction). PriVA reads VEP's consequence terms; here the same
branches are entered from the concept columns:

  truncation        a new stop codon (decay expected or escapes):
                    PriVA's frameshift and stop_gained branch
  in_frame_deletion original stop kept, protein shorter:
                    PriVA's inframe_deletion branch
  in_frame_insertion original stop kept, protein longer (PM4, BP3)
  stop_lost         reading runs past the stop (PM4)
  no_protein_change nothing changes in the protein: criteria not met

Situations PriVA has no rule for are 'not_assessed', never 'not met':
a lost start codon (PriVA's rule needs a search for another start
codon, not built here), a whole transcript deleted, no stop codon
left, and rows nmd_projector could not assess.

Strength values as in PriVA: 4 PVS1, 3 PVS1_Strong, 2 PVS1_Moderate,
1 PVS1_Supporting, 0 not met. PM4 is 2 or 0, BP3 is 1 or 0.

With --annotsv (the table of collect_annotsv.py), AnnotSV's ClinGen/ACMG
copy-number scoring is added to every row of the record (user,
2026-11-16: "Yes, reuse it"): its class, score, criteria and what
triggered criterion 2A. It is reported beside PriVA's criteria, not mixed
into them. The same option adds the population frequency columns of the
record (user, 2026-11-16: benign layer plus gnomAD-SV v4.1 through
AnnotSV, the revised TruVari same-allele rule, TruPath cohort counts as
a separate column only): gnomad_sv_status and the best same-allele
site's frequencies, AnnotSV's benign entries, annotsv_status and the
cohort counts. PriVA's PM2, BA1, BS1 and BS2 are not matched here yet;
they are to use these columns with PriVA's own rules unchanged.
"""
import argparse
import bisect
import collections
import gzip
import re
import sys

EMPTY = "."
EXON_AF_THRESHOLD = 0.01     # PriVA exon_patho_af_threshold
TEN_PERCENT = 0.1
LARGE_BASES = 50
LABEL = {4: "PVS1", 3: "PVS1_Strong", 2: "PVS1_Moderate",
         1: "PVS1_Supporting", 0: "not_met"}
OUT_COLUMNS = [
    "record", "variant_id", "transcript_id", "gene_name",
    "effect_class", "lof_mechanism", "gate_sources",
    "functional_domain_hit", "priva_truncate_fraction",
    "exon_rare_pathogenic", "large_change", "in_repeat_region",
    "pvs1", "pvs1_label", "pvs1_reason", "pm4", "bp3",
    "criteria_basis",
]
ANNOTSV_COLUMNS = ["annotsv_acmg_class", "annotsv_ranking_score",
                   "annotsv_ranking_criteria", "annotsv_2a_basis"]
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
NEEDED = ["record", "variant_id", "chrom", "pos", "end",
          "transcript_id", "gene_name", "decay", "frame", "stop_status",
          "start_codon", "ref_protein_length", "alt_protein_length",
          "protein_position", "exons_affected", "ref_exon_count",
          "stop_exon", "functional_domain_hit", "domains_hit", "note"]
NO_CHANGE_NOTES = (
    "no exon or canonical splice-site change",
    "duplication inside an intron",
    "inversion inside an intron",
    "duplication with one end outside the transcript",
    "whole transcript duplicated",
    "whole transcript inverted",
)
WHOLE_DELETION_NOTES = ("whole transcript deleted",
                        "whole transcript replaced")


def open_text(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path)


def bare(chrom):
    chrom = chrom[3:] if chrom.lower().startswith("chr") else chrom
    return "MT" if chrom == "M" else chrom


def to_int(text):
    try:
        return int(text)
    except (TypeError, ValueError):
        return None


def effect_class(get):
    """Name the protein effect of a row from its concept columns."""
    decay, frame = get("decay"), get("frame")
    note = get("note")
    if get("start_codon") in ("lost", "lost_by_exon_skipping",
                              "changed"):
        return "start_codon_lost"
    if decay in ("expected", "escapes"):
        return "truncation"
    if decay == "not_assessed":
        return "not_assessed"
    if frame == "no_protein_change":
        return "no_protein_change"
    if frame == "in_frame_stop_lost":
        return "stop_lost"
    if get("stop_status") == "none":
        return "no_stop_codon_left"
    if frame == "in_frame" and get("stop_status") == "normal":
        ref_len = to_int(get("ref_protein_length"))
        alt_len = to_int(get("alt_protein_length"))
        if ref_len is None or alt_len is None:
            return "other"
        if alt_len < ref_len:
            return "in_frame_deletion"
        if alt_len > ref_len:
            return "in_frame_insertion"
        return "in_frame_same_length"
    if note.startswith(WHOLE_DELETION_NOTES):
        return "whole_transcript_deleted"
    if note.startswith(NO_CHANGE_NOTES):
        return "no_protein_change"
    return "other"


def priva_truncate_fraction(position, truncation):
    """PriVA's truncate_fraction from a Protein_position text."""
    m = re.fullmatch(r"(\d+)(?:-(\d+))?/(\d+)", position or "")
    if not m or int(m.group(3)) == 0:
        return None
    first, length = int(m.group(1)), int(m.group(3))
    if truncation:
        return 1 - first / length
    span = (abs(int(m.group(2)) - first) + 1) if m.group(2) else 1
    return span / length


class ExonAF:
    """PriVA's ClinVar exon cache: transcript -> exon key -> median."""

    def __init__(self, path, wanted):
        self.by_tx = collections.defaultdict(dict)
        with open_text(path) as handle:
            for line in handle:
                f = line.rstrip("\n").split("\t")
                if f[0] in wanted:
                    self.by_tx[f[0]][f[1]] = float(f[2])

    def entry(self, tx, exon_number):
        """PriVA's exon_patho_af_entry; 0 when the exon is absent."""
        exons = self.by_tx.get(tx, {})
        total = next((k.split("/")[1] for k in exons if "/" in k), None)
        if total is None:
            return 0.0
        return exons.get("%d/%s" % (exon_number, total), 0.0)

    def downstream_rare(self, tx, first, total):
        """PriVA's downstream_exon_patho_af with logic 'any'."""
        return any(self.entry(tx, n) < EXON_AF_THRESHOLD
                   for n in range(first, total + 1))

    def key_rare(self, tx, key):
        """PriVA's lookup for other variants: the EXON text as key."""
        return self.by_tx.get(tx, {}).get(key, 0.0) < EXON_AF_THRESHOLD


class Repeats:
    """Repeat regions; a record counts when one region contains it."""

    def __init__(self, path, chroms):
        starts = collections.defaultdict(list)
        with open_text(path) as handle:
            for line in handle:
                f = line.split("\t")
                if len(f) < 3:
                    continue
                c = bare(f[0])
                if c in chroms:
                    starts[c].append((int(f[1]), int(f[2])))
        self.starts, self.max_end = {}, {}
        for c, spans in starts.items():
            spans.sort()
            self.starts[c] = [s for s, _ in spans]
            best, ends = 0, []
            for _, e in spans:
                best = max(best, e)
                ends.append(best)
            self.max_end[c] = ends

    def contains(self, chrom, pos, end):
        """BED region with start <= pos-1 and end >= the record end."""
        c = bare(chrom)
        if c not in self.starts:
            return False
        i = bisect.bisect_right(self.starts[c], pos - 1)
        return i > 0 and self.max_end[c][i - 1] >= end


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--concepts", required=True)
    parser.add_argument("--gene-gate", required=True)
    parser.add_argument("--exon-af", required=True)
    parser.add_argument("--repeats", required=True)
    parser.add_argument("--annotsv", help="collect_annotsv.py table")
    parser.add_argument("--out", required=True)
    parser.add_argument("--counts", required=True)
    args = parser.parse_args()
    columns = list(OUT_COLUMNS)
    annotsv = {}
    joined = ANNOTSV_COLUMNS + POPULATION_COLUMNS
    if args.annotsv:
        columns += joined
        with open_text(args.annotsv) as handle:
            a = {n: i for i, n in enumerate(
                handle.readline().rstrip("\n").split("\t"))}
            missing = [n for n in ["variant_id"] + joined if n not in a]
            if missing:
                sys.exit("%s lacks column(s): %s"
                         % (args.annotsv, ", ".join(missing)))
            for line in handle:
                f = line.rstrip("\n").split("\t")
                annotsv[f[a["variant_id"]]] = [f[a[n]] for n in joined]

    wanted, chroms = set(), set()
    with open_text(args.concepts) as handle:
        names = handle.readline().rstrip("\n").split("\t")
        col = {n: i for i, n in enumerate(names)}
        missing = [n for n in NEEDED if n not in col]
        if missing:
            sys.exit("the concept table lacks column(s): "
                     + ", ".join(missing))
        for line in handle:
            f = line.rstrip("\n").split("\t")
            wanted.add(f[col["transcript_id"]].split(".")[0])
            chroms.add(bare(f[col["chrom"]]))

    gate = {}
    with open_text(args.gene_gate) as handle:
        g = {n: i for i, n in enumerate(
            handle.readline().rstrip("\n").split("\t"))}
        for line in handle:
            f = line.rstrip("\n").split("\t")
            if f[g["transcript_id"]] in wanted:
                gate[f[g["transcript_id"]]] = (
                    f[g["lof_mechanism"]] == "yes",
                    f[g["gate_sources"]])
    exon_af = ExonAF(args.exon_af, wanted)
    repeats = Repeats(args.repeats, chroms)

    counts = collections.Counter()
    with open_text(args.concepts) as handle, \
            open(args.out, "w") as out:
        handle.readline()
        out.write("\t".join(columns) + "\n")
        for line in handle:
            f = line.rstrip("\n").split("\t")

            def get(name):
                v = f[col[name]]
                return "" if v == EMPTY else v
            row = {n: EMPTY for n in OUT_COLUMNS}
            for n in ("record", "variant_id", "transcript_id",
                      "gene_name"):
                row[n] = get(n) or EMPTY
            tx = get("transcript_id").split(".")[0]
            cls = effect_class(get)
            row["effect_class"] = cls
            gene = gate.get(tx)
            if gene is not None:
                row["lof_mechanism"] = "yes" if gene[0] else "no"
                row["gate_sources"] = gene[1]
            hit = get("functional_domain_hit")
            row["functional_domain_hit"] = hit or EMPTY
            domain_known = hit in ("yes", "no")
            functional = hit == "yes"
            basis = "complete"
            pvs1 = pm4 = bp3 = None
            reason = ""

            if cls in ("not_assessed", "other", "start_codon_lost",
                       "no_stop_codon_left",
                       "whole_transcript_deleted"):
                basis = "not_assessed"
                reason = {
                    "not_assessed": "nmd_projector did not assess "
                                    "the row",
                    "other": "situation not recognised",
                    "start_codon_lost": "start codon lost: PriVA's "
                                        "start-loss rule is not "
                                        "built here",
                    "no_stop_codon_left": "no stop codon left: "
                                          "PriVA has no rule",
                    "whole_transcript_deleted": "whole transcript "
                                                "deleted: PriVA has "
                                                "no rule",
                }[cls]
            elif cls in ("truncation", "in_frame_deletion") and \
                    gene is None:
                basis = "not_assessed"
                reason = "transcript not in the gene gate table"
            elif cls == "truncation":
                frac = priva_truncate_fraction(
                    get("protein_position"), True)
                if frac is not None:
                    row["priva_truncate_fraction"] = format(frac, ".4f")
                escapes = get("decay") == "escapes"
                if not gene[0]:
                    pvs1, reason = 0, "gene gate closed"
                elif not escapes:
                    pvs1, reason = 4, "new stop, decay expected"
                else:
                    m = re.match(r"(\d+)(?:-\d+)?/(\d+)$",
                                 get("exons_affected"))
                    s = re.match(r"ref_exon_(\d+)", get("stop_exon"))
                    total = to_int(get("ref_exon_count"))
                    if m:
                        first, total = int(m.group(1)), int(m.group(2))
                    else:
                        first = int(s.group(1)) if s else None
                    # PriVA: no exon text means the exon test fails.
                    rare = (first is not None and total is not None
                            and exon_af.downstream_rare(tx, first,
                                                        total))
                    row["exon_rare_pathogenic"] = "yes" if rare else "no"
                    if functional:
                        pvs1, reason = 3, ("decay escapes, functional "
                                           "domain lost")
                    elif rare and frac is not None and \
                            frac >= TEN_PERCENT:
                        pvs1, reason = 3, ("decay escapes, 10% or more "
                                           "of the protein lost")
                    elif rare and frac is not None:
                        pvs1, reason = 2, ("decay escapes, under 10% "
                                           "of the protein lost")
                    else:
                        pvs1, reason = 0, ("decay escapes, exon "
                                           "condition not met")
                    if not domain_known and pvs1 < 3:
                        basis = "lower_bound"
                        reason += "; domain lookup not assessed"
                # PM4: a truncation that escapes decay still changes
                # the protein length.
                pm4 = 2 if escapes and pvs1 < 2 else 0
                bp3 = 0
            elif cls in ("in_frame_deletion", "in_frame_insertion"):
                frac = priva_truncate_fraction(
                    get("protein_position"), False)
                if frac is not None:
                    row["priva_truncate_fraction"] = format(frac, ".4f")
                pos, end = to_int(get("pos")), to_int(get("end"))
                affected = get("exons_affected")
                large = bool(re.fullmatch(r"\d+-\d+/\d+", affected)) or (
                    pos is not None and end is not None
                    and end - pos + 1 > LARGE_BASES)
                row["large_change"] = "yes" if large else "no"
                in_repeat = (pos is not None and end is not None
                             and repeats.contains(get("chrom"), pos,
                                                  end)) or \
                    "Low_complexity" in get("domains_hit")
                row["in_repeat_region"] = "yes" if in_repeat else "no"
                pvs1 = 0
                reason = "in-frame change"
                if cls == "in_frame_deletion" and gene is not None \
                        and large and gene[0]:
                    rare = exon_af.key_rare(tx, affected)
                    row["exon_rare_pathogenic"] = "yes" if rare else "no"
                    if functional:
                        pvs1, reason = 3, ("large in-frame deletion, "
                                           "intolerant domain lost")
                    elif rare and frac is not None and \
                            frac >= TEN_PERCENT:
                        pvs1, reason = 3, ("large in-frame deletion, "
                                           "10% or more of the "
                                           "protein lost")
                    elif rare and frac is not None:
                        pvs1, reason = 2, ("large in-frame deletion, "
                                           "under 10% of the protein "
                                           "lost")
                    else:
                        reason = ("large in-frame deletion, exon "
                                  "condition not met")
                elif cls == "in_frame_deletion" and gene is not None \
                        and not gene[0]:
                    reason = "gene gate closed"
                eligible = pvs1 < 3 and (not in_repeat or functional)
                pm4 = 2 if eligible and pvs1 < 2 else 0
                bp3 = 1 if (in_repeat and not functional
                            and not eligible and pm4 == 0) else 0
                if not domain_known:
                    basis = "lower_bound"
                    reason += "; domain lookup not assessed"
            elif cls == "stop_lost":
                pvs1, pm4, bp3 = 0, 2, 0
                reason = "stop codon lost: protein extended"
            else:
                pvs1, pm4, bp3 = 0, 0, 0
                reason = ("no protein change"
                          if cls == "no_protein_change"
                          else "same protein length")

            if pvs1 is not None:
                row["pvs1"] = str(pvs1)
                row["pvs1_label"] = LABEL[pvs1]
                row["pm4"], row["bp3"] = str(pm4), str(bp3)
            else:
                row["pvs1_label"] = "not_assessed"
            row["pvs1_reason"] = reason or EMPTY
            row["criteria_basis"] = basis
            if args.annotsv:
                values = annotsv.get(row["variant_id"])
                counts["annotsv_scored_rows" if values
                       else "annotsv_rows_without_score"] += 1
                for n, v in zip(joined, values or [EMPTY] * len(joined)):
                    row[n] = v
            out.write("\t".join(row[n] for n in columns) + "\n")
            counts["rows"] += 1
            counts["effect_class:" + cls] += 1
            counts["pvs1:" + row["pvs1_label"]] += 1
            counts["criteria_basis:" + basis] += 1
            if pm4:
                counts["pm4_met"] += 1
            if bp3:
                counts["bp3_met"] += 1

    with open(args.counts, "w") as out:
        out.write("item\tvalue\n")
        for key in sorted(counts):
            out.write("%s\t%d\n" % (key, counts[key]))
        out.write("transcripts_in_gate_table\t%d\n" % len(gate))


if __name__ == "__main__":
    main()
