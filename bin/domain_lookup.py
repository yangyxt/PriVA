#!/usr/bin/env python3
"""Test the lost stretch of each nmd_projector row against domain spans.

Input 1: an nmd_projector table (0.4.0 or later). Columns read, by
name: record, variant_id, transcript_id, protein_position,
protein_truncated_fraction, stop_status, ref_protein_length,
alt_protein_length.
Input 2: the span table from build_ensembl_domain_spans.py.
Input 3: PriVA's intolerant list, one 'gene ID:source:domain ID' per
line (export_priva_intolerant_list.py).
Input 4 (optional): the judgement table of PriVA's second check
(judge_domain_function.py).

Output: one row per input row. A domain is hit when the lost stretch
overlaps at least one copy of it. The space between two copies of a
repeated domain is not part of the domain.
"""
import argparse
import collections
import gzip
import sys

OUT_COLUMNS = [
    "record", "variant_id", "transcript_id", "gene_id",
    "lost_stretch", "lost_stretch_kind", "domain_lookup_status",
    "domains_hit_count", "domains_hit",
    "intolerant_domains_hit_count", "intolerant_domains_hit",
    "second_check_domains_hit_count", "second_check_domains_hit",
    "functional_domain_hit", "interpro_entries_hit",
    "transcript_intolerant_domain_count",
]
EMPTY = "."


def open_text(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path)


def value(fields, index, name):
    i = index.get(name)
    if i is None or i >= len(fields):
        return ""
    v = fields[i]
    return "" if v == EMPTY else v


def lost_stretch(position, fraction, stop_status, ref_len, alt_len):
    """Return (first, last, kind, protein_length) or None.

    nmd_projector writes 'a/L' both for 'everything from a on' and for
    one residue with the original stop kept; stop_status tells them
    apart. 'a-b/L' with nothing lost and a longer protein is an
    insertion between residues a and b.
    """
    try:
        span, length = position.split("/")
        length = int(length)
        if "-" in span:
            first, last = (int(x) for x in span.split("-"))
        else:
            first = last = int(span)
    except ValueError:
        return None
    if not 1 <= first <= last <= length:
        return None
    if "-" not in span:
        if stop_status == "normal":
            return first, first, "range", length
        return first, length, "to_end", length
    try:
        nothing_lost = float(fraction) == 0.0
        longer = int(alt_len) > int(ref_len)
    except ValueError:
        nothing_lost = longer = False
    if last == first + 1 and nothing_lost and longer:
        return first, last, "insertion_point", length
    return first, last, "range", length


def union_length(spans):
    total = 0
    end = 0
    for a, b in sorted(spans):
        if b <= end:
            continue
        total += b - max(a, end + 1) + 1
        end = b
    return total


def clipped(spans, first, last):
    out = []
    for a, b in spans:
        lo, hi = max(a, first), min(b, last)
        if lo <= hi:
            out.append((lo, hi))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--nmd-table", required=True)
    parser.add_argument("--spans", required=True)
    parser.add_argument("--intolerant", required=True)
    parser.add_argument("--judgement",
                        help="judgement table of the second check")
    parser.add_argument("--out", required=True)
    parser.add_argument("--counts", required=True)
    args = parser.parse_args()

    # Pass 1: which transcripts need spans.
    wanted = set()
    with open_text(args.nmd_table) as handle:
        header = handle.readline().rstrip("\n").split("\t")
        index = {name: i for i, name in enumerate(header)}
        for needed in ("record", "variant_id", "transcript_id",
                       "protein_position", "stop_status"):
            if needed not in index:
                sys.exit("column missing in the nmd_projector table: "
                         + needed)
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if value(fields, index, "protein_position"):
                wanted.add(value(fields, index,
                                 "transcript_id").split(".")[0])

    with open_text(args.intolerant) as handle:
        intolerant = {line.strip() for line in handle if line.strip()}

    functional_label = None
    if args.judgement:
        functional_label = set()
        with open_text(args.judgement) as handle:
            handle.readline()
            for line in handle:
                f = line.rstrip("\n").split("\t")
                if f[1] == "functional":
                    functional_label.add(f[0])

    # transcript -> label -> [(start, end)]
    spans = collections.defaultdict(
        lambda: collections.defaultdict(list))
    info = {}       # transcript -> (version, gene)
    entry = {}      # (transcript, label) -> InterPro accession
    with open_text(args.spans) as handle:
        cols = handle.readline().rstrip("\n").split("\t")
        c = {name: i for i, name in enumerate(cols)}
        for line in handle:
            f = line.rstrip("\n").split("\t")
            enst = f[c["transcript_id"]]
            if enst not in wanted:
                continue
            label = f[c["source"]] + ":" + f[c["domain_id"]]
            spans[enst][label].append(
                (int(f[c["aa_start"]]), int(f[c["aa_end"]])))
            info[enst] = (f[c["transcript_version"]], f[c["gene_id"]])
            if f[c["interpro_ac"]]:
                entry[(enst, label)] = f[c["interpro_ac"]]

    status_count = collections.Counter()
    hit_rows = intolerant_rows = second_rows = functional_rows = 0
    with open_text(args.nmd_table) as handle, \
            open(args.out, "w") as out:
        handle.readline()
        out.write("\t".join(OUT_COLUMNS) + "\n")
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            full_id = value(fields, index, "transcript_id")
            enst, _, version = full_id.partition(".")
            row = {name: EMPTY for name in OUT_COLUMNS}
            row["record"] = value(fields, index, "record") or EMPTY
            row["variant_id"] = (value(fields, index, "variant_id")
                                 or EMPTY)
            row["transcript_id"] = full_id or EMPTY
            if enst in info:
                row["gene_id"] = info[enst][1]
            position = value(fields, index, "protein_position")
            status = "assessed"
            stretch = None
            if not position:
                status = "no_lost_stretch"
            else:
                stretch = lost_stretch(
                    position,
                    value(fields, index, "protein_truncated_fraction"),
                    value(fields, index, "stop_status"),
                    value(fields, index, "ref_protein_length"),
                    value(fields, index, "alt_protein_length"))
                if stretch is None:
                    status = "unreadable_protein_position"
                elif enst not in spans:
                    status = "transcript_without_spans"
                elif version and version != info[enst][0]:
                    status = "transcript_version_differs"
                elif max(b for sp in spans[enst].values()
                         for _, b in sp) > stretch[3]:
                    status = "span_beyond_protein_length"
            if stretch is not None:
                row["lost_stretch"] = "%d-%d" % stretch[:2]
                row["lost_stretch_kind"] = stretch[2]
            if status == "assessed":
                first, last, kind, _ = stretch
                gene = info[enst][1]
                hits, intol, second, entries = [], [], [], []
                on_transcript = 0
                for label in sorted(spans[enst]):
                    copies = spans[enst][label]
                    listed = gene + ":" + label in intolerant
                    on_transcript += listed
                    if kind == "insertion_point":
                        inside = any(a <= first and last <= b
                                     for a, b in copies)
                        lost = 0
                    else:
                        lost = union_length(
                            clipped(copies, first, last))
                        inside = lost > 0
                    if not inside:
                        continue
                    text = "%s=%d/%d" % (label, lost,
                                         union_length(copies))
                    hits.append(text)
                    if listed:
                        intol.append(text)
                    if functional_label and label in functional_label:
                        second.append(text)
                    accession = entry.get((enst, label))
                    if accession and accession not in entries:
                        entries.append(accession)
                row["domains_hit_count"] = str(len(hits))
                row["domains_hit"] = ";".join(hits) or EMPTY
                row["intolerant_domains_hit_count"] = str(len(intol))
                row["intolerant_domains_hit"] = (";".join(intol)
                                                 or EMPTY)
                if functional_label is not None:
                    row["second_check_domains_hit_count"] = str(
                        len(second))
                    row["second_check_domains_hit"] = (
                        ";".join(second) or EMPTY)
                    # As PriVA's PVS1 step: a truncation counts a
                    # domain that is on the list or passes the
                    # second check; other changes count the list.
                    if kind == "to_end":
                        functional = bool(intol or second)
                    else:
                        functional = bool(intol)
                    row["functional_domain_hit"] = (
                        "yes" if functional else "no")
                    second_rows += bool(second)
                    functional_rows += functional
                row["interpro_entries_hit"] = (";".join(entries)
                                               or EMPTY)
                row["transcript_intolerant_domain_count"] = str(
                    on_transcript)
                hit_rows += bool(hits)
                intolerant_rows += bool(intol)
            row["domain_lookup_status"] = status
            status_count[status] += 1
            out.write("\t".join(row[name] for name in OUT_COLUMNS)
                      + "\n")

    with open(args.counts, "w") as out:
        out.write("item\tvalue\n")
        out.write("rows\t%d\n" % sum(status_count.values()))
        for status, n in sorted(status_count.items()):
            out.write("status:%s\t%d\n" % (status, n))
        out.write("assessed_rows_with_a_domain_hit\t%d\n" % hit_rows)
        out.write("assessed_rows_with_an_intolerant_domain_hit\t%d\n"
                  % intolerant_rows)
        if functional_label is not None:
            out.write("assessed_rows_with_a_second_check_hit\t%d\n"
                      % second_rows)
            out.write("assessed_rows_with_functional_domain_hit\t%d\n"
                      % functional_rows)
            out.write("labels_judged_functional\t%d\n"
                      % len(functional_label))
        out.write("intolerant_list_entries\t%d\n" % len(intolerant))


if __name__ == "__main__":
    main()
