#!/usr/bin/env python3
"""Read a Nirvana JSON file into flat tables.

Nirvana (Illumina Connected Annotations) writes one JSON file: a
header line, one position object per line, then a genes section.
This reader streams it once and writes

  <stem>_Nirvana_Records.tsv.gz   one row per record
  <stem>_Nirvana_Rows.tsv.gz      one row per record and transcript
  <stem>_Nirvana_Genes.tsv        the genes section
  <stem>_Transcripts.txt          transcript IDs of the rows, for
                                  nmd_projector's -i option
  <stem>_Nirvana_Reader_Counts.tsv  versions and counts

The VCF ID (Nirvana's position field 'id') is written as variant_id;
with chrom and pos it is the key that joins these rows to
nmd_projector's table. Alleles and sample genotypes are not written;
for a multi-person file each record carries two counts only: the people
with a genotype call, and the people whose genotype holds a non-reference
allele ('.' when the file has no sample columns).

Nirvana 3.25.1 sets isManeSelect only on RefSeq entries. For Ensembl
entries the MANE Select transcripts come from --mane-select-ids (see
mane_select_list.py); the column is_mane_select is 'yes' when Nirvana
flags the entry or its ID is in that list.

Filter A reads the record table's last column, protein_coding_transcripts:
the number of the record's --source transcript entries whose ID is in
--protein-coding-ids (the transcripts the annotation types protein_coding)
and whose consequence terms are not all in --outside-consequences (the
record lies beside them). It counts every such transcript, not only the
kept rows, and is '.' without the list. Nirvana's own type 'mRNA' is not
used for this: it also covers Ensembl's nonsense-mediated-decay,
non-stop-decay and protein_coding_LoF transcripts.
"""
import argparse
import collections
import gzip
import json
import re
import sys

EMPTY = "."
RECORD_COLUMNS = [
    "variant_id", "chrom", "pos", "end", "variant_type", "sv_length",
    "ref_length", "alt_length", "alt_symbol", "quality", "filters",
    "ci_pos", "ci_end", "breakend_event_id", "transcripts_total",
    "transcripts_kept", "mate_chrom", "mate_pos",
    "cohort_people_called", "cohort_people_with_record",
    "protein_coding_transcripts",
]
# The other end of a breakend, from its ALT notation (t[p[, t]p], ]p]t,
# [p[t): chromosome and position only, never the bases.
MATE = re.compile(r"[\[\]]([^\[\]:]+):(\d+)[\[\]]")
ROW_COLUMNS = [
    "variant_id", "chrom", "pos", "end", "variant_type",
    "transcript_id", "gene_id", "gene_name", "biotype", "source",
    "consequence", "impact", "exons", "introns", "cdna_position",
    "cds_position", "protein_position", "hgvsc", "hgvsp",
    "protein_id", "is_canonical", "is_mane_select",
    "complete_overlap", "gene_fusion_count", "gene_fusion_in_frame",
]
GENE_COLUMNS = [
    "gene_name", "ensembl_gene_id", "hgnc_id", "ncbi_gene_id",
    "gnomad_pli", "gnomad_loeuf", "gnomad_mis_z", "gnomad_syn_z",
    "clingen_haploinsufficiency", "clingen_triplosensitivity",
    "clingen_gene_validity", "omim_mim_numbers",
]


def cohort_counts(samples):
    """(people with a genotype call, people carrying the record)."""
    if not samples:
        return EMPTY, EMPTY
    called = carrying = 0
    for sample in samples:
        if not isinstance(sample, dict) or sample.get("isEmpty"):
            continue
        alleles = [a for a in re.split(r"[/|]", str(
            sample.get("genotype") or "")) if a not in ("", ".")]
        if not alleles:
            continue
        called += 1
        carrying += any(a != "0" for a in alleles)
    return str(called), str(carrying)


def text(value):
    if value is None or value == "":
        return EMPTY
    if isinstance(value, bool):
        return "yes" if value else "no"
    if isinstance(value, list):
        return ",".join(str(v) for v in value) or EMPTY
    return str(value).replace("\t", " ").replace("\n", " ")


def gz_writer(path):
    raw = open(path, "wb")
    packed = gzip.GzipFile(filename="", mode="wb", fileobj=raw,
                           compresslevel=6, mtime=0)
    return raw, packed


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--json", required=True,
                        help="Nirvana JSON, plain or .gz")
    parser.add_argument("--stem", required=True,
                        help="start of every output file name")
    parser.add_argument("--source", default="Ensembl",
                        help="transcript source to keep "
                             "(default: %(default)s)")
    parser.add_argument("--transcript-set", default="mane_select",
                        choices=["mane_select", "canonical", "all"])
    parser.add_argument("--mane-select-ids",
                        help="file of MANE Select transcript IDs, one "
                             "per line; versions are ignored")
    parser.add_argument("--protein-coding-ids",
                        help="file of the transcript IDs the annotation "
                             "types protein_coding, one per line; "
                             "versions are ignored (see "
                             "mane_select_list.py --protein-coding-out)")
    parser.add_argument("--biotypes", default="mRNA",
                        help="comma-separated Nirvana bioType values "
                             "to keep, or 'all' (default: %(default)s)")
    parser.add_argument(
        "--outside-consequences",
        default="upstream_gene_variant,downstream_gene_variant",
        help="a transcript whose consequence terms are all in this "
             "list lies beside the record and is dropped; 'none' "
             "keeps every transcript")
    parser.add_argument("--annotator-prefix",
                        default="Illumina Connected Annotations 3.25",
                        help="required start of header.annotator; "
                             "'any' accepts every version")
    parser.add_argument("--assembly", default="GRCh38")
    args = parser.parse_args()

    mane_ids = None
    if args.mane_select_ids:
        with open(args.mane_select_ids) as handle:
            mane_ids = {l.strip().split(".")[0] for l in handle
                        if l.strip()}
    elif args.transcript_set == "mane_select" and \
            args.source == "Ensembl":
        sys.exit("Nirvana does not mark MANE Select on Ensembl "
                 "entries: give --mane-select-ids, or choose "
                 "another --transcript-set")
    coding_ids = None
    if args.protein_coding_ids:
        with open(args.protein_coding_ids) as handle:
            coding_ids = {l.strip().split(".")[0] for l in handle
                          if l.strip()}
        if not coding_ids:
            sys.exit("%s lists no transcript" % args.protein_coding_ids)
    biotypes = (None if args.biotypes == "all"
                else set(args.biotypes.split(",")))
    outside = (set() if args.outside_consequences == "none"
               else set(args.outside_consequences.split(",")))

    opener = gzip.open if args.json.endswith(".gz") else open
    counts = collections.Counter()
    types = collections.Counter()
    consequences = collections.Counter()
    transcripts = set()
    header = None
    section = None

    rec_raw, rec_out = gz_writer(args.stem + "_Nirvana_Records.tsv.gz")
    row_raw, row_out = gz_writer(args.stem + "_Nirvana_Rows.tsv.gz")
    rec_out.write(("\t".join(RECORD_COLUMNS) + "\n").encode())
    row_out.write(("\t".join(ROW_COLUMNS) + "\n").encode())
    gene_out = open(args.stem + "_Nirvana_Genes.tsv", "w")
    gene_out.write("\t".join(GENE_COLUMNS) + "\n")

    with opener(args.json, "rt", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if header is None:
                tail = ',"positions":['
                if not (line.startswith('{"header":')
                        and line.endswith(tail)):
                    sys.exit("first line is not a Nirvana header")
                header = json.loads(line[:-len(tail)] + "}")["header"]
                annotator = header.get("annotator", "")
                if (args.annotator_prefix != "any" and not
                        annotator.startswith(args.annotator_prefix)):
                    sys.exit("annotator is '%s', expected it to start "
                             "with '%s'" % (annotator,
                                            args.annotator_prefix))
                if header.get("genomeAssembly") != args.assembly:
                    sys.exit("genome assembly is '%s', expected '%s'"
                             % (header.get("genomeAssembly"),
                                args.assembly))
                section = "positions"
                continue
            if line.startswith("]"):
                if line.startswith('],"'):
                    section = line[3:].split('"', 1)[0]
                else:
                    section = None
                continue
            obj = json.loads(line.strip(","))
            if section == "genes":
                counts["genes"] += 1
                gn = obj.get("gnomAD") or {}
                cg = obj.get("clingenDosageSensitivityMap") or {}
                validity = sorted({v.get("classification", "")
                                   for v in obj.get(
                                       "clingenGeneValidity") or []})
                mims = [str(o.get("mimNumber"))
                        for o in obj.get("omim") or []
                        if o.get("mimNumber") is not None]
                gene_out.write("\t".join(text(v) for v in [
                    obj.get("name"), obj.get("ensemblGeneId"),
                    obj.get("hgncId"), obj.get("ncbiGeneId"),
                    gn.get("pLi"), gn.get("loeuf"), gn.get("misZ"),
                    gn.get("synZ"), cg.get("haploinsufficiency"),
                    cg.get("triplosensitivity"), validity, mims,
                ]) + "\n")
                continue
            if section != "positions":
                continue
            counts["records"] += 1
            alts = obj.get("altAlleles") or []
            if len(alts) != 1:
                sys.exit("a record has %d alternate alleles; this "
                         "reader needs one per record (record number "
                         "%d)" % (len(alts), counts["records"]))
            variants = obj.get("variants") or []
            if len(variants) > 1:
                sys.exit("a record has %d variant entries (record "
                         "number %d)" % (len(variants),
                                         counts["records"]))
            variant = variants[0] if variants else {}
            vtype = variant.get("variantType")
            types[text(vtype)] += 1
            end = obj.get("svEnd", variant.get("end"))
            alt = alts[0]
            mate = MATE.search(alt) if not alt.startswith("<") else None
            key = [text(obj.get("id")), text(obj.get("chromosome")),
                   text(obj.get("position")), text(end), text(vtype)]
            all_tx = variant.get("transcripts") or []
            kept = 0
            coding = EMPTY
            if coding_ids is not None:
                n = 0
                for tx in all_tx:
                    terms = tx.get("consequence") or []
                    if tx.get("source") == args.source and \
                            (tx.get("transcript") or "").split(".")[0] \
                            in coding_ids and not (
                                outside and terms
                                and set(terms) <= outside):
                        n += 1
                coding = str(n)
                counts["records_with_protein_coding_overlap"] += n > 0
            for tx in all_tx:
                counts["transcript_entries"] += 1
                if tx.get("source") != args.source:
                    counts["dropped:other_source"] += 1
                    continue
                if biotypes is not None and \
                        tx.get("bioType") not in biotypes:
                    counts["dropped:other_biotype"] += 1
                    continue
                is_mane = bool(tx.get("isManeSelect")) or (
                    mane_ids is not None and (tx.get("transcript")
                                              or "").split(".")[0]
                    in mane_ids)
                if args.transcript_set == "mane_select" and \
                        not is_mane:
                    counts["dropped:not_mane_select"] += 1
                    continue
                if args.transcript_set == "canonical" and \
                        not tx.get("isCanonical"):
                    counts["dropped:not_canonical"] += 1
                    continue
                terms = tx.get("consequence") or []
                if outside and terms and set(terms) <= outside:
                    counts["dropped:beside_the_record"] += 1
                    continue
                fusions = tx.get("geneFusions") or []
                in_frame = (EMPTY if not fusions else "yes" if any(
                    f.get("inFrame") for f in fusions) else "no")
                row_out.write(("\t".join(key + [
                    text(tx.get("transcript")), text(tx.get("geneId")),
                    text(tx.get("hgnc")), text(tx.get("bioType")),
                    text(tx.get("source")), "&".join(terms) or EMPTY,
                    text(tx.get("impact")), text(tx.get("exons")),
                    text(tx.get("introns")), text(tx.get("cdnaPos")),
                    text(tx.get("cdsPos")), text(tx.get("proteinPos")),
                    text(tx.get("hgvsc")), text(tx.get("hgvsp")),
                    text(tx.get("proteinId")),
                    text(bool(tx.get("isCanonical"))),
                    text(is_mane),
                    text(bool(tx.get("completeOverlap"))),
                    str(len(fusions)), in_frame,
                ]) + "\n").encode())
                kept += 1
                for term in terms:
                    consequences[term] += 1
                if tx.get("transcript"):
                    transcripts.add(tx["transcript"])
            counts["rows_written"] += kept
            counts["records_with_a_row"] += bool(kept)
            rec_out.write(("\t".join(key + [
                text(obj.get("svLength")),
                str(len(obj.get("refAllele") or "")), str(len(alt)),
                alt if alt.startswith("<") and alt.endswith(">")
                else EMPTY,
                text(obj.get("quality")),
                ";".join(obj.get("filters") or []) or EMPTY,
                text(obj.get("ciPos")), text(obj.get("ciEnd")),
                text(obj.get("breakendEventId")),
                str(len(all_tx)), str(kept),
            ] + (list(mate.groups()) if mate else [EMPTY, EMPTY])
              + list(cohort_counts(obj.get("samples")))
              + [coding]
            ) + "\n").encode())

    for raw, packed in ((rec_raw, rec_out), (row_raw, row_out)):
        packed.close()
        raw.close()
    gene_out.close()
    if header is None:
        sys.exit("empty input")
    with open(args.stem + "_Transcripts.txt", "w") as out:
        for tid in sorted(transcripts):
            out.write(tid + "\n")
    with open(args.stem + "_Nirvana_Reader_Counts.tsv", "w") as out:
        out.write("item\tvalue\n")
        for name in ("annotator", "genomeAssembly", "schemaVersion",
                     "creationTime"):
            out.write("header:%s\t%s\n" % (name, text(header.get(name))))
        # Sample names are in the header; only their number is kept.
        out.write("header:samples\t%d\n"
                  % len(header.get("samples") or []))
        for source in header.get("dataSources") or []:
            out.write("data_source:%s\t%s\n" % (
                text(source.get("name")), text(source.get("version"))))
        out.write("setting:source\t%s\n" % args.source)
        out.write("setting:transcript_set\t%s\n" % args.transcript_set)
        out.write("setting:mane_select_ids\t%s\n" % (
            len(mane_ids) if mane_ids is not None else "none"))
        out.write("setting:protein_coding_ids\t%s\n" % (
            len(coding_ids) if coding_ids is not None else "none"))
        out.write("setting:biotypes\t%s\n" % args.biotypes)
        out.write("setting:outside_consequences\t%s\n"
                  % args.outside_consequences)
        for name in sorted(counts):
            out.write("%s\t%d\n" % (name, counts[name]))
        out.write("transcripts_in_list\t%d\n" % len(transcripts))
        for name, n in sorted(types.items()):
            out.write("variant_type:%s\t%d\n" % (name, n))
        for name, n in sorted(consequences.items()):
            out.write("consequence:%s\t%d\n" % (name, n))


if __name__ == "__main__":
    main()
