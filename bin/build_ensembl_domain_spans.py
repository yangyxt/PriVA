#!/usr/bin/env python3
"""Build the table of protein domain spans from Ensembl core tables.

One output row per protein_feature row, so each copy of a repeated
domain keeps its own span. The label follows the rule VEP uses for
its DOMAINS field (OutputFactory.pm, VEP 116.3): the display label
of the analysis, ':' and the hit name, with whitespace, ';' and '='
replaced by '_'. PriVA's key for a domain is the gene ID, ':' and
that label.

Needs these tables as <name>.txt.gz in one folder: protein_feature,
translation, transcript, gene, analysis, analysis_description,
transcript_attrib, attrib_type, interpro.
"""
import argparse
import collections
import gzip
import hashlib
import os
import re
import sys

TABLES = [
    "protein_feature", "translation", "transcript", "gene",
    "analysis", "analysis_description", "transcript_attrib",
    "attrib_type", "interpro",
]
# Sources PriVA leaves out when it collects domains
# (scripts/stat_protein_domain_amscores.py, _NON_DOMAIN_SOURCES).
DEFAULT_DROP = "PDB-ENSP_mappings,AFDB-ENSP_mappings,MobiDB_lite"
COLUMNS = [
    "transcript_id", "transcript_version", "gene_id", "protein_id",
    "source", "domain_id", "aa_start", "aa_end", "interpro_ac",
    "analysis_logic_name", "is_mane_select",
]
BAD = re.compile(r"[\s;=]")


def rows(path):
    """Yield the fields of each row of a MySQL text dump."""
    with gzip.open(path, "rt", encoding="utf-8", errors="replace",
                   newline="\n") as handle:
        held = ""
        for line in handle:
            line = line.rstrip("\n")
            # A backslash at the line end escapes a newline inside a
            # field; an even run of backslashes does not.
            tail = len(line) - len(line.rstrip("\\"))
            if tail % 2 == 1:
                held += line[:-1] + " "
                continue
            yield (held + line).split("\t")
            held = ""


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--tables", required=True,
                        help="folder with the Ensembl core tables")
    parser.add_argument("--out", required=True,
                        help="span table to write (.tsv.gz)")
    parser.add_argument("--counts", required=True,
                        help="counts and input checksums to write (.tsv)")
    parser.add_argument("--drop-sources", default=DEFAULT_DROP,
                        help="comma-separated sources to leave out "
                             "(default: %(default)s)")
    args = parser.parse_args()

    def table(name):
        path = os.path.join(args.tables, name + ".txt.gz")
        if not os.path.exists(path):
            sys.exit("missing table: " + path)
        return path

    drop = {s for s in args.drop_sources.split(",") if s}
    label = {r[0]: r[2] for r in rows(table("analysis_description"))}
    logic = {r[0]: r[2] for r in rows(table("analysis"))}
    gene = {r[0]: r[12] for r in rows(table("gene"))}
    transcript = {}
    for r in rows(table("transcript")):
        transcript[r[0]] = (r[13], r[14], gene.get(r[1], ""))
    code = {r[0]: r[1] for r in rows(table("attrib_type"))}
    mane = set()
    for r in rows(table("transcript_attrib")):
        if code.get(r[1]) == "MANE_Select":
            mane.add(r[0])
    translation = {}
    for r in rows(table("translation")):
        translation[r[0]] = (r[1], r[6], r[7])
    interpro = {}
    for r in rows(table("interpro")):
        interpro.setdefault(r[1], r[0])

    kept = collections.Counter()
    dropped = collections.Counter()
    unlinked = 0
    transcripts = set()
    mane_with_span = set()
    raw = open(args.out, "wb")
    # mtime=0 and no file name: the same input gives the same bytes.
    out_gz = gzip.GzipFile(filename="", mode="wb", fileobj=raw,
                           compresslevel=6, mtime=0)
    out_gz.write(("\t".join(COLUMNS) + "\n").encode())
    for r in rows(table("protein_feature")):
        if len(r) < 8 or r[1] not in translation:
            unlinked += 1
            continue
        t_key, protein, protein_version = translation[r[1]]
        if t_key not in transcript:
            unlinked += 1
            continue
        enst, version, ensg = transcript[t_key]
        source = BAD.sub("_", label.get(r[7]) or "")
        if source in drop:
            dropped[source] += 1
            continue
        hit = BAD.sub("_", r[6])
        is_mane = t_key in mane
        out_gz.write(("\t".join([
            enst, version, ensg, protein + "." + protein_version,
            source, hit, r[2], r[3], interpro.get(r[6], ""),
            logic.get(r[7], ""), "1" if is_mane else "0",
        ]) + "\n").encode())
        kept[source] += 1
        transcripts.add(enst)
        if is_mane:
            mane_with_span.add(enst)
    out_gz.close()
    raw.close()

    with open(args.counts, "w") as out:
        out.write("item\tvalue\n")
        out.write("spans_written\t%d\n" % sum(kept.values()))
        out.write("spans_dropped_by_source\t%d\n"
                  % sum(dropped.values()))
        out.write("rows_without_transcript\t%d\n" % unlinked)
        out.write("transcripts_with_a_span\t%d\n" % len(transcripts))
        out.write("mane_select_transcripts\t%d\n" % len(mane))
        out.write("mane_select_with_a_span\t%d\n"
                  % len(mane_with_span))
        for source, n in sorted(kept.items()):
            out.write("spans_kept:%s\t%d\n" % (source, n))
        for source, n in sorted(dropped.items()):
            out.write("spans_dropped:%s\t%d\n" % (source, n))
        for name in TABLES:
            out.write("sha256:%s.txt.gz\t%s\n"
                      % (name, sha256(table(name))))


if __name__ == "__main__":
    main()
