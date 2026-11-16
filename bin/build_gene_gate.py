#!/usr/bin/env python3
"""Build the gene gate table of the first ACMG criterion (PVS1).

PriVA grants PVS1 only when loss of function is a disease mechanism
of the gene (scripts/acmg_pvs1_null_variant.py, PVS1_criteria). Any
one of six sources opens the gate:
  hpo        a curated loss-of-function mechanism in PriVA's condition
             cache (gene_has_lof_mechanism_history)
  clinvar    the gene has a pathogenic or likely pathogenic ClinVar
             record at two stars or better
  loeuf      LOEUF (gnomAD oe_lof_upper of the transcript) below 0.35
  alphamissense  mean AlphaMissense score above 0.6
  clingen_hi     ClinGen haploinsufficiency score 3
  clingen_recessive  ClinGen haploinsufficiency score 30 or 40
A gene on PriVA's non-loss-of-function list is blocked unless it has
the hpo source or ClinGen score 3.

Output: one row per transcript of the annotation.
"""
import argparse
import csv
import gzip
import json
import re
import sys

COLUMNS = [
    "transcript_id", "gene_id", "gene_name", "hpo_lof_history",
    "clinvar_pathogenic_gene", "loeuf", "mean_alphamissense",
    "clingen_hi_score", "non_lof_gene", "gate_sources",
    "non_lof_blocked", "lof_mechanism",
]
LOEUF_CUTOFF = 0.35
ALPHAMISSENSE_CUTOFF = 0.6


def open_text(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path)


def clean(value):
    return str(value or "").strip()


def has_lof_history(record):
    """PriVA's gene_has_lof_mechanism_history."""
    for condition in (record.get("conditions") or {}).values():
        if (condition.get("priva_scope") or {}).get("decision") \
                != "include":
            continue
        lof = (condition.get("pathogenic_mechanisms") or {}).get("LOF")
        if not lof:
            continue
        for evidence in lof.get("evidence") or []:
            if (evidence.get("assertion_basis") or "") != "curated":
                continue
            if clean(evidence.get("source")) == \
                    "ClinGen_haploinsufficiency" and clean(
                        evidence.get("mechanism_confidence")) \
                    != "sufficient_evidence":
                continue
            return True
    return False


def transcripts_of(annotation):
    """Yield (transcript ID without version, gene ID, gene name)."""
    with open_text(annotation) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in ("transcript", "mRNA"):
                continue
            a = f[8]
            m = re.search(r'transcript_id "([^"]+)"', a)
            if m:
                gene = re.search(r'gene_id "([^"]+)"', a)
                name = re.search(r'gene_name "([^"]+)"', a)
                yield (m.group(1).split(".")[0],
                       gene.group(1).split(".")[0] if gene else "",
                       name.group(1) if name else "")
                continue
            m = re.search(r"(?:^|;)ID=([^;]+)", a)
            if m:
                gene = re.search(r"(?:^|;)Parent=([^;]+)", a)
                name = re.search(r"(?:^|;)gene_name=([^;]+)", a)
                yield (m.group(1).split(":")[-1].split(".")[0],
                       gene.group(1).split(":")[-1].split(".")[0]
                       if gene else "", name.group(1) if name else "")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--annotation", required=True)
    parser.add_argument("--clinvar-transcripts", required=True,
                        help="transcripts with a qualifying ClinVar "
                             "record, first column")
    parser.add_argument("--loeuf", required=True)
    parser.add_argument("--alphamissense-mean", required=True)
    parser.add_argument("--clingen-dosage", required=True)
    parser.add_argument("--nonlof-json", required=True)
    parser.add_argument("--hpo-cache", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--counts", required=True)
    args = parser.parse_args()

    transcripts = list(dict.fromkeys(transcripts_of(args.annotation)))
    gene_of = {t: g for t, g, _ in transcripts}

    clinvar_tx = set()
    with open_text(args.clinvar_transcripts) as handle:
        for line in handle:
            if line.strip():
                clinvar_tx.add(line.split("\t")[0].strip().split(".")[0])
    clinvar_genes = {gene_of[t] for t in clinvar_tx if t in gene_of}

    loeuf = {}
    with open_text(args.loeuf) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            try:
                loeuf[row["transcript"].split(".")[0]] = float(
                    row["oe_lof_upper"])
            except (ValueError, KeyError):
                continue

    # PriVA maps the mean score from the transcript to its gene.
    am_gene = {}
    with open_text(args.alphamissense_mean) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            gene = gene_of.get(row["transcript"].split(".")[0])
            if gene:
                try:
                    am_gene[gene] = float(row["mean_am_pathogenicity"])
                except ValueError:
                    continue

    clingen = {}
    with open_text(args.clingen_dosage) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            symbol = row.get("#Gene Symbol")
            score = row.get("Haploinsufficiency Score")
            if symbol and score not in (None, ""):
                try:
                    clingen[symbol] = int(float(score))
                except ValueError:
                    continue

    with gzip.open(args.nonlof_json, "rb") as handle:
        non_lof = {entry.get("symbol")
                   for entry in json.load(handle).values()
                   if isinstance(entry, dict) and entry.get("symbol")}
    with gzip.open(args.hpo_cache, "rb") as handle:
        cache = json.load(handle)
    records = cache.get("genes", cache)
    hpo = {symbol for symbol, record in records.items()
           if isinstance(record, dict) and has_lof_history(record)}

    counts = {"transcripts": 0, "lof_mechanism": 0, "non_lof_blocked": 0}
    genes_open = set()
    with open(args.out, "w") as out:
        out.write("\t".join(COLUMNS) + "\n")
        for tid, gene, name in transcripts:
            sources = []
            if name in hpo:
                sources.append("hpo")
            if gene in clinvar_genes:
                sources.append("clinvar")
            value = loeuf.get(tid)
            if value is not None and value < LOEUF_CUTOFF:
                sources.append("loeuf")
            am = am_gene.get(gene)
            if am is not None and am > ALPHAMISSENSE_CUTOFF:
                sources.append("alphamissense")
            score = clingen.get(name)
            if score == 3:
                sources.append("clingen_hi")
            if score in (30, 40):
                sources.append("clingen_recessive")
            blocked = (name in non_lof and "hpo" not in sources
                       and score != 3)
            is_open = bool(sources) and not blocked
            out.write("\t".join([
                tid, gene or ".", name or ".",
                "yes" if "hpo" in sources else "no",
                "yes" if "clinvar" in sources else "no",
                "." if value is None else format(value, "g"),
                "." if am is None else format(am, ".6g"),
                "." if score is None else str(score),
                "yes" if name in non_lof else "no",
                ",".join(sources) or ".",
                "yes" if blocked else "no",
                "yes" if is_open else "no"]) + "\n")
            counts["transcripts"] += 1
            counts["lof_mechanism"] += is_open
            counts["non_lof_blocked"] += blocked
            for s in sources:
                counts["source:" + s] = counts.get("source:" + s, 0) + 1
            if is_open:
                genes_open.add(gene)
    with open(args.counts, "w") as out:
        out.write("item\tvalue\n")
        for key in sorted(counts):
            out.write("%s\t%d\n" % (key, counts[key]))
        out.write("genes_in_annotation\t%d\n"
                  % len({g for _, g, _ in transcripts}))
        out.write("genes_with_open_gate\t%d\n" % len(genes_open))
        out.write("clinvar_transcripts_read\t%d\n" % len(clinvar_tx))
        out.write("clinvar_transcripts_not_in_annotation\t%d\n"
                  % len(clinvar_tx - set(gene_of)))
        out.write("clinvar_pathogenic_genes\t%d\n" % len(clinvar_genes))
        out.write("hpo_genes_with_lof_history\t%d\n" % len(hpo))
        out.write("non_lof_gene_symbols\t%d\n" % len(non_lof))
        out.write("clingen_genes_with_a_score\t%d\n" % len(clingen))


if __name__ == "__main__":
    main()
