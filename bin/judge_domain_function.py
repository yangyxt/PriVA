#!/usr/bin/env python3
"""Judge every domain label of the span table with PriVA's second check.

PriVA's PVS1 step calls a domain functional when it is on the
intolerant list or, failing that, when this second check says so
(PriVA scripts/protein_domain_mapping.py: interpret_functionality,
query_interpro_entry_vep_anno, normalize_vep_to_interpro,
is_functional_domain). This script repeats that check, rule for rule,
on each distinct 'source:domain ID' label and writes one row per label.

Inputs from PriVA's data/InterPro folder:
  InterPro_domain_norm_map.json        source and ID translation
  Interpro_entry_mapping.pkl.gz        (database, accession) -> entries
  curated_InterPro_func_domains.tsv.gz InterPro entry -> yes or no
Only load a mapping file you trust: reading a pickle can run code.

Judgement values, as in PriVA: functional ("Functional"), unknown
("Unknown": InterPro entries found, none functional), missing (PriVA
returns NaN: no entry and not a predicted feature).
"""
import argparse
import csv
import gzip
import json
import pickle
import re
import sys

# PriVA's vep_pred_domains; Low_complexity_(Seg) is taken out before
# the functional test.
PREDICTED = {"Cleavage_site_(Signalp)", "Coiled-coils_(Ncoils)",
             "Low_complexity_(Seg)", "Transmembrane_helices"}
PREDICTED_FUNCTIONAL = PREDICTED - {"Low_complexity_(Seg)"}

FUNCTIONAL_PROCESSES = {
    "catalysis", "transport", "signaling", "regulation",
    "biosynthetic", "metabolic", "synthesis", "activity", "binding",
    "interaction", "transcription", "replication", "repair",
    "modification",
}
FUNCTIONAL_KEYWORDS = {
    "enzyme", "activity", "binding", "receptor", "kinase",
    "transferase", "hydrolase", "isomerase", "ligase", "lyase",
    "reductase", "oxidase", "synthase", "synthetase", "phosphatase",
    "channel", "transporter", "carrier", "permease", "catalytic",
    "regulatory", "effector", "interaction", "recognition",
    "transcription", "replication", "repair", "modification",
    "inhibitor", "activator", "homeobox", "helix-loop-helix",
    "zinc finger", "zn finger", "sh2", "sh3", "wd40", "ankyrin",
    "bzip", "bromodomain", "chromodomain", "active site",
    "binding site", "catalytic site", "substrate", "ligand",
}
FUNCTIONAL_PATTERNS = [
    r"ase$", r"_dom$", r"domain$", r"motif$", r"finger$", r"box$",
    r"active_site", r"binding_site", r"catalytic_site",
    r"dna-binding", r"rna-binding", r"protein-binding",
]
FUNCTIONAL_TYPES = ["Active_site", "Binding_site", "Conserved_site",
                    "PTM"]


def load_mapping(path):
    """As PriVA's interpro_mapping_io.load_interpro_mapping."""
    with open(path, "rb") as handle:
        magic = handle.read(2)
        handle.seek(0)
        if magic == b"\x1f\x8b":
            with gzip.GzipFile(fileobj=handle, mode="rb") as packed:
                return pickle.load(packed)
        return pickle.load(handle)


def load_curated(path):
    curated = {}
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for row in csv.reader(handle, delimiter="\t"):
            curated[row[0]] = row[8]
    return curated


def normalize(source, accession, name_map, id_rules):
    """PriVA's normalize_vep_to_interpro; None when not mapped."""
    database = name_map.get(source)
    if not database:
        return None
    rule = id_rules.get(source, id_rules["__default__"])
    kind = rule.get("rule_type")
    out = accession
    if kind == "regex_capture":
        pattern = rule.get("pattern")
        group = rule.get("group", 1)
        if pattern:
            match = re.match(pattern, accession)
            if match and len(match.groups()) >= group:
                out = match.group(group)
            else:
                return None
    elif kind == "prefix_add":
        out = rule.get("prefix", "") + accession
    elif kind == "prefix_check":
        prefix = rule.get("prefix", "")
        if (not accession.startswith(prefix)
                and rule.get("action_if_missing") == "prepend"):
            out = prefix + accession
    if not out:
        return None
    return database, out


def entry_is_functional(entry, curated):
    """PriVA's is_functional_domain. Returns (answer, reason)."""
    if not isinstance(entry, tuple) or len(entry) < 5:
        raise ValueError("Invalid entry data format: %r" % (entry,))
    entry_id, entry_type, short_name, full_name, go_terms = entry[:5]
    answer = curated.get(entry_id)
    if answer is not None:
        return answer == "yes", "curated_" + (
            "yes" if answer == "yes" else "no")
    # PriVA tests each GO term with isinstance(go_term, list); the
    # test is kept as written.
    if isinstance(go_terms, list) and go_terms:
        for term in go_terms:
            if isinstance(term, list) and len(term) >= 3:
                if term[1] == "molecular_function":
                    return True, "go_term"
                if term[1] == "biological_process":
                    text = term[2].lower()
                    if any(p in text for p in FUNCTIONAL_PROCESSES):
                        return True, "go_term"
    name = (short_name + " " + full_name).lower()
    if any(word in name for word in FUNCTIONAL_KEYWORDS):
        return True, "name"
    if any(re.search(p, name) for p in FUNCTIONAL_PATTERNS):
        return True, "name"
    if entry_type in FUNCTIONAL_TYPES:
        return True, "entry_type"
    return False, "no_evidence"


def judge(label, name_map, id_rules, mapping, curated):
    """PriVA's interpret_functionality for one label.

    Returns (judgement, reason, InterPro entry IDs considered).
    """
    parts = label.split(":", 1)
    entries = None
    if len(parts) == 2:
        key = normalize(parts[0], parts[1], name_map, id_rules)
        if key is not None:
            entries = list(mapping.get(key) or [])
    if parts[0] in PREDICTED_FUNCTIONAL and len(parts) == 2:
        ids = [e[0] for e in entries or []]
        return "functional", "predicted_feature", ids
    if entries:
        ids = [e[0] for e in entries]
        reasons = []
        for entry in entries:
            answer, reason = entry_is_functional(entry, curated)
            if answer:
                return "functional", reason, ids
            reasons.append(reason)
        return "unknown", reasons[0], ids
    if len(parts) == 2 and parts[0] not in name_map:
        return "missing", "source_not_mapped", []
    return "missing", "no_interpro_entry", []


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--spans", required=True)
    parser.add_argument("--norm-map", required=True)
    parser.add_argument("--interpro-mapping", required=True)
    parser.add_argument("--curated", required=True)
    parser.add_argument("--out", required=True,
                        help="judgement table to write (.tsv.gz)")
    parser.add_argument("--counts", required=True)
    args = parser.parse_args()

    with open(args.norm_map) as handle:
        data = json.load(handle)
    name_map = data["database_name_mappings"]["vep_to_interpro"]
    id_rules = data["accession_id_normalization"]["vep_to_interpro_key"]
    mapping = load_mapping(args.interpro_mapping)
    curated = load_curated(args.curated)

    labels = set()
    with gzip.open(args.spans, "rt") as handle:
        cols = handle.readline().rstrip("\n").split("\t")
        s, d = cols.index("source"), cols.index("domain_id")
        for line in handle:
            f = line.rstrip("\n").split("\t")
            labels.add(f[s] + ":" + f[d])

    counts = {}
    raw = open(args.out, "wb")
    out = gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0)
    out.write(b"label\tjudgement\treason\tinterpro_entries\n")
    for label in sorted(labels):
        judgement, reason, ids = judge(label, name_map, id_rules,
                                       mapping, curated)
        out.write(("\t".join([label, judgement, reason,
                              ";".join(ids) or "."]) + "\n").encode())
        key = judgement + ":" + reason
        counts[key] = counts.get(key, 0) + 1
    out.close()
    raw.close()
    with open(args.counts, "w") as handle:
        handle.write("item\tvalue\n")
        handle.write("labels\t%d\n" % len(labels))
        for key in sorted(counts):
            handle.write("%s\t%d\n" % (key, counts[key]))
        handle.write("interpro_mapping_keys\t%d\n" % len(mapping))
        handle.write("curated_entries\t%d\n" % len(curated))


if __name__ == "__main__":
    main()
