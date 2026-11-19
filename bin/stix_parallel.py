#!/usr/bin/env python3
"""Run STIX on a sites VCF in parallel and write one STIX VCF.

STIX (github.com/ryanlayer/stix, stix -f) reloads its GIGGLE index for
every site it queries, so one process manages about 0.5 to 2 sites per
second. The time is spent in STIX itself: a node-local copy of the index
was no faster (HGSC, 2026-11-17), but processes running at once add up.
This script, used by the STIX_ANNOTATE task:

  1. queries each distinct site once: records with the same chromosome,
     POS, SVTYPE, END, SVLEN, CIPOS and CIEND (the only fields STIX
     reads for a query) share one query;
  2. splits the distinct sites into --jobs parts and runs one STIX
     process per part at the same time, in the task folder (which holds
     stix_index, beds/ and the database);
  3. queries the sites of a failed part one at a time; a site that
     still makes STIX fail is left out, as STIX leaves out a site it
     skips, and counted (more than --max-failed-sites stops the task);
  4. writes every input record, in input order, with the STIX_* INFO
     fields of its site's query. Records STIX skipped (it writes only
     sites it could query) are written without STIX_* fields, as STIX
     leaves them out; the frequency step reads both as not assessed.

STIX prints one line per query, with coordinates, to its error stream.
Those lines are kept out of the task log; on a failure only the other
lines of that part are shown.
"""
import argparse
import math
import os
import shutil
import signal
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

KEY_FIELDS = ("SVTYPE", "END", "SVLEN", "CIPOS", "CIEND")
QUERY_LINE = "stix_run_giggle_query:"


def info_map(info):
    out = {}
    if info == ".":
        return out
    for item in info.split(";"):
        k, _, v = item.partition("=")
        out[k] = v
    return out


def site_key(f):
    i = info_map(f[7])
    return (f[0], f[1]) + tuple(i.get(k, "") for k in KEY_FIELDS)


def read_sites(path):
    header, records = [], []
    with open(path) as h:
        for line in h:
            if line.startswith("#"):
                header.append(line)
            elif line.strip():
                records.append(line.rstrip("\n").split("\t"))
    if not header or not header[-1].startswith("#CHROM"):
        sys.exit(f"stix_parallel: {path} has no #CHROM header line")
    return header, records


def distinct_sites(records):
    """Index of the first record of each distinct site, and, for every
    record, the position of its site in that list."""
    first, site_of, seen = [], [], {}
    for n, f in enumerate(records):
        k = site_key(f)
        if k not in seen:
            seen[k] = len(first)
            first.append(n)
        site_of.append(seen[k])
    return first, site_of


def stix_command(a, part, run_dir):
    cmd = []
    if a.container:
        binds = [b for b in (a.bind or "").split(",") if b]
        # STIX reads the parts and the index from run_dir; add it unless
        # a listed host folder already holds it
        real = os.path.realpath(run_dir)
        if not any(real == os.path.realpath(b) or
                   real.startswith(os.path.realpath(b).rstrip("/") + "/") for b in binds):
            binds.append(run_dir)
        cmd = ["apptainer", "exec", "-B", ",".join(binds), a.container]
    db = os.path.basename(a.database)
    return cmd + ["stix", "-i", "stix_index", "-d", db, "-s", str(a.slop),
                  "-v", a.sample_column, "-f", part]


def exit_text(code):
    if code < 0:
        try:
            return f"killed by {signal.Signals(-code).name}"
        except ValueError:
            return f"killed by signal {-code}"
    return f"exit code {code}"


def show_failure(err_path, name, code):
    lines = []
    with open(err_path, errors="replace") as h:
        for line in h:
            if not line.startswith(QUERY_LINE) and not line.startswith("#"):
                lines.append(line.rstrip("\n"))
    print(f"stix_parallel: STIX failed on {name} ({exit_text(code)}); its messages "
          "(query and debug lines left out):", file=sys.stderr)
    for line in lines[-20:]:
        print("  " + line, file=sys.stderr)


def run_parts(a, header, records, chunks, run_dir, parts_dir, prefix, workers):
    """Runs one STIX process per chunk (list of record indexes), at most
    `workers` at once. Returns (name, output path, exit code) per chunk."""
    def one(j):
        part = os.path.join(parts_dir, f"{prefix}_{j}.vcf")
        with open(part, "w") as o:
            o.writelines(header)
            for n in chunks[j]:
                o.write("\t".join(records[n]) + "\n")
        with open(part + ".out", "w") as out, open(part + ".err", "w") as err:
            code = subprocess.run(stix_command(a, part, run_dir), cwd=run_dir,
                                  stdout=out, stderr=err).returncode
        return (f"{prefix} {j}", part, code)
    with ThreadPoolExecutor(max_workers=max(1, workers)) as pool:
        return list(pool.map(one, range(len(chunks))))


def read_output(path, results):
    head = []
    with open(path + ".out") as h:
        for line in h:
            if line.startswith("#"):
                head.append(line)
                continue
            f = line.rstrip("\n").split("\t")
            results[f[2]] = stix_fields(f[7])
    return head


def stix_fields(info):
    return [x for x in info.split(";") if x.startswith("STIX_")] if info != "." else []


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--sites", required=True, help="sites VCF (plain text)")
    p.add_argument("--out", required=True, help="STIX VCF to write")
    p.add_argument("--index", required=True, help="STIX GIGGLE index folder")
    p.add_argument("--beds", required=True, help="the index's evidence files (beds/)")
    p.add_argument("--database", required=True, help="STIX sample database")
    p.add_argument("--slop", type=int, required=True)
    p.add_argument("--sample-column", required=True)
    p.add_argument("--jobs", type=int, default=1, help="STIX processes at once")
    p.add_argument("--min-sites-per-job", type=int, default=50)
    p.add_argument("--container", default="", help="Apptainer image with stix")
    p.add_argument("--bind", default="", help="host folders for apptainer -B, comma-separated")
    p.add_argument("--max-failed-sites", type=int, default=20,
                   help="stop when more distinct sites than this make STIX fail alone")
    p.add_argument("--counts", default="", help="optional counts table to write")
    a = p.parse_args()

    header, records = read_sites(a.sites)
    first, site_of = distinct_sites(records)
    ids = [records[n][2] for n in first]
    if len(set(ids)) != len(ids):
        sys.exit("stix_parallel: two distinct sites share an ID; IDs must be unique")
    jobs = max(1, min(a.jobs, math.ceil(len(first) / max(1, a.min_sites_per_job))))

    run_dir = os.getcwd()
    # the index records its evidence files as beds/<Sample>.bed.gz,
    # relative to the folder STIX runs in
    for name, path in (("stix_index", a.index), ("beds", a.beds)):
        if os.path.realpath(path) != os.path.realpath(os.path.join(run_dir, name)):
            sys.exit(f"stix_parallel: {path} must be ./{name}")
    parts_dir = tempfile.mkdtemp(prefix="stix_parts_", dir=run_dir)
    try:
        size = math.ceil(len(first) / jobs) if first else 0
        chunks = [first[j * size:(j + 1) * size] for j in range(jobs)] if first else [[]]
        stix_header, results = None, {}
        failed_sites, retried = [], 0
        for name, part, code in run_parts(a, header, records, chunks, run_dir,
                                          parts_dir, "part", jobs):
            if code == 0:
                head = read_output(part, results)
                stix_header = stix_header or head
                continue
            show_failure(part + ".err", name, code)
            retried += 1
            singles = [[n] for n in chunks[int(name.split()[-1])]]
            print(f"stix_parallel: querying the {len(singles)} sites of {name} "
                  "one at a time", file=sys.stderr)
            for sname, spart, scode in run_parts(a, header, records, singles, run_dir,
                                                 parts_dir, "site", jobs):
                if scode == 0:
                    head = read_output(spart, results)
                    stix_header = stix_header or head
                else:
                    failed_sites.append(exit_text(scode))
        if failed_sites:
            print(f"stix_parallel: {len(failed_sites)} distinct sites make STIX fail "
                  f"alone ({', '.join(sorted(set(failed_sites)))}); left out", file=sys.stderr)
        if len(failed_sites) > a.max_failed_sites:
            sys.exit(f"stix_parallel: more than {a.max_failed_sites} sites failed; "
                     "stopping, as this looks like a general problem")
        if not stix_header or not stix_header[-1].startswith("#CHROM"):
            sys.exit("stix_parallel: STIX wrote no VCF header")

        written = 0
        with open(a.out, "w") as o:
            o.writelines(stix_header)
            for n, f in enumerate(records):
                extra = results.get(records[first[site_of[n]]][2])
                if extra is None:
                    continue
                g = list(f)
                g[7] = ";".join(([g[7]] if g[7] != "." else []) + extra) or "."
                o.write("\t".join(g) + "\n")
                written += 1
    finally:
        shutil.rmtree(parts_dir, ignore_errors=True)

    if a.counts:
        with open(a.counts, "w") as o:
            o.write("count\tvalue\n")
            for k, v in (("records_read", len(records)), ("distinct_sites", len(first)),
                         ("stix_processes", jobs),
                         ("distinct_sites_queried", len(results)),
                         ("parts_retried_site_by_site", retried),
                         ("distinct_sites_stix_failed_on", len(failed_sites)),
                         ("records_written", written),
                         ("records_skipped_by_stix", len(records) - written)):
                o.write(f"{k}\t{v}\n")


if __name__ == "__main__":
    main()
