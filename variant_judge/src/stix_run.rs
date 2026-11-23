//! Runs STIX on a sites VCF in parallel and writes one STIX VCF.
//!
//! STIX (github.com/ryanlayer/stix, stix -f) reloads its GIGGLE index for
//! every site it queries, so one process manages about 0.5 to 2 sites per
//! second. The time is spent in STIX itself: a node-local copy of the index
//! was no faster (HGSC, 2026-11-17), but processes running at once add up.
//! This step:
//!
//!   1. queries each distinct site once: records with the same chromosome,
//!      POS, SVTYPE, END, SVLEN, CIPOS and CIEND (the only fields STIX reads
//!      for a query) share one query;
//!   2. splits the distinct sites into --jobs parts and runs one STIX process
//!      per part at the same time, in the task folder (which holds
//!      stix_index, beds/ and the database);
//!   3. queries the sites of a failed part one at a time; a site that still
//!      makes STIX fail is left out, as STIX leaves out a site it skips, and
//!      counted (more than --max-failed-sites stops the task);
//!   4. writes every input record, in input order, with the STIX_* INFO
//!      fields of its site's query. Records STIX skipped (it writes only
//!      sites it could query) are left out, as STIX leaves them out; the
//!      frequency step reads both as not assessed.
//!
//! STIX prints one line per query, with coordinates, to its error stream.
//! Those lines are kept out of the task log; on a failure only the other
//! lines of that part are shown.
use crate::io::{create, open, put_str, Res};
use crate::text::{fields, EMPTY};
use clap::Args as ClapArgs;
use std::collections::{BTreeSet, HashMap};
use std::fs::{self, File};
use std::io::{BufRead, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, ExitStatus};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

#[derive(ClapArgs)]
pub struct Args {
    /// Sites VCF (plain text)
    #[arg(long)]
    pub sites: String,
    /// STIX VCF to write
    #[arg(long)]
    pub out: String,
    /// STIX GIGGLE index folder
    #[arg(long)]
    pub index: String,
    /// The index's evidence files (beds/)
    #[arg(long)]
    pub beds: String,
    /// STIX sample database
    #[arg(long)]
    pub database: String,
    #[arg(long)]
    pub slop: u64,
    #[arg(long)]
    pub sample_column: String,
    /// STIX processes at once
    #[arg(long, default_value_t = 1)]
    pub jobs: usize,
    #[arg(long, default_value_t = 50)]
    pub min_sites_per_job: usize,
    /// Apptainer image with stix
    #[arg(long)]
    pub container: Option<String>,
    /// Host folders for apptainer -B, comma-separated
    #[arg(long, default_value = "")]
    pub bind: String,
    /// Stop when more distinct sites than this make STIX fail alone
    #[arg(long, default_value_t = 20)]
    pub max_failed_sites: usize,
    /// Optional counts table to write
    #[arg(long)]
    pub counts: Option<String>,
}

const KEY_FIELDS: [&str; 5] = ["SVTYPE", "END", "SVLEN", "CIPOS", "CIEND"];
const QUERY_LINE: &str = "stix_run_giggle_query:";

/// The fields STIX reads for a query.
fn site_key(f: &[String]) -> Vec<String> {
    let mut key = vec![f[0].clone(), f[1].clone()];
    for name in KEY_FIELDS {
        // the last value of a repeated field
        let value = f[7].split(';').filter_map(|i| {
            let (k, v) = i.split_once('=').unwrap_or((i, ""));
            (k == name).then_some(v)
        }).last();
        key.push(value.unwrap_or("").to_string());
    }
    key
}

fn read_sites(path: &str) -> Res<(Vec<String>, Vec<Vec<String>>)> {
    let (mut header, mut records) = (Vec::new(), Vec::new());
    for line in open(path)?.lines() {
        let line = line.map_err(|e| format!("{}: {}", path, e))?;
        if line.starts_with('#') {
            header.push(line);
        } else if !line.trim().is_empty() {
            let f: Vec<String> = fields(&line).into_iter().map(String::from).collect();
            if f.len() < 8 {
                return Err(format!("{}: a record has fewer than 8 columns", path));
            }
            records.push(f);
        }
    }
    if !header.last().is_some_and(|h| h.starts_with("#CHROM")) {
        return Err(format!("{} has no #CHROM header line", path));
    }
    Ok((header, records))
}

/// Index of the first record of each distinct site, and for every record the
/// position of its site in that list.
fn distinct_sites(records: &[Vec<String>]) -> (Vec<usize>, Vec<usize>) {
    let (mut first, mut site_of, mut seen) = (Vec::new(), Vec::new(), HashMap::new());
    for (n, f) in records.iter().enumerate() {
        let next = first.len();
        let at = *seen.entry(site_key(f)).or_insert(next);
        if at == next {
            first.push(n);
        }
        site_of.push(at);
    }
    (first, site_of)
}

fn stix_command(a: &Args, part: &Path, run_dir: &Path) -> Command {
    let mut words: Vec<String> = Vec::new();
    if let Some(image) = &a.container {
        let mut binds: Vec<String> = a.bind.split(',').filter(|b| !b.is_empty()).map(String::from).collect();
        // STIX reads the parts and the index from run_dir; add it unless a
        // listed host folder already holds it
        let held = |b: &String| fs::canonicalize(b).is_ok_and(|b| run_dir.starts_with(b));
        if !binds.iter().any(held) {
            binds.push(run_dir.display().to_string());
        }
        words.extend(["apptainer", "exec", "-B"].map(String::from));
        words.extend([binds.join(","), image.clone()]);
    }
    let database = Path::new(&a.database).file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
    words.extend(["stix", "-i", "stix_index", "-d"].map(String::from));
    words.extend([database, "-s".into(), a.slop.to_string(), "-v".into(), a.sample_column.clone(), "-f".into(),
        part.display().to_string()]);
    let mut c = Command::new(&words[0]);
    c.args(&words[1..]).current_dir(run_dir);
    c
}

fn exit_text(status: &ExitStatus) -> String {
    #[cfg(unix)]
    if let Some(signal) = std::os::unix::process::ExitStatusExt::signal(status) {
        return format!("killed by signal {}", signal);
    }
    format!("exit code {}", status.code().unwrap_or(-1))
}

fn show_failure(part: &Path, name: &str, status: &ExitStatus) {
    eprintln!("stix-run: STIX failed on {} ({}); its messages (query and debug lines left out):", name,
        exit_text(status));
    let text = fs::read(with_suffix(part, ".err")).unwrap_or_default();
    let text = String::from_utf8_lossy(&text);
    let lines: Vec<&str> = text.lines().filter(|l| !l.starts_with(QUERY_LINE) && !l.starts_with('#')).collect();
    for l in &lines[lines.len().saturating_sub(20)..] {
        eprintln!("  {}", l);
    }
}

fn with_suffix(part: &Path, suffix: &str) -> PathBuf {
    PathBuf::from(format!("{}{}", part.display(), suffix))
}

type Done = (String, PathBuf, ExitStatus);

/// Runs one STIX process per chunk (list of record indexes), at most
/// `workers` at once; the results in chunk order.
fn run_parts(a: &Args, header: &[String], records: &[Vec<String>], chunks: &[Vec<usize>], run_dir: &Path,
    parts: &Path, prefix: &str, workers: usize) -> Res<Vec<Done>> {
    let one = |j: usize| -> Res<Done> {
        let part = parts.join(format!("{}_{}.vcf", prefix, j));
        let mut w = create(&part.display().to_string())?;
        for h in header {
            writeln!(w, "{}", h).map_err(|e| e.to_string())?;
        }
        for &n in &chunks[j] {
            writeln!(w, "{}", records[n].join("\t")).map_err(|e| e.to_string())?;
        }
        w.flush().map_err(|e| e.to_string())?;
        let file = |s: &str| File::create(with_suffix(&part, s)).map_err(|e| e.to_string());
        let status = stix_command(a, &part, run_dir).stdout(file(".out")?).stderr(file(".err")?).status()
            .map_err(|e| format!("cannot run STIX: {}", e))?;
        Ok((format!("{} {}", prefix, j), part, status))
    };
    let next = AtomicUsize::new(0);
    let done: Mutex<Vec<Option<Res<Done>>>> = Mutex::new((0..chunks.len()).map(|_| None).collect());
    std::thread::scope(|s| {
        for _ in 0..workers.clamp(1, chunks.len().max(1)) {
            s.spawn(|| loop {
                let j = next.fetch_add(1, Ordering::Relaxed);
                if j >= chunks.len() {
                    break;
                }
                let r = one(j);
                done.lock().unwrap()[j] = Some(r);
            });
        }
    });
    done.into_inner().unwrap().into_iter().map(|r| r.unwrap_or_else(|| Err("a part was not run".into()))).collect()
}

/// Adds a part's results (record ID to its STIX_* fields); returns its header.
fn read_output(part: &Path, results: &mut HashMap<String, Vec<String>>) -> Res<Vec<String>> {
    let mut head = Vec::new();
    for line in open(&with_suffix(part, ".out").display().to_string())?.lines() {
        let line = line.map_err(|e| e.to_string())?;
        if line.starts_with('#') {
            head.push(line);
            continue;
        }
        let f = fields(&line);
        if f.len() < 8 {
            return Err("STIX wrote a record with fewer than 8 columns".into());
        }
        let own = f[7].split(';').filter(|x| x.starts_with("STIX_")).map(String::from).collect();
        results.insert(f[2].to_string(), own);
    }
    Ok(head)
}

pub fn run(a: Args) -> Res<()> {
    let (header, records) = read_sites(&a.sites)?;
    let (first, site_of) = distinct_sites(&records);
    let ids: BTreeSet<&str> = first.iter().map(|&n| records[n][2].as_str()).collect();
    if ids.len() != first.len() {
        return Err("two distinct sites share an ID; IDs must be unique".into());
    }
    let jobs = a.jobs.min(first.len().div_ceil(a.min_sites_per_job.max(1))).max(1);
    let here = std::env::current_dir().and_then(fs::canonicalize).map_err(|e| e.to_string())?;
    // the index records its evidence files as beds/<Sample>.bed.gz, relative
    // to the folder STIX runs in
    for (name, path) in [("stix_index", &a.index), ("beds", &a.beds)] {
        if fs::canonicalize(path).ok() != fs::canonicalize(here.join(name)).ok() {
            return Err(format!("{} must be ./{}", path, name));
        }
    }
    let parts = here.join(format!("stix_parts_{}", std::process::id()));
    fs::create_dir(&parts).map_err(|e| format!("{}: {}", parts.display(), e))?;
    let outcome = query(&a, &header, &records, &first, &site_of, jobs, &here, &parts);
    let _ = fs::remove_dir_all(&parts);
    outcome
}

#[allow(clippy::too_many_arguments)]
fn query(a: &Args, header: &[String], records: &[Vec<String>], first: &[usize], site_of: &[usize], jobs: usize,
    here: &Path, parts: &Path) -> Res<()> {
    let size = first.len().div_ceil(jobs);
    let chunks: Vec<Vec<usize>> = if first.is_empty() { vec![Vec::new()] } else {
        (0..jobs).map(|j| first[(j * size).min(first.len())..((j + 1) * size).min(first.len())].to_vec()).collect()
    };
    let mut stix_header: Vec<String> = Vec::new();
    let mut results: HashMap<String, Vec<String>> = HashMap::new();
    let (mut failed, mut retried) = (Vec::new(), 0);
    for (j, (name, part, status)) in run_parts(a, header, records, &chunks, here, parts, "part", jobs)?.into_iter().enumerate() {
        if status.success() {
            let head = read_output(&part, &mut results)?;
            if stix_header.is_empty() {
                stix_header = head;
            }
            continue;
        }
        show_failure(&part, &name, &status);
        retried += 1;
        let singles: Vec<Vec<usize>> = chunks[j].iter().map(|&n| vec![n]).collect();
        eprintln!("stix-run: querying the {} sites of {} one at a time", singles.len(), name);
        for (_, part, status) in run_parts(a, header, records, &singles, here, parts, "site", jobs)? {
            if status.success() {
                let head = read_output(&part, &mut results)?;
                if stix_header.is_empty() {
                    stix_header = head;
                }
            } else {
                failed.push(exit_text(&status));
            }
        }
    }
    if !failed.is_empty() {
        let kinds: BTreeSet<&str> = failed.iter().map(String::as_str).collect();
        eprintln!("stix-run: {} distinct sites make STIX fail alone ({}); left out", failed.len(),
            kinds.into_iter().collect::<Vec<_>>().join(", "));
    }
    if failed.len() > a.max_failed_sites {
        return Err(format!("more than {} sites failed; stopping, as this looks like a general problem",
            a.max_failed_sites));
    }
    if !stix_header.last().is_some_and(|h| h.starts_with("#CHROM")) {
        return Err("STIX wrote no VCF header".into());
    }
    let mut written = 0;
    let mut w = create(&a.out)?;
    for h in &stix_header {
        writeln!(w, "{}", h).map_err(|e| e.to_string())?;
    }
    for (n, f) in records.iter().enumerate() {
        let Some(extra) = results.get(&records[first[site_of[n]]][2]) else { continue };
        let mut info: Vec<&str> = if f[7] == EMPTY { Vec::new() } else { vec![&f[7]] };
        info.extend(extra.iter().map(String::as_str));
        let info = if info.is_empty() { EMPTY.to_string() } else { info.join(";") };
        let mut row: Vec<&str> = f.iter().map(String::as_str).collect();
        row[7] = &info;
        put_str(&mut w, &row)?;
        written += 1;
    }
    w.flush().map_err(|e| e.to_string())?;
    if let Some(path) = &a.counts {
        let rows = [("records_read", records.len()), ("distinct_sites", first.len()), ("stix_processes", jobs),
            ("distinct_sites_queried", results.len()), ("parts_retried_site_by_site", retried),
            ("distinct_sites_stix_failed_on", failed.len()), ("records_written", written),
            ("records_skipped_by_stix", records.len() - written)];
        crate::io::write_counts(path, &rows.map(|(k, v)| (k.to_string(), v.to_string())))?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn record(text: &str) -> Vec<String> {
        text.split(' ').map(String::from).collect()
    }

    #[test]
    fn records_with_the_same_query_share_a_site() {
        let records = [record("chr1 10 A N <DEL> . PASS SVTYPE=DEL;END=90;SVLEN=-80;X=1"),
            record("chr1 10 B N <DEL> . PASS X=2;SVTYPE=DEL;END=90;SVLEN=-80"),
            record("chr1 10 C N <DEL> . PASS SVTYPE=DEL;END=91;SVLEN=-80")];
        assert_eq!(distinct_sites(&records), (vec![0, 2], vec![0, 0, 1]));
    }
}
