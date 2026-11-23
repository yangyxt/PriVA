//! Reads pext over the coding bases each nmd_projector row affects.
//!
//! pext (proportion expressed across transcripts, gnomAD) says how much of a
//! gene's expression includes a base. PriVA reads it through VEP at the
//! variant's own bases and keeps the largest value. For a structural variant
//! the bases that matter are the coding bases of the exons it changes.
//!
//! Region of a row = coding bases of the transcript that lie
//!   (a) in the exons named by nmd_projector's exons_affected, or
//!   (b) inside the record's own span (pos to end).
//!
//! Inputs: an nmd_projector table (columns record, variant_id, chrom, pos,
//! end, transcript_id, exons_affected), the annotation nmd_projector used
//! (GTF or GFF3, plain or .gz), the all-tissue mean pext bigWig and any number
//! of tissue bigWig files.
use crate::gtf::{after_colon, exon_range, gff, quoted};
use crate::io::{create, open, put_str, Res};
use crate::join::Table;
use crate::text::{fields, filled, general, int, item, or_empty, write_items, Tally, EMPTY};
use bigtools::utils::reopen::ReopenableFile;
use bigtools::BigWigRead;
use clap::Args as ClapArgs;
use std::collections::{HashMap, HashSet};
use std::io::{BufRead, Write};
use std::path::Path;

#[derive(ClapArgs)]
pub struct Args {
    #[arg(long)]
    pub nmd_table: String,
    #[arg(long)]
    pub annotation: String,
    #[arg(long)]
    pub pext_mean: String,
    /// Tissue bigWig; may be given repeatedly
    #[arg(long)]
    pub pext_tissue: Vec<String>,
    #[arg(long)]
    pub out: String,
    #[arg(long)]
    pub counts: String,
}

const BASE_COLUMNS: [&str; 9] = ["record", "variant_id", "transcript_id", "expression_lookup_status",
    "expression_region", "coding_bases", "bases_with_pext", "pext_mean_max", "pext_mean_average"];

type Span = (i64, i64);

fn bare_chrom(name: &str) -> String {
    let n = match name.get(..3) {
        Some(p) if p.eq_ignore_ascii_case("chr") => &name[3..],
        _ => name,
    };
    if n == "M" { "MT".into() } else { n.into() }
}

/// Transcript ID and version from a GTF or GFF3 attribute field.
fn attributes(text: &str) -> Option<(&str, &str)> {
    if let Some(id) = quoted(text, "transcript_id") {
        let (id, dotted) = id.split_once('.').unwrap_or((id, ""));
        return Some((id, quoted(text, "transcript_version").unwrap_or(dotted)));
    }
    let found = gff(text, "Parent").or_else(|| gff(text, "ID"))?;
    let found = after_colon(found.split(',').next().unwrap_or(found));
    let (id, dotted) = found.split_once('.').unwrap_or((found, ""));
    Some((id, gff(text, "version").unwrap_or(dotted)))
}

#[derive(Default)]
struct Model {
    chrom: String,
    minus: bool,
    version: String,
    /// In transcript order, number 1 first.
    exons: Vec<Span>,
    coding: Vec<Span>,
}

fn merge(mut spans: Vec<Span>) -> Vec<Span> {
    spans.sort_unstable();
    let mut out: Vec<Span> = Vec::new();
    for (a, b) in spans {
        match out.last_mut() {
            Some(last) if a <= last.1 + 1 => last.1 = last.1.max(b),
            _ => out.push((a, b)),
        }
    }
    out
}

fn clip(spans: &[Span], lo: i64, hi: i64) -> Vec<Span> {
    spans.iter().map(|&(a, b)| (a.max(lo), b.min(hi))).filter(|(a, b)| a <= b).collect()
}

fn load_annotation(path: &str, wanted: &HashSet<String>) -> Res<HashMap<String, Model>> {
    let mut models: HashMap<String, Model> = HashMap::new();
    for line in open(path)?.lines() {
        let line = line.map_err(|e| format!("{}: {}", path, e))?;
        if line.starts_with('#') {
            continue;
        }
        let f = fields(&line);
        if f.len() < 9 || !matches!(f[2], "exon" | "CDS" | "stop_codon" | "transcript" | "mRNA") {
            continue;
        }
        let Some((id, version)) = attributes(f[8]).filter(|(id, _)| wanted.contains(*id)) else { continue };
        let m = models.entry(id.to_string()).or_insert_with(|| Model {
            chrom: bare_chrom(f[0]), minus: f[6] == "-", ..Default::default() });
        if !version.is_empty() && matches!(f[2], "exon" | "transcript" | "mRNA") {
            m.version = version.to_string();
        }
        let number = |s: &str| int(s).ok_or_else(|| format!("{}: '{}' is not a position", path, s));
        let span = (number(f[3])?, number(f[4])?);
        match f[2] {
            "exon" => m.exons.push(span),
            "CDS" | "stop_codon" => m.coding.push(span),
            _ => {}
        }
    }
    for m in models.values_mut() {
        m.exons.sort_unstable();
        m.exons.dedup();
        if m.minus {
            m.exons.reverse();
        }
        m.coding = merge(std::mem::take(&mut m.coding));
    }
    Ok(models)
}

/// A bigWig file, its sequences by name without "chr".
struct Pext {
    bw: BigWigRead<ReopenableFile>,
    names: HashMap<String, (String, i64)>,
}

/// Number, largest and summed values of the bases that have one.
#[derive(Clone, Copy, Default)]
struct Summary {
    bases: u64,
    largest: f64,
    sum: f64,
}

impl Pext {
    fn open(path: &str) -> Res<Pext> {
        let bw = BigWigRead::open_file(path).map_err(|e| format!("not a bigWig file: {}: {}", path, e))?;
        let names = bw.chroms().iter().map(|c| (bare_chrom(&c.name), (c.name.clone(), c.length as i64))).collect();
        Ok(Pext { bw, names })
    }
    fn has(&self, chrom: &str) -> bool {
        self.names.contains_key(chrom)
    }
    fn summary(&mut self, chrom: &str, spans: &[Span]) -> Res<Summary> {
        let (name, length) = self.names[chrom].clone();
        let mut s = Summary { largest: f64::NEG_INFINITY, ..Default::default() };
        let mut lost = 0.0;
        for &(a, b) in spans {
            let (start, end) = (a.max(1) - 1, b.min(length));
            if start >= end {
                continue;
            }
            let values = self.bw.get_interval(&name, start as u32, end as u32).map_err(|e| e.to_string())?;
            for v in values {
                let v = v.map_err(|e| e.to_string())?;
                let x = v.value as f64;
                if x.is_nan() {
                    continue;
                }
                let n = (v.end as i64).min(end) - (v.start as i64).max(start);
                s.largest = s.largest.max(x);
                // summed base by base, with the lost digits kept apart
                for _ in 0..n {
                    let t = s.sum + x;
                    lost += if s.sum.abs() >= x.abs() { (s.sum - t) + x } else { (x - t) + s.sum };
                    s.sum = t;
                }
                s.bases += n.max(0) as u64;
            }
        }
        s.sum += lost;
        Ok(s)
    }
}

pub fn run(a: Args) -> Res<()> {
    let needed = ["record", "variant_id", "chrom", "pos", "end", "transcript_id", "exons_affected"];
    let mut wanted = HashSet::new();
    let mut nmd = Table::open(&a.nmd_table, &needed)?;
    let tx = nmd.col("transcript_id");
    while let Some(f) = nmd.next()? {
        wanted.insert(f[tx].split('.').next().unwrap_or("").to_string());
    }
    let models = load_annotation(&a.annotation, &wanted)?;
    let mut mean = Pext::open(&a.pext_mean)?;
    let mut paths = a.pext_tissue.clone();
    paths.sort();
    let mut tissues: Vec<(String, Pext)> = Vec::new();
    for p in &paths {
        let base = Path::new(p).file_name().and_then(|n| n.to_str()).unwrap_or(p);
        let name: String = base.strip_suffix(".bw").unwrap_or(base).chars()
            .map(|c| if c.is_ascii_alphanumeric() || c == '_' { c } else { '_' }).collect();
        tissues.push((name, Pext::open(p)?));
    }
    let mut columns: Vec<String> = BASE_COLUMNS.iter().map(|s| s.to_string()).collect();
    columns.extend(tissues.iter().map(|(n, _)| format!("pext_{}_max", n)));

    let mut status_count = Tally::default();
    let mut low = 0u64;
    type Read = (Summary, Vec<Option<f64>>);
    let mut memo: HashMap<(String, Vec<Span>), Read> = HashMap::new();
    let mut nmd = Table::open(&a.nmd_table, &needed)?;
    let c = nmd.cols(&needed);
    let mut out = create(&a.out)?;
    put_str(&mut out, &columns.iter().map(String::as_str).collect::<Vec<_>>())?;
    while let Some(f) = nmd.next()? {
        let get = |i: usize| filled(f.get(c[i]).map(String::as_str).unwrap_or(""));
        let full = get(5);
        let (id, version) = full.split_once('.').unwrap_or((full, ""));
        let mut row: Vec<String> = vec![EMPTY.to_string(); columns.len()];
        row[0] = or_empty(get(0)).into();
        row[1] = or_empty(get(1)).into();
        row[2] = or_empty(full).into();
        let mut status = "assessed";
        let mut region: Vec<Span> = Vec::new();
        let model = models.get(id).filter(|m| !m.exons.is_empty());
        match model {
            None => status = "transcript_not_in_annotation",
            Some(m) if !version.is_empty() && !m.version.is_empty() && version != m.version =>
                status = "transcript_version_differs",
            Some(m) => {
                let mut from_exons = Vec::new();
                if !get(6).is_empty() {
                    match exon_range(get(6)) {
                        Some((first, last, total)) if total == m.exons.len() => {
                            let last = last.min(m.exons.len());
                            for &(x, y) in m.exons.get(first.max(1) - 1..last).unwrap_or(&[]) {
                                from_exons.extend(clip(&m.coding, x, y));
                            }
                        }
                        _ => status = "exon_count_differs",
                    }
                }
                let pos = int(get(3));
                let end = if get(4).is_empty() { pos } else { int(get(4)) };
                let from_span = match (pos, end) {
                    (Some(p), Some(e)) if bare_chrom(get(2)) == m.chrom => clip(&m.coding, p.min(e), p.max(e)),
                    _ => Vec::new(),
                };
                if status == "assessed" {
                    let source = match (from_exons.is_empty(), from_span.is_empty()) {
                        (false, false) => "both",
                        (false, true) => "affected_exons",
                        _ => "record_span",
                    };
                    region = merge(from_exons.into_iter().chain(from_span).collect());
                    if region.is_empty() {
                        status = "no_coding_bases_affected";
                    } else if !mean.has(&m.chrom) {
                        status = "chromosome_not_in_pext";
                    } else {
                        row[4] = source.into();
                    }
                }
            }
        }
        if !region.is_empty() {
            row[5] = region.iter().map(|(x, y)| y - x + 1).sum::<i64>().to_string();
        }
        if let (true, Some(m)) = (status == "assessed", model) {
            let key = (m.chrom.clone(), region);
            if !memo.contains_key(&key) {
                let s = mean.summary(&key.0, &key.1)?;
                let mut per_tissue = Vec::with_capacity(tissues.len());
                for (_, p) in tissues.iter_mut() {
                    per_tissue.push(if p.has(&key.0) {
                        let t = p.summary(&key.0, &key.1)?;
                        (t.bases > 0).then_some(t.largest)
                    } else {
                        None
                    });
                }
                memo.insert(key.clone(), (s, per_tissue));
            }
            let (s, per_tissue) = &memo[&key];
            row[6] = s.bases.to_string();
            if s.bases == 0 {
                status = "no_pext_value";
            } else {
                row[7] = general(s.largest, 6);
                row[8] = general(s.sum / s.bases as f64, 6);
                low += (s.largest < 0.1) as u64;
            }
            for (i, v) in per_tissue.iter().enumerate() {
                if let Some(v) = v {
                    row[BASE_COLUMNS.len() + i] = general(*v, 6);
                }
            }
        }
        row[3] = status.into();
        status_count.add(status, 1);
        put_str(&mut out, &row.iter().map(String::as_str).collect::<Vec<_>>())?;
    }
    out.flush().map_err(|e| e.to_string())?;
    let mut items = vec![item("rows", status_count.0.values().sum::<u64>())];
    items.extend(status_count.rows().into_iter().map(|(k, n)| (format!("status:{}", k), n)));
    items.push(item("assessed_rows_with_pext_mean_max_below_0.1", low));
    items.push(item("transcripts_read_from_annotation", models.len()));
    items.push(item("tissue_files", tissues.len()));
    write_items(&a.counts, &items)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn spans_and_names() {
        assert_eq!(merge(vec![(30, 40), (1, 10), (11, 20)]), vec![(1, 20), (30, 40)]);
        assert_eq!(clip(&[(1, 10), (20, 30)], 5, 25), vec![(5, 10), (20, 25)]);
        assert_eq!(bare_chrom("chrM"), "MT");
        assert_eq!(bare_chrom("Chr7"), "7");
        assert_eq!(exon_range("3-5/9"), Some((3, 5, 9)));
        assert_eq!(exon_range("3/9"), Some((3, 3, 9)));
        assert_eq!(exon_range("3-/9"), None);
        assert_eq!(attributes("gene_id \"G\"; transcript_id \"T.2\"; transcript_version \"2\";"), Some(("T", "2")));
        assert_eq!(attributes("ID=exon:E;Parent=transcript:T1"), Some(("T1", "")));
    }
}
