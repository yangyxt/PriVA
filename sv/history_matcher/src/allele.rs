//! Matching by allele: history entries with coordinates (built from
//! ClinVar's summary table) compared with query records of the same
//! allele class. "Same variant" follows the rules of the revised TruVari
//! (interval_sv_merger, branch rust_interval_merger, src/matching.rs):
//! the interval rule (mutual overlap and size similarity), the insertion
//! rule (distance and size similarity; no sequences here) and a
//! duplication read as an insertion at the point of its segment nearest
//! to the insertion. Entries that fail it can still be related by overlap
//! ("same event", containment), which history needs and merging does not.

use crate::clinvar;
use crate::table::{int, open_in, open_out, write_counts, Header, EMPTY};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::{BufRead, Write};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Class {
    Deletion,
    Duplication,
    Insertion,
    Indel,
    Inversion,
    CopyNumberLoss,
    CopyNumberGain,
    Rearrangement,
    Breakend,
    /// a rearrangement given as breakpoints (DGAP): two to four points
    Junction,
}

impl Class {
    pub fn name(self) -> &'static str {
        match self {
            Class::Deletion => "deletion",
            Class::Duplication => "duplication",
            Class::Insertion => "insertion",
            Class::Indel => "indel",
            Class::Inversion => "inversion",
            Class::CopyNumberLoss => "copy_number_loss",
            Class::CopyNumberGain => "copy_number_gain",
            Class::Rearrangement => "rearrangement",
            Class::Breakend => "breakend",
            Class::Junction => "junction",
        }
    }
    pub fn from_name(t: &str) -> Option<Class> {
        [
            Class::Deletion, Class::Duplication, Class::Insertion, Class::Indel,
            Class::Inversion, Class::CopyNumberLoss, Class::CopyNumberGain,
            Class::Rearrangement, Class::Breakend, Class::Junction,
        ]
        .into_iter()
        .find(|c| c.name() == t)
    }
}

/// Which rule compares a query class with an entry class.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Rule {
    Interval,
    Overlap,
    InsertionToInsertion,
    InsertionToDuplication,
    BreakendNear,
}

pub fn rules_for(query: Class) -> &'static [(Class, Rule)] {
    use Class::*;
    use Rule::*;
    match query {
        Deletion => &[(Deletion, Interval), (Indel, Interval), (CopyNumberLoss, Overlap)],
        Indel => &[(Indel, Interval), (Deletion, Interval)],
        Duplication => &[(Duplication, Interval), (CopyNumberGain, Overlap)],
        Inversion => &[(Inversion, Interval)],
        Insertion => &[(Insertion, InsertionToInsertion), (Duplication, InsertionToDuplication)],
        CopyNumberLoss => &[(CopyNumberLoss, Overlap), (Deletion, Overlap)],
        CopyNumberGain => &[(CopyNumberGain, Overlap), (Duplication, Overlap)],
        Breakend => &[(Rearrangement, BreakendNear)],
        Rearrangement | Junction => &[],
    }
}

pub fn norm_chrom(c: &str) -> String {
    let c = c.strip_prefix("chr").unwrap_or(c);
    if c == "M" { "MT".to_string() } else { c.to_string() }
}

#[derive(Clone, Copy)]
pub struct Thresholds {
    /// revised TruVari --min-overlap (shared length / longer interval)
    pub min_overlap: f64,
    /// revised TruVari --min-size-similarity (shorter / longer)
    pub min_size_similarity: f64,
    /// revised TruVari --insertion-distance
    pub insertion_distance: i64,
    /// revised TruVari --junction-distance (window on each side)
    pub junction_distance: i64,
    /// mutual overlap for "same event" (history only)
    pub same_event_overlap: f64,
    /// share for the two "inside" relations (history only)
    pub contained: f64,
}

#[derive(Clone, Debug)]
pub struct Span {
    pub start: i64,
    pub end: i64,
    /// 0 when unknown
    pub size: i64,
}

pub struct Outcome {
    pub relation: &'static str,
    pub start_distance: Option<i64>,
    pub end_distance: Option<i64>,
    pub size_ratio: Option<f64>,
    pub reciprocal: Option<f64>,
    pub query_share: Option<f64>,
    pub entry_share: Option<f64>,
}

/// Size similarity as in TruVari: shorter / longer; an unknown length (0)
/// counts as one base, so it never resembles a known one.
fn ratio(a: i64, b: i64) -> Option<f64> {
    let (a, b) = (a.max(1), b.max(1));
    Some(a.min(b) as f64 / a.max(b) as f64)
}

/// Overlapping bases and the share of each span they cover.
fn shares(q: &Span, e: &Span) -> (i64, f64, f64) {
    let ov = (q.end.min(e.end) - q.start.max(e.start) + 1).max(0);
    let qlen = (q.end - q.start + 1).max(1);
    let elen = (e.end - e.start + 1).max(1);
    (ov, ov as f64 / qlen as f64, ov as f64 / elen as f64)
}

fn overlap_relation(q: &Span, e: &Span, t: &Thresholds) -> Option<Outcome> {
    let (ov, qs, es) = shares(q, e);
    if ov == 0 {
        return None;
    }
    let relation = if qs.min(es) >= t.same_event_overlap {
        "same_event"
    } else if es >= t.contained {
        "smaller_entry_inside_record"
    } else if qs >= t.contained {
        "record_inside_larger_entry"
    } else {
        return None;
    };
    Some(Outcome {
        relation,
        start_distance: Some((q.start - e.start).abs()),
        end_distance: Some((q.end - e.end).abs()),
        size_ratio: ratio(q.size, e.size),
        reciprocal: Some(qs.min(es)),
        query_share: Some(qs),
        entry_share: Some(es),
    })
}

/// Compares one query span with one entry span under one rule.
pub fn compare(rule: Rule, q: &Span, e: &Span, t: &Thresholds) -> Option<Outcome> {
    match rule {
        Rule::Interval => {
            // the interval rule of the revised TruVari
            let (_, qs, es) = shares(q, e);
            let mutual = qs.min(es);
            let r = ratio(q.end - q.start + 1, e.end - e.start + 1);
            if mutual >= t.min_overlap && r.map_or(false, |r| r >= t.min_size_similarity) {
                return Some(Outcome {
                    relation: "same_variant",
                    start_distance: Some((q.start - e.start).abs()),
                    end_distance: Some((q.end - e.end).abs()),
                    size_ratio: r,
                    reciprocal: Some(mutual),
                    query_share: Some(qs),
                    entry_share: Some(es),
                });
            }
            overlap_relation(q, e, t)
        }
        Rule::Overlap => overlap_relation(q, e, t),
        Rule::InsertionToInsertion => {
            // the insertion rule without sequences: distance and size
            let d = (q.start - e.start).abs();
            if d > t.insertion_distance {
                return None;
            }
            let base = Outcome {
                relation: "",
                start_distance: Some(d),
                end_distance: None,
                size_ratio: ratio(q.size, e.size),
                reciprocal: None,
                query_share: None,
                entry_share: None,
            };
            if e.size == 0 {
                // TruVari never matches an unknown length; kept as a weak
                // relation for history only
                return Some(Outcome { relation: "nearby_insertion_size_unknown", ..base });
            }
            match base.size_ratio {
                Some(r) if r >= t.min_size_similarity => Some(Outcome { relation: "same_variant", ..base }),
                _ => None,
            }
        }
        Rule::InsertionToDuplication => {
            // the duplication read as one copy inserted at the point of its
            // segment nearest to the insertion (inside the segment: 0)
            let point = q.start.clamp(e.start, e.end);
            let d = (q.start - point).abs();
            let r = ratio(q.size, e.end - e.start + 1);
            if d <= t.insertion_distance && r.map_or(false, |r| r >= t.min_size_similarity) {
                Some(Outcome {
                    relation: "insertion_matches_duplication",
                    start_distance: Some(d),
                    end_distance: None,
                    size_ratio: r,
                    reciprocal: None,
                    query_share: None,
                    entry_share: None,
                })
            } else {
                None
            }
        }
        Rule::BreakendNear => {
            // junction windows of the revised TruVari: each side
            // --junction-distance, so under twice that apart; the query's
            // uncertainty is added by the caller through q.size
            let d = (q.start - e.start).abs().min((q.start - e.end).abs());
            if d == 0 || d < 2 * t.junction_distance + q.size {
                Some(Outcome {
                    relation: "breakend_near_entry_end",
                    start_distance: Some(d),
                    end_distance: None,
                    size_ratio: None,
                    reciprocal: None,
                    query_share: None,
                    entry_share: None,
                })
            } else {
                None
            }
        }
    }
}

pub fn strength(relation: &str) -> i32 {
    match relation {
        "same_variant" | "same_junction" => 6,
        "insertion_matches_duplication" => 5,
        "same_event" => 4,
        "smaller_entry_inside_record" => 3,
        "record_inside_larger_entry" => 2,
        "nearby_insertion_size_unknown" | "breakend_near_entry_end" | "one_end_near" => 1,
        _ => 0,
    }
}

// ---------------------------------------------------------------- cache

pub const CACHE_COLUMNS: [&str; 15] = [
    "variation_id",
    "clinvar_type",
    "entry_class",
    "chrom",
    "start",
    "end",
    "size",
    "precise",
    "clinvar_group",
    "stars",
    "review_status",
    "source",
    "release",
    "points",
    "link",
];

fn entry_class(clinvar_type: &str) -> Option<Class> {
    match clinvar_type {
        "Deletion" => Some(Class::Deletion),
        "Duplication" => Some(Class::Duplication),
        "Insertion" => Some(Class::Insertion),
        "Indel" => Some(Class::Indel),
        "Inversion" => Some(Class::Inversion),
        "copy number loss" => Some(Class::CopyNumberLoss),
        "copy number gain" => Some(Class::CopyNumberGain),
        "Translocation" | "Complex" => Some(Class::Rearrangement),
        _ => None,
    }
}

pub struct CacheArgs<'a> {
    pub summary: &'a str,
    /// DGAP breakpoints (dbVar nstd133 GVF) and ClinVar's submission table
    /// for their classifications; both or neither
    pub dgap_gvf: Option<&'a str>,
    pub submissions: Option<&'a str>,
    pub dgap_release: &'a str,
    pub min_size: i64,
    pub release: &'a str,
    pub out: &'a str,
    pub counts: &'a str,
}

/// Allele cache from ClinVar's variant_summary table: GRCh38 rows of the
/// SV and CNV types, 50 bases or more (copy-number and rearrangement
/// records of any size; insertions of unknown size kept).
pub fn build_cache(a: &CacheArgs) -> Result<(), String> {
    let needed = [
        "Type", "ClinicalSignificance", "ReviewStatus", "Assembly", "Chromosome", "Start",
        "Stop", "VariationID", "PositionVCF", "ReferenceAlleleVCF", "AlternateAlleleVCF",
    ];
    let mut lines = open_in(a.summary).map_err(|e| e.to_string())?.lines();
    let head = lines.next().ok_or("empty summary table")?.map_err(|e| e.to_string())?;
    let h = Header::parse(&head, a.summary, &needed)?;
    let mut out = open_out(a.out).map_err(|e| e.to_string())?;
    writeln!(out, "{}", CACHE_COLUMNS.join("\t")).map_err(|e| e.to_string())?;
    let mut seen: HashSet<String> = HashSet::new();
    let mut counts: BTreeMap<String, u64> = BTreeMap::new();
    for line in lines {
        let line = line.map_err(|e| e.to_string())?;
        let f: Vec<&str> = line.split('\t').collect();
        if h.get(&f, "Assembly") != "GRCh38" {
            continue;
        }
        let ty = h.get(&f, "Type");
        let Some(class) = entry_class(ty) else { continue };
        let var = h.get(&f, "VariationID");
        if !seen.insert(var.to_string()) {
            continue;
        }
        *counts.entry(format!("grch38_records:{ty}")).or_default() += 1;
        let (Some(start), Some(stop)) = (int(h.get(&f, "Start")), int(h.get(&f, "Stop"))) else {
            *counts.entry(format!("skipped_no_coordinates:{ty}")).or_default() += 1;
            continue;
        };
        if start <= 0 || stop < start {
            *counts.entry(format!("skipped_no_coordinates:{ty}")).or_default() += 1;
            continue;
        }
        let span = stop - start + 1;
        let (start, end, size) = if class == Class::Insertion {
            let r = h.get(&f, "ReferenceAlleleVCF");
            let al = h.get(&f, "AlternateAlleleVCF");
            let known = r != "na" && al != "na" && r != EMPTY && al != EMPTY && !r.is_empty();
            let size = if known { al.len() as i64 - r.len() as i64 } else { 0 };
            let p = int(h.get(&f, "PositionVCF")).filter(|p| *p > 0).unwrap_or(start);
            (p, p, size.max(0))
        } else {
            (start, stop, span)
        };
        let keep = match class {
            Class::CopyNumberLoss | Class::CopyNumberGain | Class::Rearrangement => true,
            Class::Insertion => size == 0 || size >= a.min_size,
            _ => size >= a.min_size,
        };
        if !keep {
            continue;
        }
        let precise = !matches!(class, Class::CopyNumberLoss | Class::CopyNumberGain | Class::Rearrangement);
        let group = clinvar::group(h.get(&f, "ClinicalSignificance"));
        let review = h.get(&f, "ReviewStatus");
        writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\tClinVar\t{}\t.\t.",
            var, ty, class.name(), norm_chrom(h.get(&f, "Chromosome")), start, end, size,
            if precise { "yes" } else { "no" }, group, clinvar::stars(review), review, a.release
        )
        .map_err(|e| e.to_string())?;
        *counts.entry(format!("entries_written:{}", class.name())).or_default() += 1;
        *counts.entry(format!("entries_written:{}:{group}", class.name())).or_default() += 1;
    }
    match (a.dgap_gvf, a.submissions) {
        (Some(gvf), Some(sub)) => write_dgap(gvf, sub, a.dgap_release, &mut out, &mut counts)?,
        (None, None) => {}
        _ => return Err("--dgap-gvf and --clinvar-submissions go together".into()),
    }
    out.flush().map_err(|e| e.to_string())?;
    let mut items: Vec<(String, String)> = vec![("release".into(), a.release.into())];
    if a.dgap_gvf.is_some() {
        items.push(("dgap_release".into(), a.dgap_release.into()));
    }
    items.extend(counts.into_iter().map(|(k, v)| (k, v.to_string())));
    write_counts(a.counts, &items).map_err(|e| e.to_string())
}

/// RefSeq chromosome accession (NC_000001.11) to a chromosome name.
pub fn nc_chrom(acc: &str) -> Option<String> {
    let core = acc.strip_prefix("NC_")?.split('.').next()?;
    let n: u32 = core.parse().ok()?;
    match n {
        1..=22 => Some(n.to_string()),
        23 => Some("X".into()),
        24 => Some("Y".into()),
        12920 => Some("MT".into()),
        _ => None,
    }
}

struct DgapCall {
    kind: String,
    points: Vec<(String, i64)>,
    scv: String,
    case: String,
}

fn attr<'a>(attrs: &'a str, key: &str) -> &'a str {
    attrs
        .split(';')
        .find_map(|kv| kv.strip_prefix(key).and_then(|v| v.strip_prefix('=')))
        .unwrap_or(EMPTY)
}

/// DGAP calls: the lines of one dbVar call (Name) are its breakpoints.
/// Placements on sequences other than the 24 chromosomes and the
/// mitochondrial genome (alternate loci, unplaced contigs) are skipped and
/// counted.
fn read_dgap(path: &str) -> Result<(BTreeMap<String, DgapCall>, u64), String> {
    let mut calls: BTreeMap<String, DgapCall> = BTreeMap::new();
    let mut skipped = 0u64;
    for line in open_in(path).map_err(|e| e.to_string())?.lines() {
        let line = line.map_err(|e| e.to_string())?;
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 {
            return Err(format!("{path}: short GVF line"));
        }
        let Some(chrom) = nc_chrom(f[0]) else {
            skipped += 1;
            continue;
        };
        let pos = int(f[3]).ok_or(format!("{path}: bad start"))?;
        let name = attr(f[8], "Name").to_string();
        let scv = attr(f[8], "Dbxref")
            .split(',')
            .find_map(|x| x.strip_prefix("ClinVar:"))
            .unwrap_or(EMPTY)
            .split('.')
            .next()
            .unwrap_or(EMPTY)
            .to_string();
        let call = calls.entry(name).or_insert_with(|| DgapCall {
            kind: f[2].to_string(),
            points: vec![],
            scv,
            case: attr(f[8], "sample_name").to_string(),
        });
        call.points.push((chrom, pos));
    }
    Ok((calls, skipped))
}

/// Classification and review status of the wanted ClinVar submissions.
fn read_submissions(
    path: &str,
    wanted: &HashSet<String>,
) -> Result<HashMap<String, (String, String)>, String> {
    let mut found = HashMap::new();
    let mut lines = open_in(path).map_err(|e| e.to_string())?.lines();
    let mut header = None;
    for line in lines.by_ref() {
        let line = line.map_err(|e| e.to_string())?;
        // the column header; comment lines above it describe the columns
        if line.starts_with("#VariationID\t") {
            header = Some(Header::parse(&line, path, &["ClinicalSignificance", "ReviewStatus", "SCV"])?);
            break;
        }
    }
    let h = header.ok_or(format!("{path}: no #VariationID header line"))?;
    for line in lines {
        let line = line.map_err(|e| e.to_string())?;
        let f: Vec<&str> = line.split('\t').collect();
        let scv = h.get(&f, "SCV").split('.').next().unwrap_or(EMPTY);
        if wanted.contains(scv) {
            found.insert(
                scv.to_string(),
                (h.get(&f, "ClinicalSignificance").to_string(), h.get(&f, "ReviewStatus").to_string()),
            );
        }
    }
    Ok(found)
}

fn write_dgap(
    gvf: &str,
    submissions: &str,
    release: &str,
    out: &mut Box<dyn std::io::Write>,
    counts: &mut BTreeMap<String, u64>,
) -> Result<(), String> {
    let (calls, skipped) = read_dgap(gvf)?;
    counts.insert("dgap_placements_off_chromosomes_skipped".into(), skipped);
    let wanted: HashSet<String> = calls.values().map(|c| c.scv.clone()).collect();
    let classes = read_submissions(submissions, &wanted)?;
    let mut per_case: HashMap<&str, usize> = HashMap::new();
    for c in calls.values() {
        *per_case.entry(c.case.as_str()).or_default() += 1;
    }
    for (name, c) in &calls {
        let (sig, review) = classes
            .get(&c.scv)
            .cloned()
            .unwrap_or_else(|| (EMPTY.to_string(), EMPTY.to_string()));
        if !classes.contains_key(&c.scv) {
            *counts.entry("dgap_calls_without_classification".into()).or_default() += 1;
        }
        let group = clinvar::group(&sig);
        let points: Vec<String> = c.points.iter().map(|(ch, p)| format!("{ch}:{p}")).collect();
        let one_chrom = c.points.iter().all(|(ch, _)| *ch == c.points[0].0);
        let (class, start, end) = match c.kind.as_str() {
            "copy_number_loss" | "copy_number_gain" if one_chrom => {
                let lo = c.points.iter().map(|p| p.1).min().unwrap_or(0);
                let hi = c.points.iter().map(|p| p.1).max().unwrap_or(0);
                let k = if c.kind == "copy_number_loss" { Class::CopyNumberLoss } else { Class::CopyNumberGain };
                (k, lo, hi)
            }
            _ => (Class::Junction, c.points[0].1, c.points[0].1),
        };
        let size = if class == Class::Junction { 0 } else { end - start + 1 };
        writeln!(
            out,
            "{name}\t{}\t{}\t{}\t{start}\t{end}\t{size}\tyes\t{group}\t{}\t{review}\tDGAP\t{release}\t{}\t{}",
            c.kind, class.name(), c.points[0].0, clinvar::stars(&review), points.join(";"),
            format!("{};{};calls_in_case={}", c.scv, c.case, per_case[c.case.as_str()])
        )
        .map_err(|e| e.to_string())?;
        *counts.entry(format!("dgap_calls:{}", c.kind)).or_default() += 1;
        *counts.entry(format!("dgap_calls:{}:{group}", c.kind)).or_default() += 1;
    }
    counts.insert("dgap_cases".into(), per_case.len() as u64);
    Ok(())
}

// -------------------------------------------------------------- matcher

struct Entry {
    fields: Vec<String>,
    class: Class,
    span: Span,
}

/// Query class from the Nirvana reader's record columns; None when the
/// record is a small variant or of a kind this matcher does not handle.
pub fn query_class(variant_type: &str, size: i64, min_size: i64) -> Option<Class> {
    let c = match variant_type {
        "deletion" => Class::Deletion,
        "insertion" | "mobile_element_insertion" => Class::Insertion,
        "delins" | "indel" => Class::Indel,
        "tandem_duplication" | "duplication" => Class::Duplication,
        "inversion" => Class::Inversion,
        "copy_number_loss" => Class::CopyNumberLoss,
        "copy_number_gain" => Class::CopyNumberGain,
        "translocation_breakend" | "translocation" => Class::Breakend,
        _ => return None,
    };
    let sized = matches!(c, Class::Deletion | Class::Insertion | Class::Indel);
    if sized && size < min_size {
        return None;
    }
    Some(c)
}

pub struct MatchArgs<'a> {
    pub records: &'a str,
    pub cache: &'a str,
    pub groups: &'a [String],
    pub thresholds: Thresholds,
    pub min_size: i64,
    pub out: &'a str,
    pub summary: &'a str,
    pub counts: &'a str,
}

pub const MATCH_COLUMNS: [&str; 19] = [
    "variant_id",
    "query_class",
    "query_size",
    "history_variation_id",
    "history_type",
    "history_class",
    "history_size",
    "relation",
    "start_distance",
    "end_distance",
    "size_ratio",
    "reciprocal_overlap",
    "query_covered_share",
    "entry_covered_share",
    "note",
    "clinvar_group",
    "stars",
    "review_status",
    "release",
];

/// Summary columns: these, then `clinvar::Tally::columns(true)`.
pub const SUMMARY_COLUMNS: [&str; 3] = ["variant_id", "query_class", "history_status"];

fn fmt_f(v: Option<f64>) -> String {
    v.map(|x| format!("{x:.4}")).unwrap_or_else(|| EMPTY.to_string())
}
fn fmt_i(v: Option<i64>) -> String {
    v.map(|x| x.to_string()).unwrap_or_else(|| EMPTY.to_string())
}

/// The junction rule of the revised TruVari without directions (DGAP
/// gives none): each query end must lie within the window of a breakpoint
/// (under `allowed` bases apart, or at the same base). Two query ends on
/// two different breakpoints of one call: the same junction. One end only:
/// a weak relation. Returns the relation and the distance at each end.
pub fn junction_relation(
    ends: &[(String, i64)],
    points: &[(String, i64)],
    allowed: i64,
) -> Option<(&'static str, Option<i64>, Option<i64>)> {
    let near = |e: &(String, i64)| -> Vec<(usize, i64)> {
        points
            .iter()
            .enumerate()
            .filter(|(_, p)| p.0 == e.0)
            .map(|(j, p)| (j, (p.1 - e.1).abs()))
            .filter(|(_, d)| *d == 0 || *d < allowed)
            .collect()
    };
    let m: Vec<Vec<(usize, i64)>> = ends.iter().map(near).collect();
    if m.len() == 2 {
        let mut best: Option<(i64, i64)> = None;
        for (j0, d0) in &m[0] {
            for (j1, d1) in &m[1] {
                if j0 != j1 && best.map_or(true, |(b0, b1)| d0 + d1 < b0 + b1) {
                    best = Some((*d0, *d1));
                }
            }
        }
        if let Some((d0, d1)) = best {
            return Some(("same_junction", Some(d0), Some(d1)));
        }
    }
    let d: Vec<Option<i64>> = m.iter().map(|v| v.iter().map(|x| x.1).min()).collect();
    if d.iter().any(Option::is_some) {
        return Some(("one_end_near", d.first().copied().flatten(), d.get(1).copied().flatten()));
    }
    None
}

fn parse_points(text: &str) -> Vec<(String, i64)> {
    text.split(';')
        .filter_map(|x| {
            let (c, p) = x.rsplit_once(':')?;
            Some((norm_chrom(c), p.parse().ok()?))
        })
        .collect()
}

pub fn match_alleles(a: &MatchArgs) -> Result<(), String> {
    let groups: HashSet<&str> = a.groups.iter().map(String::as_str).collect();
    let mut by_chrom: HashMap<String, Vec<Entry>> = HashMap::new();
    let mut lines = open_in(a.cache).map_err(|e| e.to_string())?.lines();
    let head = lines.next().ok_or("empty cache")?.map_err(|e| e.to_string())?;
    let h = Header::parse(&head, a.cache, &CACHE_COLUMNS)?;
    let mut loaded = 0u64;
    // junctions (DGAP): their breakpoints, indexed by chromosome
    let mut junctions: Vec<(Vec<String>, Vec<(String, i64)>)> = Vec::new();
    let mut jindex: HashMap<String, Vec<(i64, usize)>> = HashMap::new();
    for line in lines {
        let line = line.map_err(|e| e.to_string())?;
        let f: Vec<&str> = line.split('\t').collect();
        if !clinvar::keep(&groups, h.get(&f, "clinvar_group")) {
            continue;
        }
        let class = Class::from_name(h.get(&f, "entry_class"))
            .ok_or(format!("{}: unknown class {}", a.cache, h.get(&f, "entry_class")))?;
        if class == Class::Junction {
            let points = parse_points(h.get(&f, "points"));
            for (c, p) in &points {
                jindex.entry(c.clone()).or_default().push((*p, junctions.len()));
            }
            junctions.push((CACHE_COLUMNS.iter().map(|c| h.get(&f, c).to_string()).collect(), points));
            loaded += 1;
            continue;
        }
        let (Some(s), Some(e), Some(z)) =
            (int(h.get(&f, "start")), int(h.get(&f, "end")), int(h.get(&f, "size")))
        else {
            return Err(format!("{}: bad coordinates", a.cache));
        };
        by_chrom.entry(norm_chrom(h.get(&f, "chrom"))).or_default().push(Entry {
            fields: CACHE_COLUMNS.iter().map(|c| h.get(&f, c).to_string()).collect(),
            class,
            span: Span { start: s, end: e, size: z },
        });
        loaded += 1;
    }
    for v in jindex.values_mut() {
        v.sort();
    }
    let mut longest: HashMap<String, i64> = HashMap::new();
    for (c, v) in by_chrom.iter_mut() {
        v.sort_by_key(|e| e.span.start);
        longest.insert(c.clone(), v.iter().map(|e| e.span.end - e.span.start + 1).max().unwrap_or(0));
    }
    let col = |n: &str| CACHE_COLUMNS.iter().position(|c| *c == n).unwrap();
    let (c_var, c_type, c_group, c_stars, c_review, c_release, c_source) = (
        col("variation_id"), col("clinvar_type"), col("clinvar_group"), col("stars"),
        col("review_status"), col("release"), col("source"),
    );

    let needed = ["variant_id", "chrom", "pos", "end", "variant_type", "sv_length", "ref_length", "alt_length"];
    let mut lines = open_in(a.records).map_err(|e| e.to_string())?.lines();
    let head = lines.next().ok_or("empty record table")?.map_err(|e| e.to_string())?;
    let q = Header::parse(&head, a.records, &needed)?;
    let mut out = open_out(a.out).map_err(|e| e.to_string())?;
    let mut sum = open_out(a.summary).map_err(|e| e.to_string())?;
    writeln!(out, "{}", MATCH_COLUMNS.join("\t")).map_err(|e| e.to_string())?;
    let mut head: Vec<&str> = SUMMARY_COLUMNS.to_vec();
    head.extend(clinvar::Tally::columns(true));
    writeln!(sum, "{}", head.join("\t")).map_err(|e| e.to_string())?;
    let mut counts: BTreeMap<String, u64> = BTreeMap::new();
    let t = &a.thresholds;
    let reach = t.insertion_distance.max(2 * t.junction_distance) + 1_000;
    for line in lines {
        let line = line.map_err(|e| e.to_string())?;
        let f: Vec<&str> = line.split('\t').collect();
        *counts.entry("records_read".into()).or_default() += 1;
        let vt = q.get(&f, "variant_type");
        let pos = int(q.get(&f, "pos")).ok_or(format!("{}: bad pos", a.records))?;
        let end = int(q.get(&f, "end")).unwrap_or(pos);
        let size = match int(q.get(&f, "sv_length")) {
            Some(s) if s != 0 => s.abs(),
            _ => {
                let r = int(q.get(&f, "ref_length")).unwrap_or(0);
                let al = int(q.get(&f, "alt_length")).unwrap_or(0);
                if matches!(vt, "deletion" | "insertion" | "delins" | "indel") {
                    (al - r).abs()
                } else {
                    (end - pos).abs()
                }
            }
        };
        let vid = q.get(&f, "variant_id");
        let Some(class) = query_class(vt, size, a.min_size) else {
            *counts.entry("records_not_handled".into()).or_default() += 1;
            writeln!(sum, "{vid}\t{EMPTY}\tclass_not_handled\t{}",
                clinvar::Tally::default().fields(true).join("\t"))
                .map_err(|e| e.to_string())?;
            continue;
        };
        *counts.entry(format!("records_by_class:{}", class.name())).or_default() += 1;
        // for a breakend, size carries the position uncertainty (CIPOS)
        let ci = q.get(&f, "ci_pos").split(|c: char| !(c.is_ascii_digit()))
            .filter_map(|x| x.parse::<i64>().ok()).max().unwrap_or(0);
        let span = match class {
            Class::Breakend => Span { start: pos, end: pos, size: ci },
            Class::Insertion => Span { start: pos, end: pos, size },
            _ if end > pos => Span { start: pos + 1, end, size: if size > 0 { size } else { end - pos } },
            _ => Span { start: pos, end: pos, size },
        };
        let chrom = norm_chrom(q.get(&f, "chrom"));
        let mut tally = clinvar::Tally::default();
        if let Some(entries) = by_chrom.get(&chrom) {
            let lo = span.start - longest[&chrom] - reach;
            let first = entries.partition_point(|e| e.span.start < lo);
            for e in &entries[first..] {
                if e.span.start > span.end + reach {
                    break;
                }
                for (ec, rule) in rules_for(class) {
                    if *ec != e.class {
                        continue;
                    }
                    let Some(o) = compare(*rule, &span, &e.span, t) else { continue };
                    let note = if e.fields[c_source] == "DGAP" {
                        "case_level_classification"
                    } else if class == Class::Duplication && e.class == Class::CopyNumberGain {
                        "one_extra_copy_assumed"
                    } else {
                        EMPTY
                    };
                    tally.add(&e.fields[c_group], strength(o.relation),
                        int(&e.fields[c_stars]).unwrap_or(0), o.relation);
                    writeln!(
                        out,
                        "{vid}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{note}\t{}\t{}\t{}\t{}",
                        class.name(), span.size, e.fields[c_var], e.fields[c_type], e.class.name(),
                        e.span.size, o.relation, fmt_i(o.start_distance), fmt_i(o.end_distance),
                        fmt_f(o.size_ratio), fmt_f(o.reciprocal), fmt_f(o.query_share),
                        fmt_f(o.entry_share), e.fields[c_group], e.fields[c_stars],
                        e.fields[c_review], e.fields[c_release]
                    )
                    .map_err(|e| e.to_string())?;
                    *counts.entry(format!("matches:{}:{}", class.name(), o.relation)).or_default() += 1;
                }
            }
        }
        // junction rule against DGAP breakpoints
        if matches!(class, Class::Breakend | Class::Inversion) && !junctions.is_empty() {
            let mut ends = vec![(chrom.clone(), if class == Class::Inversion { pos + 1 } else { pos })];
            if class == Class::Inversion {
                ends.push((chrom.clone(), end));
            } else if let Some(mp) = int(q.get(&f, "mate_pos")) {
                let mc = q.get(&f, "mate_chrom");
                if mc != EMPTY {
                    ends.push((norm_chrom(mc), mp));
                }
            }
            let ci_end = q.get(&f, "ci_end").split(|c: char| !(c.is_ascii_digit()))
                .filter_map(|x| x.parse::<i64>().ok()).max().unwrap_or(0);
            let allowed = 2 * t.junction_distance + ci.max(ci_end);
            let mut cand: Vec<usize> = Vec::new();
            for (c, p) in &ends {
                if let Some(v) = jindex.get(c) {
                    let lo = v.partition_point(|x| x.0 < p - allowed);
                    for (pp, idx) in &v[lo..] {
                        if *pp > p + allowed {
                            break;
                        }
                        cand.push(*idx);
                    }
                }
            }
            cand.sort_unstable();
            cand.dedup();
            for idx in cand {
                let (fields, points) = &junctions[idx];
                let Some((rel, d0, d1)) = junction_relation(&ends, points, allowed) else { continue };
                tally.add(&fields[c_group], strength(rel), int(&fields[c_stars]).unwrap_or(0), rel);
                writeln!(
                    out,
                    "{vid}\t{}\t{}\t{}\t{}\tjunction\t0\t{rel}\t{}\t{}\t.\t.\t.\t.\tcase_level_classification\t{}\t{}\t{}\t{}",
                    class.name(), span.size, fields[c_var], fields[c_type], fmt_i(d0), fmt_i(d1),
                    fields[c_group], fields[c_stars], fields[c_review], fields[c_release]
                )
                .map_err(|e| e.to_string())?;
                *counts.entry(format!("matches:{}:{rel}", class.name())).or_default() += 1;
            }
        }
        let status = if tally.total() > 0 { "matched" } else { "no_entry" };
        *counts.entry(format!("records_by_status:{status}")).or_default() += 1;
        writeln!(sum, "{vid}\t{}\t{status}\t{}", class.name(), tally.fields(true).join("\t"))
            .map_err(|e| e.to_string())?;
    }
    out.flush().map_err(|e| e.to_string())?;
    sum.flush().map_err(|e| e.to_string())?;
    let mut items: Vec<(String, String)> = vec![("cache_entries_loaded".into(), loaded.to_string())];
    items.extend(counts.into_iter().map(|(k, v)| (k, v.to_string())));
    write_counts(a.counts, &items).map_err(|e| e.to_string())
}

#[cfg(test)]
mod tests {
    use super::*;

    const T: Thresholds = Thresholds {
        min_overlap: 0.8,
        min_size_similarity: 0.95,
        insertion_distance: 500,
        junction_distance: 100,
        same_event_overlap: 0.5,
        contained: 0.999,
    };

    fn sp(s: i64, e: i64) -> Span {
        Span { start: s, end: e, size: e - s + 1 }
    }

    #[test]
    fn truvari_rule_for_precise_deletions() {
        // three bases apart: same variant by the interval rule (Nirvana
        // would not list it: its start differs)
        let o = compare(Rule::Interval, &sp(1001, 2000), &sp(1004, 2002), &T).unwrap();
        assert_eq!(o.relation, "same_variant");
        // mutual overlap 0.7: not the same variant, but the same event
        let o = compare(Rule::Interval, &sp(1001, 3000), &sp(1601, 3500), &T).unwrap();
        assert_eq!(o.relation, "same_event");
        // much larger entry: containment
        let o = compare(Rule::Interval, &sp(1001, 1100), &sp(901, 5000), &T).unwrap();
        assert_eq!(o.relation, "record_inside_larger_entry");
    }

    #[test]
    fn overlap_relations_for_copy_number_entries() {
        let o = compare(Rule::Overlap, &sp(10_000, 12_000), &sp(5_000, 900_000), &T).unwrap();
        assert_eq!(o.relation, "record_inside_larger_entry");
        let o = compare(Rule::Overlap, &sp(5_000, 900_000), &sp(10_000, 12_000), &T).unwrap();
        assert_eq!(o.relation, "smaller_entry_inside_record");
        assert!(compare(Rule::Overlap, &sp(1, 100), &sp(80, 1000), &T).is_none());
    }

    #[test]
    fn insertions() {
        let q = Span { start: 5_000, end: 5_000, size: 300 };
        let e = Span { start: 5_200, end: 5_200, size: 290 };
        let far = Span { start: 5_200, end: 5_200, size: 280 }; // 0.93: too different
        assert!(compare(Rule::InsertionToInsertion, &q, &far, &T).is_none());
        assert_eq!(compare(Rule::InsertionToInsertion, &q, &e, &T).unwrap().relation, "same_variant");
        let e0 = Span { start: 5_100, end: 5_100, size: 0 };
        assert_eq!(
            compare(Rule::InsertionToInsertion, &q, &e0, &T).unwrap().relation,
            "nearby_insertion_size_unknown"
        );
        // a short tandem duplication written as an insertion; a point
        // inside the segment is at distance 0
        let dup = sp(4_701, 5_000);
        let inside = Span { start: 4_800, end: 4_800, size: 300 };
        assert_eq!(compare(Rule::InsertionToDuplication, &inside, &dup, &T).unwrap().start_distance, Some(0));
        assert_eq!(
            compare(Rule::InsertionToDuplication, &q, &dup, &T).unwrap().relation,
            "insertion_matches_duplication"
        );
    }

    #[test]
    fn dgap_junctions() {
        let pts = vec![("16".to_string(), 75_837_526), ("9".to_string(), 357_742)];
        let e = |c: &str, p: i64| (c.to_string(), p);
        // both ends near the two breakpoints, in either order
        assert_eq!(junction_relation(&[e("9", 357_800), e("16", 75_837_500)], &pts, 200).unwrap().0, "same_junction");
        // one end only
        assert_eq!(junction_relation(&[e("9", 357_800), e("16", 70_000_000)], &pts, 200).unwrap().0, "one_end_near");
        // window: under 200 bases apart
        assert!(junction_relation(&[e("9", 357_942)], &pts, 200).is_none());
        assert_eq!(junction_relation(&[e("9", 357_941)], &pts, 200).unwrap().0, "one_end_near");
        // two query ends at the same breakpoint are not a junction
        assert_eq!(junction_relation(&[e("9", 357_740), e("9", 357_745)], &pts, 200).unwrap().0, "one_end_near");
        assert_eq!(nc_chrom("NC_000023.11").as_deref(), Some("X"));
        assert_eq!(nc_chrom("NC_000002.12").as_deref(), Some("2"));
        assert_eq!(parse_points("16:75837526;9:357742"), pts);
    }

    #[test]
    fn query_classes() {
        assert_eq!(query_class("deletion", 49, 50), None);
        assert_eq!(query_class("deletion", 50, 50), Some(Class::Deletion));
        assert_eq!(query_class("tandem_duplication", 0, 50), Some(Class::Duplication));
        assert_eq!(query_class("SNV", 1, 50), None);
        assert_eq!(query_class("translocation", 0, 50), Some(Class::Breakend));
        assert_eq!(rules_for(Class::Duplication)[1], (Class::CopyNumberGain, Rule::Overlap));
        // breakend window: under 2 x 100 bases plus its uncertainty
        let b = Span { start: 1_000, end: 1_000, size: 0 };
        assert!(compare(Rule::BreakendNear, &b, &sp(1_150, 9_000), &T).is_some());
        assert!(compare(Rule::BreakendNear, &b, &sp(1_250, 9_000), &T).is_none());
        let b_ci = Span { start: 1_000, end: 1_000, size: 100 };
        assert!(compare(Rule::BreakendNear, &b_ci, &sp(1_250, 9_000), &T).is_some());
    }
}
