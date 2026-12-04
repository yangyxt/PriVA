//! Tests the lost stretch of each nmd_projector row against domain spans.
//!
//! Inputs: an nmd_projector table (0.4.0 or later; columns record,
//! variant_id, transcript_id, protein_position, protein_truncated_fraction,
//! stop_status, ref_protein_length, alt_protein_length); the span table of
//! domain-spans; PriVA's intolerant list, one 'gene ID:source:domain ID' per
//! line; and optionally the judgement table of PriVA's second check
//! (domain-function).
//!
//! One output row per input row. A domain is hit when the lost stretch
//! overlaps at least one copy of it; the space between two copies of a
//! repeated domain is not part of the domain.
use crate::gtf::bare;
use crate::io::{create, put_str, read_lines, Res};
use crate::join::Table;
use crate::text::{filled, float, int, item, or_empty, write_items, yes_no, Tally, EMPTY};
use clap::Args as ClapArgs;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::Write;

#[derive(ClapArgs)]
pub struct Args {
    #[arg(long)]
    pub nmd_table: String,
    #[arg(long)]
    pub spans: String,
    #[arg(long)]
    pub intolerant: String,
    /// Judgement table of the second check
    #[arg(long)]
    pub judgement: Option<String>,
    #[arg(long)]
    pub out: String,
    #[arg(long)]
    pub counts: String,
}

const OUT_COLUMNS: [&str; 16] = ["record", "variant_id", "transcript_id", "gene_id", "lost_stretch",
    "lost_stretch_kind", "domain_lookup_status", "domains_hit_count", "domains_hit", "intolerant_domains_hit_count",
    "intolerant_domains_hit", "second_check_domains_hit_count", "second_check_domains_hit", "functional_domain_hit",
    "interpro_entries_hit", "transcript_intolerant_domain_count"];

type Span = (i64, i64);

struct Stretch {
    first: i64,
    last: i64,
    kind: &'static str,
    length: i64,
}

/// nmd_projector writes 'a/L' both for 'everything from a on' and for one
/// residue with the original stop kept; stop_status tells them apart. 'a-b/L'
/// with nothing lost and a longer protein is an insertion between residues a
/// and b.
fn lost_stretch(position: &str, fraction: &str, stop_status: &str, ref_len: &str, alt_len: &str) -> Option<Stretch> {
    let mut parts = position.split('/');
    let (span, length) = (parts.next()?, int(parts.next()?)?);
    if parts.next().is_some() {
        return None;
    }
    let (first, last) = match span.split_once('-') {
        Some((a, b)) => (int(a)?, int(b)?),
        None => (int(span)?, int(span)?),
    };
    if !(1 <= first && first <= last && last <= length) {
        return None;
    }
    if !span.contains('-') {
        return Some(if stop_status == "normal" {
            Stretch { first, last: first, kind: "range", length }
        } else {
            Stretch { first, last: length, kind: "to_end", length }
        });
    }
    let insertion = match (float(fraction), int(alt_len), int(ref_len)) {
        (Some(f), Some(alt), Some(reference)) => f == 0.0 && alt > reference,
        _ => false,
    };
    let kind = if last == first + 1 && insertion { "insertion_point" } else { "range" };
    Some(Stretch { first, last, kind, length })
}

fn union_length(spans: &[Span]) -> i64 {
    let mut s = spans.to_vec();
    s.sort_unstable();
    let (mut total, mut end) = (0, 0);
    for (a, b) in s {
        if b > end {
            total += b - a.max(end + 1) + 1;
            end = b;
        }
    }
    total
}

fn clipped(spans: &[Span], first: i64, last: i64) -> Vec<Span> {
    spans.iter().map(|&(a, b)| (a.max(first), b.min(last))).filter(|(a, b)| a <= b).collect()
}

#[derive(Default)]
struct Protein {
    /// label ("source:domain ID") to its copies
    spans: BTreeMap<String, Vec<Span>>,
    version: String,
    gene: String,
    /// label to InterPro accession
    entry: HashMap<String, String>,
}

pub fn run(a: Args) -> Res<()> {
    let needed = ["record", "variant_id", "transcript_id", "protein_position", "stop_status"];
    // first pass: which transcripts need spans
    let mut wanted: HashSet<String> = HashSet::new();
    let mut nmd = Table::open(&a.nmd_table, &needed)?;
    fn value<'a>(f: &'a [String], at: Option<usize>) -> &'a str {
        filled(at.and_then(|i| f.get(i)).map(String::as_str).unwrap_or(""))
    }
    let (position_at, transcript_at) = (nmd.at("protein_position"), nmd.at("transcript_id"));
    while let Some(f) = nmd.next()? {
        if !value(&f, position_at).is_empty() {
            wanted.insert(bare(value(&f, transcript_at)).to_string());
        }
    }
    let intolerant: HashSet<String> = read_lines(&a.intolerant)?.iter().map(|l| l.trim().to_string())
        .filter(|l| !l.is_empty()).collect();
    let functional_label: Option<HashSet<String>> = match &a.judgement {
        None => None,
        Some(path) => Some(read_lines(path)?.iter().skip(1).filter_map(|l| {
            let mut f = l.split('\t');
            let label = f.next()?;
            (f.next() == Some("functional")).then(|| label.to_string())
        }).collect()),
    };
    let mut proteins: HashMap<String, Protein> = HashMap::new();
    let mut t = Table::open(&a.spans, &["transcript_id", "transcript_version", "gene_id", "source", "domain_id",
        "aa_start", "aa_end", "interpro_ac"])?;
    let c = t.cols(&["transcript_id", "transcript_version", "gene_id", "source", "domain_id", "aa_start", "aa_end",
        "interpro_ac"]);
    while let Some(f) = t.next()? {
        if !wanted.contains(&f[c[0]]) {
            continue;
        }
        let label = format!("{}:{}", f[c[3]], f[c[4]]);
        let number = |s: &str| int(s).ok_or_else(|| format!("{}: '{}' is not a position", a.spans, s));
        let p = proteins.entry(f[c[0]].clone()).or_default();
        p.version = f[c[1]].clone();
        p.gene = f[c[2]].clone();
        if !f[c[7]].is_empty() {
            p.entry.insert(label.clone(), f[c[7]].clone());
        }
        p.spans.entry(label).or_default().push((number(&f[c[5]])?, number(&f[c[6]])?));
    }

    let mut status_count = Tally::default();
    let (mut hit_rows, mut intolerant_rows, mut second_rows, mut functional_rows) = (0u64, 0u64, 0u64, 0u64);
    let mut nmd = Table::open(&a.nmd_table, &needed)?;
    let at: Vec<Option<usize>> = ["record", "variant_id", "transcript_id", "protein_position",
        "protein_truncated_fraction", "stop_status", "ref_protein_length", "alt_protein_length"]
        .iter().map(|n| nmd.at(n)).collect();
    let mut out = create(&a.out)?;
    put_str(&mut out, &OUT_COLUMNS)?;
    while let Some(f) = nmd.next()? {
        let v = |i: usize| value(&f, at[i]);
        let full = v(2);
        let (enst, version) = full.split_once('.').unwrap_or((full, ""));
        let protein = proteins.get(enst);
        let mut row: Vec<String> = vec![EMPTY.to_string(); OUT_COLUMNS.len()];
        row[0] = or_empty(v(0)).into();
        row[1] = or_empty(v(1)).into();
        row[2] = or_empty(full).into();
        if let Some(p) = protein {
            row[3] = p.gene.clone();
        }
        let stretch = if v(3).is_empty() { None } else { lost_stretch(v(3), v(4), v(5), v(6), v(7)) };
        let status = match (&stretch, protein) {
            _ if v(3).is_empty() => "no_lost_stretch",
            (None, _) => "unreadable_protein_position",
            (_, None) => "transcript_without_spans",
            (_, Some(p)) if !version.is_empty() && version != p.version => "transcript_version_differs",
            (Some(s), Some(p)) if p.spans.values().flatten().map(|&(_, b)| b).max().unwrap_or(0) > s.length =>
                "span_beyond_protein_length",
            _ => "assessed",
        };
        if let Some(s) = &stretch {
            row[4] = format!("{}-{}", s.first, s.last);
            row[5] = s.kind.into();
        }
        if let (true, Some(s), Some(p)) = (status == "assessed", &stretch, protein) {
            let (mut hits, mut intol, mut second) = (Vec::new(), Vec::new(), Vec::new());
            let mut entries: Vec<&str> = Vec::new();
            let mut on_transcript = 0;
            for (label, copies) in &p.spans {
                let listed = intolerant.contains(&format!("{}:{}", p.gene, label));
                on_transcript += listed as u32;
                let (inside, lost) = if s.kind == "insertion_point" {
                    (copies.iter().any(|&(x, y)| x <= s.first && s.last <= y), 0)
                } else {
                    let lost = union_length(&clipped(copies, s.first, s.last));
                    (lost > 0, lost)
                };
                if !inside {
                    continue;
                }
                let words = format!("{}={}/{}", label, lost, union_length(copies));
                if listed {
                    intol.push(words.clone());
                }
                if functional_label.as_ref().is_some_and(|s| s.contains(label)) {
                    second.push(words.clone());
                }
                hits.push(words);
                if let Some(e) = p.entry.get(label) {
                    if !entries.contains(&e.as_str()) {
                        entries.push(e);
                    }
                }
            }
            let joined = |list: &[String]| or_empty(&list.join(";")).to_string();
            row[7] = hits.len().to_string();
            row[8] = joined(&hits);
            row[9] = intol.len().to_string();
            row[10] = joined(&intol);
            if functional_label.is_some() {
                row[11] = second.len().to_string();
                row[12] = joined(&second);
                // As PriVA's PVS1 step: a truncation counts a domain that is
                // on the list or passes the second check; other changes
                // count the list.
                let functional = !intol.is_empty() || (s.kind == "to_end" && !second.is_empty());
                row[13] = yes_no(functional).into();
                second_rows += !second.is_empty() as u64;
                functional_rows += functional as u64;
            }
            row[14] = or_empty(&entries.join(";")).into();
            row[15] = on_transcript.to_string();
            hit_rows += !hits.is_empty() as u64;
            intolerant_rows += !intol.is_empty() as u64;
        }
        row[6] = status.into();
        status_count.add(status, 1);
        put_str(&mut out, &row.iter().map(String::as_str).collect::<Vec<_>>())?;
    }
    out.flush().map_err(|e| e.to_string())?;
    let mut items = vec![item("rows", status_count.0.values().sum::<u64>())];
    items.extend(status_count.rows().into_iter().map(|(k, n)| (format!("status:{}", k), n)));
    items.push(item("assessed_rows_with_a_domain_hit", hit_rows));
    items.push(item("assessed_rows_with_an_intolerant_domain_hit", intolerant_rows));
    if let Some(labels) = &functional_label {
        items.push(item("assessed_rows_with_a_second_check_hit", second_rows));
        items.push(item("assessed_rows_with_functional_domain_hit", functional_rows));
        items.push(item("labels_judged_functional", labels.len()));
    }
    items.push(item("intolerant_list_entries", intolerant.len()));
    write_items(&a.counts, &items)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn s(position: &str, fraction: &str, stop: &str, r: &str, a: &str) -> Option<(i64, i64, &'static str, i64)> {
        lost_stretch(position, fraction, stop, r, a).map(|s| (s.first, s.last, s.kind, s.length))
    }

    #[test]
    fn lost_stretches() {
        assert_eq!(s("40/100", "0.61", "new", "100", "39"), Some((40, 100, "to_end", 100)));
        assert_eq!(s("40/100", "0.01", "normal", "100", "99"), Some((40, 40, "range", 100)));
        assert_eq!(s("40-50/100", "0.11", "normal", "100", "89"), Some((40, 50, "range", 100)));
        assert_eq!(s("40-41/100", "0", "normal", "100", "120"), Some((40, 41, "insertion_point", 100)));
        assert_eq!(s("40-41/100", "0", "normal", "", ""), Some((40, 41, "range", 100)));
        for bad in ["", "x/100", "0/100", "50-40/100", "40-120/100", "40", "1/2/3"] {
            assert_eq!(s(bad, "0", "normal", "", ""), None);
        }
    }

    #[test]
    fn lengths_of_spans() {
        assert_eq!(union_length(&[(10, 50), (40, 60), (110, 150)]), 92);
        assert_eq!(clipped(&[(10, 50), (110, 150)], 45, 120), vec![(45, 50), (110, 120)]);
    }
}
