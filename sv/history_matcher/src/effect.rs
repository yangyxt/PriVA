//! Matching by impact: the fixed list of effect terms, how each source is
//! translated into it, the effect cache built from PriVA's VEP-annotated
//! ClinVar, and the effect matcher.
//!
//! Scope (user, 2026-11-16): only decay and truncation are matched. A
//! query whose effect is "decay expected" or "decay escaped" (a truncation
//! that escapes decay) is matched with history entries of the same
//! transcript that (1) are truncations themselves, of a similar or smaller
//! size: "decay expected" is the whole protein, so both kinds fit under
//! it; under "decay escaped" only an escaping truncation that begins at or
//! after the query's lost stretch fits; and (2) lie inside the query
//! record on the genome and are smaller than it. Every other effect is
//! classified (for the summary) but not matched.

use crate::clinvar;
use crate::table::{int, open_in, open_out, write_counts, Header, EMPTY};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::{BufRead, Write};

/// The fixed list of effect terms (one per record and transcript).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Effect {
    DecayExpected,
    DecayEscaped,
    StartLost,
    StopLost,
    InframeDeletion,
    InframeInsertion,
    AminoAcidChange,
    SpliceSiteLost,
    WholeTranscriptDeleted,
    WholeTranscriptDuplicated,
    NoProteinChange,
    NotAssessed,
}

pub const ALL: [Effect; 12] = [
    Effect::DecayExpected,
    Effect::DecayEscaped,
    Effect::StartLost,
    Effect::StopLost,
    Effect::InframeDeletion,
    Effect::InframeInsertion,
    Effect::AminoAcidChange,
    Effect::SpliceSiteLost,
    Effect::WholeTranscriptDeleted,
    Effect::WholeTranscriptDuplicated,
    Effect::NoProteinChange,
    Effect::NotAssessed,
];

impl Effect {
    pub fn name(self) -> &'static str {
        match self {
            Effect::DecayExpected => "decay_expected",
            Effect::DecayEscaped => "decay_escaped",
            Effect::StartLost => "start_lost",
            Effect::StopLost => "stop_lost",
            Effect::InframeDeletion => "inframe_deletion",
            Effect::InframeInsertion => "inframe_insertion",
            Effect::AminoAcidChange => "amino_acid_change",
            Effect::SpliceSiteLost => "splice_site_lost",
            Effect::WholeTranscriptDeleted => "whole_transcript_deleted",
            Effect::WholeTranscriptDuplicated => "whole_transcript_duplicated",
            Effect::NoProteinChange => "no_protein_change",
            Effect::NotAssessed => "not_assessed",
        }
    }

    pub fn from_name(text: &str) -> Option<Effect> {
        ALL.iter().copied().find(|e| e.name() == text)
    }

    /// Terms that are matched (the scope above); the others never match.
    pub fn matchable(self) -> bool {
        matches!(self, Effect::DecayExpected | Effect::DecayEscaped)
    }
}

/// History side: VEP consequence terms plus the NMD plugin field.
/// Order of the checks decides a record with several terms.
pub fn from_vep(consequence: &str, nmd: &str) -> Effect {
    let terms: HashSet<&str> = consequence.split('&').collect();
    let has = |t: &str| terms.contains(t);
    if has("transcript_ablation") {
        Effect::WholeTranscriptDeleted
    } else if has("transcript_amplification") {
        Effect::WholeTranscriptDuplicated
    } else if has("start_lost") {
        Effect::StartLost
    } else if has("stop_gained") || has("frameshift_variant") {
        if nmd.contains("NMD_escaping_variant") {
            Effect::DecayEscaped
        } else {
            Effect::DecayExpected
        }
    } else if has("splice_donor_variant") || has("splice_acceptor_variant") {
        Effect::SpliceSiteLost
    } else if has("stop_lost") {
        Effect::StopLost
    } else if has("inframe_deletion") {
        Effect::InframeDeletion
    } else if has("inframe_insertion") {
        Effect::InframeInsertion
    } else if has("missense_variant") || has("protein_altering_variant") {
        Effect::AminoAcidChange
    } else if has("coding_sequence_variant") || has("incomplete_terminal_codon_variant") {
        Effect::NotAssessed
    } else {
        Effect::NoProteinChange
    }
}

const WHOLE_DELETION_NOTES: [&str; 2] = ["whole transcript deleted", "whole transcript replaced"];
const NO_CHANGE_NOTES: [&str; 5] = [
    "no exon or canonical splice-site change",
    "duplication inside an intron",
    "inversion inside an intron",
    "duplication with one end outside the transcript",
    "whole transcript inverted",
];

/// Query side: the concept table's nmd_projector and Nirvana columns.
/// Follows effect_class() of privasv 0.8.0 (privasv/src/criteria.rs before
/// the judgement columns of 0.9.0), with two additions:
/// whole-transcript changes are named first, and "no stop codon left"
/// is a stop loss (VEP calls both stop_lost).
pub fn from_concepts(get: &dyn Fn(&str) -> String) -> Effect {
    let consequence = get("nirvana_consequence");
    let note = get("note");
    let terms: HashSet<&str> = consequence.split('&').collect();
    if terms.contains("transcript_ablation")
        || WHOLE_DELETION_NOTES.iter().any(|n| note.starts_with(n))
    {
        return Effect::WholeTranscriptDeleted;
    }
    if terms.contains("transcript_amplification") || note.starts_with("whole transcript duplicated") {
        return Effect::WholeTranscriptDuplicated;
    }
    let start = get("start_codon");
    if matches!(start.as_str(), "lost" | "lost_by_exon_skipping" | "changed") {
        return Effect::StartLost;
    }
    let decay = get("decay");
    let frame = get("frame");
    match decay.as_str() {
        "expected" => return Effect::DecayExpected,
        "escapes" => return Effect::DecayEscaped,
        "not_assessed" => return Effect::NotAssessed,
        _ => {}
    }
    if frame == "no_protein_change" {
        return Effect::NoProteinChange;
    }
    if frame == "in_frame_stop_lost" || get("stop_status") == "none" {
        return Effect::StopLost;
    }
    if frame == "in_frame" && get("stop_status") == "normal" {
        let r = int(&get("ref_protein_length"));
        let a = int(&get("alt_protein_length"));
        return match (r, a) {
            (Some(r), Some(a)) if a < r => Effect::InframeDeletion,
            (Some(r), Some(a)) if a > r => Effect::InframeInsertion,
            (Some(_), Some(_)) => Effect::AminoAcidChange,
            _ => Effect::NotAssessed,
        };
    }
    if NO_CHANGE_NOTES.iter().any(|n| note.starts_with(n)) {
        return Effect::NoProteinChange;
    }
    Effect::NotAssessed
}

/// Protein positions "a", "a-b", "?-b" or "a-?" (VEP) and "a-b" (lost
/// stretch). Missing ends are None.
pub fn protein_span(text: &str) -> (Option<i64>, Option<i64>) {
    let text = text.split('/').next().unwrap_or("");
    match text.split_once('-') {
        Some((a, b)) => (int(a), int(b)),
        None => {
            let a = int(text);
            (a, a)
        }
    }
}

/// Transcript ID without its version.
pub fn stable(id: &str) -> &str {
    id.split('.').next().unwrap_or(id)
}

// ---------------------------------------------------------------- cache

pub struct CacheArgs<'a> {
    pub vcfs: &'a [String],
    pub transcripts: Option<&'a str>,
    pub groups: &'a [String],
    pub release: &'a str,
    pub out: &'a str,
    pub counts: &'a str,
}

pub const CACHE_COLUMNS: [&str; 15] = [
    "variation_id",
    "chrom",
    "pos",
    "end",
    "transcript_id",
    "gene_name",
    "effect",
    "protein_start",
    "protein_end",
    "consequence",
    "nmd",
    "clinvar_group",
    "stars",
    "review_status",
    "release",
];

fn info_value<'a>(info: &'a str, key: &str) -> &'a str {
    for part in info.split(';') {
        if let Some(v) = part.strip_prefix(key) {
            if let Some(v) = v.strip_prefix('=') {
                return v;
            }
        }
    }
    EMPTY
}

/// Effect cache: one row per ClinVar record and protein-coding transcript
/// whose effect term can be matched.
pub fn build_cache(a: &CacheArgs) -> Result<(), String> {
    let wanted: Option<HashSet<String>> = match a.transcripts {
        Some(p) => {
            let mut set = HashSet::new();
            for line in open_in(p).map_err(|e| e.to_string())?.lines() {
                let line = line.map_err(|e| e.to_string())?;
                let t = line.trim();
                if !t.is_empty() {
                    set.insert(stable(t).to_string());
                }
            }
            Some(set)
        }
        None => None,
    };
    let groups: HashSet<&str> = a.groups.iter().map(String::as_str).collect();
    let mut out = open_out(a.out).map_err(|e| e.to_string())?;
    writeln!(out, "{}", CACHE_COLUMNS.join("\t")).map_err(|e| e.to_string())?;
    let mut counts: BTreeMap<String, u64> = BTreeMap::new();
    for vcf in a.vcfs {
        let mut idx: Option<HashMap<String, usize>> = None;
        for line in open_in(vcf).map_err(|e| e.to_string())?.lines() {
            let line = line.map_err(|e| e.to_string())?;
            if line.starts_with("##INFO=<ID=CSQ") {
                let fmt = line
                    .split("Format: ")
                    .nth(1)
                    .ok_or("CSQ header without Format")?;
                let fmt = fmt.trim_end_matches(['"', '>']);
                idx = Some(fmt.split('|').enumerate().map(|(i, n)| (n.to_string(), i)).collect());
                continue;
            }
            if line.starts_with('#') {
                continue;
            }
            let ix = idx.as_ref().ok_or(format!("{vcf}: no CSQ header line"))?;
            for need in ["Consequence", "Feature", "Feature_type", "BIOTYPE", "SYMBOL", "Protein_position", "NMD"] {
                if !ix.contains_key(need) {
                    return Err(format!("{vcf}: CSQ lacks {need}"));
                }
            }
            let f: Vec<&str> = line.splitn(9, '\t').collect();
            if f.len() < 8 {
                return Err(format!("{vcf}: short line"));
            }
            *counts.entry("records_read".into()).or_default() += 1;
            let info = f[7];
            let group = clinvar::group(info_value(info, "CLNSIG"));
            if !clinvar::keep(&groups, group) {
                continue;
            }
            *counts.entry(format!("records_kept:{group}")).or_default() += 1;
            let review = info_value(info, "CLNREVSTAT").replace('_', " ");
            let stars = clinvar::stars(&review);
            let mut seen: HashSet<(String, Effect)> = HashSet::new();
            for entry in info_value(info, "CSQ").split(',') {
                let c: Vec<&str> = entry.split('|').collect();
                let g = |n: &str| c.get(ix[n]).copied().unwrap_or("");
                if g("Feature_type") != "Transcript" || g("BIOTYPE") != "protein_coding" {
                    continue;
                }
                let tx = g("Feature");
                if let Some(w) = &wanted {
                    if !w.contains(stable(tx)) {
                        continue;
                    }
                }
                let effect = from_vep(g("Consequence"), g("NMD"));
                *counts.entry(format!("rows_by_effect:{}", effect.name())).or_default() += 1;
                if !effect.matchable() || !seen.insert((tx.to_string(), effect)) {
                    continue;
                }
                let (ps, pe) = protein_span(g("Protein_position"));
                let show = |v: Option<i64>| v.map(|x| x.to_string()).unwrap_or_else(|| EMPTY.into());
                let or_dot = |s: &str| if s.is_empty() { EMPTY.to_string() } else { s.to_string() };
                // last reference base the record touches (REF length)
                let end = int(f[1]).unwrap_or(0) + f[3].len() as i64 - 1;
                writeln!(
                    out,
                    "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                    f[2], f[0], f[1], end, tx, or_dot(g("SYMBOL")), effect.name(),
                    show(ps), show(pe), or_dot(g("Consequence")), or_dot(g("NMD")),
                    group, stars, or_dot(&review), a.release
                )
                .map_err(|e| e.to_string())?;
                *counts.entry("rows_written".into()).or_default() += 1;
            }
        }
    }
    out.flush().map_err(|e| e.to_string())?;
    let mut items: Vec<(String, String)> = vec![("release".into(), a.release.into())];
    items.extend(counts.into_iter().map(|(k, v)| (k, v.to_string())));
    write_counts(a.counts, &items).map_err(|e| e.to_string())
}

pub struct ProjectedArgs<'a> {
    pub tables: &'a [String],
    pub allele_cache: &'a str,
    pub transcripts: Option<&'a str>,
    pub groups: &'a [String],
    pub label: &'a str,
    pub out: &'a str,
    pub counts: &'a str,
}

/// Effect-cache rows for ClinVar records judged by nmd_projector (the
/// large records VEP never saw). The effect comes from the nmd_projector
/// columns by the same translation as the query side; the classification
/// and stars come from the allele cache (same ClinVar record number).
pub fn build_projected_cache(a: &ProjectedArgs) -> Result<(), String> {
    let wanted: Option<HashSet<String>> = match a.transcripts {
        Some(p) => {
            let mut set = HashSet::new();
            for line in open_in(p).map_err(|e| e.to_string())?.lines() {
                let line = line.map_err(|e| e.to_string())?;
                if !line.trim().is_empty() {
                    set.insert(stable(line.trim()).to_string());
                }
            }
            Some(set)
        }
        None => None,
    };
    let groups: HashSet<&str> = a.groups.iter().map(String::as_str).collect();
    // ClinVar record number -> (group, stars, review status, release)
    let mut class: HashMap<String, (String, String, String, String)> = HashMap::new();
    let mut lines = open_in(a.allele_cache).map_err(|e| e.to_string())?.lines();
    let head = lines.next().ok_or("empty allele cache")?.map_err(|e| e.to_string())?;
    let h = Header::parse(&head, a.allele_cache, &["variation_id", "clinvar_group", "stars", "review_status", "source", "release"])?;
    for line in lines {
        let line = line.map_err(|e| e.to_string())?;
        let f: Vec<&str> = line.split('\t').collect();
        if h.get(&f, "source") == "ClinVar" {
            class.insert(
                h.get(&f, "variation_id").to_string(),
                (h.get(&f, "clinvar_group").to_string(), h.get(&f, "stars").to_string(),
                 h.get(&f, "review_status").to_string(), h.get(&f, "release").to_string()),
            );
        }
    }
    let needed = ["variant_id", "chrom", "pos", "end", "transcript_id", "gene_name", "decay",
                  "decay_rule", "frame", "stop_status", "start_codon", "ref_protein_length",
                  "alt_protein_length", "protein_position", "note"];
    let mut out = open_out(a.out).map_err(|e| e.to_string())?;
    writeln!(out, "{}", CACHE_COLUMNS.join("\t")).map_err(|e| e.to_string())?;
    let mut counts: BTreeMap<String, u64> = BTreeMap::new();
    for table in a.tables {
        let mut lines = open_in(table).map_err(|e| e.to_string())?.lines();
        let head = lines.next().ok_or("empty nmd_projector table")?.map_err(|e| e.to_string())?;
        let q = Header::parse(&head, table, &needed)?;
        for line in lines {
            let line = line.map_err(|e| e.to_string())?;
            let f: Vec<&str> = line.split('\t').collect();
            *counts.entry("rows_read".into()).or_default() += 1;
            let tx = q.get(&f, "transcript_id");
            if let Some(w) = &wanted {
                if !w.contains(stable(tx)) {
                    continue;
                }
            }
            let get = |n: &str| q.get(&f, n).to_string();
            let effect = from_concepts(&get);
            *counts.entry(format!("rows_by_effect:{}", effect.name())).or_default() += 1;
            if !effect.matchable() {
                continue;
            }
            let id = q.get(&f, "variant_id");
            let Some((group, stars, review, release)) = class.get(id) else {
                *counts.entry("rows_without_classification".into()).or_default() += 1;
                continue;
            };
            if !clinvar::keep(&groups, group) {
                continue;
            }
            let (ps, _) = protein_span(q.get(&f, "protein_position"));
            let show = |v: Option<i64>| v.map(|x| x.to_string()).unwrap_or_else(|| EMPTY.into());
            writeln!(
                out,
                "{id}\t{}\t{}\t{}\t{tx}\t{}\t{}\t{}\t{}\tnmd_projector:{}\t{}\t{group}\t{stars}\t{review}\t{release}+{}",
                q.get(&f, "chrom"), q.get(&f, "pos"), q.get(&f, "end"), q.get(&f, "gene_name"),
                effect.name(), show(ps), show(ps), q.get(&f, "frame"), q.get(&f, "decay_rule"), a.label
            )
            .map_err(|e| e.to_string())?;
            *counts.entry(format!("rows_written:{}:{group}", effect.name())).or_default() += 1;
        }
    }
    out.flush().map_err(|e| e.to_string())?;
    let mut items: Vec<(String, String)> = vec![("label".into(), a.label.into())];
    items.extend(counts.into_iter().map(|(k, v)| (k, v.to_string())));
    write_counts(a.counts, &items).map_err(|e| e.to_string())
}

// -------------------------------------------------------------- matcher

#[derive(Clone)]
pub struct HistoryRow {
    pub fields: Vec<String>,
    pub effect: Effect,
    /// first protein position of the entry (VEP Protein_position)
    pub start: Option<i64>,
    /// genomic span of the entry
    pub chrom: String,
    pub g_start: i64,
    pub g_end: i64,
}

/// The query record on the genome.
#[derive(Clone, Debug)]
pub struct QuerySpan {
    pub chrom: String,
    pub start: i64,
    pub end: i64,
}

fn norm_chrom(c: &str) -> &str {
    let c = c.strip_prefix("chr").unwrap_or(c);
    if c == "M" { "MT" } else { c }
}

/// How a history entry relates to the query, or None for no match.
/// `lost` is the query's lost stretch (protein positions).
pub fn relate(
    query: Effect,
    lost: (Option<i64>, Option<i64>),
    q: &QuerySpan,
    entry: &HistoryRow,
) -> Option<&'static str> {
    if !query.matchable() || !entry.effect.matchable() {
        return None;
    }
    // (2) inside the query record on the genome, and smaller than it
    if norm_chrom(&q.chrom) != norm_chrom(&entry.chrom)
        || entry.g_start < q.start
        || entry.g_end > q.end
        || entry.g_end - entry.g_start >= q.end - q.start
    {
        return None;
    }
    // (1) a truncation of similar or smaller size
    match (query, entry.effect) {
        (Effect::DecayExpected, Effect::DecayExpected) => Some("decay_entry_inside_record"),
        (Effect::DecayExpected, Effect::DecayEscaped) => Some("smaller_truncation_inside_record"),
        (Effect::DecayEscaped, Effect::DecayEscaped) => match (lost.0, entry.start) {
            (Some(qs), Some(a)) if a >= qs => Some("smaller_truncation_inside_record"),
            (Some(_), Some(_)) => None,
            _ => Some("truncation_inside_record_position_unknown"),
        },
        // a decay-triggering entry loses the whole protein: larger
        (Effect::DecayEscaped, Effect::DecayExpected) => None,
        _ => None,
    }
}

pub struct MatchArgs<'a> {
    pub concepts: &'a str,
    pub caches: &'a [String],
    pub groups: &'a [String],
    pub out: &'a str,
    pub summary: &'a str,
    pub counts: &'a str,
}

pub const MATCH_COLUMNS: [&str; 15] = [
    "record",
    "variant_id",
    "transcript_id",
    "gene_name",
    "query_effect",
    "query_lost_stretch",
    "history_variation_id",
    "history_transcript_id",
    "transcript_version_match",
    "history_protein_position",
    "relation",
    "clinvar_group",
    "stars",
    "review_status",
    "release",
];

/// Summary columns: these, then `clinvar::Tally::columns(false)`.
pub const SUMMARY_COLUMNS: [&str; 5] = [
    "record",
    "variant_id",
    "transcript_id",
    "query_effect",
    "history_status",
];

pub fn match_effects(a: &MatchArgs) -> Result<(), String> {
    let groups: HashSet<&str> = a.groups.iter().map(String::as_str).collect();
    // history entries by stable transcript ID
    let mut by_tx: HashMap<String, Vec<HistoryRow>> = HashMap::new();
    let mut cache_rows = 0u64;
    for cache in a.caches {
        let mut lines = open_in(cache).map_err(|e| e.to_string())?.lines();
        let head = lines.next().ok_or("empty cache")?.map_err(|e| e.to_string())?;
        let h = Header::parse(&head, cache, &CACHE_COLUMNS)?;
        for line in lines {
            let line = line.map_err(|e| e.to_string())?;
            let f: Vec<&str> = line.split('\t').collect();
            if !clinvar::keep(&groups, h.get(&f, "clinvar_group")) {
                continue;
            }
            let effect = Effect::from_name(h.get(&f, "effect"))
                .ok_or(format!("{cache}: unknown effect {}", h.get(&f, "effect")))?;
            let tx = h.get(&f, "transcript_id").to_string();
            let g_start = int(h.get(&f, "pos")).ok_or(format!("{cache}: bad pos"))?;
            let row = HistoryRow {
                fields: CACHE_COLUMNS.iter().map(|c| h.get(&f, c).to_string()).collect(),
                effect,
                start: int(h.get(&f, "protein_start")),
                chrom: h.get(&f, "chrom").to_string(),
                g_start,
                g_end: int(h.get(&f, "end")).unwrap_or(g_start),
            };
            by_tx.entry(stable(&tx).to_string()).or_default().push(row);
            cache_rows += 1;
        }
    }
    let col = |name: &str| CACHE_COLUMNS.iter().position(|c| *c == name).unwrap();
    let (c_var, c_tx, c_ps, c_pe, c_group, c_stars, c_review, c_release) = (
        col("variation_id"), col("transcript_id"), col("protein_start"), col("protein_end"),
        col("clinvar_group"), col("stars"), col("review_status"), col("release"),
    );

    let needed = [
        "record", "variant_id", "chrom", "pos", "end", "transcript_id", "gene_name",
        "nirvana_consequence", "note",
        "start_codon", "decay", "frame", "stop_status", "ref_protein_length",
        "alt_protein_length", "lost_stretch",
    ];
    let mut lines = open_in(a.concepts).map_err(|e| e.to_string())?.lines();
    let head = lines.next().ok_or("empty concept table")?.map_err(|e| e.to_string())?;
    let q = Header::parse(&head, a.concepts, &needed)?;
    let mut out = open_out(a.out).map_err(|e| e.to_string())?;
    let mut sum = open_out(a.summary).map_err(|e| e.to_string())?;
    writeln!(out, "{}", MATCH_COLUMNS.join("\t")).map_err(|e| e.to_string())?;
    let mut head: Vec<&str> = SUMMARY_COLUMNS.to_vec();
    head.extend(clinvar::Tally::columns(false));
    writeln!(sum, "{}", head.join("\t")).map_err(|e| e.to_string())?;
    let mut counts: BTreeMap<String, u64> = BTreeMap::new();
    for line in lines {
        let line = line.map_err(|e| e.to_string())?;
        let f: Vec<&str> = line.split('\t').collect();
        let get = |n: &str| q.get(&f, n).to_string();
        let effect = from_concepts(&get);
        let tx = q.get(&f, "transcript_id");
        let lost_text = q.get(&f, "lost_stretch");
        let lost = protein_span(lost_text);
        let qpos = int(q.get(&f, "pos")).ok_or(format!("{}: bad pos", a.concepts))?;
        let qspan = QuerySpan {
            chrom: q.get(&f, "chrom").to_string(),
            start: qpos,
            end: int(q.get(&f, "end")).unwrap_or(qpos),
        };
        *counts.entry("query_rows".into()).or_default() += 1;
        *counts.entry(format!("query_rows_by_effect:{}", effect.name())).or_default() += 1;
        let mut tally = clinvar::Tally::default();
        if effect.matchable() {
            if let Some(rows) = by_tx.get(stable(tx)) {
                for r in rows {
                    if let Some(rel) = relate(effect, lost, &qspan, r) {
                        tally.add(&r.fields[c_group], 0, int(&r.fields[c_stars]).unwrap_or(0), rel);
                        let pos = match (r.fields[c_ps].as_str(), r.fields[c_pe].as_str()) {
                            (s, e) if s == e => s.to_string(),
                            (s, e) => format!("{s}-{e}"),
                        };
                        writeln!(
                            out,
                            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                            q.get(&f, "record"), q.get(&f, "variant_id"), tx,
                            q.get(&f, "gene_name"), effect.name(), lost_text,
                            r.fields[c_var], r.fields[c_tx],
                            if r.fields[c_tx] == tx { "yes" } else { "no" },
                            pos, rel, r.fields[c_group], r.fields[c_stars],
                            r.fields[c_review], r.fields[c_release]
                        )
                        .map_err(|e| e.to_string())?;
                        *counts.entry(format!("matches_by_relation:{rel}")).or_default() += 1;
                    }
                }
            }
        }
        let status = if !effect.matchable() {
            "effect_not_in_scope"
        } else if tally.total() > 0 {
            "matched"
        } else {
            "no_entry"
        };
        *counts.entry(format!("query_rows_by_status:{status}")).or_default() += 1;
        writeln!(
            sum,
            "{}\t{}\t{}\t{}\t{}\t{}",
            q.get(&f, "record"), q.get(&f, "variant_id"), tx, effect.name(), status,
            tally.fields(false).join("\t")
        )
        .map_err(|e| e.to_string())?;
    }
    out.flush().map_err(|e| e.to_string())?;
    sum.flush().map_err(|e| e.to_string())?;
    let mut items: Vec<(String, String)> = vec![("cache_rows_loaded".into(), cache_rows.to_string())];
    items.extend(counts.into_iter().map(|(k, v)| (k, v.to_string())));
    write_counts(a.counts, &items).map_err(|e| e.to_string())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn concept(pairs: &[(&str, &str)]) -> impl Fn(&str) -> String {
        let m: HashMap<String, String> =
            pairs.iter().map(|(k, v)| (k.to_string(), v.to_string())).collect();
        move |k: &str| m.get(k).cloned().unwrap_or_else(|| EMPTY.to_string())
    }

    #[test]
    fn vep_terms_and_nmd_field() {
        assert_eq!(from_vep("frameshift_variant", ""), Effect::DecayExpected);
        assert_eq!(from_vep("stop_gained", "NMD_escaping_variant"), Effect::DecayEscaped);
        assert_eq!(from_vep("splice_acceptor_variant&frameshift_variant", ""), Effect::DecayExpected);
        assert_eq!(from_vep("splice_donor_variant&intron_variant", ""), Effect::SpliceSiteLost);
        assert_eq!(from_vep("start_lost&frameshift_variant", ""), Effect::StartLost);
        assert_eq!(from_vep("stop_lost", ""), Effect::StopLost);
        assert_eq!(from_vep("inframe_deletion&splice_region_variant", ""), Effect::InframeDeletion);
        assert_eq!(from_vep("inframe_insertion", ""), Effect::InframeInsertion);
        assert_eq!(from_vep("missense_variant", ""), Effect::AminoAcidChange);
        assert_eq!(from_vep("synonymous_variant", ""), Effect::NoProteinChange);
        assert_eq!(from_vep("coding_sequence_variant", ""), Effect::NotAssessed);
        assert_eq!(from_vep("transcript_ablation", ""), Effect::WholeTranscriptDeleted);
    }

    #[test]
    fn concept_columns() {
        let g = concept(&[("decay", "expected"), ("frame", "frameshift")]);
        assert_eq!(from_concepts(&g), Effect::DecayExpected);
        let g = concept(&[("decay", "escapes")]);
        assert_eq!(from_concepts(&g), Effect::DecayEscaped);
        let g = concept(&[("decay", "not_applicable"), ("frame", "in_frame"),
            ("stop_status", "normal"), ("ref_protein_length", "403"),
            ("alt_protein_length", "380")]);
        assert_eq!(from_concepts(&g), Effect::InframeDeletion);
        let g = concept(&[("frame", "in_frame"), ("stop_status", "normal"),
            ("ref_protein_length", "403"), ("alt_protein_length", "403")]);
        assert_eq!(from_concepts(&g), Effect::AminoAcidChange);
        let g = concept(&[("frame", "in_frame_stop_lost")]);
        assert_eq!(from_concepts(&g), Effect::StopLost);
        let g = concept(&[("stop_status", "none")]);
        assert_eq!(from_concepts(&g), Effect::StopLost);
        let g = concept(&[("start_codon", "lost"), ("decay", "expected")]);
        assert_eq!(from_concepts(&g), Effect::StartLost);
        let g = concept(&[("nirvana_consequence", "transcript_ablation&transcript_variant")]);
        assert_eq!(from_concepts(&g), Effect::WholeTranscriptDeleted);
        let g = concept(&[("note", "whole transcript duplicated")]);
        assert_eq!(from_concepts(&g), Effect::WholeTranscriptDuplicated);
        let g = concept(&[("note", "no exon or canonical splice-site change")]);
        assert_eq!(from_concepts(&g), Effect::NoProteinChange);
        let g = concept(&[("decay", "not_assessed")]);
        assert_eq!(from_concepts(&g), Effect::NotAssessed);
    }

    fn row(effect: Effect, protein: i64, g: (i64, i64)) -> HistoryRow {
        HistoryRow {
            fields: vec![],
            effect,
            start: Some(protein),
            chrom: "10".into(),
            g_start: g.0,
            g_end: g.1,
        }
    }

    #[test]
    fn relations() {
        // query: a deletion of 1,000 bases on chr10 that triggers decay
        let q = QuerySpan { chrom: "chr10".into(), start: 10_000, end: 11_000 };
        let lost = (Some(120), Some(403));
        // decay entry inside the deletion: match
        assert_eq!(relate(Effect::DecayExpected, lost, &q, &row(Effect::DecayExpected, 150, (10_500, 10_500))),
            Some("decay_entry_inside_record"));
        // escaping truncation inside: a smaller truncation
        assert_eq!(relate(Effect::DecayExpected, lost, &q, &row(Effect::DecayEscaped, 390, (10_900, 10_901))),
            Some("smaller_truncation_inside_record"));
        // decay entry outside the deletion: no match
        assert_eq!(relate(Effect::DecayExpected, lost, &q, &row(Effect::DecayExpected, 50, (9_000, 9_000))), None);
        // entry reaching past the end of the deletion: no match
        assert_eq!(relate(Effect::DecayExpected, lost, &q, &row(Effect::DecayExpected, 150, (10_990, 11_020))), None);
        // escaping query: escaping entry starting after the query's stretch
        assert_eq!(relate(Effect::DecayEscaped, lost, &q, &row(Effect::DecayEscaped, 300, (10_700, 10_700))),
            Some("smaller_truncation_inside_record"));
        // ... but not one that starts before it (a larger truncation)
        assert_eq!(relate(Effect::DecayEscaped, lost, &q, &row(Effect::DecayEscaped, 100, (10_100, 10_100))), None);
        // a decay entry is larger than an escaping truncation
        assert_eq!(relate(Effect::DecayEscaped, lost, &q, &row(Effect::DecayExpected, 300, (10_700, 10_700))), None);
        // other effects are out of scope
        assert_eq!(relate(Effect::InframeDeletion, lost, &q, &row(Effect::DecayExpected, 150, (10_500, 10_500))), None);
    }

    #[test]
    fn spans_and_ids() {
        assert_eq!(protein_span("50-403"), (Some(50), Some(403)));
        assert_eq!(protein_span("17"), (Some(17), Some(17)));
        assert_eq!(protein_span("?-40"), (None, Some(40)));
        assert_eq!(protein_span("50/403"), (Some(50), Some(50)));
        assert_eq!(protein_span("."), (None, None));
        assert_eq!(stable("ENST00000357654.9"), "ENST00000357654");
    }
}
