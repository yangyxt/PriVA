//! Matches ACMG criteria PVS1, PM4 and BP3 from the concept table.
//!
//! The rules are PriVA's (Rust code, branch feature/nextflow-rust-migration
//! at dd377a6f: pvs1_criteria, span_functional_domains and
//! downstream_exon_patho_af in rust/src/acmg_step/acmg_pvs1_null_variant.rs;
//! pm4_bp3_criteria and variants_in_repeats in acmg_pm4_bp3_protein_length.rs;
//! truncate_fraction in acmg_consequence.rs). PriVA reads VEP's consequence
//! terms; here the same branches are entered from the concept columns:
//!
//!   truncation         a new stop codon (decay expected or escapes):
//!                      PriVA's frameshift and stop_gained branch
//!   in_frame_deletion  original stop kept, protein shorter: PriVA's
//!                      inframe_deletion branch
//!   in_frame_insertion original stop kept, protein longer (PM4, BP3)
//!   stop_lost          reading runs past the stop (PM4)
//!   no_protein_change  nothing changes in the protein: criteria not met
//!
//! Situations PriVA has no rule for are 'not_assessed', never 'not met': a
//! lost start codon (PriVA's rule needs a search for another start codon, not
//! built here), a whole transcript deleted, no stop codon left, and rows
//! nmd_projector could not assess.
//!
//! Strength values as in PriVA: 4 PVS1, 3 PVS1_Strong, 2 PVS1_Moderate,
//! 1 PVS1_Supporting, 0 not met. PM4 is 2 or 0, BP3 is 1 or 0.
//!
//! PM1 (user, 24 November 2026, on PriVA's pm1_criteria in
//! acmg_pm1_pp2_bp1_missense.rs): moderate (2) when
//!   - the record is a deletion, an insertion, a substitution, a deletion
//!     with insertion, or an inversion (nmd_projector's variant_class);
//!   - it changes the protein (a truncation, or an in-frame change);
//!   - the changed stretch of the protein hits a functional domain (the
//!     domain lookup's functional_domain_hit, PriVA's loc_intol_domain) or
//!     a PM1 region of PriVA's cache (--pm1-regions: an HCSeeker hotspot
//!     or a missense-constrained region of gnomAD);
//!   - and PVS1 is not met at any strength. The usual reason is a gene
//!     without loss-of-function history (gene gate closed); pm1_reason
//!     names the reason. PriVA's own PM1 serves missense and small in-frame
//!     variants and only asks for PVS1 below moderate.
//! Without --pm1-regions only the domain route is used. A row PVS1 could
//! not be assessed for gets no PM1 value either.
//!
//! With --annotsv (the table of annotsv-collect), AnnotSV's ClinGen/ACMG
//! copy-number scoring is added to every row of the record (user, 2026-11-16:
//! "Yes, reuse it"), beside PriVA's criteria, not mixed into them, and so are
//! the record's population frequency columns (PM2, BA1, BS1 and BS2 are
//! matched from them in the class step).
use crate::gtf::{bare, exon_range};
use crate::io::{create, open, put_str, Res};
use crate::join::{Table, POPULATION_COLUMNS};
use crate::text::{fields, filled, float, int, item, or_empty, write_items, yes_no, Tally, EMPTY};
use clap::Args as ClapArgs;
use std::collections::{HashMap, HashSet};
use std::io::{BufRead, Write};

#[derive(ClapArgs)]
pub struct Args {
    #[arg(long)]
    pub concepts: String,
    #[arg(long)]
    pub gene_gate: String,
    #[arg(long)]
    pub exon_af: String,
    #[arg(long)]
    pub repeats: String,
    /// annotsv-collect table
    #[arg(long)]
    pub annotsv: Option<String>,
    /// PM1 regions of priva-pm1-regions: transcript_id, source, aa_start, aa_end
    #[arg(long)]
    pub pm1_regions: Option<String>,
    #[arg(long)]
    pub out: String,
    #[arg(long)]
    pub counts: String,
}

/// PriVA's exon_patho_af_threshold.
const EXON_PATHO_AF_THRESHOLD: f64 = 0.01;
const TEN_PERCENT: f64 = 0.1;
const LARGE_BASES: i64 = 50;
const OUT_COLUMNS: [&str; 20] = ["record", "variant_id", "transcript_id", "gene_name", "effect_class",
    "lof_mechanism", "gate_sources", "functional_domain_hit", "priva_truncate_fraction", "exon_rare_pathogenic",
    "large_change", "in_repeat_region", "pvs1", "pvs1_label", "pvs1_reason", "pm4", "bp3", "criteria_basis", "pm1",
    "pm1_reason"];
const ANNOTSV_COLUMNS: [&str; 4] =
    ["annotsv_acmg_class", "annotsv_ranking_score", "annotsv_ranking_criteria", "annotsv_2a_basis"];
const NEEDED: [&str; 21] = ["record", "variant_id", "variant_class", "chrom", "pos", "end", "transcript_id", "gene_name", "decay",
    "frame", "stop_status", "start_codon", "ref_protein_length", "alt_protein_length", "protein_position",
    "exons_affected", "ref_exon_count", "stop_exon", "functional_domain_hit", "domains_hit", "note"];
const NO_CHANGE_NOTES: [&str; 6] = ["no exon or canonical splice-site change", "duplication inside an intron",
    "inversion inside an intron", "duplication with one end outside the transcript", "whole transcript duplicated",
    "whole transcript inverted"];
const WHOLE_DELETION_NOTES: [&str; 2] = ["whole transcript deleted", "whole transcript replaced"];

fn label(pvs1: i64) -> &'static str {
    match pvs1 { 4 => "PVS1", 3 => "PVS1_Strong", 2 => "PVS1_Moderate", 1 => "PVS1_Supporting", _ => "not_met" }
}

fn bare_chrom(c: &str) -> String {
    let c = match c.get(..3) { Some(p) if p.eq_ignore_ascii_case("chr") => &c[3..], _ => c };
    if c == "M" { "MT".into() } else { c.into() }
}

/// One concept row, its columns by name.
struct Row<'a> {
    f: &'a [String],
    at: &'a HashMap<&'static str, usize>,
}

impl Row<'_> {
    fn get(&self, name: &str) -> &str {
        filled(&self.f[self.at[name]])
    }
}

/// The protein effect of a row from its concept columns.
fn effect_class(r: &Row) -> &'static str {
    let (decay, frame, note) = (r.get("decay"), r.get("frame"), r.get("note"));
    if matches!(r.get("start_codon"), "lost" | "lost_by_exon_skipping" | "changed") {
        return "start_codon_lost";
    }
    match decay {
        "expected" | "escapes" => return "truncation",
        "not_assessed" => return "not_assessed",
        _ => {}
    }
    match frame {
        "no_protein_change" => return "no_protein_change",
        "in_frame_stop_lost" => return "stop_lost",
        _ => {}
    }
    if r.get("stop_status") == "none" {
        return "no_stop_codon_left";
    }
    if frame == "in_frame" && r.get("stop_status") == "normal" {
        return match (int(r.get("ref_protein_length")), int(r.get("alt_protein_length"))) {
            (Some(reference), Some(alt)) if alt < reference => "in_frame_deletion",
            (Some(reference), Some(alt)) if alt > reference => "in_frame_insertion",
            (Some(_), Some(_)) => "in_frame_same_length",
            _ => "other",
        };
    }
    if WHOLE_DELETION_NOTES.iter().any(|n| note.starts_with(n)) {
        "whole_transcript_deleted"
    } else if NO_CHANGE_NOTES.iter().any(|n| note.starts_with(n)) {
        "no_protein_change"
    } else {
        "other"
    }
}

/// PriVA's truncate_fraction from a protein position ("pos/length" or
/// "start-end/length"): 1 - position / length for a truncation, else
/// span / length.
fn truncate_fraction(position: &str, truncation: bool) -> Option<f64> {
    let (first, last, length) = exon_range(position)?;
    if length == 0 {
        return None;
    }
    if truncation {
        return Some(1.0 - first as f64 / length as f64);
    }
    let span = if position.contains('-') { first.abs_diff(last) + 1 } else { 1 };
    Some(span as f64 / length as f64)
}

/// PriVA's ExonAlleleFrequencies: transcript to exon key ("4/36") to the
/// median population allele frequency of its pathogenic ClinVar variants.
#[derive(Default)]
struct ExonAf(HashMap<String, TranscriptExons>);

#[derive(Default)]
struct TranscriptExons {
    /// The exon count from the transcript's first key holding a '/'.
    count: Option<String>,
    medians: HashMap<String, f64>,
}

impl ExonAf {
    fn load(path: &str, wanted: &HashSet<String>) -> Res<ExonAf> {
        let mut all = ExonAf::default();
        for line in open(path)?.lines() {
            let line = line.map_err(|e| format!("{}: {}", path, e))?;
            let f = fields(&line);
            if f.len() < 3 || !wanted.contains(f[0]) {
                continue;
            }
            let t = all.0.entry(f[0].to_string()).or_default();
            if t.count.is_none() {
                t.count = f[1].split_once('/').map(|(_, n)| n.to_string());
            }
            t.medians.insert(f[1].to_string(), float(f[2]).ok_or(format!("{}: '{}' is not a number", path, f[2]))?);
        }
        Ok(all)
    }
    /// The exon text as key; 0 when the exon is absent.
    fn by_exon_text(&self, tx: &str, exon: &str) -> f64 {
        self.0.get(tx).and_then(|t| t.medians.get(exon)).copied().unwrap_or(0.0)
    }
    /// The exon number, with the transcript's own exon count; 0 when absent.
    fn by_exon_number(&self, tx: &str, exon: usize) -> f64 {
        match self.0.get(tx).and_then(|t| t.count.as_ref()) {
            Some(count) => self.by_exon_text(tx, &format!("{}/{}", exon, count)),
            None => 0.0,
        }
    }
    /// PriVA's downstream_exon_patho_af with logic "any".
    fn downstream_rare(&self, tx: &str, first: usize, last: usize) -> bool {
        (first..=last).any(|n| self.by_exon_number(tx, n) < EXON_PATHO_AF_THRESHOLD)
    }
}

/// PriVA's Regions: per chromosome the repeat regions sorted by start, with
/// the running maximum of their ends.
#[derive(Default)]
struct Regions(HashMap<String, (Vec<i64>, Vec<i64>)>);

impl Regions {
    fn load(path: &str, chroms: &HashSet<String>) -> Res<Regions> {
        let mut spans: HashMap<String, Vec<(i64, i64)>> = HashMap::new();
        for line in open(path)?.lines() {
            let line = line.map_err(|e| format!("{}: {}", path, e))?;
            let f = fields(&line);
            if f.len() < 3 {
                continue;
            }
            let c = bare_chrom(f[0]);
            if chroms.contains(&c) {
                let number = |s: &str| int(s).ok_or(format!("{}: '{}' is not a position", path, s));
                spans.entry(c).or_default().push((number(f[1])?, number(f[2])?));
            }
        }
        let mut all = Regions::default();
        for (c, mut s) in spans {
            s.sort_unstable();
            let mut best = i64::MIN;
            let ends = s.iter().map(|&(_, e)| { best = best.max(e); best }).collect();
            all.0.insert(c, (s.iter().map(|&(b, _)| b).collect(), ends));
        }
        Ok(all)
    }
    /// One region holds the whole record: start <= pos - 1 and end >= the
    /// record's end.
    fn contains(&self, chrom: &str, pos: i64, end: i64) -> bool {
        let Some((starts, ends)) = self.0.get(&bare_chrom(chrom)) else { return false };
        let i = starts.partition_point(|s| *s <= pos - 1);
        i > 0 && ends[i - 1] >= end
    }
}

/// The criteria of one row.
#[derive(Default)]
struct Verdict {
    strengths: Option<(i64, i64, i64)>,
    reason: String,
    basis: &'static str,
    fraction: Option<f64>,
    exon_rare: Option<bool>,
    large: Option<bool>,
    in_repeat: Option<bool>,
}

fn not_assessed(reason: &str) -> Verdict {
    Verdict { reason: reason.into(), basis: "not_assessed", ..Default::default() }
}

/// PVS1 of a change whose domain, exon and length decide: Strong for a lost
/// functional domain, or (exon rare in pathogenic variants) for 10% or more
/// of the protein; Moderate for less. None when the exon test fails.
fn by_domain_exon_length(functional: bool, rare: bool, fraction: Option<f64>) -> Option<(i64, usize)> {
    match (functional, rare, fraction) {
        (true, _, _) => Some((3, 0)),
        (false, true, Some(x)) if x >= TEN_PERCENT => Some((3, 1)),
        (false, true, Some(_)) => Some((2, 2)),
        _ => None,
    }
}

fn truncation(r: &Row, tx: &str, gate_open: bool, exon_af: &ExonAf) -> Verdict {
    let fraction = truncate_fraction(r.get("protein_position"), true);
    let escapes = r.get("decay") == "escapes";
    let hit = r.get("functional_domain_hit");
    let mut v = Verdict { basis: "complete", fraction, ..Default::default() };
    let pvs1 = if !gate_open {
        v.reason = "gene gate closed".into();
        0
    } else if !escapes {
        v.reason = "new stop, decay expected".into();
        4
    } else {
        let (first, total) = match exon_range(r.get("exons_affected")) {
            Some((first, _, total)) => (Some(first), Some(total)),
            None => {
                let digits: String = r.get("stop_exon").strip_prefix("ref_exon_").unwrap_or("")
                    .chars().take_while(char::is_ascii_digit).collect();
                (digits.parse().ok(), int(r.get("ref_exon_count")).and_then(|n| usize::try_from(n).ok()))
            }
        };
        // PriVA: no exon text means the exon test fails
        let rare = matches!((first, total), (Some(a), Some(b)) if exon_af.downstream_rare(tx, a, b));
        v.exon_rare = Some(rare);
        let words = ["decay escapes, functional domain lost", "decay escapes, 10% or more of the protein lost",
            "decay escapes, under 10% of the protein lost"];
        let pvs1 = match by_domain_exon_length(hit == "yes", rare, fraction) {
            Some((strength, why)) => {
                v.reason = words[why].into();
                strength
            }
            None => {
                v.reason = "decay escapes, exon condition not met".into();
                0
            }
        };
        if !matches!(hit, "yes" | "no") && pvs1 < 3 {
            v.basis = "lower_bound";
            v.reason.push_str("; domain lookup not assessed");
        }
        pvs1
    };
    // PM4: a truncation that escapes decay still changes the protein length
    v.strengths = Some((pvs1, if escapes && pvs1 < 2 { 2 } else { 0 }, 0));
    v
}

fn in_frame(r: &Row, tx: &str, deletion: bool, gate: Option<bool>, exon_af: &ExonAf, repeats: &Regions) -> Verdict {
    let fraction = truncate_fraction(r.get("protein_position"), false);
    let affected = r.get("exons_affected");
    let span = match (int(r.get("pos")), int(r.get("end"))) { (Some(p), Some(e)) => Some((p, e)), _ => None };
    let large = (affected.contains('-') && exon_range(affected).is_some())
        || span.is_some_and(|(p, e)| e - p + 1 > LARGE_BASES);
    let in_repeat = span.is_some_and(|(p, e)| repeats.contains(r.get("chrom"), p, e))
        || r.get("domains_hit").contains("Low_complexity");
    let hit = r.get("functional_domain_hit");
    let functional = hit == "yes";
    let mut v = Verdict { basis: "complete", fraction, large: Some(large), in_repeat: Some(in_repeat),
        reason: "in-frame change".into(), ..Default::default() };
    let mut pvs1 = 0;
    if deletion && large && gate == Some(true) {
        let rare = exon_af.by_exon_text(tx, affected) < EXON_PATHO_AF_THRESHOLD;
        v.exon_rare = Some(rare);
        let words = ["large in-frame deletion, intolerant domain lost",
            "large in-frame deletion, 10% or more of the protein lost",
            "large in-frame deletion, under 10% of the protein lost"];
        match by_domain_exon_length(functional, rare, fraction) {
            Some((strength, why)) => {
                pvs1 = strength;
                v.reason = words[why].into();
            }
            None => v.reason = "large in-frame deletion, exon condition not met".into(),
        }
    } else if deletion && gate == Some(false) {
        v.reason = "gene gate closed".into();
    }
    let eligible = pvs1 < 3 && (!in_repeat || functional);
    let pm4 = if eligible && pvs1 < 2 { 2 } else { 0 };
    let bp3 = (in_repeat && !functional && !eligible && pm4 == 0) as i64;
    if !matches!(hit, "yes" | "no") {
        v.basis = "lower_bound";
        v.reason.push_str("; domain lookup not assessed");
    }
    v.strengths = Some((pvs1, pm4, bp3));
    v
}

/// PriVA's PM1 regions per transcript: (source, first residue, last residue).
#[derive(Default)]
struct Pm1Regions(HashMap<String, Vec<(String, i64, i64)>>);

impl Pm1Regions {
    fn load(path: &str, wanted: &HashSet<String>) -> Res<Pm1Regions> {
        let mut all = Pm1Regions::default();
        let mut t = Table::open(path, &["transcript_id", "source", "aa_start", "aa_end"])?;
        let c = t.cols(&["transcript_id", "source", "aa_start", "aa_end"]);
        while let Some(f) = t.next()? {
            let tx = bare(&f[c[0]]).to_string();
            if !wanted.contains(&tx) {
                continue;
            }
            let number = |s: &str| int(s).ok_or(format!("{}: '{}' is not a residue number", path, s));
            all.0.entry(tx).or_default().push((f[c[1]].clone(), number(&f[c[2]])?, number(&f[c[3]])?));
        }
        Ok(all)
    }
    /// The sources whose regions the stretch first..=last touches.
    fn hit(&self, tx: &str, first: i64, last: i64) -> Vec<&str> {
        let mut found: Vec<&str> = Vec::new();
        for (source, a, b) in self.0.get(tx).into_iter().flatten() {
            if *a <= last && first <= *b && !found.contains(&source.as_str()) {
                found.push(source);
            }
        }
        found.sort_unstable();
        found
    }
}

/// The stretch of the reference protein a row changes: first and last
/// residue. A truncation changes everything from its position on.
fn changed_stretch(position: &str, truncation: bool) -> Option<(i64, i64)> {
    let (first, last, length) = exon_range(position)?;
    let end = if truncation { length.max(first) } else { last };
    Some((first as i64, end as i64))
}

const PM1_VARIANT_CLASSES: [&str; 5] = ["deletion", "insertion", "substitution", "deletion_insertion", "inversion"];
const PM1_EFFECT_CLASSES: [&str; 5] =
    ["truncation", "in_frame_deletion", "in_frame_insertion", "in_frame_same_length", "stop_lost"];

/// PM1 of one row: the strength (None: not assessed) and the reason.
fn pm1(variant_class: &str, class: &str, pvs1: Option<i64>, gate: Option<bool>, domain_hit: &str, hotspots: &[&str],
    regions_given: bool) -> (Option<i64>, String) {
    let Some(pvs1) = pvs1 else { return (None, "PVS1 not assessed".into()) };
    if !PM1_VARIANT_CLASSES.contains(&variant_class) {
        return (Some(0), "SV type not eligible".into());
    }
    if !PM1_EFFECT_CLASSES.contains(&class) {
        return (Some(0), "no protein change".into());
    }
    if pvs1 > 0 {
        return (Some(0), "PVS1 met".into());
    }
    let mut hits: Vec<String> = Vec::new();
    if domain_hit == "yes" {
        hits.push("functional domain".into());
    }
    for source in hotspots {
        hits.push(match *source { "hcseeker" => "mutational hotspot".into(), "rmc" => "missense-constrained region".into(),
            other => other.to_string() });
    }
    let why = match gate { Some(false) => "gene without loss-of-function history", Some(true) => "PVS1 not met in a gene with \
        loss-of-function history", None => "transcript not in the gene gate table" };
    if hits.is_empty() {
        let mut reason = "no functional domain or PM1 region changed".to_string();
        if !matches!(domain_hit, "yes" | "no") {
            reason.push_str("; domain lookup not assessed");
        }
        if !regions_given {
            reason.push_str("; no PM1 region table given");
        }
        return (Some(0), reason);
    }
    (Some(2), format!("{} changed; {}", hits.join(" and "), why))
}

fn judge(r: &Row, class: &str, tx: &str, gate: Option<bool>, exon_af: &ExonAf, repeats: &Regions) -> Verdict {
    match class {
        "not_assessed" => not_assessed("nmd_projector did not assess the row"),
        "other" => not_assessed("situation not recognised"),
        "start_codon_lost" => not_assessed("start codon lost: PriVA's start-loss rule is not built here"),
        "no_stop_codon_left" => not_assessed("no stop codon left: PriVA has no rule"),
        "whole_transcript_deleted" => not_assessed("whole transcript deleted: PriVA has no rule"),
        "truncation" | "in_frame_deletion" if gate.is_none() => not_assessed("transcript not in the gene gate table"),
        "truncation" => truncation(r, tx, gate == Some(true), exon_af),
        "in_frame_deletion" | "in_frame_insertion" =>
            in_frame(r, tx, class == "in_frame_deletion", gate, exon_af, repeats),
        "stop_lost" => Verdict { strengths: Some((0, 2, 0)), reason: "stop codon lost: protein extended".into(),
            basis: "complete", ..Default::default() },
        _ => Verdict { strengths: Some((0, 0, 0)), basis: "complete",
            reason: if class == "no_protein_change" { "no protein change" } else { "same protein length" }.into(),
            ..Default::default() },
    }
}

pub fn run(a: Args) -> Res<()> {
    let joined: Vec<&str> = ANNOTSV_COLUMNS.into_iter().chain(POPULATION_COLUMNS).collect();
    let mut columns: Vec<&str> = OUT_COLUMNS.to_vec();
    let mut annotsv: HashMap<String, Vec<String>> = HashMap::new();
    if let Some(path) = &a.annotsv {
        columns.extend(&joined);
        let mut t = Table::open(path, &[&["variant_id"], &joined[..]].concat())?;
        let (id, at) = (t.col("variant_id"), t.cols(&joined));
        while let Some(f) = t.next()? {
            annotsv.insert(f[id].clone(), at.iter().map(|&i| f[i].clone()).collect());
        }
    }
    let (mut wanted, mut chroms) = (HashSet::new(), HashSet::new());
    let mut concepts = Table::open(&a.concepts, &NEEDED)
        .map_err(|e| e.replacen(&a.concepts, "the concept table", 1))?;
    let at: HashMap<&'static str, usize> = NEEDED.iter().map(|n| (*n, concepts.col(n))).collect();
    while let Some(f) = concepts.next()? {
        wanted.insert(bare(&f[at["transcript_id"]]).to_string());
        chroms.insert(bare_chrom(&f[at["chrom"]]));
    }
    let mut gate: HashMap<String, (bool, String)> = HashMap::new();
    let mut t = Table::open(&a.gene_gate, &["transcript_id", "lof_mechanism", "gate_sources"])?;
    let g = t.cols(&["transcript_id", "lof_mechanism", "gate_sources"]);
    while let Some(f) = t.next()? {
        if wanted.contains(&f[g[0]]) {
            gate.insert(f[g[0]].clone(), (f[g[1]] == "yes", f[g[2]].clone()));
        }
    }
    let exon_af = ExonAf::load(&a.exon_af, &wanted)?;
    let pm1_regions = match &a.pm1_regions { Some(p) => Pm1Regions::load(p, &wanted)?, None => Pm1Regions::default() };
    let repeats = Regions::load(&a.repeats, &chroms)?;

    let mut counts = Tally::default();
    let mut concepts = Table::open(&a.concepts, &NEEDED)?;
    let mut w = create(&a.out)?;
    put_str(&mut w, &columns)?;
    let no_score: Vec<String> = vec![EMPTY.to_string(); joined.len()];
    while let Some(f) = concepts.next()? {
        let r = Row { f: &f, at: &at };
        let tx = bare(r.get("transcript_id"));
        let class = effect_class(&r);
        let gene = gate.get(tx);
        let v = judge(&r, class, tx, gene.map(|g| g.0), &exon_af, &repeats);
        let answer = |b: Option<bool>| b.map_or(EMPTY, yes_no);
        let fraction = v.fraction.map_or(EMPTY.to_string(), |x| format!("{:.4}", x));
        let number = |pick: fn((i64, i64, i64)) -> i64| v.strengths.map_or(EMPTY.to_string(), |s| pick(s).to_string());
        let (pvs1, pm4, bp3) = (number(|s| s.0), number(|s| s.1), number(|s| s.2));
        let name = v.strengths.map_or("not_assessed", |s| label(s.0));
        let truncating = class == "truncation";
        let hotspots = match changed_stretch(r.get("protein_position"), truncating) {
            Some((first, last)) => pm1_regions.hit(tx, first, last),
            None => Vec::new(),
        };
        let (pm1_value, pm1_reason) = pm1(r.get("variant_class"), class, v.strengths.map(|s| s.0), gene.map(|g| g.0),
            r.get("functional_domain_hit"), &hotspots, a.pm1_regions.is_some());
        let pm1_text = pm1_value.map_or(EMPTY.to_string(), |x| x.to_string());
        let mut row: Vec<&str> = vec![or_empty(r.get("record")), or_empty(r.get("variant_id")),
            or_empty(r.get("transcript_id")), or_empty(r.get("gene_name")), class,
            gene.map_or(EMPTY, |g| yes_no(g.0)), gene.map_or(EMPTY, |g| g.1.as_str()),
            or_empty(r.get("functional_domain_hit")), &fraction, answer(v.exon_rare), answer(v.large),
            answer(v.in_repeat), &pvs1, name, or_empty(&v.reason), &pm4, &bp3, v.basis, &pm1_text, &pm1_reason];
        if a.annotsv.is_some() {
            let values = annotsv.get(or_empty(r.get("variant_id")));
            counts.add(if values.is_some() { "annotsv_scored_rows" } else { "annotsv_rows_without_score" }, 1);
            row.extend(values.unwrap_or(&no_score).iter().map(String::as_str));
        }
        put_str(&mut w, &row)?;
        counts.add("rows", 1);
        counts.add(format!("effect_class:{}", class), 1);
        counts.add(format!("pvs1:{}", name), 1);
        counts.add(format!("criteria_basis:{}", v.basis), 1);
        if let Some((_, pm4, bp3)) = v.strengths {
            if pm4 > 0 {
                counts.add("pm4_met", 1);
            }
            if bp3 > 0 {
                counts.add("bp3_met", 1);
            }
        }
        if pm1_value == Some(2) {
            counts.add("pm1_met", 1);
            counts.add(format!("pm1_met:{}", if gene.map(|g| g.0) == Some(false) { "gene_without_lof_history" } else {
                "pvs1_not_met_in_a_gene_with_lof_history" }), 1);
        }
    }
    w.flush().map_err(|e| e.to_string())?;
    let mut items = counts.rows();
    items.push(item("transcripts_in_gate_table", gate.len()));
    items.push(item("pm1_region_table_given", yes_no(a.pm1_regions.is_some())));
    items.push(item("transcripts_with_a_pm1_region", pm1_regions.0.len()));
    write_items(&a.counts, &items)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lost_fraction_as_in_priva() {
        assert_eq!(truncate_fraction("25/100", true), Some(0.75));
        assert_eq!(truncate_fraction("25-30/100", true), Some(0.75));
        assert_eq!(truncate_fraction("10-14/100", false), Some(0.05));
        assert_eq!(truncate_fraction("10/100", false), Some(0.01));
        assert_eq!(truncate_fraction("?-5/100", false), None);
        assert_eq!(truncate_fraction("5/0", true), None);
    }

    #[test]
    fn containment_needs_one_region_holding_the_whole_record() {
        // PriVA's own test: [10, 20) and [15, 30) hold [19, 20) but not [10, 30)
        let mut r = Regions::default();
        r.0.insert("1".into(), (vec![10, 15, 40], vec![20, 30, 41]));
        assert!(!r.contains("chr1", 11, 30));
        assert!(r.contains("chr1", 20, 20));
        assert!(!r.contains("1", 26, 31));
        assert!(!r.contains("1", 40, 40));
        assert!(r.contains("1", 41, 41));
        assert!(!r.contains("2", 41, 41));
    }

    #[test]
    fn exons_by_number_and_by_text() {
        let t = TranscriptExons { count: Some("3".into()), medians: [("1/3", 0.5), ("2/3", 0.02), ("3/3", 0.001)]
            .map(|(k, v)| (k.to_string(), v)).into() };
        let e = ExonAf([("T".to_string(), t)].into());
        assert!(!e.downstream_rare("T", 1, 2));
        assert!(e.downstream_rare("T", 1, 3));
        assert!(e.downstream_rare("other", 1, 1));
        assert!(!e.downstream_rare("T", 3, 2));
        assert_eq!(e.by_exon_text("T", "2/3"), 0.02);
        assert_eq!(e.by_exon_text("T", "2-3/3"), 0.0);
    }

    #[test]
    fn pm1_for_sv_records() {
        let mut regions = Pm1Regions::default();
        regions.0.insert("T".into(), vec![("hcseeker".into(), 100, 110), ("rmc".into(), 300, 400)]);
        assert_eq!(regions.hit("T", 105, 500), ["hcseeker", "rmc"]);
        assert_eq!(regions.hit("T", 111, 299), Vec::<&str>::new());
        assert_eq!(regions.hit("other", 1, 999), Vec::<&str>::new());
        assert_eq!(changed_stretch("27/403", true), Some((27, 403)));
        assert_eq!(changed_stretch("55-70/403", false), Some((55, 70)));
        assert_eq!(changed_stretch("55/403", false), Some((55, 55)));
        // a deletion that truncates the protein in a gene without loss-of-function history, domain lost
        let (v, why) = pm1("deletion", "truncation", Some(0), Some(false), "yes", &[], false);
        assert_eq!((v, why.as_str()), (Some(2), "functional domain changed; gene without loss-of-function history"));
        // a hotspot alone is enough; PVS1 at any strength blocks; a duplication is not eligible
        assert_eq!(pm1("inversion", "in_frame_same_length", Some(0), Some(true), "no", &["hcseeker"], true).0, Some(2));
        assert_eq!(pm1("deletion", "truncation", Some(1), Some(true), "yes", &["rmc"], true).0, Some(0));
        assert_eq!(pm1("tandem_duplication", "truncation", Some(0), Some(false), "yes", &[], true).0, Some(0));
        assert_eq!(pm1("deletion", "no_protein_change", Some(0), Some(false), "yes", &[], true).0, Some(0));
        assert_eq!(pm1("deletion", "in_frame_deletion", Some(0), Some(false), "no", &[], true).0, Some(0));
        // PVS1 not assessed: PM1 not assessed
        assert_eq!(pm1("deletion", "start_codon_lost", None, Some(false), "yes", &[], true).0, None);
    }

    #[test]
    fn strong_moderate_or_neither() {
        assert_eq!(by_domain_exon_length(true, false, None).map(|x| x.0), Some(3));
        assert_eq!(by_domain_exon_length(false, true, Some(0.1)).map(|x| x.0), Some(3));
        assert_eq!(by_domain_exon_length(false, true, Some(0.0999)).map(|x| x.0), Some(2));
        assert_eq!(by_domain_exon_length(false, false, Some(0.9)), None);
        assert_eq!(by_domain_exon_length(false, true, None), None);
    }
}
