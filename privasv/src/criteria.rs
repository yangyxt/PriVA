//! Matches ACMG criteria PVS1, PM4, BP3 and PM1 from the concept table.
//!
//! Two passes (user, 27 November 2026: "first create all the intermediate
//! judgement in batch, then perform the vectorized logical arithmetic
//! operation to match ACMG criteria").
//!
//! Pass 1 fills the judgement columns of every row. No row leaves early and
//! no single label stands for a row.
//!
//!   level 0  message_state     changed | unchanged | no_protein |
//!                              whole_transcript_deleted | no_message |
//!                              not_assessed | not_recognised
//!            (no_message: a whole transcript inverted without its
//!            promoter, nmd_projector 0.9.0's "promoter left behind")
//!   level 1  tree_decay        expected | escapes | no_new_stop |
//!                              not_assessed | none
//!   level 2  tree_frame        frameshift | in_frame | none
//!   level 3  tree_length       truncation (shorter) | elongation (longer) |
//!                              substitution (same length) | none
//!   level 4  exons_affected, protein_position, functional_domain_hit,
//!            priva_truncate_fraction
//!   level 5  start_codon_state kept | lost_in_frame_atg | lost_no_atg |
//!                              lost_not_searched | absent
//!            stop_codon_state  kept | new | read_through | none_in_frame |
//!                              none
//!            nirvana_start_lost, nirvana_stop_lost (Nirvana's own terms)
//!   looked up lof_mechanism and gate_sources (gene gate),
//!            exon_rare_downstream, exon_rare_affected, large_change,
//!            in_repeat_region, pm1_region_hit
//!
//! 'no_new_stop' is the branch the user's two decay branches do not hold: a
//! changed protein without a new stop codon, so the decay question does not
//! arise. Levels 1 to 3 come from nmd_projector's decay, frame and protein
//! lengths; level 5 from its start_codon, start_search and stop_codon columns
//! (nmd_projector 0.5.0) beside Nirvana's consequence terms.
//!
//! Pass 2 computes each criterion for all rows at once, as conditions over
//! those columns (the masks in `criteria`). The rules are PriVA's (Rust code,
//! branch feature/nextflow-rust-migration: pvs1_criteria,
//! span_functional_domains and downstream_exon_patho_af in
//! rust/src/acmg_step/acmg_pvs1_null_variant.rs; adjust_pvs1_for_start_lost
//! in alternative_start_codon.rs; pm4_bp3_criteria and variants_in_repeats in
//! acmg_pm4_bp3_protein_length.rs; truncate_fraction in acmg_consequence.rs).
//! PriVA writes them as masks over VEP's consequence terms; here the same
//! masks are built from the judgement columns.
//!
//! The branches of pass 2 (a row is in at most one):
//!
//!   start lost, other ATG   start_codon_state = lost_in_frame_atg. PriVA's
//!                           start-loss rule: gate closed 0; more than 10%
//!                           of the protein lost and a functional domain in
//!                           the lost front stretch 3; one of the two 2;
//!                           neither 1. No PM4.
//!   start lost, no ATG      lost_no_atg: gate open 4, closed 0.
//!   read through            stop_codon_state = read_through: the whole
//!                           reference protein is kept and extended. PM4 only
//!                           (PriVA's stop_lost).
//!   new stop                tree_decay expected or escapes: PriVA's
//!                           frameshift and stop_gained branch. Gate closed
//!                           0; decay expected 4; escapes: functional domain
//!                           3, exon rare with 10% or more lost 3, rare with
//!                           less 2, else 0. PM4 when decay escapes and PVS1
//!                           is below moderate.
//!   in frame, stop kept     no_new_stop with stop_codon_state = kept. A
//!                           shorter protein (PriVA's inframe_deletion) that
//!                           is large in a gene with the gate open goes down
//!                           the same three rungs with the affected exon;
//!                           PM4 unless in a repeat without a functional
//!                           domain, then BP3. A longer protein: PM4 or BP3
//!                           only. Same length: nothing.
//!   stop lost, in frame     none_in_frame: PM4.
//!   unchanged               nothing met.
//!
//! Not assessed, never 'not met': rows nmd_projector could not assess, a
//! lost start codon without a search result (a table of nmd_projector before
//! 0.5.0), a whole transcript deleted, a whole transcript inverted without
//! its promoter (no normal message), no stop codon left (PriVA has no
//! rule), a new stop, a shorter in-frame protein or a lost start codon in a
//! transcript missing from the gene gate table, and rows no branch holds.
//!
//! A row with a lost start codon is judged by the start rule alone, although
//! the protein read from the other ATG is also a shorter in-frame protein:
//! PriVA and ClinGen give a lost start codon its own PVS1 branch and no PM4.
//!
//! Strength values as in PriVA: 4 PVS1, 3 PVS1_Strong, 2 PVS1_Moderate,
//! 1 PVS1_Supporting, 0 not met. PM4 is 2 or 0, BP3 is 1 or 0.
//!
//! PM1 (user, 24 November 2026, on PriVA's pm1_criteria in
//! acmg_pm1_pp2_bp1_missense.rs): moderate (2) when
//!   - the record is a deletion, an insertion, a substitution, a deletion
//!     with insertion, or an inversion (nmd_projector's variant_class);
//!   - the row is in one of the branches above that change the protein;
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
//! PP3 and BP4 (user, 29 November 2026: "Yes, with the gate"; privasv
//! 0.15.0; without PVS1 since 0.19.0, the user that night: "I guess for
//! PriVA-SV , PP3 and BP4 should not consider PVS1"): from CADD-SV v2.0's
//! PHRED, with --cadd-sv-records (the table of cadd-sv-input) and
//! --cadd-sv-scores (CADD-SV's output for the same file), matched to the
//! record by its interval and type; supporting (1) at the calibrated cutoffs
//! of cadd_sv::CUTOFFS, on a row that changes the protein whatever its PVS1
//! ('.' when the consequence tree cannot say whether it does); never BP4 on
//! a row read the most benign way. Without the two tables both are '.' (not
//! assessed). See cadd_sv.rs.
//!
//! With --annotsv (the table of annotsv-collect), AnnotSV's ClinGen/ACMG
//! copy-number scoring is added to every row of the record (user, 2026-11-16:
//! "Yes, reuse it"), beside PriVA's criteria, not mixed into them, and so are
//! the record's population frequency columns (PM2, BA1, BS1 and BS2 are
//! matched from them in the class step).
use crate::cadd_sv::{self, CaddSv};
use crate::gtf::{bare, exon_range};
use crate::io::{create, open, put_str, Res};
use crate::join::{Table, POPULATION_COLUMNS, PROTEIN_CHANGE};
use crate::known::{self, Known};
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
    /// For PS1 and PM5: confident pathogenic ClinVar protein changes in the 13
    /// columns of PriVA's PM5 index, each as label=path or a path: PriVA's
    /// index of its VEP-annotated ClinVar, and the large ClinVar records
    /// (history_matcher protein-change-cache)
    #[arg(long, num_args = 1..)]
    pub known_changes: Vec<String>,
    /// For PP3 and BP4: the records table of cadd-sv-input for this file
    #[arg(long, requires = "cadd_sv_scores")]
    pub cadd_sv_records: Option<String>,
    /// For PP3 and BP4: CADD-SV's score table for the same records (the CADD_SV task)
    #[arg(long, requires = "cadd_sv_records")]
    pub cadd_sv_scores: Option<String>,
    #[arg(long)]
    pub out: String,
    #[arg(long)]
    pub counts: String,
}

/// PriVA's exon_patho_af_threshold.
const EXON_PATHO_AF_THRESHOLD: f64 = 0.01;
const TEN_PERCENT: f64 = 0.1;
const LARGE_BASES: i64 = 50;
const OUT_COLUMNS: [&str; 46] = ["record", "variant_id", "transcript_id", "gene_name", "message_state",
    "tree_decay", "tree_frame", "tree_length", "exons_affected", "protein_position", "functional_domain_hit",
    "priva_truncate_fraction", "start_codon_state", "rescue_start_aa", "scan_first_atg", "stop_codon_state",
    "nirvana_start_lost", "nirvana_stop_lost", "lof_mechanism", "gate_sources", "exon_rare_downstream",
    "exon_rare_affected", "large_change", "in_repeat_region", "pm1_region_hit", "pvs1", "pvs1_label", "pvs1_reason",
    "pm4", "bp3", "criteria_basis", "pm1", "pm1_reason", "hgvsp", "ps1", "ps1_reason", "pm5", "pm5_reason",
    "cadd_sv_status", "cadd_sv_phred", "pp3", "bp4", "pp3_bp4_reason", "chrom", "consequence",
    "consequence_added_by_projection"];
/// Sequence Ontology consequence terms in Ensembl VEP's order of severity
/// (VEP's consequence ranking, most severe first). A term not listed (such as
/// Nirvana's transcript_variant or copy_number_change) sorts after these, in
/// the order it was met.
const SEVERITY: [&str; 41] = ["transcript_ablation", "splice_acceptor_variant", "splice_donor_variant",
    "stop_gained", "frameshift_variant", "stop_lost", "start_lost", "transcript_amplification", "feature_elongation",
    "feature_truncation", "inframe_insertion", "inframe_deletion", "missense_variant", "protein_altering_variant",
    "splice_donor_5th_base_variant", "splice_region_variant", "splice_donor_region_variant",
    "splice_polypyrimidine_tract_variant", "incomplete_terminal_codon_variant", "start_retained_variant",
    "stop_retained_variant", "synonymous_variant", "coding_sequence_variant", "mature_miRNA_variant",
    "5_prime_UTR_variant", "3_prime_UTR_variant", "non_coding_transcript_exon_variant", "intron_variant",
    "NMD_transcript_variant", "non_coding_transcript_variant", "coding_transcript_variant", "upstream_gene_variant",
    "downstream_gene_variant", "TFBS_ablation", "TFBS_amplification", "TF_binding_site_variant",
    "regulatory_region_ablation", "regulatory_region_amplification", "regulatory_region_variant",
    "intergenic_variant", "sequence_variant"];
const ANNOTSV_COLUMNS: [&str; 4] =
    ["annotsv_acmg_class", "annotsv_ranking_score", "annotsv_ranking_criteria", "annotsv_2a_basis"];
/// The concept columns read; start_search, rescue_start_aa, scan_first_atg and stop_codon are
/// nmd_projector's from version 0.5.0.
const NEEDED: [&str; 27] = ["record", "variant_id", "variant_class", "chrom", "pos", "end", "transcript_id", "gene_name",
    "decay", "frame", "stop_status", "stop_codon", "start_codon", "start_search", "rescue_start_aa", "scan_first_atg",
    "ref_protein_length", "alt_protein_length", "protein_position", "exons_affected", "ref_exon_count", "stop_exon",
    "functional_domain_hit", "domains_hit", "nirvana_row", "nirvana_consequence", "note"];
const NO_CHANGE_NOTES: [&str; 6] = ["no exon or canonical splice-site change", "duplication inside an intron",
    "inversion inside an intron", "duplication with one end outside the transcript", "whole transcript duplicated",
    "whole transcript inverted"];
const WHOLE_DELETION_NOTES: [&str; 2] = ["whole transcript deleted", "whole transcript replaced"];
/// nmd_projector 0.9.0: a whole transcript inverted with fewer bases before its
/// transcription start than the core promoter takes up; no normal message.
const NO_MESSAGE_NOTES: [&str; 1] = ["promoter left behind"];
/// nmd_projector 0.9.0: an incomplete insertion (a run of N for the middle DRAGEN
/// could not assemble) read the most benign way, as a lower bound (user, 28 November
/// 2026). Its criteria are a floor: they may raise PVS1, PM4 or PM1 and never give BP3.
const MOST_BENIGN_NOTE: &str = "most benign reading";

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

/// PriVA's truncate_fraction from a protein position ("pos/length" or
/// "start-end/length"): 1 - position / length when everything from the
/// position on is lost (`to_end`), else span / length.
fn truncate_fraction(position: &str, to_end: bool) -> Option<f64> {
    let (first, last, length) = exon_range(position)?;
    if length == 0 {
        return None;
    }
    if to_end {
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
/// residue. `to_end`: everything from the position on is changed.
fn changed_stretch(position: &str, to_end: bool) -> Option<(i64, i64)> {
    let (first, last, length) = exon_range(position)?;
    let end = if to_end { length.max(first) } else { last };
    Some((first as i64, end as i64))
}

const PM1_VARIANT_CLASSES: [&str; 5] = ["deletion", "insertion", "substitution", "deletion_insertion", "inversion"];
const LOST_START: [&str; 3] = ["lost", "lost_by_exon_skipping", "changed"];

// ---- pass 1: the judgements of one row ----

/// Level 2: the reading frame of a changed protein.
fn tree_frame(frame: &str) -> &'static str {
    match frame {
        "frameshift" => "frameshift",
        "in_frame" | "in_frame_new_stop" | "in_frame_stop_lost" => "in_frame",
        _ => "none",
    }
}

/// Level 1: decay of the message. A changed protein without a new stop
/// codon is 'no_new_stop'.
fn tree_decay(decay: &str, frame: &str) -> &'static str {
    match decay {
        "expected" => "expected",
        "escapes" => "escapes",
        "not_assessed" => "not_assessed",
        _ if frame != "none" => "no_new_stop",
        _ => "none",
    }
}

/// Level 3: the changed protein against the reference protein.
fn tree_length(frame: &str, reference: &str, alt: &str) -> &'static str {
    match (frame, int(reference), int(alt)) {
        ("none", _, _) => "none",
        (_, Some(r), Some(a)) if a < r => "truncation",
        (_, Some(r), Some(a)) if a > r => "elongation",
        (_, Some(_), Some(_)) => "substitution",
        _ => "none",
    }
}

/// Level 5: the start codon, with the result of nmd_projector's search.
fn start_state(start: &str, search: &str) -> &'static str {
    match (LOST_START.contains(&start), start, search) {
        (true, _, "in_frame_atg") => "lost_in_frame_atg",
        (true, _, "none") => "lost_no_atg",
        (true, _, _) => "lost_not_searched",
        (false, "absent", _) => "absent",
        _ => "kept",
    }
}

/// Level 5: the stop codon on the changed message.
fn stop_state(stop_codon: &str, stop_status: &str, frame: &str) -> &'static str {
    match (stop_codon, stop_status) {
        ("read_through", _) => "read_through",
        (_, "normal") => "kept",
        (_, "new") => "new",
        (_, "none") if frame == "in_frame_stop_lost" => "none_in_frame",
        (_, "none") => "none",
        _ => EMPTY,
    }
}

/// Level 0: is there a changed protein to describe?
fn message_state(decay: &str, frame: &str, start: &str, note: &str) -> &'static str {
    if start == "lost_no_atg" {
        "no_protein"
    } else if start == "lost_not_searched" || decay == "not_assessed" {
        "not_assessed"
    } else if tree_frame(frame) != "none" {
        "changed"
    } else if frame == "no_protein_change" {
        "unchanged"
    } else if WHOLE_DELETION_NOTES.iter().any(|n| note.starts_with(n)) {
        "whole_transcript_deleted"
    } else if NO_MESSAGE_NOTES.iter().any(|n| note.starts_with(n)) {
        "no_message"
    } else if NO_CHANGE_NOTES.iter().any(|n| note.starts_with(n)) {
        "unchanged"
    } else {
        "not_recognised"
    }
}

/// Whether Nirvana's consequence of the row holds a term; empty without a
/// Nirvana entry.
fn nirvana_term(row: &str, consequence: &str, term: &str) -> &'static str {
    if row == "no" || consequence.is_empty() {
        EMPTY
    } else {
        yes_no(consequence.split(['&', ',']).any(|t| t == term))
    }
}

/// The consequence terms of one row (user, 2 December 2026: "I expect more
/// specific consequence like stop gain or stop lost or start lost or start gain
/// or frameshift, one or more can coexist if all matched"). Nirvana's terms of
/// the transcript come first; the projection (nmd_projector, read through the
/// judgement columns) adds the terms Nirvana's lack, in Sequence Ontology
/// names, as Ensembl VEP uses them:
///   transcript_ablation       the whole transcript deleted
///   frameshift_variant        the changed message is out of frame (a stop
///                             codon further on is part of the frameshift, as
///                             in VEP, not a stop_gained of its own)
///   stop_gained               an in-frame change makes a stop codon before the
///                             reference one (a shorter protein)
///   stop_lost                 the stop codon is read through, or an in-frame
///                             change leaves no stop codon
///   start_lost                the start codon is lost
///   inframe_deletion, inframe_insertion, protein_altering_variant
///                             an in-frame change with the start and the stop
///                             codon kept gives a shorter, longer or
///                             same-length protein
/// No start gain (a new start codon before the reference one): nothing judges
/// it for structural variants. Returns all terms, most severe first (VEP's
/// order), and the terms only the projection gave. `nirvana`: None for a row
/// without a Nirvana entry.
fn consequence_terms(nirvana: Option<&str>, message: &str, frame_text: &str, frame: &str, length: &str,
    start: &str, stop: &str) -> (Vec<String>, Vec<&'static str>) {
    let mut terms: Vec<String> = Vec::new();
    if let Some(nirvana) = nirvana {
        for t in nirvana.split(['&', ',']).map(str::trim).filter(|t| !t.is_empty() && *t != EMPTY) {
            if !terms.iter().any(|x| x == t) {
                terms.push(t.to_string());
            }
        }
    }
    let mut projected: Vec<&'static str> = Vec::new();
    if message == "whole_transcript_deleted" { projected.push("transcript_ablation"); }
    if frame == "frameshift" { projected.push("frameshift_variant"); }
    // a premature stop: made in frame, before the reference stop (a shorter protein)
    if frame_text == "in_frame_new_stop" && stop == "new" && length == "truncation" { projected.push("stop_gained"); }
    if matches!(stop, "read_through" | "none_in_frame") { projected.push("stop_lost"); }
    let start_lost = matches!(start, "lost_in_frame_atg" | "lost_no_atg" | "lost_not_searched");
    if start_lost { projected.push("start_lost"); }
    // codons taken out or put in: an in-frame change with both the start and the stop codon kept (a protein
    // read from another ATG, or past a read-through stop, is not an in-frame deletion or insertion)
    if frame_text == "in_frame" && stop == "kept" && !start_lost {
        match length {
            "truncation" => projected.push("inframe_deletion"),
            "elongation" => projected.push("inframe_insertion"),
            "substitution" => projected.push("protein_altering_variant"),
            _ => {}
        }
    }
    let added: Vec<&'static str> = projected.into_iter().filter(|p| !terms.iter().any(|t| t == p)).collect();
    terms.extend(added.iter().map(|t| t.to_string()));
    // most severe first; terms outside VEP's list keep the order they were met in
    let rank = |t: &str| SEVERITY.iter().position(|s| *s == t).unwrap_or(SEVERITY.len());
    terms.sort_by_key(|t| rank(t));
    (terms, added)
}

/// The judgement columns of all rows, one vector per column.
#[derive(Default)]
struct Judgements {
    /// record, variant_id, transcript_id, gene_name, chrom
    identity: Vec<[String; 5]>,
    variant_class: Vec<String>,
    message_state: Vec<&'static str>,
    tree_decay: Vec<&'static str>,
    tree_frame: Vec<&'static str>,
    tree_length: Vec<&'static str>,
    exons_affected: Vec<String>,
    protein_position: Vec<String>,
    domain_hit: Vec<String>,
    fraction: Vec<Option<f64>>,
    start_state: Vec<&'static str>,
    rescue_start_aa: Vec<String>,
    scan_first_atg: Vec<String>,
    stop_state: Vec<&'static str>,
    nirvana_start_lost: Vec<&'static str>,
    nirvana_stop_lost: Vec<&'static str>,
    gate: Vec<Option<bool>>,
    gate_sources: Vec<String>,
    rare_downstream: Vec<Option<bool>>,
    rare_affected: Vec<Option<bool>>,
    large: Vec<bool>,
    in_repeat: Vec<bool>,
    /// sources of the PM1 regions the changed stretch touches; None without a changed stretch
    pm1_regions: Vec<Option<Vec<String>>>,
    /// nmd_projector read the row the most benign way (an incomplete insertion)
    most_benign: Vec<bool>,
    /// consequence terms, most severe first, and those only the projection gave
    consequence: Vec<Vec<String>>,
    consequence_added: Vec<Vec<&'static str>>,
}

/// The looked-up tables of pass 1.
struct Lookups {
    gate: HashMap<String, (bool, String)>,
    exon_af: ExonAf,
    repeats: Regions,
    pm1_regions: Pm1Regions,
}

impl Judgements {
    fn len(&self) -> usize {
        self.message_state.len()
    }

    fn push(&mut self, r: &Row, look: &Lookups) {
        let tx = bare(r.get("transcript_id"));
        let (decay, frame_text) = (r.get("decay"), r.get("frame"));
        let frame = tree_frame(frame_text);
        let start = start_state(r.get("start_codon"), r.get("start_search"));
        let stop = stop_state(r.get("stop_codon"), r.get("stop_status"), frame_text);
        let decay_level = tree_decay(decay, frame);
        let (position, affected) = (r.get("protein_position"), r.get("exons_affected"));
        // 'a/L' means one residue when the stop codon is kept, else everything from a on
        let to_end = stop != "kept";
        self.identity.push(["record", "variant_id", "transcript_id", "gene_name", "chrom"].map(|c| r.get(c).to_string()));
        self.variant_class.push(r.get("variant_class").to_string());
        self.message_state.push(message_state(decay, frame_text, start, r.get("note")));
        self.most_benign.push(r.get("note").contains(MOST_BENIGN_NOTE));
        self.tree_decay.push(decay_level);
        self.tree_frame.push(frame);
        self.tree_length.push(tree_length(frame, r.get("ref_protein_length"), r.get("alt_protein_length")));
        self.exons_affected.push(affected.to_string());
        self.protein_position.push(position.to_string());
        self.domain_hit.push(r.get("functional_domain_hit").to_string());
        self.fraction.push(truncate_fraction(position, to_end));
        self.start_state.push(start);
        self.rescue_start_aa.push(r.get("rescue_start_aa").to_string());
        self.scan_first_atg.push(r.get("scan_first_atg").to_string());
        self.stop_state.push(stop);
        let (nirvana_row, consequence) = (r.get("nirvana_row"), r.get("nirvana_consequence"));
        self.nirvana_start_lost.push(nirvana_term(nirvana_row, consequence, "start_lost"));
        self.nirvana_stop_lost.push(nirvana_term(nirvana_row, consequence, "stop_lost"));
        let message = *self.message_state.last().unwrap_or(&EMPTY);
        let length = *self.tree_length.last().unwrap_or(&"none");
        let nirvana = (nirvana_row != "no").then_some(consequence);
        let (terms, added) = consequence_terms(nirvana, message, frame_text, frame, length, start, stop);
        self.consequence.push(terms);
        self.consequence_added.push(added);
        let gene = look.gate.get(tx);
        self.gate.push(gene.map(|g| g.0));
        self.gate_sources.push(gene.map_or(String::new(), |g| g.1.clone()));
        // PriVA's downstream_exon_patho_af: any exon from the first affected one to the last exon
        // is rare in pathogenic variants. Without an exon change the exon of the new stop is used;
        // no exon text means the test fails.
        self.rare_downstream.push(matches!(decay_level, "expected" | "escapes").then(|| {
            let (first, total) = match exon_range(affected) {
                Some((first, _, total)) => (Some(first), Some(total)),
                None => {
                    let digits: String = r.get("stop_exon").strip_prefix("ref_exon_").unwrap_or("")
                        .chars().take_while(char::is_ascii_digit).collect();
                    (digits.parse().ok(), int(r.get("ref_exon_count")).and_then(|n| usize::try_from(n).ok()))
                }
            };
            matches!((first, total), (Some(a), Some(b)) if look.exon_af.downstream_rare(tx, a, b))
        }));
        // PriVA's exon test of an in-frame deletion: the affected exon text as key; an exon
        // without pathogenic variants counts as rare
        self.rare_affected.push((frame != "none").then(|| look.exon_af.by_exon_text(tx, affected) < EXON_PATHO_AF_THRESHOLD));
        let span = match (int(r.get("pos")), int(r.get("end"))) { (Some(p), Some(e)) => Some((p, e)), _ => None };
        self.large.push((affected.contains('-') && exon_range(affected).is_some())
            || span.is_some_and(|(p, e)| e - p + 1 > LARGE_BASES));
        self.in_repeat.push(span.is_some_and(|(p, e)| look.repeats.contains(r.get("chrom"), p, e))
            || r.get("domains_hit").contains("Low_complexity"));
        self.pm1_regions.push(changed_stretch(position, to_end)
            .map(|(first, last)| look.pm1_regions.hit(tx, first, last).into_iter().map(String::from).collect()));
    }
}

// ---- pass 2: the criteria of all rows, as conditions over the columns ----

/// One yes or no per row.
#[derive(Clone)]
struct Mask(Vec<bool>);

impl Mask {
    fn of<T>(column: &[T], test: impl Fn(&T) -> bool) -> Mask {
        Mask(column.iter().map(test).collect())
    }
    fn and(&self, other: &Mask) -> Mask {
        Mask(self.0.iter().zip(&other.0).map(|(a, b)| *a && *b).collect())
    }
    fn or(&self, other: &Mask) -> Mask {
        Mask(self.0.iter().zip(&other.0).map(|(a, b)| *a || *b).collect())
    }
    fn not(&self) -> Mask {
        Mask(self.0.iter().map(|a| !*a).collect())
    }
}

fn is(column: &[&'static str], value: &str) -> Mask {
    Mask::of(column, |v| *v == value)
}

/// PVS1 of all rows. Each branch sets its rows once; a row in two branches
/// is an error of the branch conditions, not of the data.
struct Pvs1 {
    /// None: not assessed
    value: Vec<Option<i64>>,
    reason: Vec<String>,
    set: Vec<bool>,
}

impl Pvs1 {
    fn put(&mut self, rows: &Mask, value: Option<i64>, reason: &str) -> Res<()> {
        for (i, _) in rows.0.iter().enumerate().filter(|(_, m)| **m) {
            if self.set[i] {
                return Err(format!("row {}: the branches '{}' and '{}' both hold", i + 2, self.reason[i], reason));
            }
            (self.value[i], self.set[i]) = (value, true);
            self.reason[i] = reason.to_string();
        }
        Ok(())
    }
}

/// The three rungs shared by a new stop that escapes decay and a large
/// in-frame deletion: Strong for a lost functional domain, or for an exon
/// rare in pathogenic variants with 10% or more of the protein lost;
/// Moderate for such an exon with less; else not met. `words`: the reasons
/// of the four outcomes.
fn rungs(p: &mut Pvs1, rows: &Mask, functional: &Mask, rare: &Mask, fraction: &[Option<f64>], words: [&str; 4]) -> Res<()> {
    let ten = Mask::of(fraction, |f| f.is_some_and(|x| x >= TEN_PERCENT));
    let less = Mask::of(fraction, |f| f.is_some_and(|x| x < TEN_PERCENT));
    let other = rows.and(&functional.not());
    let (much, little) = (other.and(rare).and(&ten), other.and(rare).and(&less));
    p.put(&rows.and(functional), Some(3), words[0])?;
    p.put(&much, Some(3), words[1])?;
    p.put(&little, Some(2), words[2])?;
    p.put(&other.and(&much.not()).and(&little.not()), Some(0), words[3])
}

/// The criteria columns.
struct Criteria {
    pvs1: Vec<Option<i64>>,
    reason: Vec<String>,
    pm4: Vec<Option<i64>>,
    bp3: Vec<Option<i64>>,
    basis: Vec<&'static str>,
    pm1: Vec<Option<i64>>,
    pm1_reason: Vec<String>,
    /// the row's protein from the consequence tree, for PP3 and BP4: changed (Some(true)),
    /// unchanged (Some(false)) or not judged (None)
    protein_change: Vec<Option<bool>>,
}

fn criteria(j: &Judgements, regions_given: bool) -> Res<Criteria> {
    let n = j.len();
    // the facts of a row, each from one judgement column
    let start_atg = is(&j.start_state, "lost_in_frame_atg");
    let start_none = is(&j.start_state, "lost_no_atg");
    let start_unsearched = is(&j.start_state, "lost_not_searched");
    let start_lost = start_atg.or(&start_none).or(&start_unsearched);
    let gate_open = Mask::of(&j.gate, |g| *g == Some(true));
    let gate_closed = Mask::of(&j.gate, |g| *g == Some(false));
    let gate_unknown = Mask::of(&j.gate, |g| g.is_none());
    let functional = Mask::of(&j.domain_hit, |d| d == "yes");
    let domain_known = Mask::of(&j.domain_hit, |d| d == "yes" || d == "no");
    let over_ten = Mask::of(&j.fraction, |f| f.is_some_and(|x| x > TEN_PERCENT));
    let rare_downstream = Mask::of(&j.rare_downstream, |r| *r == Some(true));
    let rare_affected = Mask::of(&j.rare_affected, |r| *r == Some(true));
    let (large, repeat) = (Mask(j.large.clone()), Mask(j.in_repeat.clone()));

    // the branches: a changed protein read from the reference start codon ...
    let body = is(&j.message_state, "changed").and(&start_lost.not());
    let through = body.and(&is(&j.stop_state, "read_through"));
    let rest = body.and(&through.not());
    let expected = rest.and(&is(&j.tree_decay, "expected"));
    let escapes = rest.and(&is(&j.tree_decay, "escapes"));
    let new_stop = expected.or(&escapes);
    let no_new_stop = rest.and(&is(&j.tree_decay, "no_new_stop"));
    let stop_lost = no_new_stop.and(&is(&j.stop_state, "none_in_frame"));
    let no_stop = no_new_stop.and(&is(&j.stop_state, "none"));
    let in_frame = no_new_stop.and(&is(&j.stop_state, "kept"));
    let shorter = in_frame.and(&is(&j.tree_length, "truncation"));
    let longer = in_frame.and(&is(&j.tree_length, "elongation"));
    let same = in_frame.and(&is(&j.tree_length, "substitution"));
    let length_change = shorter.or(&longer);
    // ... an unchanged protein, or a lost start codon
    let unchanged = is(&j.message_state, "unchanged");

    let mut p = Pvs1 { value: vec![None; n], reason: vec![String::new(); n], set: vec![false; n] };
    // not assessed
    p.put(&is(&j.message_state, "not_assessed").and(&start_unsearched.not()), None,
        "nmd_projector did not assess the row")?;
    p.put(&start_unsearched, None, "start codon lost: no start codon search in the nmd_projector table (needs 0.5.0)")?;
    p.put(&is(&j.message_state, "whole_transcript_deleted"), None, "whole transcript deleted: PriVA has no rule")?;
    p.put(&is(&j.message_state, "no_message"), None, "no normal message (promoter left behind): PriVA has no rule")?;
    p.put(&is(&j.message_state, "not_recognised"), None, "situation not recognised")?;
    p.put(&no_stop, None, "no stop codon left: PriVA has no rule")?;
    let needs_gate = new_stop.or(&shorter).or(&start_atg).or(&start_none);
    p.put(&needs_gate.and(&gate_unknown), None, "transcript not in the gene gate table")?;
    // a new stop codon: PriVA's frameshift and stop_gained branch
    p.put(&new_stop.and(&gate_closed), Some(0), "gene gate closed")?;
    p.put(&expected.and(&gate_open), Some(4), "new stop, decay expected")?;
    rungs(&mut p, &escapes.and(&gate_open), &functional, &rare_downstream, &j.fraction,
        ["decay escapes, functional domain lost", "decay escapes, 10% or more of the protein lost",
            "decay escapes, under 10% of the protein lost", "decay escapes, exon condition not met"])?;
    // in frame with the stop codon kept: PriVA's inframe_deletion branch for a large shorter protein
    rungs(&mut p, &shorter.and(&large).and(&gate_open), &functional, &rare_affected, &j.fraction,
        ["large in-frame deletion, intolerant domain lost", "large in-frame deletion, 10% or more of the protein lost",
            "large in-frame deletion, under 10% of the protein lost", "large in-frame deletion, exon condition not met"])?;
    p.put(&shorter.and(&gate_closed), Some(0), "gene gate closed")?;
    p.put(&shorter.and(&large.not()).and(&gate_open), Some(0), "in-frame change")?;
    p.put(&longer, Some(0), "in-frame change")?;
    p.put(&same, Some(0), "same protein length")?;
    // the stop codon read through or lost, and no change
    p.put(&through, Some(0), "stop codon read through: the whole protein is kept and extended")?;
    p.put(&stop_lost, Some(0), "stop codon lost: protein extended")?;
    p.put(&unchanged, Some(0), "no protein change")?;
    // a lost start codon: PriVA's adjust_pvs1_for_start_lost
    let other_atg = start_atg.and(&gate_open);
    p.put(&start_atg.and(&gate_closed), Some(0), "gene gate closed")?;
    p.put(&other_atg.and(&over_ten).and(&functional), Some(3),
        "start codon lost, another ATG in frame: over 10% of the protein and a functional domain lost")?;
    p.put(&other_atg.and(&over_ten).and(&functional.not()), Some(2),
        "start codon lost, another ATG in frame: over 10% of the protein lost")?;
    p.put(&other_atg.and(&over_ten.not()).and(&functional), Some(2),
        "start codon lost, another ATG in frame: functional domain lost")?;
    p.put(&other_atg.and(&over_ten.not()).and(&functional.not()), Some(1),
        "start codon lost, another ATG in frame: 10% of the protein or less lost, no functional domain")?;
    p.put(&start_none.and(&gate_open), Some(4), "start codon lost, no other ATG in the reading frame")?;
    p.put(&start_none.and(&gate_closed), Some(0), "gene gate closed")?;
    // rows no branch holds
    let unset = Mask::of(&p.set, |s| !*s);
    p.put(&unset, None, "situation not recognised")?;

    let assessed = Mask::of(&p.value, |v| v.is_some());
    let below = |k: i64| Mask::of(&p.value, |v| v.is_some_and(|x| x < k));
    // PM4 (PriVA's pm4_bp3_criteria): a length change in frame outside a repeat or in a functional
    // domain, a stop codon lost or read through, or a new stop that escapes decay; only with
    // PVS1 below moderate
    let pm4_eligible = length_change.and(&below(3)).and(&repeat.not().or(&functional))
        .or(&through).or(&stop_lost).or(&escapes);
    let pm4_met = pm4_eligible.and(&below(2));
    // BP3: a length change in frame inside a repeat, without a functional domain and without PM4
    let bp3_met = length_change.and(&assessed).and(&repeat).and(&functional.not()).and(&pm4_met.not());
    // a result the domain lookup could still raise
    let lower = escapes.and(&gate_open).and(&below(3))
        .or(&length_change.and(&assessed))
        .or(&other_atg.and(&below(3)))
        .and(&domain_known.not());
    for (reason, _) in p.reason.iter_mut().zip(&lower.0).filter(|(_, l)| **l) {
        reason.push_str("; domain lookup not assessed");
    }
    let strength = |met: &Mask, value: i64| -> Vec<Option<i64>> {
        (0..n).map(|i| assessed.0[i].then(|| if met.0[i] { value } else { 0 })).collect()
    };
    // an incomplete insertion read the most benign way is a floor as well
    let benign = Mask(j.most_benign.clone());
    for (reason, _) in p.reason.iter_mut().zip(&benign.0).filter(|(_, b)| **b) {
        reason.push_str("; incomplete insertion read the most benign way (a lower bound)");
    }
    let basis = (0..n).map(|i| match (assessed.0[i], lower.0[i] || benign.0[i]) {
        (false, _) => "not_assessed",
        (true, true) => "lower_bound",
        (true, false) => "complete",
    }).collect();
    // a floor never gives a benign criterion: BP3 is not assessed on such rows
    let mut bp3 = strength(&bp3_met, 1);
    for (value, _) in bp3.iter_mut().zip(&benign.0).filter(|(_, b)| **b) {
        *value = None;
    }

    // PM1
    let eligible_type = Mask::of(&j.variant_class, |c| PM1_VARIANT_CLASSES.contains(&c.as_str()));
    let changes_protein = new_stop.or(&in_frame).or(&stop_lost).or(&through).or(&start_atg).or(&start_none);
    let pvs1_met = Mask::of(&p.value, |v| v.is_some_and(|x| x > 0));
    let (mut pm1, mut pm1_reason) = (Vec::with_capacity(n), Vec::with_capacity(n));
    for i in 0..n {
        let (value, reason) = if !assessed.0[i] {
            (None, "PVS1 not assessed".to_string())
        } else if !eligible_type.0[i] {
            (Some(0), "SV type not eligible".to_string())
        } else if !changes_protein.0[i] {
            (Some(0), "no protein change".to_string())
        } else if pvs1_met.0[i] {
            (Some(0), "PVS1 met".to_string())
        } else {
            pm1_hits(j.gate[i], &j.domain_hit[i], j.pm1_regions[i].as_deref().unwrap_or(&[]), regions_given)
        };
        pm1.push(value);
        pm1_reason.push(reason);
    }
    // PP3 and BP4 read the protein from the tree, not PVS1 (privasv 0.19.0): a changed message,
    // a lost start codon, the whole transcript deleted or no normal message change it
    let lost = is(&j.message_state, "whole_transcript_deleted").or(&is(&j.message_state, "no_message"));
    let changed = is(&j.message_state, "changed").or(&lost).or(&start_lost);
    let kept = unchanged.and(&start_lost.not());
    let protein_change = (0..n)
        .map(|i| if changed.0[i] { Some(true) } else if kept.0[i] { Some(false) } else { None })
        .collect();
    Ok(Criteria { pm4: strength(&pm4_met, 2), bp3, pvs1: p.value, reason: p.reason, basis, pm1,
        pm1_reason, protein_change })
}

/// PM1 of a row that changes the protein without PVS1: met when a
/// functional domain or a PM1 region is changed.
fn pm1_hits(gate: Option<bool>, domain_hit: &str, regions: &[String], regions_given: bool) -> (Option<i64>, String) {
    let mut hits: Vec<String> = Vec::new();
    if domain_hit == "yes" {
        hits.push("functional domain".into());
    }
    for source in regions {
        hits.push(match source.as_str() { "hcseeker" => "mutational hotspot".into(),
            "rmc" => "missense-constrained region".into(), other => other.to_string() });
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
    let (mut wanted, mut chroms, mut variants) = (HashSet::new(), HashSet::new(), HashSet::new());
    let mut concepts = Table::open(&a.concepts, &NEEDED)
        .map_err(|e| e.replacen(&a.concepts, "the concept table", 1))?;
    let at: HashMap<&'static str, usize> = NEEDED.iter().map(|n| (*n, concepts.col(n))).collect();
    while let Some(f) = concepts.next()? {
        wanted.insert(bare(&f[at["transcript_id"]]).to_string());
        chroms.insert(bare_chrom(&f[at["chrom"]]));
        variants.insert(f[at["variant_id"]].clone());
    }
    // CADD-SV's PHRED of each record (PP3 and BP4); both tables or neither
    let cadd = match (&a.cadd_sv_records, &a.cadd_sv_scores) {
        (Some(r), Some(s)) => Some(CaddSv::read(r, s, &variants)?),
        _ => None,
    };
    let mut gate: HashMap<String, (bool, String)> = HashMap::new();
    let mut t = Table::open(&a.gene_gate, &["transcript_id", "lof_mechanism", "gate_sources"])?;
    let g = t.cols(&["transcript_id", "lof_mechanism", "gate_sources"]);
    while let Some(f) = t.next()? {
        if wanted.contains(&f[g[0]]) {
            gate.insert(f[g[0]].clone(), (f[g[1]] == "yes", f[g[2]].clone()));
        }
    }
    let look = Lookups { gate, exon_af: ExonAf::load(&a.exon_af, &wanted)?, repeats: Regions::load(&a.repeats, &chroms)?,
        pm1_regions: match &a.pm1_regions { Some(p) => Pm1Regions::load(p, &wanted)?, None => Pm1Regions::default() } };

    // pass 1: the judgement columns of every row, and the protein change
    // Ensembl VEP writes (hgvsp, hgvsp_consequence, hgvsp_position; join-concepts)
    let mut j = Judgements::default();
    let mut concepts = Table::open(&a.concepts, &NEEDED)?;
    let pc: Vec<Option<usize>> = PROTEIN_CHANGE.iter().map(|n| concepts.at(n)).collect();
    let mut protein_change: Vec<[String; 3]> = Vec::new();
    while let Some(f) = concepts.next()? {
        j.push(&Row { f: &f, at: &at }, &look);
        protein_change.push([0, 1, 2].map(|k| pc[k].map_or(String::new(), |i| filled(&f[i]).to_string())));
    }
    let known = if a.known_changes.is_empty() { None } else { Some(Known::read(&a.known_changes, &wanted)?) };
    // pass 2: the criteria, column by column
    let c = criteria(&j, a.pm1_regions.is_some())?;

    let mut counts = Tally::default();
    let mut w = create(&a.out)?;
    put_str(&mut w, &columns)?;
    let no_score: Vec<String> = vec![EMPTY.to_string(); joined.len()];
    for i in 0..j.len() {
        let answer = |b: Option<bool>| b.map_or(EMPTY, yes_no);
        let number = |v: Option<i64>| v.map_or(EMPTY.to_string(), |x| x.to_string());
        let fraction = j.fraction[i].map_or(EMPTY.to_string(), |x| format!("{:.4}", x));
        let (pvs1, pm4, bp3, pm1) = (number(c.pvs1[i]), number(c.pm4[i]), number(c.bp3[i]), number(c.pm1[i]));
        let name = c.pvs1[i].map_or("not_assessed", label);
        let regions = match &j.pm1_regions[i] {
            None => EMPTY.to_string(),
            Some(sources) if sources.is_empty() => "no".to_string(),
            Some(sources) => sources.join(","),
        };
        let id = &j.identity[i];
        // PS1 and PM5 (PriVA's rules, known.rs); '.' without the known changes;
        // a row read the most benign way gets neither: its change is not known
        let [hgvsp, consequence, position] = &protein_change[i];
        let judged = known.as_ref().map(|k| {
            if j.most_benign[i] {
                known::Judged::not_known("read the most benign way (an incomplete insertion): its protein change is not known")
            } else {
                known::judge(k, &id[2], consequence, position, hgvsp, c.pvs1[i])
            }
        });
        let (ps1, pm5) = judged.as_ref().map_or((EMPTY.to_string(), EMPTY.to_string()),
            |x| (x.ps1.to_string(), x.pm5.to_string()));
        // PP3 and BP4 from CADD-SV's PHRED; '.' without the CADD-SV tables
        let scored = cadd.as_ref().map(|t| cadd_sv::judge(&t.get(or_empty(&id[1])), c.protein_change[i],
            j.most_benign[i]));
        let (cadd_status, cadd_phred, pp3, bp4, pp3_bp4_reason) = match &scored {
            Some(x) => (x.status.clone(), x.phred.clone(), number(x.pp3), number(x.bp4), x.reason.clone()),
            None => (EMPTY.to_string(), EMPTY.to_string(), EMPTY.to_string(), EMPTY.to_string(),
                "no CADD-SV tables given".to_string()),
        };
        let mut row: Vec<&str> = vec![or_empty(&id[0]), or_empty(&id[1]), or_empty(&id[2]), or_empty(&id[3]),
            j.message_state[i], j.tree_decay[i], j.tree_frame[i], j.tree_length[i], or_empty(&j.exons_affected[i]),
            or_empty(&j.protein_position[i]), or_empty(&j.domain_hit[i]), &fraction, j.start_state[i],
            or_empty(&j.rescue_start_aa[i]), or_empty(&j.scan_first_atg[i]), j.stop_state[i], j.nirvana_start_lost[i],
            j.nirvana_stop_lost[i], answer(j.gate[i]), or_empty(&j.gate_sources[i]), answer(j.rare_downstream[i]),
            answer(j.rare_affected[i]), yes_no(j.large[i]), yes_no(j.in_repeat[i]), &regions, &pvs1, name,
            or_empty(&c.reason[i]), &pm4, &bp3, c.basis[i], &pm1, &c.pm1_reason[i], or_empty(hgvsp), &ps1,
            judged.as_ref().map_or(EMPTY, |x| or_empty(&x.ps1_reason)), &pm5,
            judged.as_ref().map_or(EMPTY, |x| or_empty(&x.pm5_reason)), &cadd_status, &cadd_phred, &pp3, &bp4,
            &pp3_bp4_reason, or_empty(&id[4])];
        let joined = |terms: &[String]| if terms.is_empty() { EMPTY.to_string() } else { terms.join("&") };
        let all_terms = joined(&j.consequence[i]);
        let added_terms = joined(&j.consequence_added[i].iter().map(|t| t.to_string()).collect::<Vec<_>>());
        row.push(&all_terms);
        row.push(&added_terms);
        for t in &j.consequence[i] {
            counts.add(format!("consequence_term:{}", t), 1);
        }
        for t in &j.consequence_added[i] {
            counts.add(format!("consequence_added_by_projection:{}", t), 1);
        }
        if a.annotsv.is_some() {
            let values = annotsv.get(or_empty(&id[1]));
            counts.add(if values.is_some() { "annotsv_scored_rows" } else { "annotsv_rows_without_score" }, 1);
            row.extend(values.unwrap_or(&no_score).iter().map(String::as_str));
        }
        put_str(&mut w, &row)?;
        counts.add("rows", 1);
        counts.add(format!("message_state:{}", j.message_state[i]), 1);
        if j.message_state[i] == "changed" {
            counts.add(format!("tree:{}/{}/{}", j.tree_decay[i], j.tree_frame[i], j.tree_length[i]), 1);
        }
        counts.add(format!("start_codon_state:{}", j.start_state[i]), 1);
        counts.add(format!("stop_codon_state:{}", j.stop_state[i]), 1);
        for (term, value) in [("start_lost", j.nirvana_start_lost[i]), ("stop_lost", j.nirvana_stop_lost[i])] {
            if value == "yes" {
                let state = if term == "start_lost" { j.start_state[i] } else { j.stop_state[i] };
                counts.add(format!("nirvana_{}:{}", term, state), 1);
            }
        }
        counts.add(format!("pvs1:{}", name), 1);
        counts.add(format!("criteria_basis:{}", c.basis[i]), 1);
        if j.most_benign[i] {
            counts.add("most_benign_reading", 1);
        }
        if c.pm4[i] == Some(2) {
            counts.add("pm4_met", 1);
        }
        if !hgvsp.is_empty() {
            counts.add("rows_with_hgvsp", 1);
        }
        if let Some(x) = &judged {
            if x.ps1 > 0 {
                counts.add("ps1_met", 1);
            }
            if x.pm5 > 0 {
                counts.add("pm5_met", 1);
                counts.add(format!("pm5_rule:{}", x.pm5_reason.split(':').next().unwrap_or("")), 1);
            }
            if x.other_version > 0 {
                counts.add("rows_with_entries_of_another_transcript_version", 1);
                counts.add("entries_of_another_transcript_version", x.other_version as u64);
            }
        }
        if c.bp3[i] == Some(1) {
            counts.add("bp3_met", 1);
        }
        if c.pm1[i] == Some(2) {
            counts.add("pm1_met", 1);
            counts.add(format!("pm1_met:{}", if j.gate[i] == Some(false) { "gene_without_lof_history" } else {
                "pvs1_not_met_in_a_gene_with_lof_history" }), 1);
        }
        if let Some(x) = &scored {
            counts.add(format!("cadd_sv_status:{}", x.status), 1);
            match (x.pp3, x.bp4) {
                (Some(1), _) => counts.add("pp3_met", 1),
                (_, Some(1)) => counts.add("bp4_met", 1),
                (None, None) => counts.add("pp3_bp4_not_assessed", 1),
                _ => counts.add("pp3_bp4_neither", 1),
            }
        }
    }
    w.flush().map_err(|e| e.to_string())?;
    let mut items = counts.rows();
    items.push(item("transcripts_in_gate_table", look.gate.len()));
    items.push(item("pm1_region_table_given", yes_no(a.pm1_regions.is_some())));
    items.push(item("transcripts_with_a_pm1_region", look.pm1_regions.0.len()));
    items.push(item("known_change_files", known.as_ref().map_or(0, |k| k.files)));
    items.push(item("known_change_entries_of_the_table_transcripts", known.as_ref().map_or(0, |k| k.entries_read as usize)));
    items.push(item("known_change_transcripts", known.as_ref().map_or(0, |k| k.transcripts())));
    items.push(item("cadd_sv_tables_given", yes_no(cadd.is_some())));
    items.push(item("cadd_sv_records_read", cadd.as_ref().map_or(0, |t| t.records)));
    items.push(item("cadd_sv_intervals_scored", cadd.as_ref().map_or(0, |t| t.intervals_scored)));
    write_items(&a.counts, &items)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn consequence_terms_from_nirvana_and_the_projection() {
        let t = |nr, n, m, ft, f, l, s, st| {
            let (all, added) = consequence_terms((nr != "no").then_some(n), m, ft, f, l, s, st);
            (all.join("&"), added.join("&"))
        };
        // Nirvana's terms alone, most severe first
        assert_eq!(t("yes", "intron_variant&splice_acceptor_variant", "unchanged", "no_protein_change", "none", "none",
            "kept", "."), ("splice_acceptor_variant&intron_variant".into(), "".into()));
        // a frameshift the projection finds where Nirvana names only coding_sequence_variant (exon loss)
        assert_eq!(t("yes", "coding_sequence_variant", "changed", "frameshift", "frameshift", "truncation", "kept", "new"),
            ("frameshift_variant&coding_sequence_variant".into(), "frameshift_variant".into()));
        // an in-frame change that makes a stop codon: stop_gained; Nirvana's own term is not repeated
        assert_eq!(t("yes", "stop_gained&inframe_deletion", "changed", "in_frame_new_stop", "in_frame", "truncation",
            "kept", "new"), ("stop_gained&inframe_deletion".into(), "".into()));
        assert_eq!(t("yes", ".", "changed", "in_frame_new_stop", "in_frame", "truncation", "kept", "new"),
            ("stop_gained".into(), "stop_gained".into()));
        // a lost start codon and a stop codon read through: both named, and no in-frame insertion
        // (the longer protein comes from the read-through, not from codons put in)
        assert_eq!(t("yes", "coding_sequence_variant", "changed", "in_frame", "in_frame", "elongation", "lost_in_frame_atg",
            "read_through"), ("stop_lost&start_lost&coding_sequence_variant".into(), "stop_lost&start_lost".into()));
        // a stop codon read through to a later new stop is not a stop_gained
        assert_eq!(t("yes", ".", "changed", "in_frame_new_stop", "in_frame", "elongation", "kept", "read_through").0,
            "stop_lost");
        // a lost start codon read from another ATG is not an in-frame deletion
        assert_eq!(t("yes", "start_lost&5_prime_UTR_variant", "changed", "in_frame", "in_frame", "truncation",
            "lost_in_frame_atg", "kept"), ("start_lost&5_prime_UTR_variant".into(), "".into()));
        // the whole transcript deleted; no Nirvana row
        assert_eq!(t("no", "", "whole_transcript_deleted", ".", "none", "none", "kept", "."),
            ("transcript_ablation".into(), "transcript_ablation".into()));
        // an in-frame change of the same length; a term outside VEP's list sorts last
        assert_eq!(t("yes", "transcript_variant&inframe_deletion", "changed", "in_frame", "in_frame", "substitution",
            "kept", "kept"), ("inframe_deletion&protein_altering_variant&transcript_variant".into(),
            "protein_altering_variant".into()));
        // a frameshift's later stop codon is part of the frameshift, no stop_gained; nothing judged, nothing added
        assert_eq!(t("yes", "frameshift_variant", "changed", "frameshift", "frameshift", "truncation", "kept", "new").1, "");
        assert_eq!(t("yes", ".", "not_assessed", ".", "none", "none", "kept", "."), ("".into(), "".into()));
    }

    #[test]
    fn lost_fraction_as_in_priva() {
        assert_eq!(truncate_fraction("25/100", true), Some(0.75));
        assert_eq!(truncate_fraction("25-30/100", true), Some(0.75));
        assert_eq!(truncate_fraction("10-14/100", false), Some(0.05));
        assert_eq!(truncate_fraction("10/100", false), Some(0.01));
        assert_eq!(truncate_fraction("?-5/100", false), None);
        assert_eq!(truncate_fraction("5/0", true), None);
        // a lost start codon with the ATG of residue 35: the 34 residues before it
        assert_eq!(truncate_fraction("1-34/403", false), Some(34.0 / 403.0));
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
    fn the_levels_of_one_row() {
        // levels 1 to 3 of a frameshift whose new stop comes later than the reference stop
        assert_eq!(tree_frame("frameshift"), "frameshift");
        assert_eq!(tree_decay("escapes", "frameshift"), "escapes");
        assert_eq!(tree_length("frameshift", "100", "112"), "elongation");
        // a changed protein without a new stop codon is the third branch of level 1
        assert_eq!(tree_decay("not_applicable", tree_frame("in_frame")), "no_new_stop");
        assert_eq!(tree_decay("not_applicable", tree_frame("no_protein_change")), "none");
        assert_eq!(tree_length("in_frame", "100", "100"), "substitution");
        assert_eq!(tree_length("none", "100", "90"), "none");
        // level 5
        assert_eq!(start_state("lost", "in_frame_atg"), "lost_in_frame_atg");
        assert_eq!(start_state("lost_by_exon_skipping", "none"), "lost_no_atg");
        assert_eq!(start_state("lost", ""), "lost_not_searched");
        assert_eq!(start_state("absent", ""), "absent");
        assert_eq!(stop_state("read_through", "new", "in_frame_new_stop"), "read_through");
        assert_eq!(stop_state("none", "none", "in_frame_stop_lost"), "none_in_frame");
        assert_eq!(stop_state("none", "none", "in_frame"), "none");
        assert_eq!(stop_state("", "", ""), EMPTY);
        // level 0
        assert_eq!(message_state("not_applicable", "in_frame", "lost_in_frame_atg", ""), "changed");
        assert_eq!(message_state("not_applicable", "", "lost_no_atg", ""), "no_protein");
        assert_eq!(message_state("not_applicable", "", "kept", "whole transcript deleted"), "whole_transcript_deleted");
        assert_eq!(message_state("not_applicable", "", "kept", "inversion inside an intron: no exon change"), "unchanged");
        // nmd_projector 0.9.0: a whole-transcript inversion with its promoter
        // stays unchanged; without it, no normal message
        assert_eq!(message_state("not_applicable", "", "kept",
            "whole transcript inverted with its promoter: the promoter feature over the transcription start \
             lies wholly inside the inversion"), "unchanged");
        assert_eq!(message_state("not_applicable", "", "kept",
            "promoter left behind: the whole transcript is inverted, but only 12 bases before its transcription \
             start are inverted with it"), "no_message");
        assert_eq!(message_state("not_assessed", "", "kept",
            "whole transcript inverted, but its promoter is cut"), "not_assessed");
        assert_eq!(message_state("not_applicable", "", "kept", "no exon of the transcript is left"), "not_recognised");
        // Nirvana's own terms
        assert_eq!(nirvana_term("yes", "splice_donor_variant&start_lost&intron_variant", "start_lost"), "yes");
        assert_eq!(nirvana_term("yes", "frameshift_variant", "stop_lost"), "no");
        assert_eq!(nirvana_term("no", "", "stop_lost"), EMPTY);
    }

    /// One row of judgements; `set` changes the defaults (a deletion in a
    /// gene with the gate open, protein unchanged).
    fn judgements(rows: &[&dyn Fn(&mut Judgements)]) -> Judgements {
        let mut all = Judgements::default();
        for set in rows {
            let mut j = Judgements::default();
            j.identity.push(Default::default());
            j.variant_class.push("deletion".into());
            j.message_state.push("changed");
            j.tree_decay.push("no_new_stop");
            j.tree_frame.push("in_frame");
            j.tree_length.push("truncation");
            j.exons_affected.push("4/9".into());
            j.protein_position.push("100-250/1000".into());
            j.domain_hit.push("no".into());
            j.fraction.push(Some(0.151));
            j.start_state.push("kept");
            j.rescue_start_aa.push(String::new());
            j.scan_first_atg.push(String::new());
            j.stop_state.push("kept");
            j.nirvana_start_lost.push("no");
            j.nirvana_stop_lost.push("no");
            j.gate.push(Some(true));
            j.gate_sources.push("loeuf".into());
            j.rare_downstream.push(None);
            j.rare_affected.push(Some(true));
            j.large.push(true);
            j.in_repeat.push(false);
            j.pm1_regions.push(Some(Vec::new()));
            j.most_benign.push(false);
            set(&mut j);
            macro_rules! append { ($($f:ident),*) => { $(all.$f.append(&mut j.$f);)* } }
            append!(identity, variant_class, message_state, tree_decay, tree_frame, tree_length, exons_affected,
                protein_position, domain_hit, fraction, start_state, rescue_start_aa, scan_first_atg, stop_state,
                nirvana_start_lost, nirvana_stop_lost, gate, gate_sources, rare_downstream, rare_affected, large,
                in_repeat, pm1_regions, most_benign);
        }
        all
    }

    fn new_stop(j: &mut Judgements, decay: &'static str) {
        (j.tree_decay[0], j.tree_frame[0], j.stop_state[0]) = (decay, "frameshift", "new");
        (j.rare_downstream[0], j.fraction[0]) = (Some(true), Some(0.9));
    }

    #[test]
    fn a_new_stop_codon() {
        let j = judgements(&[
            &|j| new_stop(j, "expected"),
            &|j| new_stop(j, "escapes"),
            &|j| { new_stop(j, "escapes"); j.fraction[0] = Some(0.05) },
            &|j| { new_stop(j, "escapes"); j.rare_downstream[0] = Some(false) },
            &|j| { new_stop(j, "escapes"); j.gate[0] = Some(false) },
            &|j| { new_stop(j, "expected"); j.gate[0] = None },
            &|j| { new_stop(j, "escapes"); j.fraction[0] = Some(0.05); j.domain_hit[0] = String::new() },
            // a frameshift with a longer protein goes down the same rungs; the column shows the elongation
            &|j| { new_stop(j, "escapes"); j.tree_length[0] = "elongation"; j.domain_hit[0] = "yes".into() },
        ]);
        let c = criteria(&j, true).unwrap();
        assert_eq!(c.pvs1, [Some(4), Some(3), Some(2), Some(0), Some(0), None, Some(2), Some(3)]);
        assert_eq!(c.pm4, [Some(0), Some(0), Some(0), Some(2), Some(2), None, Some(0), Some(0)]);
        assert_eq!(c.basis, ["complete", "complete", "complete", "complete", "complete", "not_assessed", "lower_bound",
            "complete"]);
        assert_eq!(c.reason[5], "transcript not in the gene gate table");
        assert_eq!(c.reason[6], "decay escapes, under 10% of the protein lost; domain lookup not assessed");
    }

    #[test]
    fn in_frame_with_the_stop_codon_kept() {
        let j = judgements(&[
            &|_| {},
            &|j| j.domain_hit[0] = "yes".into(),
            &|j| j.fraction[0] = Some(0.021),
            &|j| j.large[0] = false,
            &|j| { j.large[0] = false; j.in_repeat[0] = true },
            &|j| { j.large[0] = false; j.in_repeat[0] = true; j.domain_hit[0] = "yes".into() },
            &|j| j.gate[0] = Some(false),
            &|j| j.gate[0] = None,
            &|j| { j.tree_length[0] = "elongation"; j.gate[0] = None },
            &|j| j.tree_length[0] = "substitution",
            &|j| j.tree_length[0] = "none",
        ]);
        let c = criteria(&j, true).unwrap();
        assert_eq!(c.pvs1, [Some(3), Some(3), Some(2), Some(0), Some(0), Some(0), Some(0), None, Some(0), Some(0), None]);
        assert_eq!(c.pm4, [Some(0), Some(0), Some(0), Some(2), Some(0), Some(2), Some(2), None, Some(2), Some(0), None]);
        assert_eq!(c.bp3, [Some(0), Some(0), Some(0), Some(0), Some(1), Some(0), Some(0), None, Some(0), Some(0), None]);
        assert_eq!(c.reason[6], "gene gate closed");
        assert_eq!(c.reason[9], "same protein length");
        assert_eq!(c.reason[10], "situation not recognised");
    }

    fn start_lost(j: &mut Judgements, residue: &str, fraction: f64) {
        (j.start_state[0], j.fraction[0]) = ("lost_in_frame_atg", Some(fraction));
        j.rescue_start_aa[0] = residue.into();
    }

    #[test]
    fn a_lost_start_codon_by_privas_rule() {
        let j = judgements(&[
            // PriVA's strength_tree: (over 10%, domain) 3; one of the two 2; neither 1; gate closed 0
            &|j| { start_lost(j, "201", 0.2); j.domain_hit[0] = "yes".into() },
            &|j| start_lost(j, "201", 0.2),
            &|j| { start_lost(j, "101", 0.1); j.domain_hit[0] = "yes".into() },
            &|j| start_lost(j, "35", 0.084),
            &|j| { start_lost(j, "35", 0.084); j.gate[0] = Some(false) },
            &|j| { start_lost(j, "35", 0.084); j.gate[0] = None },
            // no other ATG: no protein
            &|j| { j.start_state[0] = "lost_no_atg"; j.message_state[0] = "no_protein" },
            &|j| { j.start_state[0] = "lost_no_atg"; j.message_state[0] = "no_protein"; j.gate[0] = Some(false) },
            // a table of nmd_projector before 0.5.0
            &|j| { j.start_state[0] = "lost_not_searched"; j.message_state[0] = "not_assessed" },
            // the row is also a large shorter in-frame protein in a repeat: the start rule alone decides
            &|j| { start_lost(j, "35", 0.084); j.in_repeat[0] = true },
        ]);
        let c = criteria(&j, true).unwrap();
        assert_eq!(c.pvs1, [Some(3), Some(2), Some(2), Some(1), Some(0), None, Some(4), Some(0), None, Some(1)]);
        assert!(c.pm4.iter().zip(&c.bp3).all(|(a, b)| matches!((a, b), (Some(0), Some(0)) | (None, None))));
        assert_eq!(c.reason[6], "start codon lost, no other ATG in the reading frame");
        assert!(c.reason[8].starts_with("start codon lost: no start codon search"));
        // PM1: gate closed, PVS1 not met, a functional domain in the lost front stretch
        let j = judgements(&[&|j| { start_lost(j, "35", 0.084); j.gate[0] = Some(false); j.domain_hit[0] = "yes".into() }]);
        assert_eq!(criteria(&j, true).unwrap().pm1, [Some(2)]);
    }

    #[test]
    fn the_stop_codon_read_through_lost_or_gone() {
        let j = judgements(&[
            // read through to a later stop: nmd_projector calls it a new stop that escapes decay
            &|j| { new_stop(j, "escapes"); j.stop_state[0] = "read_through"; j.tree_length[0] = "elongation" },
            // read through without a later stop
            &|j| { j.stop_state[0] = "read_through"; j.tree_length[0] = "elongation" },
            &|j| j.stop_state[0] = "none_in_frame",
            &|j| j.stop_state[0] = "none",
        ]);
        let c = criteria(&j, true).unwrap();
        assert_eq!(c.pvs1, [Some(0), Some(0), Some(0), None]);
        assert_eq!(c.pm4, [Some(2), Some(2), Some(2), None]);
        assert_eq!(c.reason[3], "no stop codon left: PriVA has no rule");
    }

    #[test]
    fn rows_without_a_changed_protein() {
        let j = judgements(&[
            &|j| j.message_state[0] = "unchanged",
            &|j| j.message_state[0] = "whole_transcript_deleted",
            &|j| j.message_state[0] = "not_assessed",
            &|j| j.message_state[0] = "not_recognised",
            &|j| j.message_state[0] = "no_message",
        ]);
        let c = criteria(&j, true).unwrap();
        assert_eq!(c.pvs1, [Some(0), None, None, None, None]);
        assert_eq!(c.reason, ["no protein change", "whole transcript deleted: PriVA has no rule",
            "nmd_projector did not assess the row", "situation not recognised",
            "no normal message (promoter left behind): PriVA has no rule"]);
        assert_eq!(c.pm1_reason[0], "no protein change");
        assert_eq!(c.pm1[1], None);
        assert_eq!(c.pm1[4], None);
    }

    #[test]
    fn most_benign_reading_is_a_floor() {
        let j = judgements(&[
            // an in-frame length change in a repeat without a functional domain: BP3
            &|j| { j.large[0] = false; j.in_repeat[0] = true },
            // the same, read from an incomplete insertion the most benign way: no BP3
            &|j| { j.large[0] = false; j.in_repeat[0] = true; j.most_benign[0] = true },
            // a new stop codon that escapes decay, from such an insertion: PVS1 is still given
            &|j| { new_stop(j, "escapes"); j.most_benign[0] = true },
            &|j| new_stop(j, "escapes"),
        ]);
        let c = criteria(&j, true).unwrap();
        assert_eq!(c.bp3[0], Some(1));
        assert_eq!(c.bp3[1], None);
        assert_eq!(c.pm4[1], c.pm4[0]);
        assert_eq!(c.pvs1[2], c.pvs1[3]);
        assert!(c.pvs1[2].is_some_and(|v| v > 0));
        assert_eq!(&c.basis[..], ["complete", "lower_bound", "lower_bound", "complete"]);
        assert!(c.reason[2].ends_with("incomplete insertion read the most benign way (a lower bound)"));
        assert!(!c.reason[3].contains("most benign"));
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
        let closed = |j: &mut Judgements| { new_stop(j, "escapes"); j.gate[0] = Some(false) };
        let j = judgements(&[
            // a deletion that truncates the protein in a gene without loss-of-function history, domain lost
            &|j| { closed(j); j.domain_hit[0] = "yes".into() },
            // a hotspot alone is enough
            &|j| { j.variant_class[0] = "inversion".into(); j.tree_length[0] = "substitution";
                j.pm1_regions[0] = Some(vec!["hcseeker".into()]) },
            // PVS1 at any strength blocks
            &|j| { new_stop(j, "escapes"); j.pm1_regions[0] = Some(vec!["rmc".into()]) },
            // a duplication is not eligible
            &|j| { closed(j); j.domain_hit[0] = "yes".into(); j.variant_class[0] = "tandem_duplication".into() },
            &|j| { j.message_state[0] = "unchanged"; j.domain_hit[0] = "yes".into() },
            &|j| { j.large[0] = false; j.gate[0] = Some(false) },
        ]);
        let c = criteria(&j, true).unwrap();
        assert_eq!(c.pm1, [Some(2), Some(2), Some(0), Some(0), Some(0), Some(0)]);
        assert_eq!(c.pm1_reason[0], "functional domain changed; gene without loss-of-function history");
        assert_eq!(c.pm1_reason[2], "PVS1 met");
        assert_eq!(c.pm1_reason[3], "SV type not eligible");
        assert_eq!(c.pm1_reason[5], "no functional domain or PM1 region changed");
    }
}
