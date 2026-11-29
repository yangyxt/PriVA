//! PS1 and PM5 of SV rows (user, 29 November 2026: "PS1 and PM5 also needs
//! some evaluations. For PS1, I guess we need to include inframe deletions
//! and insertions", then "Yes, build them"), by PriVA's rules (PriVA
//! 8839dba, rust/src/acmg_step/acmg_pm5_residue_rules.rs and
//! ps1_pm5_criteria in acmg_ps1_pm5_known_variant.rs), on the protein
//! change Ensembl VEP 116.3 itself writes for the row (task
//! VEP_PROTEIN_CHANGE, since privasv 0.13.0; the user, 29 November 2026:
//! "THe mature tools features need to be reused as much as possible instead
//! of inventing wheels from scratch, unless we have to", then "Check, then
//! switch"): `hgvsp` (VEP's HGVSp, with the protein ID), `hgvsp_consequence`
//! (VEP's Consequence) and `hgvsp_position` (VEP's Protein_position).
//!
//! Known changes: the confident pathogenic ClinVar protein changes of each
//! transcript, in the 13 columns of PriVA's PM5 index (`priva
//! clinvar-pm5-index`): PriVA's own index of its VEP-annotated ClinVar
//! (small variants), and the same columns for the large ClinVar records
//! ClinVar's VCF lacks, written by the same VEP (bin/vep_protein_change.sh
//! and bin/clinvar_protein_changes.sh). Both sides come from one writer, so
//! the texts compare as PriVA compares them. "Confident" is PriVA's rule:
//! the classification holds `Pathogenic` with two stars or more, or is
//! exactly `Likely_pathogenic` with three or more.
//!
//! | Criterion | When | Strength |
//! |---|---|---|
//! | PS1 | the row's (Protein_position, HGVSp) is that of a confident pathogenic change of the same transcript, of any kind (PriVA's `same_change`) | 3 |
//! | PM5 | PS1 not met; PriVA's table below; a truncating row only when PVS1 is 0; the first entry that fits decides | 2 |
//!
//! | Confident pathogenic ClinVar change | Row changes that get PM5 |
//! |---|---|
//! | 1. missense, not gain of function | missense at the same residue; in-frame deletion covering it; frameshift or stop-gain at or upstream of it |
//! | 1b. missense, gain of function | missense at the same residue; in-frame deletion covering it |
//! | 2. in-frame deletion | in-frame deletion spanning all its residues; frameshift or stop-gain upstream of it |
//! | 3. frameshift escaping NMD | frameshift at or upstream of it |
//! | 3b. stop-gain escaping NMD | frameshift or stop-gain at or upstream of it |
//! | 4. in-frame insertion or duplication | the same type covering all its residues |
//! | 5. truncation that triggers NMD, any other change | not counted |
//!
//! Gain of function is PriVA's curated matcher (`match_curated_nonlof_variant`,
//! GoFCards alleles), run once over the index's missense entries; its list of
//! HGVSp (`--gof-hgvsp`) is read here as PriVA's `ListedGainOfFunction`.
//!
//! Where SV rows differ from PriVA, and why:
//! - The transcript is matched without its version, and an entry whose
//!   `HGVSc` names another version of the transcript than the row's
//!   (nmd_projector's annotation, Ensembl 115) is left out, as its residues
//!   may differ, and counted.
//! - A row read the most benign way (an incomplete insertion; nmd_projector's
//!   note) and a change with an unknown residue (`Xaa`) get neither: their
//!   protein change is not known.
//! - PriVA's splice fallback for a row without an HGVSp (SpliceAI and the
//!   ClinVar splice cache) is not used for SV rows.
//! - The row's own ClinVar classification clears PS1 in sv-class (PriVA:
//!   "the variant is itself a confident pathogenic ClinVar variant").
use crate::io::{field, Res, Tsv};
use std::collections::{HashMap, HashSet};

/// The kinds of protein change PriVA's rules tell apart.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Missense,
    InframeDeletion,
    Frameshift,
    StopGain,
    Insertion,
    Duplication,
}

impl Kind {
    pub fn truncating(self) -> bool {
        matches!(self, Kind::Frameshift | Kind::StopGain)
    }
}

/// A protein change placed on its residues (first to last, 1-based).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Change {
    pub kind: Kind,
    pub first: i64,
    pub last: i64,
}

/// PriVA's `residues`: `150`, `150-152`, either with `/length`.
pub fn residues(protein_position: &str) -> Option<(i64, i64)> {
    let span = protein_position.split('/').next()?;
    let number = |text: &str| -> Option<i64> {
        (!text.is_empty() && text.len() < 10 && text.bytes().all(|b| b.is_ascii_digit())).then(|| text.parse().ok()).flatten()
    };
    match span.split_once('-') {
        Some((first, last)) => {
            let (first, last) = (number(first)?, number(last)?);
            (first <= last).then_some((first, last))
        }
        None => number(span).map(|first| (first, first)),
    }
}

/// PriVA's `protein_change`: the change from VEP's `Consequence`,
/// `Protein_position` and `HGVSp`, taken in the order frameshift,
/// stop_gained, (a delins is another change), inframe_deletion,
/// inframe_insertion (a duplication when the HGVSp says dup), missense;
/// None for a change the rules do not count or cannot place.
pub fn protein_change(consequence: &str, protein_position: &str, hgvsp: &str) -> Option<Change> {
    let terms: Vec<&str> = consequence.split('&').collect();
    let has = |term: &str| terms.contains(&term);
    let protein = hgvsp.rsplit(':').next().unwrap_or("");
    let kind = if has("frameshift_variant") {
        Kind::Frameshift
    } else if has("stop_gained") {
        Kind::StopGain
    } else if protein.contains("delins") {
        return None;
    } else if has("inframe_deletion") {
        Kind::InframeDeletion
    } else if has("inframe_insertion") {
        if protein.contains("dup") {
            Kind::Duplication
        } else if protein.contains("ins") {
            Kind::Insertion
        } else {
            return None;
        }
    } else if has("missense_variant") {
        Kind::Missense
    } else {
        return None;
    };
    let (first, last) = residues(protein_position)?;
    if kind == Kind::Missense && first != last {
        return None;
    }
    Some(Change { kind, first, last })
}

/// PriVA's review stars (`high_confidence_status` of the step).
pub fn review_stars(status: &str) -> i64 {
    match status {
        "practice_guideline" => 4,
        "reviewed_by_expert_panel" => 3,
        "criteria_provided,_multiple_submitters,_no_conflicts" => 2,
        _ => 0,
    }
}

/// PriVA's `confident_pathogenic` (CLNSIG and CLNREVSTAT as the VCF
/// writes them, with underscores).
pub fn confident_pathogenic(clnsig: &str, clnrevstat: &str) -> bool {
    let stars = review_stars(clnrevstat);
    (clnsig.contains("Pathogenic") && stars >= 2) || (clnsig == "Likely_pathogenic" && stars >= 3)
}

/// The columns of PriVA's PM5 index, in order.
pub const INDEX_COLUMNS: [&str; 13] = ["transcript", "protein_position", "hgvsp", "consequence", "nmd", "symbol",
    "hgvsc", "chrom", "pos", "ref", "alt", "clnsig", "clnrevstat"];

/// The HGVSp text without the protein ID.
pub fn bare_hgvsp(hgvsp: &str) -> &str {
    hgvsp.rsplit(':').next().unwrap_or("")
}

/// One confident pathogenic ClinVar entry of a transcript.
#[derive(Clone, Debug, PartialEq)]
pub struct Entry {
    /// None for a change PM5 does not count (PS1 still compares it)
    pub change: Option<Change>,
    /// as the index writes it (with the protein ID)
    pub hgvsp: String,
    /// VEP's Protein_position as the index writes it (PS1 asks for the same)
    pub position: String,
    pub escapes_nmd: bool,
    /// where it was read: the file's label (small or large ClinVar records)
    pub source: String,
    /// chrom:pos:ref:alt of the ClinVar record
    pub record: String,
    pub clnsig: String,
    pub stars: i64,
}

impl Entry {
    fn describe(&self) -> String {
        format!("{} {} {} ({}, {} stars)", self.source, self.record, bare_hgvsp(&self.hgvsp), self.clnsig, self.stars)
    }
}

/// The rule under which a ClinVar entry gives PM5 (PriVA's `Pm5Rule`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Rule {
    MissenseAtResidue,
    MissenseDownstreamOfTruncation,
    InframeDeletion,
    FrameshiftEscapingNmd,
    StopGainEscapingNmd,
    InsertionOrDuplication,
}

impl Rule {
    pub fn label(self) -> &'static str {
        match self {
            Rule::MissenseAtResidue => "1/1b missense at the residue",
            Rule::MissenseDownstreamOfTruncation => "1 missense (not GoF) at or downstream",
            Rule::InframeDeletion => "2 in-frame deletion",
            Rule::FrameshiftEscapingNmd => "3 frameshift escaping NMD",
            Rule::StopGainEscapingNmd => "3b stop-gain escaping NMD",
            Rule::InsertionOrDuplication => "4 in-frame insertion or duplication",
        }
    }
}

/// PriVA's `pm5_rule`: the rule under which `entry` gives PM5 to `query`,
/// if any; `gain_of_function` is asked only when it decides.
pub fn pm5_rule(entry: &Entry, query: &Change, query_hgvsp: Option<&str>, gain_of_function: &dyn Fn(&Entry) -> bool)
    -> Option<Rule> {
    let change = entry.change?;
    if query_hgvsp.map(bare_hgvsp) == Some(bare_hgvsp(&entry.hgvsp)) {
        return None;
    }
    let (first, last) = (change.first, change.last);
    let covers = |from: i64, to: i64| query.first <= from && query.last >= to;
    match (change.kind, query.kind) {
        (Kind::Missense, Kind::Missense) => (query.first == first).then_some(Rule::MissenseAtResidue),
        (Kind::Missense, Kind::InframeDeletion) => covers(first, first).then_some(Rule::MissenseAtResidue),
        (Kind::Missense, Kind::Frameshift | Kind::StopGain) => {
            (query.first <= first && !gain_of_function(entry)).then_some(Rule::MissenseDownstreamOfTruncation)
        }
        (Kind::InframeDeletion, Kind::InframeDeletion) => covers(first, last).then_some(Rule::InframeDeletion),
        (Kind::InframeDeletion, Kind::Frameshift | Kind::StopGain) => (query.first < first).then_some(Rule::InframeDeletion),
        (Kind::Frameshift, Kind::Frameshift) if entry.escapes_nmd => {
            (query.first <= first).then_some(Rule::FrameshiftEscapingNmd)
        }
        (Kind::StopGain, Kind::Frameshift | Kind::StopGain) if entry.escapes_nmd => {
            (query.first <= first).then_some(Rule::StopGainEscapingNmd)
        }
        (Kind::Insertion, Kind::Insertion) | (Kind::Duplication, Kind::Duplication) => {
            covers(first, last).then_some(Rule::InsertionOrDuplication)
        }
        _ => None,
    }
}

/// The known changes of the table's transcripts, and the gain-of-function list.
#[derive(Default)]
pub struct Known {
    /// transcript without version -> (the transcript version the entry's HGVSc names, entry)
    entries: HashMap<String, Vec<(String, Entry)>>,
    gain_of_function: HashSet<String>,
    pub files: usize,
    pub entries_read: u64,
}

/// The version of a transcript ID (`ENST00000371953.8` -> `8`), or "".
pub fn version(id: &str) -> &str {
    id.split_once('.').map_or("", |(_, v)| v)
}

impl Known {
    /// Reads index files (`label=path`, or a path, labelled by its order) for
    /// the transcripts in `wanted` (without version); a row of another kind
    /// than a confident pathogenic one stops the read.
    pub fn read(files: &[String], gof: Option<&str>, wanted: &HashSet<String>) -> Res<Known> {
        let mut known = Known::default();
        for (n, given) in files.iter().enumerate() {
            let (label, path) = match given.split_once('=') {
                Some((label, path)) if !label.contains('/') => (label.to_string(), path),
                _ => (format!("index_{}", n + 1), given.as_str()),
            };
            let mut t = Tsv::open(path)?;
            let c: Vec<usize> = INDEX_COLUMNS.iter().map(|name| t.col(name)).collect::<Res<Vec<_>>>()?;
            // the large ClinVar records' file also names the ClinVar VariationID
            let clinvar_id = t.opt_col("clinvar_id");
            known.files += 1;
            while let Some(r) = t.row()? {
                let v = |i: usize| field(&r, c[i]);
                if !wanted.contains(crate::gtf::bare(v(0))) {
                    continue;
                }
                if !confident_pathogenic(v(11), v(12)) {
                    return Err(format!("{}: a row is not a confident pathogenic ClinVar variant", path));
                }
                known.entries_read += 1;
                let tx_version = version(v(6).split(':').next().unwrap_or("")).to_string();
                known.entries.entry(crate::gtf::bare(v(0)).to_string()).or_default().push((tx_version, Entry {
                    change: protein_change(v(3), v(1), v(2)),
                    hgvsp: v(2).to_string(),
                    position: v(1).to_string(),
                    escapes_nmd: v(4).split('&').any(|flag| flag == "NMD_escaping_variant"),
                    source: label.clone(),
                    record: match clinvar_id {
                        Some(i) => format!("VariationID {}", field(&r, i)),
                        None => format!("{}:{}:{}:{}", v(7), v(8), v(9), v(10)),
                    },
                    clnsig: v(11).to_string(),
                    stars: review_stars(v(12)),
                }));
            }
        }
        if let Some(path) = gof {
            known.gain_of_function = crate::io::read_lines(path)?.into_iter().filter(|l| !l.is_empty()).collect();
        }
        Ok(known)
    }

    pub fn transcripts(&self) -> usize {
        self.entries.len()
    }

    pub fn gain_of_function_entries(&self) -> usize {
        self.gain_of_function.len()
    }

    #[cfg(test)]
    pub fn from_entries(entries: Vec<(&str, &str, Entry)>, gof: &[&str]) -> Known {
        let mut known = Known::default();
        for (tx, v, e) in entries {
            known.entries.entry(tx.to_string()).or_default().push((v.to_string(), e));
        }
        known.gain_of_function = gof.iter().map(|s| s.to_string()).collect();
        known
    }
}

/// PS1 and PM5 of one row, with their reasons.
#[derive(Debug, PartialEq, Eq)]
pub struct Judged {
    pub ps1: u8,
    pub ps1_reason: String,
    pub pm5: u8,
    pub pm5_reason: String,
    /// entries of the transcript left out because their HGVSc names another version
    pub other_version: usize,
}

impl Judged {
    /// Neither PS1 nor PM5, for a row whose protein change is not known.
    pub fn not_known(reason: &str) -> Judged {
        Judged { ps1: 0, ps1_reason: reason.into(), pm5: 0, pm5_reason: reason.into(), other_version: 0 }
    }
}

/// PS1 and PM5 of a row of transcript `tx` (with version) whose protein
/// change is VEP's (`consequence`, `position`, `hgvsp`), "" when VEP wrote
/// none; `pvs1` is the row's PVS1 (None when not assessed).
pub fn judge(known: &Known, tx: &str, consequence: &str, position: &str, hgvsp: &str, pvs1: Option<i64>) -> Judged {
    let mut j = Judged { ps1: 0, ps1_reason: String::new(), pm5: 0, pm5_reason: String::new(), other_version: 0 };
    // no protein change written (neither Nirvana nor VEP writes one for an
    // exon-level change with both ends in introns): neither criterion, even
    // with a consequence and a protein position (the user, 29 November 2026:
    // "Then no PS1 and PM5.")
    if hgvsp.is_empty() {
        j.ps1_reason = "no protein change written for the row".into();
        j.pm5_reason = j.ps1_reason.clone();
        return j;
    }
    if hgvsp.contains("Xaa") {
        return Judged::not_known("the protein change has an unknown residue (Xaa)");
    }
    let row_version = version(tx);
    let all = known.entries.get(crate::gtf::bare(tx)).map(Vec::as_slice).unwrap_or_default();
    let mut entries: Vec<&Entry> = Vec::with_capacity(all.len());
    for (v, e) in all {
        if !v.is_empty() && !row_version.is_empty() && v != row_version {
            j.other_version += 1;
        } else {
            entries.push(e);
        }
    }
    let query_hgvsp = Some(hgvsp);
    // PS1: the same protein change, of any kind: the HGVSp without its
    // protein ID (the row's transcript and version are already matched).
    // PriVA's same_change also asks the same Protein_position; Nirvana and
    // VEP write the same HGVSp with another protein position in 240 of the
    // 1,240 TruPath MANE Select rows where their texts agree (HGSC job
    // 1568624), so the position is not compared
    if let Some(found) = entries.iter().find(|e| bare_hgvsp(&e.hgvsp) == bare_hgvsp(hgvsp)) {
        j.ps1 = 3;
        j.ps1_reason = format!("same protein change as confident pathogenic ClinVar {}", found.describe());
        j.pm5_reason = "PS1 met: PM5 is not asked".into();
        return j;
    }
    j.ps1_reason = if entries.is_empty() {
        "no confident pathogenic ClinVar change on the transcript".into()
    } else {
        "no confident pathogenic ClinVar change with this HGVSp".into()
    };
    let Some(query) = protein_change(consequence, position, hgvsp) else {
        j.pm5_reason = "the row's change is not one PM5 counts".into();
        return j;
    };
    if query.kind.truncating() && pvs1.map_or(true, |v| v > 0) {
        j.pm5_reason = if pvs1.is_none() {
            "truncating change with PVS1 not assessed: PM5 is not asked".into()
        } else {
            "truncating change with PVS1 met: PM5 is not asked".into()
        };
        return j;
    }
    let gof = |e: &Entry| known.gain_of_function.contains(&e.hgvsp);
    for e in &entries {
        if let Some(rule) = pm5_rule(e, &query, query_hgvsp, &gof) {
            j.pm5 = 2;
            j.pm5_reason = format!("{}: confident pathogenic ClinVar {}", rule.label(), e.describe());
            return j;
        }
    }
    j.pm5_reason = "no confident pathogenic ClinVar change fits PriVA's PM5 table".into();
    j
}

#[cfg(test)]
mod tests {
    use super::*;

    /// VEP's HGVSp of transcript ENST1's protein.
    fn p(hgvsp: &str) -> String {
        format!("ENSP00000000001.1:{hgvsp}")
    }

    fn entry(consequence: &str, position: &str, hgvsp: &str, escapes_nmd: bool) -> Entry {
        Entry {
            change: protein_change(consequence, position, hgvsp),
            hgvsp: p(hgvsp),
            position: position.into(),
            escapes_nmd,
            source: "small".into(),
            record: "chr1:100:A:G".into(),
            clnsig: "Pathogenic".into(),
            stars: 2,
        }
    }

    /// One entry of transcript ENST1; with `gof` its HGVSp is on the gain-of-function list.
    fn one(e: Entry, gof: bool) -> Known {
        let listed = e.hgvsp.clone();
        let mut k = Known::from_entries(vec![("ENST1", "", e)], &[]);
        if gof {
            k.gain_of_function.insert(listed);
        }
        k
    }

    fn pm5(k: &Known, consequence: &str, position: &str, hgvsp: &str, pvs1: i64) -> (u8, String) {
        let j = judge(k, "ENST1.1", consequence, position, &p(hgvsp), Some(pvs1));
        (j.pm5, j.pm5_reason)
    }

    #[test]
    fn confidence_and_classification_follow_priva() {
        assert!(confident_pathogenic("Pathogenic", "criteria_provided,_multiple_submitters,_no_conflicts"));
        assert!(confident_pathogenic("Pathogenic/Likely_pathogenic", "reviewed_by_expert_panel"));
        assert!(!confident_pathogenic("Likely_pathogenic", "criteria_provided,_multiple_submitters,_no_conflicts"));
        assert!(confident_pathogenic("Likely_pathogenic", "reviewed_by_expert_panel"));
        assert!(!confident_pathogenic("Pathogenic", "criteria_provided,_single_submitter"));
        let c = |a: &str, b: &str, h: &str| protein_change(a, b, h).map(|c| (c.kind, c.first, c.last));
        assert_eq!(c("missense_variant", "150/500", "p.Arg150Cys"), Some((Kind::Missense, 150, 150)));
        assert_eq!(c("missense_variant", "150-151/500", "p.Arg150_Gly151delinsCysSer"), None);
        assert_eq!(c("inframe_deletion", "150-152/500", "p.Arg150_Gly152del"), Some((Kind::InframeDeletion, 150, 152)));
        assert_eq!(c("inframe_deletion", "55-70/403", "p.Arg55_Leu70delinsSer"), None);
        assert_eq!(c("inframe_insertion", "165-267/403", "p.Gly165_Lys267dup"), Some((Kind::Duplication, 165, 267)));
        assert_eq!(c("inframe_insertion", "2-3/5", "p.Trp2_Met3insIleTrp"), Some((Kind::Insertion, 2, 3)));
        assert_eq!(c("stop_gained&frameshift_variant", "134/403", "p.Met134Ter"), Some((Kind::Frameshift, 134, 134)));
        assert_eq!(c("start_lost", "1/403", "p.Met1?"), None);
        assert_eq!(residues("188-189/2045"), Some((188, 189)));
        assert_eq!(residues("?/2045"), None);
    }

    #[test]
    fn ps1_takes_any_kind_and_clears_pm5() {
        // a delins and a start loss count for PS1, though PM5 ignores them
        let k = Known::from_entries(vec![("ENST1", "", entry("inframe_deletion", "55-70/403", "p.Arg55_Leu70delinsSer", false)),
            ("ENST1", "", entry("start_lost", "1/403", "p.Met1?", false))], &[]);
        let j = judge(&k, "ENST1.8", "inframe_deletion", "55-70/403", &p("p.Arg55_Leu70delinsSer"), Some(0));
        assert_eq!((j.ps1, j.pm5), (3, 0));
        assert!(j.ps1_reason.contains("p.Arg55_Leu70delinsSer"));
        assert_eq!(judge(&k, "ENST1.8", "start_lost", "1/403", &p("p.Met1?"), Some(3)).ps1, 3);
        // the same change of another transcript does not count
        assert_eq!(judge(&k, "ENST2.1", "start_lost", "1/403", &p("p.Met1?"), Some(3)).ps1, 0);
        // the protein position is not compared: the same change written at
        // another Protein_position counts, and so does a change without its
        // protein ID
        assert_eq!(judge(&k, "ENST1.8", "start_lost", "1-3/403", &p("p.Met1?"), Some(3)).ps1, 3);
        assert_eq!(judge(&k, "ENST1.8", "inframe_deletion", "56-71", "p.Arg55_Leu70delinsSer", Some(0)).ps1, 3);
        // nothing written: neither
        let none = judge(&k, "ENST1.8", "", "", "", Some(0));
        assert_eq!((none.ps1, none.pm5), (0, 0));
        // no HGVSp, though a consequence and a position (an exon-level change
        // VEP leaves without a protein change): neither, said so
        let k5 = Known::from_entries(vec![("ENST1", "", entry("missense_variant", "60/403", "p.Arg60Cys", false))], &[]);
        assert_eq!(pm5(&k5, "inframe_deletion", "50-70/403", "p.Leu50_Ala70del", 0).0, 2);
        let empty = judge(&k5, "ENST1.8", "inframe_deletion", "50-70/403", "", Some(0));
        assert_eq!((empty.ps1, empty.pm5), (0, 0));
        assert_eq!(empty.pm5_reason, "no protein change written for the row");
        // an unknown residue: neither, said so
        let unknown = judge(&k, "ENST1.8", "inframe_insertion", "55-56/403", &p("p.Arg55_Leu56insXaaXaa"), Some(0));
        assert_eq!((unknown.ps1, unknown.pm5), (0, 0));
        assert!(unknown.ps1_reason.contains("unknown residue"));
    }

    #[test]
    fn rule_1_missense_entry() {
        let e = entry("missense_variant", "120/400", "p.Arg120Cys", false);
        let k = one(e.clone(), false);
        assert_eq!(pm5(&k, "missense_variant", "120/400", "p.Arg120His", 0).0, 2);
        assert_eq!(pm5(&k, "missense_variant", "121/400", "p.Gly121Ser", 0).0, 0);
        assert_eq!(pm5(&k, "inframe_deletion", "110-130/400", "p.Leu110_Ala130del", 0).0, 2);
        assert_eq!(pm5(&k, "inframe_deletion", "121-130/400", "p.Gly121_Ala130del", 0).0, 0);
        // a truncation at or upstream of the residue, PVS1 0
        assert_eq!(pm5(&k, "frameshift_variant", "100/400", "p.Lys100GlufsTer9", 0).0, 2);
        assert_eq!(pm5(&k, "stop_gained", "120/400", "p.Arg120Ter", 0).0, 2);
        assert_eq!(pm5(&k, "stop_gained", "121/400", "p.Gly121Ter", 0).0, 0);
        // with PVS1 met a truncation is not asked
        let (v, why) = pm5(&k, "frameshift_variant", "100/400", "p.Lys100GlufsTer9", 4);
        assert_eq!(v, 0);
        assert!(why.contains("PVS1 met"));
        assert!(judge(&k, "ENST1.1", "frameshift_variant", "100/400", "p.Lys100GlufsTer9", None).pm5_reason
            .contains("not assessed"));
        // rule 1b: a gain-of-function missense gives no PM5 to a truncation
        let gof = one(e, true);
        assert_eq!(pm5(&gof, "frameshift_variant", "100/400", "p.Lys100GlufsTer9", 0).0, 0);
        assert_eq!(pm5(&gof, "missense_variant", "120/400", "p.Arg120His", 0).0, 2);
        assert_eq!(pm5(&gof, "inframe_deletion", "110-130/400", "p.Leu110_Ala130del", 0).0, 2);
    }

    #[test]
    fn rule_2_inframe_deletion_entry() {
        let k = one(entry("inframe_deletion", "150-152/500", "p.Arg150_Gly152del", false), false);
        assert_eq!(pm5(&k, "inframe_deletion", "140-160/500", "p.Leu140_Ser160del", 0).0, 2);
        assert_eq!(pm5(&k, "inframe_deletion", "151-160/500", "p.Lys151_Ser160del", 0).0, 0);
        assert_eq!(pm5(&k, "frameshift_variant", "149/500", "p.Ala149GlyfsTer5", 0).0, 2);
        // a truncation at the entry's first residue is not upstream of it
        assert_eq!(pm5(&k, "stop_gained", "150/500", "p.Arg150Ter", 0).0, 0);
        assert_eq!(pm5(&k, "missense_variant", "151/500", "p.Lys151Glu", 0).0, 0);
    }

    #[test]
    fn rule_3_truncations_that_escape_nmd() {
        let fs = one(entry("frameshift_variant", "300/400", "p.Gln300ArgfsTer12", true), false);
        assert_eq!(pm5(&fs, "frameshift_variant", "300/400", "p.Gln300SerfsTer4", 0).0, 2);
        assert_eq!(pm5(&fs, "frameshift_variant", "301/400", "p.Asp301GlyfsTer3", 0).0, 0);
        assert_eq!(pm5(&fs, "stop_gained", "250/400", "p.Trp250Ter", 0).0, 0);
        let stop = one(entry("stop_gained", "300/400", "p.Gln300Ter", true), false);
        assert_eq!(pm5(&stop, "stop_gained", "290/400", "p.Trp290Ter", 0).0, 2);
        assert_eq!(pm5(&stop, "frameshift_variant", "300/400", "p.Gln300SerfsTer4", 0).0, 2);
        // rule 5: a truncation that triggers NMD is not counted
        let decayed = one(entry("stop_gained", "300/400", "p.Gln300Ter", false), false);
        assert_eq!(pm5(&decayed, "stop_gained", "290/400", "p.Trp290Ter", 0).0, 0);
        let fs_decayed = one(entry("frameshift_variant", "300/400", "p.Gln300ArgfsTer12", false), false);
        assert_eq!(pm5(&fs_decayed, "frameshift_variant", "200/400", "p.Gln200ArgfsTer9", 0).0, 0);
    }

    #[test]
    fn rule_4_insertions_and_duplications() {
        let dup = one(entry("inframe_insertion", "1440/1566", "p.Leu1438_His1439dup", false), false);
        assert_eq!(pm5(&dup, "inframe_insertion", "1400-1450/1566", "p.Ala1400_Leu1450dup", 0).0, 2);
        assert_eq!(pm5(&dup, "inframe_insertion", "1441-1450/1566", "p.Gly1441_Leu1450dup", 0).0, 0);
        // an insertion is not a duplication
        assert_eq!(pm5(&dup, "inframe_insertion", "1439-1440/1566", "p.His1439_Pro1440insGly", 0).0, 0);
        let ins = one(entry("inframe_insertion", "126/522", "p.Trp125_Met126insIleTrp", false), false);
        assert_eq!(pm5(&ins, "inframe_insertion", "125-126/522", "p.Trp125_Met126insGly", 0).0, 2);
        assert_eq!(pm5(&ins, "inframe_deletion", "120-130/522", "p.Leu120_Ser130del", 0).0, 0);
        // rule 5: a delins entry is not counted
        let delins = one(entry("inframe_deletion", "55-70/403", "p.Arg55_Leu70delinsSer", false), false);
        assert_eq!(pm5(&delins, "inframe_deletion", "50-80/403", "p.Gly50_Asp80del", 0).0, 0);
    }

    #[test]
    fn another_version_is_left_out_and_counted() {
        let k = Known::from_entries(vec![("ENST1", "7", entry("missense_variant", "120/400", "p.Arg120Cys", false))], &[]);
        let j = judge(&k, "ENST1.8", "missense_variant", "120/400", &p("p.Arg120Cys"), Some(0));
        assert_eq!((j.ps1, j.other_version), (0, 1));
        assert_eq!(judge(&k, "ENST1.7", "missense_variant", "120/400", &p("p.Arg120Cys"), Some(0)).ps1, 3);
    }
}
