//! Step 6 for SV records: PriVA's criteria and class (PriVA e60ee1a,
//! scripts acmg_pm2_bs1_ba1_frequency.py, acmg_bs2_bp5_observation.py,
//! acmg_ps2_pm6_denovo.py, acmg_pp1_bs4_bp2_pm3_family.py and
//! acmg_scoring.py), read from the concept columns:
//!   PVS1, PM4, BP3  the criteria table of acmg_criteria (per transcript)
//!   PM2, BA1, BS1, BS2  gnomAD-SV v4.1 same-allele site (frequency table)
//!   PS2, PM6, BS4   the family evidence (PriVA's pedigree rules)
//! and combined by PriVA's Bayesian scoring (prior 0.1, odds 350^weight).
//! Differences from PriVA, all because the inputs are SV records:
//!   - gnomAD-SV gives no exon or gene ClinVar frequencies, so PriVA's
//!     gene threshold is its fallback 1e-4, and the homozygote route of
//!     PM2 and the second route of BS1 do not apply;
//!   - a record gnomAD-SV did not assess gets no PM2 (PriVA reads a
//!     missing frequency as absent; here "not assessed" stays apart);
//!   - gnomAD-SV gives no XX/XY counts: the X-linked routes of BS1 and
//!     BS2 do not apply;
//!   - PS2 and PM6 require the proband to carry the record (PriVA does
//!     not check the proband's genotype);
//!   - PP1, BP2 and PM3: see below (since 24 November 2026).
//! Since 24 November 2026 (user, 23 November):
//!   PS3, BS3, PP5, BP6  from the ClinVar entries that match the record
//!                       (--clinvar, the table of clinvar-criteria)
//!   BP5                 PriVA's rule on records also seen in people with
//!                       another established cause (--bp5, a table with
//!                       variant_id, alt_disease_hets, alt_disease_homs);
//!                       without the table BP5 stays 0, as in PriVA
//! and the row carries what the ranking step needs: the proband's
//! zygosity, sex and the chromosome type.
//! Since 24 November 2026, second set (user, 24 November):
//!   PM1   from the criteria table (acmg-criteria: a functional domain or
//!         a PM1 region changed and PVS1 not met at any strength)
//!   BS2   also from the cohort's own unaffected people (--controls, the
//!         table of cohort-controls; PriVA bs2_criteria: a control carrier
//!         counts where one copy is enough for disease, a homozygous
//!         control where two are needed; only when PM2 is not met)
//!   PP1   PriVA's co-segregation points (--pp1, the table of
//!         pp1-segregation; PriVA pp1_criteria_with); without the table 0
//!   BP2, PM3  PriVA's bp2_pm3_criteria_with on the phase against a
//!         pathogenic variant of the same gene (--phase, the table of
//!         sv-phase); without the table 0
//! Since 29 November 2026 (user: "PS1 and PM5 also needs some
//! evaluations", "Yes, build them"):
//!   PS1, PM5  from the criteria table (acmg-criteria, known.rs: PriVA's
//!         rules over the confident pathogenic ClinVar protein changes).
//!         PS1 is cleared when the record is itself a ClinVar entry with a
//!         pathogenic or likely pathogenic classification and two stars or
//!         more (the clinvar-criteria match), as PriVA clears it for a
//!         variant that is itself a confident pathogenic ClinVar variant;
//!         a criteria table without the columns gives 0
//! Since 29 November 2026, second set (user: "Yes, with the gate"):
//!   PP3, BP4  from the criteria table (acmg-criteria, cadd_sv.rs: CADD-SV
//!         v2.0's PHRED at the calibrated cutoffs, on rows that change the
//!         protein without PVS1); supporting; a criteria table without the
//!         columns, or with '.', gives 0
//! Since privasv 0.17.0 (user, 29 November 2026: "for each SV-gene pair, we
//! need to have a consequence evaluation, then LoF/GoF/unknown evaluation, then
//! inheritance/penetrance evaluation. Our final table should be SV-transcript
//! level consequence, and the ACMG criteria are also assigned at that level.
//! But for SV-specific or gene specific ACMG criteria assignment, we only need
//! to judge once per SV or per gene then broadcast the results."):
//!   - one row per record, transcript and family (before: the transcript row
//!     with the highest posterior); a record without a transcript row keeps
//!     one row without a gene;
//!   - every inheritance and penetrance criterion (PM2, BS1, BS2, BS4, PP1,
//!     BP2, PM3, BP5) reads the row's masks from PriVA's gene-condition hub
//!     (--hub, the tables of mechanism-hub: the row's effect, the gene's
//!     conditions that effect reaches, their inheritance and penetrance;
//!     PriVA's own hub code through PriVA's library), as PriVA's criteria read
//!     variant_condition_masks;
//!   - the record-level evidence (frequency, ClinVar, controls, segregation,
//!     the family evidence) is read once per record and given to every row of
//!     the record; the gene-level evidence once per gene, in the hub.
//! A record without a hub row has no inheritance (all masks false).
use crate::io::{create, field, put, put_str, read_ids, write_counts, Res, Tsv};
use clap::Args as ClapArgs;
use std::collections::{HashMap, HashSet};
use std::io::Write;

#[derive(ClapArgs)]
pub struct Args {
    /// Family evidence of the family step
    #[arg(long)]
    pub evidence: String,
    /// Frequency table of the frequency step
    #[arg(long)]
    pub frequency: String,
    /// Records kept by the frequency filter
    #[arg(long)]
    pub keep_ids: Option<String>,
    /// Criteria table(s) of acmg_criteria (PVS1, PM4, BP3 per transcript)
    #[arg(long, num_args = 1.., required = true)]
    pub criteria: Vec<String>,
    /// Tables of mechanism-hub (one per cohort file): per record and
    /// transcript the effect and PriVA's hub columns (variant_inheritance,
    /// variant_penetrance, the gene's scope rule)
    #[arg(long, num_args = 1..)]
    pub hub: Vec<String>,
    /// Table of clinvar-criteria (variant_id, PS3, BS3, PP5, BP6)
    #[arg(long)]
    pub clinvar: Option<String>,
    /// Records seen in people with another established cause: variant_id,
    /// alt_disease_hets and alt_disease_homs (yes or no)
    #[arg(long)]
    pub bp5: Option<String>,
    /// Table of cohort-controls (variant_id, control_AC, control_nhomalt)
    #[arg(long)]
    pub controls: Option<String>,
    /// Table of pp1-segregation (variant_id and PriVA's eight counts)
    #[arg(long)]
    pub pp1: Option<String>,
    /// Table of sv-phase (variant_id, family, in_cis_pathogenic, in_trans_pathogenic)
    #[arg(long)]
    pub phase: Option<String>,
    #[arg(long)]
    pub out: String,
    #[arg(long)]
    pub counts: String,
}

// ---- binomial tails, as scipy's binom.sf and binom.cdf; exact also for large
// allele numbers, where the probability of one count underflows ----
fn ln_gamma(x: f64) -> f64 {
    const G: [f64; 9] = [0.99999999999980993, 676.5203681218851, -1259.1392167224028, 771.32342877765313,
        -176.61502916214059, 12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7];
    if x < 0.5 {
        return (std::f64::consts::PI / (std::f64::consts::PI * x).sin()).ln() - ln_gamma(1.0 - x);
    }
    let x = x - 1.0;
    let mut a = G[0];
    let t = x + 7.5;
    for (i, g) in G.iter().enumerate().skip(1) {
        a += g / (x + i as f64);
    }
    0.5 * (2.0 * std::f64::consts::PI).ln() + (x + 0.5) * t.ln() - t + a.ln()
}

fn ln_pmf(k: u64, n: u64, p: f64) -> f64 {
    let (k, nf) = (k as f64, n as f64);
    ln_gamma(nf + 1.0) - ln_gamma(k + 1.0) - ln_gamma(nf - k + 1.0) + k * p.ln() + (nf - k) * (1.0 - p).ln()
}

/// Sum of the probabilities of the counts k, k+1, ..., relative to the
/// probability of k itself, so that nothing can underflow. From k at or
/// above the mode the terms fall, so the sum stays finite.
fn relative_up(k: u64, n: u64, p: f64) -> f64 {
    let ratio = p / (1.0 - p);
    let (mut term, mut sum, mut i) = (1.0, 1.0, k);
    while i < n {
        term *= (n - i) as f64 / (i + 1) as f64 * ratio;
        sum += term;
        i += 1;
        if term < sum * 1e-17 && (i as f64) > n as f64 * p { break; }
    }
    sum
}

/// Sum of the probabilities of the counts k, k-1, ..., relative to the
/// probability of k itself; from k at or below the mode the terms fall.
fn relative_down(k: u64, n: u64, p: f64) -> f64 {
    let inv = (1.0 - p) / p;
    let (mut term, mut sum, mut i) = (1.0, 1.0, k);
    while i > 0 {
        term *= i as f64 / (n - i + 1) as f64 * inv;
        sum += term;
        i -= 1;
        if term < sum * 1e-17 && (i as f64) < n as f64 * p { break; }
    }
    sum
}

/// P(X >= k), X ~ Binomial(n, p). Computed from the side away from the
/// mode, or as one minus the other side, so that the sum never starts
/// from a probability too small to store.
pub fn upper(k: u64, n: u64, p: f64) -> f64 {
    if k == 0 { return 1.0; }
    if k > n { return 0.0; }
    if p <= 0.0 { return 0.0; }
    if p >= 1.0 { return 1.0; }
    let mode = ((n + 1) as f64 * p).floor();
    if k as f64 > mode {
        (ln_pmf(k, n, p) + relative_up(k, n, p).ln()).exp().min(1.0)
    } else {
        let below = (ln_pmf(k - 1, n, p) + relative_down(k - 1, n, p).ln()).exp();
        (1.0 - below).max(0.0)
    }
}

/// P(X <= k), X ~ Binomial(n, p), the same way.
pub fn lower(k: u64, n: u64, p: f64) -> f64 {
    if k >= n { return 1.0; }
    if p <= 0.0 { return 1.0; }
    if p >= 1.0 { return 0.0; }
    let mode = ((n + 1) as f64 * p).floor();
    if (k as f64) < mode {
        (ln_pmf(k, n, p) + relative_down(k, n, p).ln()).exp().min(1.0)
    } else {
        let above = (ln_pmf(k + 1, n, p) + relative_up(k + 1, n, p).ln()).exp();
        (1.0 - above).max(0.0)
    }
}

fn ac(af: f64, an: u64) -> u64 {
    ((af * an as f64).round().max(0.0) as u64).min(an)
}

/// PriVA's upper-tail test: Some(significant), None when undecidable.
pub fn tup(af: Option<f64>, an: Option<f64>, t: f64, alpha: f64) -> Option<bool> {
    let (af, an) = (af?, an?);
    if an <= 0.0 || an.is_nan() || af.is_nan() { return None; }
    let n = an as u64;
    let k = ac(af, n);
    let p = if k == 0 { 1.0 } else { upper(k, n, t) };
    Some(p <= alpha)
}

/// PriVA's lower-tail test: Some(rare), None when undecidable.
pub fn tlow(af: Option<f64>, an: Option<f64>, t: f64, alpha: f64) -> Option<bool> {
    let (af, an) = (af?, an?);
    if an <= 0.0 || an.is_nan() || af.is_nan() { return None; }
    let n = an as u64;
    let k = ac(af, n);
    let p = if t == 0.0 { 1.0 } else { lower(k, n, t) };
    Some(p <= alpha)
}

// ---- inheritance flags: PriVA's condition masks of one SV x transcript row ----
#[derive(Default, Clone)]
pub struct Inh {
    pub dominant: bool, pub recessive: bool, pub xlr: bool, pub xld: bool,
    pub y_linked: bool, pub mito: bool, pub mendelian: bool, pub non_monogenic: bool,
    pub non_mendelian: bool, pub incomplete: bool, pub complete: bool, pub scope_review: bool,
    pub known: bool,
}

impl Inh {
    /// PriVA's gate G: Mendelian, not non-monogenic, not non-Mendelian,
    /// not incomplete penetrance.
    pub fn g(&self) -> bool { self.mendelian && !self.non_monogenic && !self.non_mendelian && !self.incomplete }
    pub fn g_scope(&self) -> bool { self.g() && !self.scope_review }
    pub fn dominant_like(&self) -> bool { self.dominant || self.xld || self.y_linked || self.mito }
    pub fn modes(&self) -> String {
        let mut v = Vec::new();
        for (f, n) in [(self.dominant, "AD"), (self.recessive, "AR"), (self.xlr, "XLR"), (self.xld, "XLD"),
            (self.y_linked, "YL"), (self.mito, "MT"), (self.non_monogenic, "non_monogenic"),
            (self.non_mendelian, "non_mendelian"), (self.incomplete, "incomplete_penetrance")] {
            if f { v.push(n); }
        }
        if v.is_empty() { ".".into() } else { v.join(",") }
    }
}

fn flag(s: &str) -> bool { matches!(s.to_ascii_lowercase().as_str(), "1" | "true" | "yes") }

impl Inh {
    /// The masks of one row from its hub columns (PriVA's
    /// variant_condition_masks of variant_inheritance and variant_penetrance,
    /// called through PriVA's library), with the gene's scope rule; a row
    /// without hub columns has none.
    pub fn from_hub(inheritance: &str, penetrance: &str, scope_review: bool) -> Res<Inh> {
        let m = crate::hub::condition_masks(inheritance, penetrance)?;
        Ok(Inh { dominant: m.get("has_dominant"), recessive: m.get("has_recessive"),
            xlr: m.get("has_x_linked_recessive"), xld: m.get("has_x_linked_dominant"), y_linked: m.get("has_y_linked"),
            mito: m.get("has_mitochondrial"), mendelian: m.get("has_mendelian"),
            non_monogenic: m.get("has_non_monogenic"), non_mendelian: m.get("has_non_mendelian"),
            incomplete: m.get("has_incomplete_penetrance"), complete: m.get("has_complete_penetrance"), scope_review,
            known: !inheritance.is_empty() })
    }
}

// ---- frequency criteria (record level) ----
/// The values PM2, BA1, BS1 and BS2 read for one record: one source's.
/// `people`: the source counts people with evidence, not alleles (STIX: af
/// is the share of people with evidence, an the people assessed); every
/// limit is then the share of people who carry an allele of that
/// frequency, 1 - (1 - limit)^2, as in the population and frequency
/// filters. `hom` and `hom_an`: a homozygote count and the allele number it
/// came from; STIX gives no genotypes, so with STIX they are gnomAD-SV's.
pub struct Freq {
    pub status: String,
    pub af: Option<f64>,
    pub an: Option<f64>,
    pub grp_af: Option<f64>,
    pub grp_an: Option<f64>,
    pub hom: Option<f64>,
    pub hom_an: Option<f64>,
    pub people: bool,
    pub source: &'static str,
}

impl Freq {
    /// A gnomAD source (gnomAD-SV or gnomAD's own allele): allele counts.
    pub fn alleles(source: &'static str, status: &str, af: Option<f64>, an: Option<f64>, grp_af: Option<f64>,
        grp_an: Option<f64>, hom: Option<f64>) -> Freq {
        Freq { status: status.to_string(), af, an, grp_af, grp_an, hom, hom_an: an, people: false, source }
    }
    /// Whether the source has the record: matched, or matched at sites that
    /// failed their filter.
    pub fn has_site(&self) -> bool { matches!(self.status.as_str(), "matched" | "matched_filtered_only") }
    /// PS2 and PM6 ask whether the record is absent from the population:
    /// no matched site (or a frequency of 0); for STIX, nobody with evidence.
    pub fn absent_or_unknown(&self) -> bool {
        if self.people { self.af.is_none_or(|x| x == 0.0) }
        else { self.status != "matched" || self.af.is_none_or(|x| x == 0.0) }
    }
}

/// The source PM2, BA1, BS1 and BS2 read for one record (privasv 0.27.0;
/// user, 1 December 2026: "STIX frequency should always be prioritized to
/// be used everywhere possible", then "Yes, as proposed"):
///   a written-out record under 50 bases: gnomAD's own allele when gnomAD
///     has it; else STIX when it assessed the record; else gnomAD's own
///     allele as absent (Nirvana has the record, gnomAD no site); else
///     gnomAD-SV. STIX counts split and discordant reads, so it misses an
///     event inside one read (58.5% of gnomAD-common records under 50
///     bases showed STIX below 0.1%, checked 1 December 2026).
///   every other record (50 bases or more, symbolic, breakend, size
///     unknown): STIX when it assessed the record; else gnomAD-SV.
/// STIX: the pooled sets with role filter (people with evidence among the
/// people assessed), else the single --stix index. With STIX the
/// homozygote counts stay gnomAD-SV's.
pub fn choose_frequency(size: Option<i64>, notation: &str, gnomad_sv: Freq, allele: Option<Freq>,
    stix: Option<(f64, f64)>) -> Freq {
    let stix_freq = |people_with: f64, people: f64| Freq {
        status: "assessed".into(), af: Some(people_with / people), an: Some(people), grp_af: None, grp_an: None,
        hom: if gnomad_sv.has_site() { gnomad_sv.hom } else { None },
        hom_an: if gnomad_sv.has_site() { gnomad_sv.an } else { None }, people: true, source: "stix" };
    let stix = stix.filter(|(_, n)| *n > 0.0);
    let small = notation == "written_out" && size.is_some_and(|s| s < 50);
    if small {
        if let Some(a) = allele.as_ref().filter(|a| a.has_site()) {
            return Freq::alleles("gnomad_allele", &a.status, a.af, a.an, a.grp_af, a.grp_an, a.hom);
        }
        if let Some((k, n)) = stix {
            return stix_freq(k, n);
        }
        if let Some(a) = allele.filter(|a| a.status == "no_match") {
            return a;
        }
        return gnomad_sv;
    }
    match stix {
        Some((k, n)) => stix_freq(k, n),
        None => gnomad_sv,
    }
}

fn num(s: &str) -> Option<f64> { if s.is_empty() || s == "." { None } else { s.parse().ok() } }

/// PriVA's is_exact_gof on the hub's effect of a row: PriVA's pvs1_criteria
/// sets PVS1 to 0 on such a row. Since 30 November 2026 no SV effect is a
/// known gain of function (sv_effect: LoF, in_frame_lengthening or unknown;
/// a known gain needs an explicit protein-level match), so for SV rows this
/// is always false; the rule is kept as PriVA's.
pub fn is_exact_gof_effect(sv_effect: &str) -> Res<bool> {
    match crate::hub::sv_effect::SvEffect::from_word(sv_effect) {
        Some(e) => Ok(crate::hub::effect_masks(e)?.get("is_exact_gof")),
        None => Ok(false),
    }
}

/// A text cell, or "." when empty.
fn or_dot(s: &str) -> String { if s.is_empty() { ".".to_string() } else { s.to_string() } }

/// PM2, BA1, BS1, BS2 by PriVA's rules on the record's frequency source
/// (values 0-5) and a note. With a source that counts people (STIX) every
/// limit is the share of people that carry an allele of the limit's
/// frequency, and BA1, with no groups, tests the people of all sets.
pub fn frequency_criteria(f: &Freq, inh: &Inh, ct: &str, control: Option<(f64, f64)>) -> (u8, u8, u8, u8, String) {
    let t = 1e-4;
    let mut notes = Vec::new();
    let assessed = matches!(f.status.as_str(), "matched" | "matched_filtered_only" | "no_match" | "assessed");
    if !assessed {
        notes.push("frequency not assessed: no PM2, BA1, BS1, BS2".to_string());
        return (0, 0, 0, 0, notes.join("; "));
    }
    notes.push(match (f.people, f.af, f.an) {
        (true, Some(s), Some(n)) => format!("frequency source: stix ({} of {} people with evidence)",
            (s * n).round(), n),
        _ => format!("frequency source: {} ({})", f.source, f.status),
    });
    let lim = |x: f64| if f.people { crate::population::people_share_of_allele_frequency(x) } else { x };
    let absent = f.status == "no_match";
    let (af, an, gaf, gan) = if absent { (Some(0.0), None, None, None) } else { (f.af, f.an, f.grp_af, f.grp_an) };
    // PM2
    let a_test = |thr: f64| -> bool {
        if af.is_none() && gaf.is_none() { return true; }
        let rare = tlow(af, an, lim(thr), 0.01).unwrap_or(false);
        let veto = gan.map_or(false, |n| n >= 1.0 / thr) && gaf.map_or(false, |x| x > thr);
        rare && !veto
    };
    let rare_mode = a_test(t) && (inh.dominant || !inh.recessive);
    let supporting = rare_mode;
    let gnomad_absent = af.map_or(true, |x| x <= 1e-7);
    let mut pm2: u8 = if gnomad_absent { 2 } else if supporting { 1 } else { 0 };
    // BA1
    let ba1 = match tup(gaf, gan, 0.05, 0.01) {
        Some(b) => b,
        None if f.people => tup(af, an, lim(0.05), 0.01).unwrap_or(false),
        None => af.map_or(false, |x| x > 0.05),
    };
    // BS1, route 1 (disease incidence)
    let common = match (tup(gaf, gan, t, 0.005), tup(af, an, lim(t), 0.005)) {
        (None, None) => af.map_or(false, |x| x > lim(t)),
        (x, y) => x.unwrap_or(false) || y.unwrap_or(false),
    };
    let rec_hom = match (f.hom_an, f.hom) {
        (Some(an), Some(x)) if an >= 2.0 => {
            let n = (an / 2.0) as u64;
            let x = x.max(0.0) as u64;
            let p = if x == 0 { 1.0 } else { upper(x, n, t) };
            n > 0 && (x as f64 / n as f64) > t && p <= 0.005
        }
        _ => false,
    };
    let floor = gaf.map_or(false, |x| x > t) || af.map_or(false, |x| x > lim(t));
    let gs = inh.g_scope();
    let bs1 = match ct {
        "AUTOSOMAL" => (inh.dominant && common && gs && floor) || (inh.recessive && rec_hom && gs && floor),
        "Y" => inh.y_linked && common && gs && floor,
        _ => false,
    };
    if bs1 && pm2 > 0 {
        pm2 = 0;
        notes.push("PM2 withdrawn by BS1 (disease incidence)".to_string());
    }
    // BS2
    let complete = inh.complete;
    // the cohort's own unaffected people: control_AC > 0, control_nhomalt > 0
    let (control_carrier, control_hom) = control.map_or((false, false), |(ac, hom)| (ac > 0.0, hom > 0.0));
    // carriers: alleles counted (gnomAD), or people with evidence (STIX)
    let carriers = control_carrier
        || match (af, an) { (Some(af), Some(an)) => af * an > if complete { 3.0 } else { 10.0 }, _ => false };
    let hom_min = f.hom_an.map_or(f64::INFINITY, |an| an / 2.0 * if complete { 9e-8 } else { 1e-6 });
    let hom_hemi = control_hom || f.hom.map_or(false, |h| h > hom_min && h > 0.0);
    let single_copy = (ct == "AUTOSOMAL" && inh.dominant && !inh.recessive) || (ct == "Y" && inh.y_linked);
    let bs2 = gs && pm2 == 0 && ((inh.recessive && hom_hemi) || (single_copy && (carriers || hom_hemi)));
    if !inh.known {
        // the reason (no hub row, gene not in the cache, the hub's basis) is the class row's own note
        notes.push("no inheritance: the inheritance gates of PM2, BS1 and BS2 closed".to_string());
    }
    (pm2, if ba1 { 5 } else { 0 }, if bs1 { 3 } else { 0 }, if bs2 { 3 } else { 0 }, notes.join("; "))
}

// ---- family criteria (record and family) ----
pub fn de_novo(ct: &str, proband_sex: &str, proband_zyg: &str, father: &str, mother: &str, af_zero: bool) -> (u8, u8) {
    if !matches!(proband_zyg, "het" | "hom_or_hemi") { return (0, 0); }
    let called = |s: &str| s == "non_carrier";
    let carrier = |s: &str| s == "carrier";
    let male = proband_sex == "1";
    if male && ct == "X" {
        return if carrier(mother) { (0, 0) } else if called(mother) { (3, 0) } else { (0, 0) };
    }
    if ct == "Y" {
        return if carrier(father) { (0, 0) } else if called(father) { (3, 0) } else { (0, 0) };
    }
    if carrier(father) || carrier(mother) { return (0, 0); }
    if called(father) && called(mother) { return (3, 0); }
    if af_zero && (called(father) ^ called(mother)) { return (0, 2); }
    (0, 0)
}

/// BS4 from the family evidence (PriVA's BS4_criteria). Affected against
/// affected (user decision, 29 November 2026): an affected member with a
/// genotype and no copy, while another affected member carries the record,
/// gives BS4 under any inheritance and on every chromosome; in a
/// recessive-only gene, an affected member homozygous (or hemizygous) while
/// another has one copy gives BS4 on autosomes. Affected against unaffected:
/// an unaffected carrier in a gene with a dominant model and no recessive one
/// gives BS4_Supporting on autosomes.
pub fn bs4(inh: &Inh, ct: &str, affected_carriers: u64, affected_hom: u64, affected_noncarriers: u64,
    unaffected_carriers: u64) -> u8 {
    if affected_carriers > 0 && affected_noncarriers > 0 { return 3; }
    if !inh.g() || ct != "AUTOSOMAL" { return 0; }
    let hom_hemi_only = (inh.recessive || inh.xlr) && !(inh.dominant || inh.xld);
    if hom_hemi_only && affected_hom > 0 && affected_carriers > affected_hom { return 3; }
    let dom_au = inh.dominant_like() && !inh.recessive;
    if unaffected_carriers > 0 && dom_au { 1 } else { 0 }
}

/// PriVA's bp2_pm3_criteria_with: BP2 (1) and PM3 (2) from the number of
/// patients in whom the record is in cis or in trans with a pathogenic
/// variant of the gene.
pub fn bp2_pm3(inh: &Inh, cis: bool, trans: bool, pm2: u8) -> (u8, u8) {
    let valid = inh.g();
    let benign = ((trans && inh.dominant_like() && !(inh.recessive || inh.xlr)) || (cis && inh.recessive)) && valid;
    let pm3 = trans && inh.recessive && pm2 > 0 && valid;
    (benign as u8, if pm3 { 2 } else { 0 })
}

/// PriVA's BP5 (acmg_bs2_bp5_observation.py): the record is seen in a
/// person with another established cause, in a way the gene's inheritance
/// makes informative.
pub fn bp5(inh: &Inh, hets: bool, homs: bool) -> u8 {
    let dominant = inh.dominant_like() && !inh.recessive && (hets || homs);
    let recessive = (inh.recessive || inh.xlr) && homs;
    (inh.g() && (dominant || recessive)) as u8
}

// ---- PriVA's scoring ----
pub fn posterior(path: &[u8], benign: &[u8]) -> f64 {
    if benign.iter().any(|v| *v == 5) { return 0.0; }
    let n = |v: u8| path.iter().filter(|x| **x == v).count() as f64;
    let (vs, s, m, p) = (n(4), n(3), n(2), n(1));
    let w = |v: u8| -> f64 { match v { 4 => 1.0, 3 => 0.5, 2 => 0.25, 1 => 0.125, 5 => 2.0, _ => 0.0 } };
    let bsum: f64 = benign.iter().filter(|v| **v != 4).map(|v| w(*v)).sum();
    let strong = if s >= 2.0 { 1514.0 * 350f64.powf(0.5 * (s - 2.0)) } else { 350f64.powf(0.5 * s) };
    let vm = if vs >= 1.0 && m >= 1.0 && p == 0.0 { 350.0 * 350f64.powf(0.25 * (m - 1.0)) } else { 350f64.powf(vs + 0.25 * m) };
    let sup = 350f64.powf(0.125 * p);
    let odds = strong * vm * sup * 350f64.powf(-bsum);
    let post = 0.1 * odds / (0.1 * (odds - 1.0) + 1.0);
    (post * 10000.0).round() / 10000.0
}

pub fn class(post: f64) -> &'static str {
    if post > 0.99 { "Pathogenic" }
    else if post > 0.899 { "Likely pathogenic" }
    else if post < 0.0005 { "Benign" }
    else if post < 0.05 { "Likely benign" }
    else { "Uncertain significance" }
}

/// PriVA's label: the bare name at the default strength of its second
/// letter, NAME_Supporting/_Moderate/_Strong/_VeryStrong otherwise.
pub fn label(name: &str, v: u8) -> String {
    let default = match name.chars().nth(1) { Some('V') => 4, Some('S') => 3, Some('M') => 2, Some('P') => 1, Some('A') => 5, _ => 0 };
    if v == default { return name.to_string(); }
    let suffix = match v { 1 => "Supporting", 2 => "Moderate", 3 => "Strong", 4 => "VeryStrong", _ => "StandAlone" };
    format!("{}_{}", name, suffix)
}

struct Crit { transcript: String, gene: String, pvs1: u8, pm4: u8, bp3: u8, pm1: u8, pvs1_label: String, ps1: u8, pm5: u8,
    pp3: u8, bp4: u8, consequence: String, consequence_added: String }

/// PriVA clears PS1 for a variant that is itself a confident pathogenic
/// ClinVar variant (CLNSIG holding 'pathogenic', two stars or more): here the
/// record's own ClinVar entry as clinvar-criteria matched it.
pub fn own_entry_clears_ps1(classification: &str, stars: &str) -> bool {
    let c = classification.to_ascii_lowercase();
    c.contains("pathogenic") && !c.contains("conflicting") && stars.parse::<u8>().map_or(false, |s| s >= 2)
}

pub fn run(a: Args) -> Res<()> {
    let keep: Option<HashSet<String>> = match &a.keep_ids { Some(p) => Some(read_ids(p)?), None => None };
    // PriVA's hub per record and transcript (the effect, the inheritance and penetrance)
    let hub = crate::hub::load_hub_table(&a.hub)?;
    // frequency, per record
    let mut freq: HashMap<String, Freq> = HashMap::new();
    let mut t = Tsv::open(&a.frequency)?;
    let c: Vec<usize> = ["variant_id", "gnomad_sv_status", "gnomad_sv_af", "gnomad_sv_an", "gnomad_sv_grpmax_af",
        "gnomad_sv_grpmax_an", "gnomad_sv_homozygotes"].iter().map(|n| t.col(n)).collect::<Res<Vec<_>>>()?;
    // since privasv 0.27.0: the record's size and notation, gnomAD's own
    // allele and STIX (pooled sets, else the single index); a table made
    // before has none of them, and then gnomAD-SV alone is read, as before
    let opt = |t: &Tsv, names: &[&str]| -> Vec<Option<usize>> { names.iter().map(|n| t.opt_col(n)).collect() };
    let rc = opt(&t, &["record_size", "record_notation"]);
    let oc = opt(&t, &crate::population::OWN_ALLELE_COLUMNS);
    let pc = opt(&t, &["stix_pooled_people", "stix_pooled_people_with_evidence", "stix_samples",
        "stix_samples_with_evidence"]);
    let mut sources: HashMap<&'static str, u64> = HashMap::new();
    while let Some(r) = t.row()? {
        let at = |i: Option<usize>| i.map_or("", |i| field(&r, i));
        let n = |i: Option<usize>| num(at(i));
        let gnomad_sv = Freq::alleles("gnomad_sv", field(&r, c[1]), num(field(&r, c[2])), num(field(&r, c[3])),
            num(field(&r, c[4])), num(field(&r, c[5])), num(field(&r, c[6])));
        let allele = oc[0].map(|_| Freq::alleles("gnomad_allele", at(oc[0]), n(oc[1]), n(oc[2]), n(oc[3]), n(oc[4]),
            n(oc[5])));
        let stix = match (n(pc[0]), n(pc[1])) {
            (Some(people), Some(with)) => Some((with, people)),
            _ => match (n(pc[2]), n(pc[3])) { (Some(people), Some(with)) => Some((with, people)), _ => None },
        };
        let size = at(rc[0]).parse::<i64>().ok();
        let chosen = choose_frequency(size, at(rc[1]), gnomad_sv, allele, stix);
        let assessed = !matches!(chosen.status.as_str(), "not_assessed" | "" | ".");
        *sources.entry(if assessed { chosen.source } else { "none" }).or_default() += 1;
        freq.insert(field(&r, c[0]).to_string(), chosen);
    }
    // criteria rows of the kept records
    let mut crit: HashMap<String, Vec<Crit>> = HashMap::new();
    for p in &a.criteria {
        let mut t = Tsv::open(p)?;
        let c: Vec<usize> = ["variant_id", "transcript_id", "gene_name", "pvs1", "pm4", "bp3", "pvs1_label"]
            .iter().map(|n| t.col(n)).collect::<Res<Vec<_>>>()?;
        // a criteria table made before 24 November 2026 has no pm1 column,
        // one made before 29 November no ps1 and pm5
        let pm1_col = t.opt_col("pm1");
        let (ps1_col, pm5_col) = (t.opt_col("ps1"), t.opt_col("pm5"));
        // and one made before 29 November (second set) no pp3 and bp4; one made
        // before privasv 0.29.0 no consequence terms ('.')
        let (pp3_col, bp4_col) = (t.opt_col("pp3"), t.opt_col("bp4"));
        let (cons_col, added_col) = (t.opt_col("consequence"), t.opt_col("consequence_added_by_projection"));
        while let Some(r) = t.row()? {
            let id = field(&r, c[0]).to_string();
            if keep.as_ref().map_or(false, |k| !k.contains(&id)) { continue; }
            let v = |i: usize| field(&r, c[i]).parse::<u8>().unwrap_or(0);
            let opt = |col: Option<usize>| col.map_or(0, |i| field(&r, i).parse().unwrap_or(0));
            crit.entry(id).or_default().push(Crit { transcript: field(&r, c[1]).into(), gene: field(&r, c[2]).into(),
                pvs1: v(3), pm4: v(4), bp3: v(5), pm1: opt(pm1_col),
                pvs1_label: field(&r, c[6]).into(),
                ps1: opt(ps1_col), pm5: opt(pm5_col), pp3: opt(pp3_col), bp4: opt(bp4_col),
                consequence: cons_col.map_or(".".into(), |i| field(&r, i).into()),
                consequence_added: added_col.map_or(".".into(), |i| field(&r, i).into()) });
        }
    }
    // ClinVar criteria per record: PS3, BS3, PP5, BP6, and whether the
    // record's own entry clears PS1
    let mut clinvar: HashMap<String, [u8; 4]> = HashMap::new();
    let mut clears_ps1: HashSet<String> = HashSet::new();
    if let Some(p) = &a.clinvar {
        let mut t = Tsv::open(p)?;
        let c: Vec<usize> = ["variant_id", "PS3", "BS3", "PP5", "BP6"].iter().map(|n| t.col(n)).collect::<Res<Vec<_>>>()?;
        let (class_col, stars_col) = (t.opt_col("clinvar_classification"), t.opt_col("clinvar_stars"));
        while let Some(r) = t.row()? {
            clinvar.insert(field(&r, c[0]).to_string(), std::array::from_fn(|i| field(&r, c[i + 1]).parse().unwrap_or(0)));
            if let (Some(k), Some(s)) = (class_col, stars_col) {
                if own_entry_clears_ps1(field(&r, k), field(&r, s)) {
                    clears_ps1.insert(field(&r, c[0]).to_string());
                }
            }
        }
    }
    // records seen in people with another established cause: hets, homs
    let mut other_cause: HashMap<String, (bool, bool)> = HashMap::new();
    if let Some(p) = &a.bp5 {
        let mut t = Tsv::open(p)?;
        let c: Vec<usize> = ["variant_id", "alt_disease_hets", "alt_disease_homs"].iter().map(|n| t.col(n))
            .collect::<Res<Vec<_>>>()?;
        while let Some(r) = t.row()? {
            other_cause.insert(field(&r, c[0]).to_string(), (flag(field(&r, c[1])), flag(field(&r, c[2]))));
        }
    }
    // the cohort's unaffected people per record: control_AC, control_nhomalt
    let mut controls: HashMap<String, (f64, f64)> = HashMap::new();
    if let Some(p) = &a.controls {
        let mut t = Tsv::open(p)?;
        let c: Vec<usize> = ["variant_id", "control_AC", "control_nhomalt"].iter().map(|n| t.col(n)).collect::<Res<Vec<_>>>()?;
        while let Some(r) = t.row()? {
            controls.insert(field(&r, c[0]).to_string(), (num(field(&r, c[1])).unwrap_or(0.0), num(field(&r, c[2])).unwrap_or(0.0)));
        }
    }
    // PriVA's co-segregation counts per record
    let mut segregation: HashMap<String, crate::pp1::Counts> = HashMap::new();
    if let Some(p) = &a.pp1 {
        let mut t = Tsv::open(p)?;
        let id = t.col("variant_id")?;
        let c: Vec<usize> = crate::pp1::COLUMNS.iter().map(|n| t.col(n)).collect::<Res<Vec<_>>>()?;
        while let Some(r) = t.row()? {
            let n = |i: usize| field(&r, c[i]).parse::<i64>().unwrap_or(0);
            segregation.insert(field(&r, id).to_string(), crate::pp1::Counts { affected: n(0), unaffected: n(1),
                affected_hom: n(2), unaffected_nonhom: n(3), male_affected: n(4), male_unaffected: n(5),
                female_affected: n(6), female_unaffected: n(7) });
        }
    }
    // (record, family, gene) -> patients in cis, in trans with a pathogenic variant of the gene
    let mut phase: HashMap<(String, String, String), (bool, bool)> = HashMap::new();
    if let Some(p) = &a.phase {
        let mut t = Tsv::open(p)?;
        let c: Vec<usize> = ["variant_id", "family", "gene_name", "in_cis_pathogenic", "in_trans_pathogenic"].iter()
            .map(|n| t.col(n)).collect::<Res<Vec<_>>>()
            .map_err(|e| format!("{} (a table of sv-phase 0.17.0 or later is needed)", e))?;
        while let Some(r) = t.row()? {
            let n = |i: usize| field(&r, c[i]).parse::<u64>().unwrap_or(0) > 0;
            phase.insert((field(&r, c[0]).to_string(), field(&r, c[1]).to_string(), field(&r, c[2]).to_string()),
                (n(3), n(4)));
        }
    }
    let mut e = Tsv::open(&a.evidence)?;
    let ec: Vec<usize> = ["variant_id", "family", "chrom_type", "proband_sex", "proband_zygosity", "father_status",
        "mother_status", "affected_noncarriers", "unaffected_carriers", "source"].iter().map(|n| e.col(n)).collect::<Res<Vec<_>>>()?;
    // Evidence files written before 29 November 2026 lack the homozygous count;
    // there the recessive-only comparison of affected members stays off.
    let (affected_carriers_col, affected_hom_col) =
        (e.col("affected_carriers")?, e.col("affected_hom_or_hemi_carriers").ok());
    // PriVA's copies for the ranking's one-copy penalty, passed on to sv-rank (privasv 0.21.0)
    let copy_cols: Vec<usize> = ["affected_two_copy_carriers", "affected_male_one_copy", "affected_female_one_copy"]
        .iter().map(|n| e.col(n).map_err(|x| format!("{} (an evidence table of privasv 0.21.0 or later is needed)", x)))
        .collect::<Res<Vec<_>>>()?;
    let mut out = create(&a.out)?;
    put_str(&mut out, &["variant_id", "family", "transcript_id", "gene_name", "inheritance", "source", "PVS1", "PM4",
        "BP3", "PM2", "BA1", "BS1", "BS2", "PS2", "PM6", "BS4", "criteria", "posterior", "class", "notes", "PS3", "BS3",
        "PP5", "BP6", "BP5", "proband_zygosity", "proband_sex", "chrom_type", "PM1", "PP1", "PM3", "BP2", "PS1", "PM5",
        "PP3", "BP4", "sv_effect", "variant_inheritance", "variant_penetrance", "variant_inheritance_basis",
        "affected_two_copy_carriers", "affected_male_one_copy", "affected_female_one_copy", "variant_condition_ids",
        "variant_condition_histories", "frequency_source", "consequence", "consequence_added_by_projection"])?;
    let mut tally: HashMap<String, u64> = HashMap::new();
    while let Some(r) = e.row()? {
        let id = field(&r, ec[0]).to_string();
        if keep.as_ref().map_or(false, |k| !k.contains(&id)) { continue; }
        let ct = field(&r, ec[2]);
        let f = freq.get(&id);
        let af_zero = f.map_or(true, |f| f.absent_or_unknown());
        let frequency_source = f.map_or("none", |f| if f.status == "not_assessed" { "none" } else { f.source });
        let family = field(&r, ec[1]).to_string();
        let (father, mother) = (field(&r, ec[5]), field(&r, ec[6]));
        let (ps2, pm6) = de_novo(ct, field(&r, ec[3]), field(&r, ec[4]), father, mother, af_zero);
        let rows = crit.get(&id);
        let blank = vec![Crit { transcript: ".".into(), gene: ".".into(), pvs1: 0, pm4: 0, bp3: 0, pm1: 0,
            pvs1_label: "no_criteria_row".into(), ps1: 0, pm5: 0, pp3: 0, bp4: 0, consequence: ".".into(),
            consequence_added: ".".into() }];
        let own_pathogenic = clears_ps1.contains(&id);
        let rows = rows.map(|v| v.as_slice()).unwrap_or(&blank);
        // one row per transcript: the record-level evidence above is given to each
        for cr in rows {
            let cells = hub.get(&(id.clone(), cr.transcript.clone()));
            let inh = &match cells {
                Some(c) => Inh::from_hub(&c.inheritance, &c.penetrance, c.scope_review)?,
                None => Inh::default(),
            };
            let (cis, trans) = phase.get(&(id.clone(), family.clone(), cr.gene.clone())).copied().unwrap_or((false, false));
            let (pm2, ba1, bs1, bs2, note) = match f {
                Some(f) => frequency_criteria(f, inh, ct, controls.get(&id).copied()),
                None => (0, 0, 0, 0, "record not in the frequency table".to_string()),
            };
            let affected_hom = affected_hom_col.map_or(0, |c| field(&r, c).parse().unwrap_or(0));
            let b4 = bs4(inh, ct, field(&r, affected_carriers_col).parse().unwrap_or(0), affected_hom,
                field(&r, ec[7]).parse().unwrap_or(0), field(&r, ec[8]).parse().unwrap_or(0));
            let [ps3, bs3, pp5, bp6] = clinvar.get(&id).copied().unwrap_or([0; 4]);
            let b5 = other_cause.get(&id).map_or(0, |(het, hom)| bp5(inh, *het, *hom));
            let pp1 = segregation.get(&id).map_or(0, |c| crate::pp1::pp1_strength(c, inh, ct));
            let (bp2, pm3) = bp2_pm3(inh, cis, trans, pm2);
            let ps1 = if own_pathogenic { 0 } else { cr.ps1 };
            // PriVA's pvs1_criteria sets PVS1 to 0 on a row whose effect is an exact gain of function
            // (is_exact_gof; user, 30 November 2026: "for variant effect only known to GOF, then do not give it PVS1")
            let exact_gof = match cells {
                Some(c) => is_exact_gof_effect(&c.sv_effect)?,
                None => false,
            };
            let pvs1 = if exact_gof { 0 } else { cr.pvs1 };
            let path = [pvs1, cr.pm4, pm2, ps2, pm6, ps3, pp5, cr.pm1, pp1, pm3, ps1, cr.pm5, cr.pp3];
            let ben = [cr.bp3, ba1, bs1, bs2, b4, bs3, bp6, b5, bp2, cr.bp4];
            let post = posterior(&path, &ben);
            let mut names = Vec::new();
            for (n, v) in [("PVS1", pvs1), ("PS1", ps1), ("PS2", ps2), ("PS3", ps3), ("PM1", cr.pm1), ("PM2", pm2),
                ("PM3", pm3), ("PM4", cr.pm4), ("PM5", cr.pm5), ("PM6", pm6), ("PP1", pp1), ("PP3", cr.pp3), ("PP5", pp5),
                ("BA1", ba1), ("BS1", bs1), ("BS2", bs2), ("BS3", bs3), ("BS4", b4), ("BP2", bp2), ("BP3", cr.bp3),
                ("BP4", cr.bp4), ("BP5", b5), ("BP6", bp6)] {
                if v > 0 { names.push(label(n, v)); }
            }
            let mut notes = vec![format!("PVS1 row: {}", cr.pvs1_label)];
            if exact_gof && cr.pvs1 > 0 {
                notes.push("PVS1 cleared: the hub calls the row a gain of function (PriVA's rule)".into());
            }
            if !note.is_empty() { notes.push(note); }
            if !inh.known {
                notes.push(match cells {
                    None => "no inheritance: no hub row for this record and transcript".to_string(),
                    Some(c) if !c.known => format!("no inheritance: the gene is not in PriVA's condition cache (hub: {})",
                        c.inheritance_basis),
                    Some(c) => format!("no inheritance for this record and gene (hub: {})", c.inheritance_basis),
                });
            }
            if own_pathogenic && cr.ps1 > 0 {
                notes.push("PS1 cleared: the record is itself a pathogenic ClinVar entry with two stars or more".into());
            }
            let row = vec![id.clone(), family.clone(), cr.transcript.clone(), cr.gene.clone(), inh.modes(),
                field(&r, ec[9]).to_string(), pvs1.to_string(), cr.pm4.to_string(), cr.bp3.to_string(), pm2.to_string(),
                ba1.to_string(), bs1.to_string(), bs2.to_string(), ps2.to_string(), pm6.to_string(), b4.to_string(),
                if names.is_empty() { ".".into() } else { names.join(";") }, format!("{:.4}", post), class(post).into(), notes.join("; "),
                ps3.to_string(), bs3.to_string(), pp5.to_string(), bp6.to_string(), b5.to_string(),
                field(&r, ec[4]).to_string(), field(&r, ec[3]).to_string(), ct.to_string(), cr.pm1.to_string(),
                pp1.to_string(), pm3.to_string(), bp2.to_string(), ps1.to_string(), cr.pm5.to_string(),
                cr.pp3.to_string(), cr.bp4.to_string(),
                cells.map_or(".".to_string(), |c| c.sv_effect.clone()),
                cells.map_or(String::new(), |c| c.inheritance.clone()),
                cells.map_or(String::new(), |c| c.penetrance.clone()),
                cells.map_or(".".to_string(), |c| c.inheritance_basis.clone()),
                field(&r, copy_cols[0]).to_string(), field(&r, copy_cols[1]).to_string(),
                field(&r, copy_cols[2]).to_string(),
                // the conditions that decided the row, for review (user, 30 November 2026)
                cells.map_or(".".to_string(), |c| or_dot(&c.condition_ids)),
                cells.map_or(".".to_string(), |c| or_dot(&c.condition_histories)),
                frequency_source.to_string(),
                // Nirvana's and the projection's terms of the transcript (acmg-criteria, privasv 0.29.0)
                cr.consequence.clone(), cr.consequence_added.clone()];
            *tally.entry(format!("class:{}", class(post))).or_default() += 1;
            *tally.entry("rows_with_an_inheritance".into()).or_default() += inh.known as u64;
            *tally.entry("rows_with_pvs1_cleared_as_gain_of_function".into()).or_default() += (exact_gof && cr.pvs1 > 0) as u64;
            for (name, at) in [("PS2", 13), ("PM6", 14), ("BS2", 12), ("BS4", 15), ("PM1", 28), ("PP1", 29), ("PM3", 30), ("BP2", 31),
                ("PS1", 32), ("PM5", 33), ("PP3", 34), ("BP4", 35)] {
                *tally.entry(format!("rows_with:{}", name)).or_default() += (row[at] != "0") as u64;
            }
            put(&mut out, &row)?;
        }
    }
    out.flush().map_err(|e| e.to_string())?;
    let mut v: Vec<_> = tally.into_iter().map(|(k, n)| (k, n.to_string())).collect();
    v.sort();
    v.insert(0, ("records_with_criteria_rows".into(), crit.len().to_string()));
    v.insert(1, ("hub_rows_read".into(), hub.len().to_string()));
    v.insert(2, ("clinvar_table_given".into(), if a.clinvar.is_some() { "yes" } else { "no" }.to_string()));
    v.insert(3, ("bp5_table_given".into(), if a.bp5.is_some() { "yes" } else { "no" }.to_string()));
    let given = |x: &Option<String>| if x.is_some() { "yes" } else { "no" }.to_string();
    v.insert(4, ("controls_table_given".into(), given(&a.controls)));
    v.insert(5, ("pp1_table_given".into(), given(&a.pp1)));
    v.insert(6, ("phase_table_given".into(), given(&a.phase)));
    let mut by_source: Vec<_> = sources.into_iter().collect();
    by_source.sort();
    for (s, n) in by_source {
        v.push((format!("records_by_frequency_source:{}", s), n.to_string()));
    }
    write_counts(&a.counts, &v)
}

#[cfg(test)]
mod ps1_tests {
    use super::*;

    #[test]
    fn own_clinvar_entry_clears_ps1() {
        assert!(own_entry_clears_ps1("Pathogenic", "2"));
        assert!(own_entry_clears_ps1("Likely pathogenic", "3"));
        assert!(own_entry_clears_ps1("pathogenic/likely pathogenic", "2"));
        assert!(!own_entry_clears_ps1("Pathogenic", "1"));
        assert!(!own_entry_clears_ps1("Conflicting classifications of pathogenicity", "2"));
        assert!(!own_entry_clears_ps1("Benign", "4"));
        assert!(!own_entry_clears_ps1(".", "."));
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn pvs1_cleared_only_on_gain_of_function() {
        // PriVA sets PVS1 to 0 on an exact gain of function; no SV effect is one, so every SV row keeps its PVS1
        for w in ["LoF", "in_frame_lengthening", "unknown", ".", "GoF"] {
            assert!(!super::is_exact_gof_effect(w).unwrap(), "{}", w);
        }
    }

    use super::*;
    #[test]
    fn scoring_matches_priva_examples() {
        // PriVA examples (acmg_scoring.py, checked by the review)
        // PS1 (strong) and PM5 (moderate) count as any strong and moderate criterion
        assert_eq!(posterior(&[3, 2], &[]), posterior(&[3, 0, 2], &[]));
        assert_eq!(posterior(&[4, 2], &[]), 0.9749);
        assert_eq!(posterior(&[4, 1], &[]), 0.9878);
        assert_eq!(posterior(&[3, 2], &[]), 0.8999);
        assert_eq!(posterior(&[], &[1]), 0.0507);
        assert_eq!(posterior(&[], &[3]), 0.0059);
        assert_eq!(posterior(&[], &[3, 3]), 0.0003);
        assert_eq!(posterior(&[4], &[3]), 0.6752);
        assert_eq!(class(0.9749), "Likely pathogenic");
        assert_eq!(class(0.0507), "Uncertain significance");
        assert_eq!(class(0.0003), "Benign");
        assert_eq!(label("PM2", 1), "PM2_Supporting");
        assert_eq!(label("PM2", 2), "PM2");
        assert_eq!(label("BS4", 1), "BS4_Supporting");
    }

    #[test]
    fn bs4_compares_affected_members_as_the_user_decided() {
        let recessive = Inh { recessive: true, mendelian: true, ..Default::default() };
        let both = Inh { recessive: true, dominant: true, mendelian: true, ..Default::default() };
        let none = Inh::default();
        // An affected member without a copy: any inheritance, any chromosome.
        assert_eq!(bs4(&none, "X", 1, 0, 1, 0), 3);
        assert_eq!(bs4(&recessive, "AUTOSOMAL", 1, 0, 1, 0), 3);
        // Homozygous against one copy: recessive-only genes, autosomes.
        assert_eq!(bs4(&recessive, "AUTOSOMAL", 2, 1, 0, 0), 3);
        assert_eq!(bs4(&both, "AUTOSOMAL", 2, 1, 0, 0), 0);
        assert_eq!(bs4(&recessive, "X", 2, 1, 0, 0), 0);
        // One copy in both affected members gives nothing.
        assert_eq!(bs4(&recessive, "AUTOSOMAL", 2, 0, 0, 0), 0);
        // An unaffected carrier of a dominant-only gene: supporting.
        let dominant = Inh { dominant: true, mendelian: true, ..Default::default() };
        assert_eq!(bs4(&dominant, "AUTOSOMAL", 1, 0, 0, 1), 1);
    }
    #[test]
    fn binomial_tails() {
        assert!((upper(1, 10, 0.1) - (1.0 - 0.9f64.powi(10))).abs() < 1e-12);
        assert!((lower(0, 10, 0.1) - 0.9f64.powi(10)).abs() < 1e-12);
        assert!(tlow(Some(0.0), Some(100000.0), 1e-4, 0.01).unwrap());
        assert!(!tlow(Some(0.0), Some(1000.0), 1e-4, 0.01).unwrap());
        assert!(tup(Some(0.2), Some(10000.0), 0.05, 0.01).unwrap());
        assert!(tup(None, Some(1.0), 0.05, 0.01).is_none());
    }
    #[test]
    fn exact_tails_match_scipy() {
        // (upper?, k, n, p, scipy's value): binom.sf(k - 1, n, p) or binom.cdf(k, n, p)
        let cases: [(bool, u64, u64, f64, f64); 18] = [
            (true, 250, 50000, 0.05, 1.0), (true, 2600, 50000, 0.05, 0.021070081571607648), (true, 500, 100000, 0.05, 1.0),
            (true, 60, 120000, 0.05, 1.0), (true, 30, 100000, 0.0001, 2.505077167296915e-07), (true, 7, 50000, 0.0001, 0.2378092252164098),
            (true, 12000, 100000, 0.05, 0.0), (true, 1, 10, 0.1, 0.6513215599000001), (true, 3, 2000, 0.001, 0.3233235612384794),
            (true, 60, 1000, 0.05, 0.08673217838486141), (false, 2400, 50000, 0.05, 0.020102001377658406),
            (false, 3, 100000, 0.0001, 0.010333402489842509), (false, 1500, 100000, 0.05, 0.0),
            (false, 40, 100000, 0.0001, 0.9999999999998231), (false, 0, 120000, 0.0001, 6.1405266860137706e-06),
            (false, 5000, 100000, 0.05, 0.5037624048046629), (false, 2, 1000, 0.01, 0.00267943199379151), (true, 950, 1000, 0.95, 0.5375290408014255),
        ];
        for (is_upper, k, n, p, want) in cases {
            let got = if is_upper { upper(k, n, p) } else { lower(k, n, p) };
            assert!((got - want).abs() < 1e-9 || (want > 0.0 && ((got - want) / want).abs() < 1e-6),
                "{} k={} n={} p={}: {} against {}", if is_upper { "upper" } else { "lower" }, k, n, p, got, want);
            assert!((0.0..=1.0).contains(&got));
        }
        assert_eq!(lower(50000, 50000, 0.5), 1.0);
    }
    #[test]
    fn large_allele_numbers_do_not_make_rare_variants_common() {
        // 0.5% of 100,000 alleles is far below 5%: no BA1; the naive sum gave 0 here
        assert_eq!(tup(Some(0.005), Some(100000.0), 0.05, 0.01), Some(false));
        assert_eq!(tup(Some(0.10), Some(100000.0), 0.05, 0.01), Some(true));
        // 0.5% of 100,000 is far above 1e-4: not rare; the naive sum gave 0 here
        assert_eq!(tlow(Some(0.005), Some(100000.0), 1e-4, 0.01), Some(false));
        assert_eq!(tlow(Some(1e-6), Some(100000.0), 1e-4, 0.01), Some(true));
        let dominant = Inh { dominant: true, mendelian: true, known: true, ..Default::default() };
        let seen = Freq::alleles("gnomad_sv", "matched", Some(0.005), Some(100000.0), Some(0.006), Some(50000.0), Some(0.0));
        let (pm2, ba1, bs1, bs2, _) = frequency_criteria(&seen, &dominant, "AUTOSOMAL", None);
        assert_eq!((pm2, ba1, bs1, bs2), (0, 0, 3, 3));
        let rare = Freq::alleles("gnomad_sv", "matched", Some(1e-5), Some(100000.0), Some(2e-5), Some(50000.0), Some(0.0));
        let (pm2, ba1, bs1, _, _) = frequency_criteria(&rare, &dominant, "AUTOSOMAL", None);
        assert_eq!((pm2, ba1, bs1), (1, 0, 0));
    }
    #[test]
    fn de_novo_rules() {
        assert_eq!(de_novo("AUTOSOMAL", "2", "het", "non_carrier", "non_carrier", true), (3, 0));
        assert_eq!(de_novo("AUTOSOMAL", "2", "het", "non_carrier", "not_sequenced", true), (0, 2));
        assert_eq!(de_novo("AUTOSOMAL", "2", "het", "non_carrier", "not_sequenced", false), (0, 0));
        assert_eq!(de_novo("AUTOSOMAL", "2", "het", "carrier", "non_carrier", true), (0, 0));
        assert_eq!(de_novo("X", "1", "hom_or_hemi", "not_sequenced", "non_carrier", true), (3, 0));
        assert_eq!(de_novo("AUTOSOMAL", "2", "reference", "non_carrier", "non_carrier", true), (0, 0));
    }
    #[test]
    fn controls_phase_rules() {
        // a record gnomAD-SV holds at a frequency that is not rare, in a dominant gene: one control carrier gives BS2
        let dominant = Inh { dominant: true, mendelian: true, known: true, ..Default::default() };
        let seen = Freq::alleles("gnomad_sv", "matched", Some(0.00002), Some(100000.0), Some(0.0006), Some(50000.0), Some(0.0));
        let (pm2, _, _, bs2, _) = frequency_criteria(&seen, &dominant, "AUTOSOMAL", None);
        assert_eq!((pm2, bs2), (0, 0));
        assert_eq!(frequency_criteria(&seen, &dominant, "AUTOSOMAL", Some((1.0, 0.0))).3, 3);
        // a recessive gene needs a homozygous control
        let recessive = Inh { recessive: true, mendelian: true, known: true, ..Default::default() };
        assert_eq!(frequency_criteria(&seen, &recessive, "AUTOSOMAL", Some((3.0, 0.0))).3, 0);
        assert_eq!(frequency_criteria(&seen, &recessive, "AUTOSOMAL", Some((3.0, 2.0))).3, 3);
        // PM2 met (absent from gnomAD-SV): no BS2, whatever the controls
        let absent = Freq::alleles("gnomad_sv", "no_match", None, None, None, None, None);
        assert_eq!(frequency_criteria(&absent, &dominant, "AUTOSOMAL", Some((5.0, 2.0))).3, 0);
        // BP2 and PM3
        assert_eq!(bp2_pm3(&recessive, false, true, 2), (0, 2));
        assert_eq!(bp2_pm3(&recessive, false, true, 0), (0, 0));
        assert_eq!(bp2_pm3(&recessive, true, false, 2), (1, 0));
        assert_eq!(bp2_pm3(&dominant, false, true, 2), (1, 0));
        assert_eq!(bp2_pm3(&dominant, true, false, 2), (0, 0));
        assert_eq!(bp2_pm3(&Inh::default(), true, true, 2), (0, 0));
    }
    #[test]
    fn frequency_rules() {
        let inh = Inh { dominant: true, mendelian: true, known: true, ..Default::default() };
        let absent = Freq::alleles("gnomad_sv", "no_match", None, None, None, None, None);
        assert_eq!(frequency_criteria(&absent, &inh, "AUTOSOMAL", None).0, 2);
        let common = Freq::alleles("gnomad_sv", "matched", Some(0.08), Some(100000.0), Some(0.1), Some(20000.0), Some(400.0));
        let (pm2, ba1, bs1, _, _) = frequency_criteria(&common, &inh, "AUTOSOMAL", None);
        assert_eq!((pm2, ba1, bs1), (0, 5, 3));
        let na = Freq::alleles("gnomad_sv", "not_assessed", None, None, None, None, None);
        assert_eq!(frequency_criteria(&na, &inh, "AUTOSOMAL", None).0, 0);
    }
    #[test]
    fn frequency_source_by_size_and_notation() {
        let sv = || Freq::alleles("gnomad_sv", "matched", Some(0.02), Some(100000.0), None, None, Some(30.0));
        let own = |status: &str| Some(Freq::alleles("gnomad_allele", status, Some(0.03), Some(150000.0), None, None,
            Some(5.0)));
        let stix = Some((40.0, 3600.0));
        // 50 bases and over, symbolic, breakend, unknown size: STIX first, then gnomAD-SV
        for (size, notation) in [(Some(50), "written_out"), (Some(20), "symbolic"), (None, "breakend"),
            (None, "written_out")] {
            let f = choose_frequency(size, notation, sv(), own("matched"), stix);
            assert!(f.people && f.source == "stix" && f.an == Some(3600.0), "{:?} {}", size, notation);
            // with STIX, the homozygote count stays gnomAD-SV's
            assert_eq!((f.hom, f.hom_an), (Some(30.0), Some(100000.0)));
            assert_eq!(choose_frequency(size, notation, sv(), own("matched"), None).source, "gnomad_sv");
        }
        // under 50 bases: gnomAD's own allele first, STIX where gnomAD has no site
        assert_eq!(choose_frequency(Some(49), "written_out", sv(), own("matched"), stix).source, "gnomad_allele");
        assert_eq!(choose_frequency(Some(49), "written_out", sv(), own("matched_filtered_only"), stix).source,
            "gnomad_allele");
        assert_eq!(choose_frequency(Some(30), "written_out", sv(), own("no_match"), stix).source, "stix");
        let absent = choose_frequency(Some(30), "written_out", sv(), own("no_match"), None);
        assert_eq!((absent.source, absent.status.as_str()), ("gnomad_allele", "no_match"));
        assert_eq!(choose_frequency(Some(30), "written_out", sv(), own("not_assessed"), None).source, "gnomad_sv");
        // STIX with nobody assessed does not count
        assert_eq!(choose_frequency(Some(500), "written_out", sv(), None, Some((0.0, 0.0))).source, "gnomad_sv");
    }
    #[test]
    fn stix_people_tests() {
        let dominant = Inh { dominant: true, mendelian: true, known: true, ..Default::default() };
        let sv = || Freq::alleles("gnomad_sv", "not_assessed", None, None, None, None, None);
        let stix = |k: f64| choose_frequency(Some(500), "symbolic", sv(), None, Some((k, 3612.0)));
        // nobody with evidence: absent, PM2 at moderate; and absent for PS2 and PM6
        assert_eq!(frequency_criteria(&stix(0.0), &dominant, "AUTOSOMAL", None).0, 2);
        assert!(stix(0.0).absent_or_unknown() && !stix(1.0).absent_or_unknown());
        // one person of 3,612 cannot show a share below 0.02% (expected 0.72): no PM2
        assert_eq!(frequency_criteria(&stix(1.0), &dominant, "AUTOSOMAL", None).0, 0);
        // BA1: tested against 9.75% of people; 9% of people is 4.6% of alleles
        assert_eq!(frequency_criteria(&stix(325.0), &dominant, "AUTOSOMAL", None).1, 0);
        assert_eq!(frequency_criteria(&stix(500.0), &dominant, "AUTOSOMAL", None).1, 5);
        // BS1 on 0.02% of people: 3 people is within chance, 10 is not
        assert_eq!(frequency_criteria(&stix(3.0), &dominant, "AUTOSOMAL", None).2, 0);
        assert_eq!(frequency_criteria(&stix(10.0), &dominant, "AUTOSOMAL", None).2, 3);
        // BS2 on people with evidence: more than 10 (penetrance not complete)
        let y = Inh { y_linked: true, mendelian: true, known: true, ..Default::default() };
        let bs2 = |k: f64| frequency_criteria(&stix(k), &y, "Y", None).3;
        assert_eq!((bs2(10.0), bs2(11.0)), (0, 3));
    }
}
