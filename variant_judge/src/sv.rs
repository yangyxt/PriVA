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
//!   - PP1, BP2 and PM3 need inputs not built yet and stay 0.
//! Since 24 November 2026 (user, 23 November):
//!   PS3, BS3, PP5, BP6  from the ClinVar entries that match the record
//!                       (--clinvar, the table of clinvar-criteria)
//!   BP5                 PriVA's rule on records also seen in people with
//!                       another established cause (--bp5, a table with
//!                       variant_id, alt_disease_hets, alt_disease_homs);
//!                       without the table BP5 stays 0, as in PriVA
//! and the row carries what the ranking step needs: the proband's
//! zygosity, sex and the chromosome type.
//! Inheritance comes from PriVA's condition cache, summed per gene.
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
    /// Gene inheritance table (gene_name and PriVA's condition flags)
    #[arg(long)]
    pub inheritance: Option<String>,
    /// Table of clinvar-criteria (variant_id, PS3, BS3, PP5, BP6)
    #[arg(long)]
    pub clinvar: Option<String>,
    /// Records seen in people with another established cause: variant_id,
    /// alt_disease_hets and alt_disease_homs (yes or no)
    #[arg(long)]
    pub bp5: Option<String>,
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

// ---- inheritance flags (PriVA's condition masks, per gene) ----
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

pub fn load_inheritance(path: &str) -> Res<HashMap<String, Inh>> {
    let mut t = Tsv::open(path)?;
    let names = ["has_dominant", "has_recessive", "has_x_linked_recessive", "has_x_linked_dominant",
        "has_y_linked", "has_mitochondrial", "has_mendelian", "has_non_monogenic", "has_non_mendelian",
        "has_incomplete_penetrance", "has_complete_penetrance", "scope_review_required"];
    let gi = t.col("gene_name")?;
    let ix: Vec<usize> = names.iter().map(|n| t.col(n)).collect::<Res<Vec<_>>>()?;
    let mut m = HashMap::new();
    while let Some(r) = t.row()? {
        let f = |i: usize| flag(field(&r, ix[i]));
        m.insert(field(&r, gi).to_string(), Inh {
            dominant: f(0), recessive: f(1), xlr: f(2), xld: f(3), y_linked: f(4), mito: f(5), mendelian: f(6),
            non_monogenic: f(7), non_mendelian: f(8), incomplete: f(9), complete: f(10), scope_review: f(11), known: true,
        });
    }
    Ok(m)
}

// ---- frequency criteria (record level) ----
pub struct Freq { pub status: String, pub af: Option<f64>, pub an: Option<f64>, pub grp_af: Option<f64>, pub grp_an: Option<f64>, pub hom: Option<f64> }

fn num(s: &str) -> Option<f64> { if s.is_empty() || s == "." { None } else { s.parse().ok() } }

/// PM2, BA1, BS1, BS2 by PriVA's rules on gnomAD-SV (values 0-5) and
/// a note.
pub fn frequency_criteria(f: &Freq, inh: &Inh, ct: &str) -> (u8, u8, u8, u8, String) {
    let t = 1e-4;
    let mut notes = Vec::new();
    let assessed = matches!(f.status.as_str(), "matched" | "matched_filtered_only" | "no_match");
    if !assessed {
        notes.push("frequency not assessed: no PM2, BA1, BS1, BS2");
        return (0, 0, 0, 0, notes.join("; "));
    }
    let absent = f.status == "no_match";
    let (af, an, gaf, gan) = if absent { (Some(0.0), None, None, None) } else { (f.af, f.an, f.grp_af, f.grp_an) };
    // PM2
    let a_test = |thr: f64| -> bool {
        if af.is_none() && gaf.is_none() { return true; }
        let rare = tlow(af, an, thr, 0.01).unwrap_or(false);
        let veto = gan.map_or(false, |n| n >= 1.0 / thr) && gaf.map_or(false, |x| x > thr);
        rare && !veto
    };
    let rare_mode = a_test(t) && (inh.dominant || !inh.recessive);
    let supporting = rare_mode;
    let gnomad_absent = af.map_or(true, |x| x <= 1e-7);
    let mut pm2: u8 = if gnomad_absent { 2 } else if supporting { 1 } else { 0 };
    // BA1
    let ba1 = match tup(gaf, gan, 0.05, 0.01) { Some(b) => b, None => af.map_or(false, |x| x > 0.05) };
    // BS1, route 1 (disease incidence)
    let common = match (tup(gaf, gan, t, 0.005), tup(af, an, t, 0.005)) {
        (None, None) => af.map_or(false, |x| x > t),
        (x, y) => x.unwrap_or(false) || y.unwrap_or(false),
    };
    let rec_hom = match (an, f.hom) {
        (Some(an), Some(x)) if an >= 2.0 => {
            let n = (an / 2.0) as u64;
            let x = x.max(0.0) as u64;
            let p = if x == 0 { 1.0 } else { upper(x, n, t) };
            n > 0 && (x as f64 / n as f64) > t && p <= 0.005
        }
        _ => false,
    };
    let floor = gaf.map_or(false, |x| x > t) || af.map_or(false, |x| x > t);
    let gs = inh.g_scope();
    let bs1 = match ct {
        "AUTOSOMAL" => (inh.dominant && common && gs && floor) || (inh.recessive && rec_hom && gs && floor),
        "Y" => inh.y_linked && common && gs && floor,
        _ => false,
    };
    if bs1 && pm2 > 0 {
        pm2 = 0;
        notes.push("PM2 withdrawn by BS1 (disease incidence)");
    }
    // BS2
    let complete = inh.complete;
    let carriers = match (af, an) { (Some(af), Some(an)) => af * an > if complete { 3.0 } else { 10.0 }, _ => false };
    let hom_min = an.map_or(f64::INFINITY, |an| an / 2.0 * if complete { 9e-8 } else { 1e-6 });
    let hom_hemi = f.hom.map_or(false, |h| h > hom_min && h > 0.0);
    let single_copy = (ct == "AUTOSOMAL" && inh.dominant && !inh.recessive) || (ct == "Y" && inh.y_linked);
    let bs2 = gs && pm2 == 0 && ((inh.recessive && hom_hemi) || (single_copy && (carriers || hom_hemi)));
    if !inh.known {
        notes.push("gene has no inheritance in PriVA's condition cache: gates closed");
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

pub fn bs4(inh: &Inh, ct: &str, proband_zyg: &str, affected_noncarriers: u64, unaffected_carriers: u64) -> u8 {
    if !inh.g() || ct != "AUTOSOMAL" { return 0; }
    let rec_like = inh.recessive || inh.xlr;
    let dom_aa = inh.dominant_like() && !rec_like;
    let dom_au = inh.dominant_like() && !inh.recessive;
    let mut v = 0;
    if affected_noncarriers > 0 && (proband_zyg == "hom_or_hemi" || dom_aa) { v = 3; }
    if v == 0 && unaffected_carriers > 0 && dom_au { v = 1; }
    v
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

struct Crit { transcript: String, gene: String, pvs1: u8, pm4: u8, bp3: u8, pvs1_label: String }

pub fn run(a: Args) -> Res<()> {
    let keep: Option<HashSet<String>> = match &a.keep_ids { Some(p) => Some(read_ids(p)?), None => None };
    let inh_map = match &a.inheritance { Some(p) => load_inheritance(p)?, None => HashMap::new() };
    // frequency, per record
    let mut freq: HashMap<String, Freq> = HashMap::new();
    let mut t = Tsv::open(&a.frequency)?;
    let c: Vec<usize> = ["variant_id", "gnomad_sv_status", "gnomad_sv_af", "gnomad_sv_an", "gnomad_sv_grpmax_af",
        "gnomad_sv_grpmax_an", "gnomad_sv_homozygotes"].iter().map(|n| t.col(n)).collect::<Res<Vec<_>>>()?;
    while let Some(r) = t.row()? {
        freq.insert(field(&r, c[0]).to_string(), Freq { status: field(&r, c[1]).into(), af: num(field(&r, c[2])),
            an: num(field(&r, c[3])), grp_af: num(field(&r, c[4])), grp_an: num(field(&r, c[5])), hom: num(field(&r, c[6])) });
    }
    // criteria rows of the kept records
    let mut crit: HashMap<String, Vec<Crit>> = HashMap::new();
    for p in &a.criteria {
        let mut t = Tsv::open(p)?;
        let c: Vec<usize> = ["variant_id", "transcript_id", "gene_name", "pvs1", "pm4", "bp3", "pvs1_label"]
            .iter().map(|n| t.col(n)).collect::<Res<Vec<_>>>()?;
        while let Some(r) = t.row()? {
            let id = field(&r, c[0]).to_string();
            if keep.as_ref().map_or(false, |k| !k.contains(&id)) { continue; }
            let v = |i: usize| field(&r, c[i]).parse::<u8>().unwrap_or(0);
            crit.entry(id).or_default().push(Crit { transcript: field(&r, c[1]).into(), gene: field(&r, c[2]).into(),
                pvs1: v(3), pm4: v(4), bp3: v(5), pvs1_label: field(&r, c[6]).into() });
        }
    }
    // ClinVar criteria per record: PS3, BS3, PP5, BP6
    let mut clinvar: HashMap<String, [u8; 4]> = HashMap::new();
    if let Some(p) = &a.clinvar {
        let mut t = Tsv::open(p)?;
        let c: Vec<usize> = ["variant_id", "PS3", "BS3", "PP5", "BP6"].iter().map(|n| t.col(n)).collect::<Res<Vec<_>>>()?;
        while let Some(r) = t.row()? {
            clinvar.insert(field(&r, c[0]).to_string(), std::array::from_fn(|i| field(&r, c[i + 1]).parse().unwrap_or(0)));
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
    let mut e = Tsv::open(&a.evidence)?;
    let ec: Vec<usize> = ["variant_id", "family", "chrom_type", "proband_sex", "proband_zygosity", "father_status",
        "mother_status", "affected_noncarriers", "unaffected_carriers", "source"].iter().map(|n| e.col(n)).collect::<Res<Vec<_>>>()?;
    let mut out = create(&a.out)?;
    put_str(&mut out, &["variant_id", "family", "transcript_id", "gene_name", "inheritance", "source", "PVS1", "PM4",
        "BP3", "PM2", "BA1", "BS1", "BS2", "PS2", "PM6", "BS4", "criteria", "posterior", "class", "notes", "PS3", "BS3",
        "PP5", "BP6", "BP5", "proband_zygosity", "proband_sex", "chrom_type"])?;
    let mut tally: HashMap<String, u64> = HashMap::new();
    let none = Inh::default();
    while let Some(r) = e.row()? {
        let id = field(&r, ec[0]).to_string();
        if keep.as_ref().map_or(false, |k| !k.contains(&id)) { continue; }
        let ct = field(&r, ec[2]);
        let f = freq.get(&id);
        let af_zero = f.map_or(true, |f| f.status != "matched" || f.af.map_or(true, |x| x == 0.0));
        let (ps2, pm6) = de_novo(ct, field(&r, ec[3]), field(&r, ec[4]), field(&r, ec[5]), field(&r, ec[6]), af_zero);
        let rows = crit.get(&id);
        let blank = vec![Crit { transcript: ".".into(), gene: ".".into(), pvs1: 0, pm4: 0, bp3: 0, pvs1_label: "no_criteria_row".into() }];
        let rows = rows.map(|v| v.as_slice()).unwrap_or(&blank);
        let mut best: Option<(f64, Vec<String>)> = None;
        for cr in rows {
            let inh = inh_map.get(&cr.gene).unwrap_or(&none);
            let (pm2, ba1, bs1, bs2, note) = match f {
                Some(f) => frequency_criteria(f, inh, ct),
                None => (0, 0, 0, 0, "record not in the frequency table".to_string()),
            };
            let b4 = bs4(inh, ct, field(&r, ec[4]), field(&r, ec[7]).parse().unwrap_or(0), field(&r, ec[8]).parse().unwrap_or(0));
            let [ps3, bs3, pp5, bp6] = clinvar.get(&id).copied().unwrap_or([0; 4]);
            let b5 = other_cause.get(&id).map_or(0, |(het, hom)| bp5(inh, *het, *hom));
            let path = [cr.pvs1, cr.pm4, pm2, ps2, pm6, ps3, pp5];
            let ben = [cr.bp3, ba1, bs1, bs2, b4, bs3, bp6, b5];
            let post = posterior(&path, &ben);
            let mut names = Vec::new();
            for (n, v) in [("PVS1", cr.pvs1), ("PS2", ps2), ("PS3", ps3), ("PM2", pm2), ("PM4", cr.pm4), ("PM6", pm6),
                ("PP5", pp5), ("BA1", ba1), ("BS1", bs1), ("BS2", bs2), ("BS3", bs3), ("BS4", b4), ("BP3", cr.bp3),
                ("BP5", b5), ("BP6", bp6)] {
                if v > 0 { names.push(label(n, v)); }
            }
            let mut notes = vec![format!("PVS1 row: {}", cr.pvs1_label)];
            if !note.is_empty() { notes.push(note); }
            if !inh.known { notes.push("no inheritance known for the gene".into()); }
            let row = vec![id.clone(), field(&r, ec[1]).to_string(), cr.transcript.clone(), cr.gene.clone(), inh.modes(),
                field(&r, ec[9]).to_string(), cr.pvs1.to_string(), cr.pm4.to_string(), cr.bp3.to_string(), pm2.to_string(),
                ba1.to_string(), bs1.to_string(), bs2.to_string(), ps2.to_string(), pm6.to_string(), b4.to_string(),
                if names.is_empty() { ".".into() } else { names.join(";") }, format!("{:.4}", post), class(post).into(), notes.join("; "),
                ps3.to_string(), bs3.to_string(), pp5.to_string(), bp6.to_string(), b5.to_string(),
                field(&r, ec[4]).to_string(), field(&r, ec[3]).to_string(), ct.to_string()];
            if best.as_ref().map_or(true, |(b, _)| post > *b) {
                best = Some((post, row));
            }
        }
        if let Some((post, row)) = best {
            *tally.entry(format!("class:{}", class(post))).or_default() += 1;
            put(&mut out, &row)?;
        }
    }
    out.flush().map_err(|e| e.to_string())?;
    let mut v: Vec<_> = tally.into_iter().map(|(k, n)| (k, n.to_string())).collect();
    v.sort();
    v.insert(0, ("records_with_criteria_rows".into(), crit.len().to_string()));
    v.insert(1, ("genes_with_inheritance".into(), inh_map.len().to_string()));
    v.insert(2, ("clinvar_table_given".into(), if a.clinvar.is_some() { "yes" } else { "no" }.to_string()));
    v.insert(3, ("bp5_table_given".into(), if a.bp5.is_some() { "yes" } else { "no" }.to_string()));
    write_counts(&a.counts, &v)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn scoring_matches_priva_examples() {
        // PriVA examples (acmg_scoring.py, checked by the review)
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
        let seen = Freq { status: "matched".into(), af: Some(0.005), an: Some(100000.0), grp_af: Some(0.006), grp_an: Some(50000.0), hom: Some(0.0) };
        let (pm2, ba1, bs1, bs2, _) = frequency_criteria(&seen, &dominant, "AUTOSOMAL");
        assert_eq!((pm2, ba1, bs1, bs2), (0, 0, 3, 3));
        let rare = Freq { status: "matched".into(), af: Some(1e-5), an: Some(100000.0), grp_af: Some(2e-5), grp_an: Some(50000.0), hom: Some(0.0) };
        let (pm2, ba1, bs1, _, _) = frequency_criteria(&rare, &dominant, "AUTOSOMAL");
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
    fn frequency_rules() {
        let inh = Inh { dominant: true, mendelian: true, known: true, ..Default::default() };
        let absent = Freq { status: "no_match".into(), af: None, an: None, grp_af: None, grp_an: None, hom: None };
        assert_eq!(frequency_criteria(&absent, &inh, "AUTOSOMAL").0, 2);
        let common = Freq { status: "matched".into(), af: Some(0.08), an: Some(100000.0), grp_af: Some(0.1), grp_an: Some(20000.0), hom: Some(400.0) };
        let (pm2, ba1, bs1, _, _) = frequency_criteria(&common, &inh, "AUTOSOMAL");
        assert_eq!((pm2, ba1, bs1), (0, 5, 3));
        let na = Freq { status: "not_assessed".into(), af: None, an: None, grp_af: None, grp_an: None, hom: None };
        assert_eq!(frequency_criteria(&na, &inh, "AUTOSOMAL").0, 0);
    }
}
