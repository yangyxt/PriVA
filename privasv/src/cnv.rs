//! Step 6 for CNV records: points and class by the 2020 ACMG/ClinGen CNV
//! standard (Riggs et al., Genet Med 22:245-257). Sections 1 to 4 come
//! from AnnotSV's ranking (its own section 5 entries are taken out);
//! section 5 comes from this cohort's family evidence:
//!   5A  de novo (both parents sequenced, neither carries)       +0.45
//!   5C  inherited from an unaffected parent                       -0.30
//!       (5B, -0.45, needs a specific, well-defined phenotype; the
//!       phenotype is not read here, so the milder 5C is used)
//!   5D  inherited from an affected parent: segregation by 4F-4H,
//!       counting affected carriers besides the proband (3-4 0.15,
//!       5-6 0.30, 7 or more 0.45; fewer than 3 give 0)
//!   5E  an affected relative does not carry the CNV (4I)          -0.45
//!   5F  inheritance unknown or uninformative                       0
//! Two AnnotSV entries are held to the standard's wording, their
//! points withdrawn otherwise: 2A needs an established (ClinGen-curated)
//! dosage-sensitive gene or region, not only a ClinVar record or an OMIM
//! disease gene inside; 2E (losses) and 2I (gains), the intragenic
//! categories, follow the SVI PVS1 rules, which apply only where loss of
//! function is a disease mechanism of the gene (the PVS1 gene gate).
//! Class: 0.99 or more pathogenic, 0.90 to 0.98 likely pathogenic,
//! -0.89 to 0.89 uncertain, -0.90 to -0.98 likely benign, -0.99 or
//! less benign.
use crate::io::{create, field, put, put_str, read_ids, write_counts, Res, Tsv};
use clap::Args as ClapArgs;
use std::collections::{HashMap, HashSet};
use std::io::Write;

#[derive(ClapArgs)]
pub struct Args {
    /// Collected AnnotSV table of the CNV records
    #[arg(long)]
    pub annotsv: String,
    /// Family evidence of the family step (CNV kind)
    #[arg(long)]
    pub evidence: String,
    /// Records kept by the frequency filter
    #[arg(long)]
    pub keep_ids: Option<String>,
    /// PVS1 gene gate table (gene_name, lof_mechanism yes/no)
    #[arg(long)]
    pub gene_gate: Option<String>,
    #[arg(long)]
    pub out: String,
    /// Folder for one prioritized table per family (user, 1 December 2026:
    /// "Yes, build them"): <family>_CNV_Prioritized.tsv, the family's rows
    /// sorted by class (pathogenic first), then total points (highest
    /// first), then record; no new scoring
    #[arg(long)]
    pub per_family_dir: Option<String>,
    #[arg(long)]
    pub counts: String,
}

/// AnnotSV's criteria entries: (category, points).
pub fn entries(criteria: &str) -> Vec<(String, f64)> {
    criteria
        .split(';')
        .filter_map(|item| {
            let item = item.trim();
            let cat = item.split_whitespace().next()?.to_string();
            Some((cat, last_signed_number(item).unwrap_or(0.0)))
        })
        .collect()
}

/// Points of AnnotSV entries the standard's wording does not support
/// here, and their categories.
pub fn withdrawn(criteria: &str, basis_2a: &str, gene_open: bool) -> (f64, Vec<String>) {
    let mut pts = 0.0;
    let mut cats = Vec::new();
    for (cat, p) in entries(criteria) {
        if cat == "2A" && p > 0.0 && !basis_2a.contains("clingen_curated") {
            pts += p;
            cats.push("2A:not_ClinGen_curated".to_string());
        } else if (cat.starts_with("2E") || cat.starts_with("2I")) && p > 0.0 && !gene_open {
            pts += p;
            cats.push(format!("{}:no_LoF_mechanism", cat));
        }
    }
    (pts, cats)
}

/// Sum of the points of AnnotSV's section 5 entries in its criteria
/// text, e.g. "1A (cf Gene_count, +0.00);2A (HI3, +1.00);5F (+0.00)".
pub fn section5_points_in(criteria: &str) -> f64 {
    let mut total = 0.0;
    for item in criteria.split(';') {
        let item = item.trim();
        if !item.starts_with('5') {
            continue;
        }
        if let Some(p) = last_signed_number(item) {
            total += p;
        }
    }
    total
}

fn last_signed_number(s: &str) -> Option<f64> {
    let b = s.as_bytes();
    let mut i = b.len();
    while i > 0 {
        i -= 1;
        if b[i] == b'+' || b[i] == b'-' {
            let rest: String = s[i + 1..].chars().take_while(|c| c.is_ascii_digit() || *c == '.').collect();
            if let Ok(v) = rest.parse::<f64>() {
                return Some(if b[i] == b'-' { -v } else { v });
            }
        }
    }
    None
}

pub fn class(points: f64) -> &'static str {
    let p = (points * 100.0).round() / 100.0;
    if p >= 0.99 {
        "Pathogenic"
    } else if p >= 0.90 {
        "Likely pathogenic"
    } else if p <= -0.99 {
        "Benign"
    } else if p <= -0.90 {
        "Likely benign"
    } else {
        "Uncertain significance"
    }
}

/// Section 5 categories and points from one family-evidence row.
pub fn section5(source: &str, transmitting_affected: &str, other_affected_carriers: u64, affected_noncarriers: u64) -> (String, f64, String) {
    let mut cats = Vec::new();
    let mut pts = 0.0;
    let mut why = Vec::new();
    match source {
        "DENOVO" => {
            cats.push("5A");
            pts += 0.45;
            why.push("de novo: both parents sequenced, neither carries");
        }
        "PATERNAL" | "MATERNAL" | "INHERITED" => {
            if transmitting_affected == "1" {
                cats.push("5C");
                pts -= 0.30;
                why.push("inherited from an unaffected parent (phenotype not assessed: 5C, not 5B)");
            } else if transmitting_affected == "2" || transmitting_affected.contains('2') {
                let seg = other_affected_carriers;
                let s = if seg >= 7 { 0.45 } else if seg >= 5 { 0.30 } else if seg >= 3 { 0.15 } else { 0.0 };
                cats.push("5D");
                pts += s;
                why.push("inherited from an affected parent; segregation by 4F-4H");
            } else {
                cats.push("5F");
                why.push("transmitting parent's status unknown");
            }
        }
        _ => {
            cats.push("5F");
            why.push("inheritance unknown or uninformative");
        }
    }
    if affected_noncarriers > 0 {
        cats.push("5E");
        pts -= 0.45;
        why.push("an affected relative does not carry it (4I)");
    }
    (cats.join("+"), pts, why.join("; "))
}

pub fn run(a: Args) -> Res<()> {
    let keep: Option<HashSet<String>> = match &a.keep_ids { Some(p) => Some(read_ids(p)?), None => None };
    let mut t = Tsv::open(&a.annotsv)?;
    let vi = t.col("variant_id")?;
    let si = t.col("annotsv_ranking_score")?;
    let ci = t.col("annotsv_ranking_criteria")?;
    let ki = t.opt_col("annotsv_acmg_class");
    let ti = t.opt_col("annotsv_sv_type");
    let bi = t.opt_col("annotsv_2a_basis");
    let gi = t.opt_col("annotsv_genes");
    let mut gate: HashMap<String, bool> = HashMap::new();
    if let Some(p) = &a.gene_gate {
        let mut g = Tsv::open(p)?;
        let (ni, li) = (g.col("gene_name")?, g.col("lof_mechanism")?);
        while let Some(r) = g.row()? {
            let open = field(&r, li) == "yes";
            let e = gate.entry(field(&r, ni).to_string()).or_insert(false);
            *e = *e || open;
        }
    }
    let mut ann: HashMap<String, (String, String, String, String, String, bool)> = HashMap::new();
    while let Some(row) = t.row()? {
        let genes = gi.map(|i| field(&row, i).to_string()).unwrap_or_default();
        let open = a.gene_gate.is_none()
            || genes.split(|c| c == ';' || c == ',').any(|g| gate.get(g.trim()).copied().unwrap_or(false));
        ann.entry(field(&row, vi).to_string()).or_insert((
            field(&row, si).to_string(), field(&row, ci).to_string(),
            ki.map(|i| field(&row, i).to_string()).unwrap_or(".".into()),
            ti.map(|i| field(&row, i).to_string()).unwrap_or(".".into()),
            bi.map(|i| field(&row, i).to_string()).unwrap_or(".".into()),
            open,
        ));
    }
    let mut e = Tsv::open(&a.evidence)?;
    let (evi, efi) = (e.col("variant_id")?, e.col("family")?);
    let (sri, tai, oai, ani) = (e.col("source")?, e.col("transmitting_parent_affected")?, e.col("other_affected_carriers")?, e.col("affected_noncarriers")?);
    let mut out = create(&a.out)?;
    let header = ["variant_id", "family", "sv_type", "annotsv_class", "annotsv_score", "annotsv_section5_taken_out",
        "annotsv_points_withdrawn", "withdrawn_categories", "sections_1_to_4_points", "section5_categories",
        "section5_points", "total_points", "class", "section5_basis"];
    put_str(&mut out, &header)?;
    // family -> (class order, total points, record, cells), for the per-family tables
    let mut by_family: std::collections::BTreeMap<String, Vec<(u8, f64, String, Vec<String>)>> = Default::default();
    let mut tally: HashMap<String, u64> = HashMap::new();
    let mut no_annotsv = 0u64;
    while let Some(row) = e.row()? {
        let id = field(&row, evi).to_string();
        if keep.as_ref().map_or(false, |k| !k.contains(&id)) {
            continue;
        }
        let Some((score, crit, aclass, stype, basis, open)) = ann.get(&id) else {
            no_annotsv += 1;
            continue;
        };
        let s: f64 = score.parse().unwrap_or(0.0);
        let s5 = section5_points_in(crit);
        let (wd, wcats) = withdrawn(crit, basis, *open);
        let base = s - s5 - wd;
        for c in &wcats {
            *tally.entry(format!("withdrawn:{}", c)).or_default() += 1;
        }
        let (cats, p5, why) = section5(field(&row, sri), field(&row, tai),
            field(&row, oai).parse().unwrap_or(0), field(&row, ani).parse().unwrap_or(0));
        let total = base + p5;
        let c = class(total);
        *tally.entry(format!("class:{}", c)).or_default() += 1;
        *tally.entry(format!("section5:{}", cats)).or_default() += 1;
        let family = field(&row, efi).to_string();
        let cells = vec![id.clone(), family.clone(), stype.clone(), aclass.clone(), score.clone(),
            format!("{:.2}", s5), format!("{:.2}", wd), if wcats.is_empty() { ".".into() } else { wcats.join(",") },
            format!("{:.2}", base), cats, format!("{:.2}", p5), format!("{:.2}", total), c.to_string(), why];
        put(&mut out, &cells)?;
        if a.per_family_dir.is_some() {
            by_family.entry(family).or_default().push((crate::rank::class_order(c), total, id, cells));
        }
    }
    out.flush().map_err(|e| e.to_string())?;
    if let Some(dir) = &a.per_family_dir {
        let sorted: std::collections::BTreeMap<String, Vec<Vec<String>>> = by_family.into_iter().map(|(f, mut rows)| {
            rows.sort_by(|x, y| x.0.cmp(&y.0).then(y.1.partial_cmp(&x.1).unwrap_or(std::cmp::Ordering::Equal))
                .then(x.2.cmp(&y.2)));
            (f, rows.into_iter().map(|r| r.3).collect())
        }).collect();
        let n = crate::rank::write_family_tables(dir, "CNV", &header, &sorted)?;
        tally.insert("per_family_tables".to_string(), n);
    }
    let mut v: Vec<_> = tally.into_iter().map(|(k, n)| (k, n.to_string())).collect();
    v.sort();
    v.insert(0, ("evidence_rows_without_annotsv".to_string(), no_annotsv.to_string()));
    write_counts(&a.counts, &v)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn annotsv_section5_and_classes() {
        let c = "1A (cf Gene_count, RE_gene, +0.00);2A (HI3, +1.00);3A (4 genes, +0.00);5F (+0.00)";
        assert_eq!(section5_points_in(c), 0.0);
        assert_eq!(section5_points_in("2H (+0.15);5A (+0.45);5E (-0.45)"), 0.0);
        assert!((section5_points_in("5A (+0.45)") - 0.45).abs() < 1e-9);
        assert_eq!(class(0.99), "Pathogenic");
        assert_eq!(class(0.90), "Likely pathogenic");
        assert_eq!(class(0.89), "Uncertain significance");
        assert_eq!(class(-0.90), "Likely benign");
        assert_eq!(class(-1.0), "Benign");
        assert_eq!(section5("DENOVO", ".", 0, 0).1, 0.45);
        assert_eq!(section5("MATERNAL", "1", 0, 0).1, -0.30);
        assert_eq!(section5("PATERNAL", "2", 3, 0).1, 0.15);
        assert!((section5("DENOVO", ".", 0, 1).1 - 0.0).abs() < 1e-9);
        assert_eq!(section5("UNKNOWN", ".", 0, 0).0, "5F");
        let c = "1A (cf Gene_count, +0.00);2A (cf P_loss_source, +1.00);2E-1 (G, +0.90);5F (+0.00)";
        assert_eq!(withdrawn(c, "clingen_curated;omim_disease_gene", true).0, 0.0);
        let (w, cats) = withdrawn(c, "omim_disease_gene", false);
        assert!((w - 1.90).abs() < 1e-9 && cats.len() == 2);
    }

    #[test]
    fn per_family_tables_sorted_by_class_then_points() {
        let dir = std::env::temp_dir().join(format!("privasv_cnv_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let f = |n: &str| dir.join(n).to_string_lossy().into_owned();
        // A: 2A ClinGen-curated, 1.00 -> likely pathogenic (+0.00 family) · B: 0.50 uncertain · C: 1.20 pathogenic ·
        // D: -1.00 benign · E (family F2): 0.30 uncertain
        std::fs::write(f("annotsv.tsv"), "variant_id\tannotsv_ranking_score\tannotsv_ranking_criteria\tannotsv_2a_basis\tannotsv_genes\n\
            A\t0.90\t1A (+0.00);2A (HI3, +0.90);5F (+0.00)\tclingen_curated\tG1\n\
            B\t0.50\t1A (+0.00);2H (+0.50);5F (+0.00)\t.\tG2\n\
            C\t1.20\t1A (+0.00);2A (HI3, +1.20);5F (+0.00)\tclingen_curated\tG3\n\
            D\t-1.00\t1A (+0.00);2F (-1.00);5F (+0.00)\t.\tG4\n\
            E\t0.30\t1A (+0.00);2H (+0.30);5F (+0.00)\t.\tG5\n").unwrap();
        std::fs::write(f("evidence.tsv"), "variant_id\tfamily\tsource\ttransmitting_parent_affected\tother_affected_carriers\taffected_noncarriers\n\
            D\tF1\tUNKNOWN\t.\t0\t0\nB\tF1\tUNKNOWN\t.\t0\t0\nA\tF1\tUNKNOWN\t.\t0\t0\nC\tF1\tUNKNOWN\t.\t0\t0\n\
            E\tF2\tUNKNOWN\t.\t0\t0\n").unwrap();
        run(Args { annotsv: f("annotsv.tsv"), evidence: f("evidence.tsv"), keep_ids: None, gene_gate: None,
            out: f("out.tsv"), per_family_dir: Some(f("fam")), counts: f("counts.tsv") }).unwrap();
        let t = std::fs::read_to_string(crate::rank::family_file(&f("fam"), "F1", "CNV")).unwrap();
        let order: Vec<(String, String)> = t.lines().skip(1).map(|l| {
            let c: Vec<&str> = l.split('\t').collect();
            (c[0].to_string(), c[1].to_string())
        }).collect();
        assert_eq!(order, [("1", "C"), ("2", "A"), ("3", "B"), ("4", "D")].map(|(a, b)| (a.to_string(), b.to_string())), "{}", t);
        assert!(t.starts_with("family_rank\tvariant_id\tfamily\t"));
        assert_eq!(std::fs::read_dir(f("fam")).unwrap().count(), 2);
        assert!(std::fs::read_to_string(f("counts.tsv")).unwrap().lines().any(|l| l == "per_family_tables\t2"));
        std::fs::remove_dir_all(&dir).ok();
    }
}
