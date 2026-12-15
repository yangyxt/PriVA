//! PriVA's ranking for SV records, per family (user, 23 November 2026: "Use
//! the PriVA's ranking system to rank the variants per family"). Every factor
//! is PriVA's sort_and_rank_variants (rust/src/acmg_step/acmg_scoring.rs,
//! branch feature/nextflow-rust-migration at 54b62e45), read from the SV class
//! table, with two choices of the user (30 November 2026): each SV x
//! transcript row is ranked on its own (PriVA ranks a variant by its best
//! row), and "one copy is enough" reads the hub's own inheritance of the row.
//!
//!   sort_index = posterior (PriVA's ACMG_quant_score)
//!     x control_common_index   PriVA's compute_control_common on the
//!                              cohort's own unaffected people (control_AC,
//!                              control_AN, control_AF, control_nhomalt of
//!                              cohort-controls): common when the binomial
//!                              chance of at most the seen count at a 5%
//!                              frequency is above 0.999 (control_nhomalt
//!                              among half of control_AN for a homozygous or
//!                              hemizygous proband, else control_AC among
//!                              control_AN; where control_AC is missing,
//!                              control_AF above 5%); the index is then 1
//!                              minus the 1st percentile of Beta(AC + 1,
//!                              AN - AC + 1), held between 0.01 and 0.5;
//!                              else 1. A record whose control_AN is at
//!                              most --control-an-too-small (10) is never
//!                              common: too few control alleles (user, 30
//!                              November 2026: "if AN <= 10 then we do not
//!                              need to tag common. Sample size too small.";
//!                              not in PriVA)
//!     x dispensable_gene_index 0.9 for a gene of --dispensable-genes
//!     x gene bonus             the larger of 1.2 for a gene of
//!                              --relevant-genes and the phenotype index
//!                              (since 0.28.0, PriVA 531200a5: every gene
//!                              the ranking lists, 1.002 at its lowest
//!                              positive score to 1.2 at its top, on a log
//!                              scale; see phenotype_index) from the
//!                              family's phenotype gene
//!                              ranking (a .gene_ranked.tsv of priva
//!                              hpo-gene-ranking in --phenotype-genes-dir
//!                              or one folder below it, named by the
//!                              family or by the family and '_' and more,
//!                              as <family>_1 for a proband)
//!     x compatibility          0.9 when all of these hold, else 1:
//!                              the posterior is above 0.89; no patient has
//!                              two copies (affected_two_copy_carriers 0:
//!                              PriVA counts allele 1 in each patient's
//!                              genotype); the row is a loss (PriVA's
//!                              is_predicted_lof and not is_exact_gof, on the
//!                              hub's effect of the row: LoF, in-frame lengthening or unknown,
//!                              see hub/sv_effect.rs); and one copy is not
//!                              enough: the hub's inheritance of the row
//!                              (variant_inheritance: the conditions the
//!                              row's effect reaches, else the gene's
//!                              ClinGen and LOEUF constraint) is not
//!                              dominant, and on chrX neither a male patient
//!                              with one copy meets an X-linked condition
//!                              nor a female patient with one copy an
//!                              X-linked dominant one
//!     x pext index             for rows with a posterior above 0.89 (PriVA's
//!                              R7): with pext below the cutoff (0.1),
//!                              floor + (1 - floor) x (pext / cutoff)^shape
//!                              (floor 0.8, shape 0.5), else 1; a missing
//!                              pext counts as 1. The pext of a row is the
//!                              expression step's highest pext over the
//!                              coding bases the SV changes in that
//!                              transcript (user, 30 November 2026), of the
//!                              first tissue of --pext-tissues when the
//!                              expression tables carry it (PriVA's choice),
//!                              else of the mean over tissues.
//! Rows are ordered per family by sort_index, then posterior, then record.
use crate::hub::sv_effect::SvEffect;
use crate::io::{create, field, put_str, write_counts, Res, Tsv};
use crate::sv::{lower, upper, Inh};
use crate::text::Tally;
use clap::Args as ClapArgs;
use std::collections::{HashMap, HashSet};
use std::io::Write;

#[derive(ClapArgs)]
pub struct Args {
    /// SV class tables of sv-class (one per cohort file)
    #[arg(long, num_args = 1.., required = true)]
    pub class: Vec<String>,
    /// Tables of cohort-controls: the cohort's own unaffected people per record
    #[arg(long, num_args = 1..)]
    pub controls: Vec<String>,
    /// A record whose control_AN is at most this is never common in the
    /// controls: too few control alleles (user, 30 November 2026)
    #[arg(long, default_value_t = 10.0)]
    pub control_an_too_small: f64,
    /// Tables of expression-lookup: variant_id, transcript_id, pext_mean_max
    /// and pext_<tissue>_max
    #[arg(long, num_args = 1..)]
    pub expression: Vec<String>,
    /// PriVA's pext_tissues (comma-separated): the first tissue's pext ranks
    /// when the expression tables carry it, else the mean over tissues
    #[arg(long, default_value = "")]
    pub pext_tissues: String,
    #[arg(long, default_value_t = 0.1)]
    pub pext_low_expression_cutoff: f64,
    #[arg(long, default_value_t = 0.8)]
    pub pext_penalty_floor: f64,
    #[arg(long, default_value_t = 0.5)]
    pub pext_penalty_shape: f64,
    /// Folder with the families' .gene_ranked.tsv tables (gene_symbol,
    /// total_score), in it or one folder below, named <family> or <family>_<more>
    #[arg(long)]
    pub phenotype_genes_dir: Option<String>,
    /// Gene names, one per line ('#' lines skipped)
    #[arg(long)]
    pub dispensable_genes: Option<String>,
    #[arg(long)]
    pub relevant_genes: Option<String>,
    #[arg(long)]
    pub out: String,
    /// Folder for one prioritized table per family (user, 29 November 2026:
    /// "Each family should come with a prioritized SV table"):
    /// <family>_SV_Prioritized.tsv, the family's rows of the ranked table in
    /// rank order, with the same columns
    #[arg(long)]
    pub per_family_dir: Option<String>,
    #[arg(long)]
    pub counts: String,
}

fn num(s: &str) -> Option<f64> {
    if s.is_empty() || s == "." { None } else { s.parse().ok().filter(|x: &f64| x.is_finite()) }
}

/// The per-family table of `family` in `dir`: <family>_SV_Prioritized.tsv,
/// with any character other than a letter, a digit, '.', '_' or '-' in the
/// family name written as '_'.
pub fn per_family_path(dir: &str, family: &str) -> String {
    family_file(dir, family, "SV")
}

/// <family>_<kind>_Prioritized.tsv in `dir` (kind SV, CNV or TR), with the
/// family name made safe as in per_family_path.
pub fn family_file(dir: &str, family: &str, kind: &str) -> String {
    let safe: String = family.chars()
        .map(|c| if c.is_ascii_alphanumeric() || matches!(c, '.' | '_' | '-') { c } else { '_' }).collect();
    format!("{}/{}_{}_Prioritized.tsv", dir.trim_end_matches('/'), if safe.is_empty() { "_" } else { &safe }, kind)
}

/// Order of the ACMG classes in a prioritized table: pathogenic first.
pub fn class_order(class: &str) -> u8 {
    match class {
        "Pathogenic" => 0,
        "Likely pathogenic" => 1,
        "Uncertain significance" => 2,
        "Likely benign" => 3,
        "Benign" => 4,
        _ => 5,
    }
}

/// Writes one table per family into `dir`: the header with family_rank in
/// front, then the family's rows in the order given, ranked from 1. Returns
/// the number of tables written.
pub fn write_family_tables(dir: &str, kind: &str, header: &[&str],
    by_family: &std::collections::BTreeMap<String, Vec<Vec<String>>>) -> Res<u64> {
    std::fs::create_dir_all(dir).map_err(|e| format!("{}: {}", dir, e))?;
    let mut names: Vec<&str> = vec!["family_rank"];
    names.extend(header.iter().copied());
    let mut n = 0;
    for (family, rows) in by_family {
        let mut w = create(&family_file(dir, family, kind))?;
        put_str(&mut w, &names)?;
        for (i, row) in rows.iter().enumerate() {
            writeln!(w, "{}\t{}", i + 1, row.join("\t")).map_err(|e| e.to_string())?;
        }
        w.flush().map_err(|e| e.to_string())?;
        n += 1;
    }
    Ok(n)
}

fn gene_list(path: &Option<String>) -> Res<HashSet<String>> {
    match path {
        None => Ok(HashSet::new()),
        Some(p) => Ok(crate::io::read_ids(p)?),
    }
}

/// The 1st percentile of Beta(ac + 1, an - ac + 1): the frequency below
/// which the true value lies with a chance of 1%.
pub fn frequency_lower_bound(ac: u64, an: u64) -> f64 {
    // Beta(a, b) below x, for whole a and b, is the chance of at least a
    // successes in a + b - 1 draws at chance x
    let (mut lo, mut hi) = (0.0f64, 1.0f64);
    for _ in 0..60 {
        let mid = (lo + hi) / 2.0;
        if upper(ac + 1, an + 1, mid) < 0.01 { lo = mid } else { hi = mid }
    }
    (lo + hi) / 2.0
}

/// PriVA's compute_control_common for one row (acmg_scoring.rs): common in
/// the controls, and the index. Without a control_AN above `too_small`
/// nothing is common (PriVA: above 0; the user's rule for SV records: above
/// 10); a homozygous or hemizygous proband is tested on control_nhomalt
/// among half of control_AN, else control_AC among control_AN, and where
/// control_AC is missing control_AF above 5% decides. The cutoff was 1%
/// before privasv 0.31.0 (user, 15 December 2026).
pub fn control_common(ac: Option<f64>, an: Option<f64>, af: Option<f64>, nhomalt: Option<f64>, proband_hom: bool,
    too_small: f64) -> (bool, f64) {
    const CUTOFF: f64 = 0.05;
    const CONF_LEVEL: f64 = 0.999;
    let Some(an) = an.filter(|n| *n > too_small.max(0.0)) else { return (false, 1.0) };
    let common = match (proband_hom, nhomalt, ac, af) {
        (true, Some(h), _, _) => {
            let n = (an / 2.0).round_ties_even().max(1.0).trunc() as u64;
            lower(h.max(0.0).trunc() as u64, n, CUTOFF) > CONF_LEVEL
        }
        (_, _, Some(c), _) => lower(c.max(0.0).trunc() as u64, an.round_ties_even().max(1.0).trunc() as u64, CUTOFF) > CONF_LEVEL,
        (_, _, None, Some(f)) => f > CUTOFF,
        _ => false,
    };
    if !common {
        return (false, 1.0);
    }
    let bound = frequency_lower_bound(ac.unwrap_or(0.0).max(0.0) as u64, an as u64);
    (true, (1.0 - bound).clamp(0.01, 0.5))
}

/// PriVA's phenotype gene index (PriVA 531200a5, phenotype_gene_index; user,
/// 1 December 2026: "Any gene found related to the HPOs are considered a
/// relevant candidate ... All these genes should have a ranking bonus ranged
/// from 1 to 1.2", then "By score"): a gene the family's ranking lists, on a
/// log scale from the ranking's lowest positive score `low` to its top score
/// `top`, 1 + 0.2 x (0.01 + 0.99 x (log10(score) - log10(low)) /
/// (log10(top) - log10(low))). The top gene 1.2; the lowest-scoring gene, and
/// a listed gene with a score of zero or below, 1.002; top equal to low 1.2;
/// a ranking whose top is not above zero 1.0. A gene the ranking does not
/// list keeps 1.0 (the caller). Before privasv 0.28.0 the index was
/// 1 + 0.2 x clip(1 + log10(score / top) / 2, 0, 1): nothing at a hundredth of
/// the top score or below.
pub fn phenotype_index(score: f64, low: f64, top: f64) -> f64 {
    if top.is_nan() || top <= 0.0 {
        return 1.0;
    }
    let level = if top <= low || score >= top {
        1.0
    } else if score.is_nan() || score <= low {
        0.0
    } else {
        (score.log10() - low.log10()) / (top.log10() - low.log10())
    };
    1.0 + 0.2 * (0.01 + 0.99 * level)
}

/// PriVA's pext index (R7) for one row: a missing pext counts as 1; pext
/// is held between 0 and 1; below the cutoff it is floor + (1 - floor) x
/// (pext / cutoff)^shape, else 1.
pub fn pext_index(pext: Option<f64>, cutoff: f64, floor: f64, shape: f64) -> f64 {
    let p = pext.unwrap_or(1.0).clamp(0.0, 1.0);
    if p >= cutoff {
        return 1.0;
    }
    let scaled = (p / cutoff).clamp(0.0, 1.0);
    let power = if shape == 1.0 { scaled } else if shape == 0.5 { scaled.sqrt() } else if shape == 2.0 { scaled * scaled }
        else { scaled.powf(shape) };
    floor + (1.0 - floor) * power
}

/// The one-copy penalty's loss test on the class table's sv_effect: PriVA's
/// is_predicted_lof and not is_exact_gof on the hub's effect of the row.
pub fn is_loss(sv_effect: &str) -> Res<bool> {
    match SvEffect::from_word(sv_effect) {
        Some(e) => {
            let m = crate::hub::effect_masks(e)?;
            Ok(m.get("is_predicted_lof") && !m.get("is_exact_gof"))
        }
        None => Ok(false),
    }
}

/// One ranked row: sort index, posterior, record, and the table cells.
type Ranked = (f64, f64, String, Vec<String>);

pub fn run(a: Args) -> Res<()> {
    let (cutoff, floor, shape) = (a.pext_low_expression_cutoff, a.pext_penalty_floor, a.pext_penalty_shape);
    if cutoff <= 0.0 {
        return Err("pext_low_expression_cutoff must be > 0".into());
    }
    if !(0.0..=1.0).contains(&floor) {
        return Err("pext_penalty_floor must be between 0 and 1".into());
    }
    if shape <= 0.0 {
        return Err("pext_penalty_shape must be > 0".into());
    }
    let dispensable = gene_list(&a.dispensable_genes)?;
    let relevant = gene_list(&a.relevant_genes)?;
    // record -> control_AC, control_AN, control_AF, control_nhomalt of the cohort's own unaffected people
    type Controls = (Option<f64>, Option<f64>, Option<f64>, Option<f64>);
    let mut cohort_controls: HashMap<String, Controls> = HashMap::new();
    for p in &a.controls {
        let mut t = Tsv::open(p)?;
        let c: Vec<usize> = ["variant_id", "control_AC", "control_AN", "control_AF", "control_nhomalt"].iter()
            .map(|n| t.col(n)).collect::<Res<Vec<_>>>()?;
        while let Some(r) = t.row()? {
            cohort_controls.insert(field(&r, c[0]).to_string(),
                (num(field(&r, c[1])), num(field(&r, c[2])), num(field(&r, c[3])), num(field(&r, c[4]))));
        }
    }
    // (record, transcript) -> pext; PriVA's column choice: the first tissue, else the mean
    let first_tissue = a.pext_tissues.split(',').map(str::trim).find(|t| !t.is_empty()).map(|t| t.replace('-', "_"));
    let mut pext_column: Option<String> = None;
    let mut pext: HashMap<(String, String), Option<f64>> = HashMap::new();
    for p in &a.expression {
        let mut t = Tsv::open(p)?;
        let tissue = first_tissue.as_ref().map(|t| format!("pext_{}_max", t)).filter(|n| t.col(n).is_ok());
        let name = match tissue {
            Some(n) => n,
            None => {
                t.col("pext_mean_max")?;
                "pext_mean_max".to_string()
            }
        };
        if pext_column.as_ref().is_some_and(|n| *n != name) {
            return Err(format!("{}: the pext column {} differs from {} of the other expression tables", p, name,
                pext_column.unwrap_or_default()));
        }
        let (ci, ct, cp) = (t.col("variant_id")?, t.col("transcript_id")?, t.col(&name)?);
        pext_column = Some(name);
        while let Some(r) = t.row()? {
            pext.insert((field(&r, ci).to_string(), field(&r, ct).to_string()), num(field(&r, cp)));
        }
    }
    // family -> gene -> (score, place), and the family's top score
    let mut phenotype: HashMap<String, (HashMap<String, (f64, usize)>, f64, f64)> = HashMap::new();
    let mut rows: Vec<(Vec<String>, HashMap<String, usize>)> = Vec::new();
    let mut header: Vec<String> = Vec::new();
    for p in &a.class {
        let mut t = Tsv::open(p)?;
        for need in ["variant_id", "family", "transcript_id", "gene_name", "posterior", "proband_zygosity", "chrom_type",
            "sv_effect", "variant_inheritance", "variant_penetrance", "affected_two_copy_carriers",
            "affected_male_one_copy", "affected_female_one_copy"] {
            t.col(need).map_err(|e| format!("{} (a class table of privasv 0.21.0 or later is needed)", e))?;
        }
        if header.is_empty() {
            header = t.header.clone();
        } else if header != t.header {
            return Err(format!("{} has other columns than the first class table", p));
        }
        let cols = t.columns.clone();
        while let Some(r) = t.row()? {
            rows.push((r, cols.clone()));
        }
    }
    if let Some(dir) = &a.phenotype_genes_dir {
        let families: HashSet<String> = rows.iter().map(|(r, c)| field(r, c["family"]).to_string()).collect();
        // the tables in the folder and one folder below, by file name
        let mut tables: Vec<(String, String)> = Vec::new();
        let mut look = vec![(std::path::PathBuf::from(dir), true)];
        while let Some((d, deeper)) = look.pop() {
            for e in std::fs::read_dir(&d).map_err(|e| format!("{}: {}", d.display(), e))?.flatten() {
                let path = e.path();
                let name = e.file_name().to_string_lossy().to_string();
                if path.is_dir() {
                    if deeper {
                        look.push((path, false));
                    }
                } else if let Some(stem) = name.strip_suffix(".gene_ranked.tsv") {
                    tables.push((stem.to_string(), path.to_string_lossy().to_string()));
                }
            }
        }
        tables.sort();
        for f in families {
            let Some((_, path)) = tables.iter().find(|(stem, _)| *stem == f)
                .or_else(|| tables.iter().find(|(stem, _)| stem.strip_prefix(f.as_str()).is_some_and(|x| x.starts_with('_'))))
            else { continue };
            let mut t = Tsv::open(path)?;
            let (g, s) = (t.col("gene_symbol")?, t.col("total_score")?);
            let mut by: HashMap<String, (f64, usize)> = HashMap::new();
            let mut top = 0.0f64;
            let mut place = 0usize;
            while let Some(r) = t.row()? {
                place += 1;
                if let Some(x) = num(field(&r, s)) {
                    top = top.max(x);
                    // a gene listed twice keeps its larger score, so its larger bonus (PriVA)
                    let e = by.entry(field(&r, g).to_string()).or_insert((x, place));
                    if x > e.0 {
                        *e = (x, place);
                    }
                }
            }
            let low = by.values().map(|v| v.0).filter(|x| *x > 0.0).fold(f64::INFINITY, f64::min);
            phenotype.insert(f, (by, low, top));
        }
    }
    let mut counts = Tally::default();
    // family -> (sort index, posterior, record, cells)
    let mut by_family: HashMap<String, Vec<Ranked>> = HashMap::new();
    for (r, c) in &rows {
        let at = |n: &str| field(r, c[n]);
        let (family, gene, id, transcript) = (at("family"), at("gene_name"), at("variant_id"), at("transcript_id"));
        let post = num(at("posterior")).unwrap_or(0.0);
        let high = post > 0.89;
        let proband_hom = at("proband_zygosity") == "hom_or_hemi";
        let x = at("chrom_type") == "X";
        // the one-copy penalty, PriVA's R4
        let no_two_copies = at("affected_two_copy_carriers").parse::<u64>().map_err(|_|
            format!("{} in family {}: affected_two_copy_carriers is not a count", id, family))? == 0;
        let (male_one, female_one) = (at("affected_male_one_copy") == "yes", at("affected_female_one_copy") == "yes");
        let inh = &Inh::from_hub(at("variant_inheritance"), at("variant_penetrance"), false)?;
        let one_copy_enough = inh.dominant || (x && male_one && (inh.xlr || inh.xld)) || (x && female_one && inh.xld);
        let loss = is_loss(at("sv_effect"))?;
        let compatibility = if high && no_two_copies && loss && !one_copy_enough { 0.9 } else { 1.0 };
        // common in the cohort's own unaffected people, PriVA's R3
        let (ac, an, af, nhom) = cohort_controls.get(id).copied().unwrap_or((None, None, None, None));
        let (common, common_index) = control_common(ac, an, af, nhom, proband_hom, a.control_an_too_small);
        // rows PriVA's rule alone would call common, left out because control_AN is too small
        let common_by_priva_alone = control_common(ac, an, af, nhom, proband_hom, 0.0).0;
        counts.add("rows_not_common_because_control_AN_is_too_small", (common_by_priva_alone && !common) as u64);
        let dispensable_index: f64 = if dispensable.contains(gene) { 0.9 } else { 1.0 };
        let relevant_index: f64 = if relevant.contains(gene) { 1.2 } else { 1.0 };
        let (ph_index, ph_place) = match phenotype.get(family) {
            Some((by, low, top)) => by.get(gene).map_or((1.0, ".".to_string()), |(s, p)| (phenotype_index(*s, *low, *top), p.to_string())),
            None => (1.0, ".".to_string()),
        };
        // pext, PriVA's R7: rows above 0.89 only, when a pext column was read
        let row_pext = pext.get(&(id.to_string(), transcript.to_string())).copied().flatten();
        let pext_factor = if pext_column.is_some() && high { pext_index(row_pext, cutoff, floor, shape) } else { 1.0 };
        let sort_index = post * common_index * dispensable_index * relevant_index.max(ph_index) * compatibility * pext_factor;
        counts.add("rows", 1);
        counts.add("rows_common_in_cohort_controls", common as u64);
        counts.add("rows_with_a_phenotype_gene", (ph_place != ".") as u64);
        counts.add("rows_with_a_loss_effect", loss as u64);
        counts.add("rows_with_the_compatibility_penalty", (compatibility < 1.0) as u64);
        counts.add("rows_with_a_pext", row_pext.is_some() as u64);
        counts.add("rows_with_the_pext_penalty", (pext_factor < 1.0) as u64);
        let mut cells = r.clone();
        cells.extend([format!("{:.6}", sort_index), if common { "yes" } else { "no" }.to_string(), format!("{:.4}", common_index),
            format!("{:.1}", compatibility), format!("{:.1}", dispensable_index), format!("{:.1}", relevant_index),
            format!("{:.4}", ph_index), ph_place, if one_copy_enough { "yes" } else { "no" }.to_string(),
            row_pext.map_or(".".to_string(), |p| format!("{:.4}", p)), format!("{:.4}", pext_factor)]);
        by_family.entry(family.to_string()).or_default().push((sort_index, post, id.to_string(), cells));
    }
    let mut out = create(&a.out)?;
    let mut names: Vec<&str> = vec!["family_rank"];
    names.extend(header.iter().map(String::as_str));
    names.extend(["sort_index", "control_common", "control_common_index", "zygosity_inheritance_mechanism_compatibility",
        "dispensable_gene_index", "relevant_gene_index", "phenotype_gene_index", "phenotype_gene_place",
        "one_lost_copy_can_cause_disease", "pext", "pext_sort_index"]);
    put_str(&mut out, &names)?;
    let mut families: Vec<&String> = by_family.keys().collect();
    families.sort();
    counts.add("families", families.len() as u64);
    counts.add("families_with_a_phenotype_gene_ranking", families.iter().filter(|f| phenotype.contains_key(**f)).count() as u64);
    if let Some(dir) = &a.per_family_dir {
        std::fs::create_dir_all(dir).map_err(|e| format!("{}: {}", dir, e))?;
    }
    for f in families {
        let mut list: Vec<&Ranked> = by_family[f].iter().collect();
        list.sort_by(|x, y| y.0.partial_cmp(&x.0).unwrap_or(std::cmp::Ordering::Equal)
            .then(y.1.partial_cmp(&x.1).unwrap_or(std::cmp::Ordering::Equal)).then(x.2.cmp(&y.2)));
        // the family's own prioritized table: its rows of the ranked table, in rank order
        let mut own = match &a.per_family_dir {
            Some(dir) => {
                let mut w = create(&per_family_path(dir, f))?;
                put_str(&mut w, &names)?;
                counts.add("per_family_tables", 1);
                Some(w)
            }
            None => None,
        };
        for (i, row) in list.iter().enumerate() {
            let line = format!("{}\t{}", i + 1, row.3.join("\t"));
            writeln!(out, "{}", line).map_err(|e| e.to_string())?;
            if let Some(w) = own.as_mut() {
                writeln!(w, "{}", line).map_err(|e| e.to_string())?;
            }
        }
        if let Some(mut w) = own {
            w.flush().map_err(|e| e.to_string())?;
        }
    }
    out.flush().map_err(|e| e.to_string())?;
    let mut items = vec![("records_with_cohort_control_counts".to_string(), cohort_controls.len().to_string()),
        ("control_AN_too_small".to_string(), format!("{}", a.control_an_too_small)),
        ("pext_column".to_string(), pext_column.clone().unwrap_or_else(|| ".".to_string())),
        ("transcript_rows_with_an_expression_value".to_string(), pext.len().to_string())];
    items.extend(counts.rows());
    write_counts(&a.counts, &items)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn controls_pext_and_phenotype_index() {
        // 8,000 of 100,000 alleles: common at 5%, index capped at 0.5; 3,000 are not common
        let (common, index) = control_common(Some(8000.0), Some(100000.0), Some(0.08), Some(40.0), false, 0.0);
        assert!(common && index == 0.5, "{}", index);
        assert_eq!(control_common(Some(3000.0), Some(100000.0), Some(0.03), Some(40.0), false, 0.0), (false, 1.0));
        // PriVA's own cases: of 152 control alleles 16 are not significantly above 5%, 17 are
        assert_eq!(control_common(Some(16.0), Some(152.0), Some(0.105), Some(0.0), false, 0.0), (false, 1.0));
        assert_eq!(control_common(Some(17.0), Some(152.0), Some(0.112), Some(0.0), false, 0.0), (true, 0.5));
        let bound = frequency_lower_bound(3000, 100000);
        assert!(bound > 0.0285 && bound < 0.03, "{}", bound);
        // 60% of alleles: the index is 1 minus the lower bound
        let (common, index) = control_common(Some(6000.0), Some(10000.0), Some(0.6), None, false, 0.0);
        assert!(common && index > 0.39 && index < 0.42, "{}", index);
        // rare, or no allele number: no penalty, whatever the frequency
        assert_eq!(control_common(Some(100.0), Some(100000.0), Some(0.001), Some(0.0), false, 0.0), (false, 1.0));
        assert_eq!(control_common(None, None, Some(0.5), None, false, 0.0), (false, 1.0));
        // without control_AC, control_AF above 5% decides (PriVA's last test)
        assert_eq!(control_common(None, Some(150.0), Some(0.06), None, false, 0.0), (true, 0.5));
        assert!(!control_common(None, Some(150.0), Some(0.04), None, false, 0.0).0);
        // a homozygous proband: homozygotes among half the alleles
        assert!(control_common(Some(20000.0), Some(100000.0), Some(0.2), Some(4000.0), true, 0.0).0);
        assert!(!control_common(Some(20000.0), Some(100000.0), Some(0.2), Some(10.0), true, 0.0).0);
        // the user's rule: at most 10 control alleles are too few to call a record common
        assert!(control_common(Some(2.0), Some(2.0), Some(1.0), Some(1.0), false, 0.0).0);
        assert_eq!(control_common(Some(2.0), Some(2.0), Some(1.0), Some(1.0), false, 10.0), (false, 1.0));
        assert_eq!(control_common(Some(5.0), Some(10.0), Some(0.5), Some(1.0), false, 10.0), (false, 1.0));
        assert_eq!(control_common(None, Some(8.0), Some(0.5), None, false, 10.0), (false, 1.0));
        assert_eq!(control_common(Some(1.0), Some(4.0), Some(0.25), Some(1.0), true, 10.0), (false, 1.0));
        assert!(control_common(Some(6.0), Some(12.0), Some(0.5), Some(1.0), false, 10.0).0);
        // PriVA 531200a5's own cases: scores from 0.001 to 10, four steps of ten
        let close = |v: f64, e: f64| (v - e).abs() < 1e-12;
        let (low, top) = (0.001, 10.0);
        assert!(close(phenotype_index(top, low, top), 1.2));
        assert!(close(phenotype_index(low, low, top), 1.002));
        assert!(close(phenotype_index(0.1, low, top), 1.0 + 0.2 * (0.01 + 0.99 * 0.5)));
        assert!(close(phenotype_index(1.0, low, top), 1.0 + 0.2 * (0.01 + 0.99 * 0.75)));
        // listed with a score of zero: the lowest bonus; one gene or equal scores: the top
        assert!(close(phenotype_index(0.0, low, top), 1.002));
        assert!(close(phenotype_index(2.0, 2.0, 2.0), 1.2));
        // a ranking whose top is not above zero gives no gain
        assert!(close(phenotype_index(0.0, f64::INFINITY, 0.0), 1.0));
        // PriVA's pext index: 1 at or above the cutoff or when missing; the floor at 0
        assert_eq!(pext_index(Some(0.1), 0.1, 0.8, 0.5), 1.0);
        assert_eq!(pext_index(None, 0.1, 0.8, 0.5), 1.0);
        assert!((pext_index(Some(0.0), 0.1, 0.8, 0.5) - 0.8).abs() < 1e-12);
        assert!((pext_index(Some(0.025), 0.1, 0.8, 0.5) - 0.9).abs() < 1e-12);
        // the hub's effects: only LoF is a loss
        let loss = |w: &str| is_loss(w).unwrap();
        assert!(loss("LoF") && !loss("in_frame_lengthening") && !loss("unknown") && !loss("."));
    }

    #[test]
    fn penalty_reads_every_patient() {
        let dir = std::env::temp_dir().join(format!("privasv_rank_affected_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let f = |n: &str| dir.join(n).to_str().unwrap().to_string();
        let head = "variant_id\tfamily\ttranscript_id\tgene_name\tposterior\tclass\tproband_zygosity\tproband_sex\tchrom_type\t\
            sv_effect\tvariant_inheritance\tvariant_penetrance\taffected_two_copy_carriers\taffected_male_one_copy\t\
            affected_female_one_copy";
        // P: only a sibling carries one copy; Q: a sibling has two copies; R: one copy in the proband;
        // S: chrX, a male patient with one copy, X-linked recessive; T: chrX, only a female patient
        // with one copy, X-linked recessive; U: a gain; V: effect unknown; W: dominant;
        // Z: the gene's constraint made it dominant in the hub
        std::fs::write(f("class.tsv"), format!("{}\n\
            P\tF1\tT1\tREC\t0.9500\tLikely pathogenic\treference\t2\tAUTOSOMAL\tLoF\trecessive\t\t0\tno\tyes\n\
            Q\tF1\tT1\tREC\t0.9500\tLikely pathogenic\thet\t2\tAUTOSOMAL\tLoF\trecessive\t\t1\tno\tyes\n\
            R\tF1\tT1\tREC\t0.9500\tLikely pathogenic\thet\t2\tAUTOSOMAL\tLoF\trecessive\t\t0\tno\tyes\n\
            S\tF1\tT2\tXR\t0.9500\tLikely pathogenic\thom_or_hemi\t1\tX\tLoF\tx_linked_recessive\t\t0\tyes\tno\n\
            T\tF1\tT2\tXR\t0.9500\tLikely pathogenic\treference\t1\tX\tLoF\tx_linked_recessive\t\t0\tno\tyes\n\
            U\tF1\tT1\tREC\t0.9500\tLikely pathogenic\thet\t2\tAUTOSOMAL\tin_frame_lengthening\trecessive\t\t0\tno\tyes\n\
            V\tF1\tT1\tREC\t0.9500\tLikely pathogenic\thet\t2\tAUTOSOMAL\tunknown\trecessive\t\t0\tno\tyes\n\
            W\tF1\tT3\tDOM\t0.9500\tLikely pathogenic\thet\t2\tAUTOSOMAL\tLoF\tdominant\t\t0\tno\tyes\n\
            Z\tF1\tT4\tHI\t0.9500\tLikely pathogenic\thet\t2\tAUTOSOMAL\tLoF\tdominant\t\t0\tno\tyes\n", head)).unwrap();
        run(Args { class: vec![f("class.tsv")], controls: vec![], control_an_too_small: 10.0, expression: vec![], pext_tissues: String::new(),
            pext_low_expression_cutoff: 0.1, pext_penalty_floor: 0.8, pext_penalty_shape: 0.5,
            phenotype_genes_dir: None, dispensable_genes: None, relevant_genes: None,
            out: f("ranked.tsv"), per_family_dir: None, counts: f("counts.tsv") }).unwrap();
        let text = std::fs::read_to_string(f("ranked.tsv")).unwrap();
        let header: Vec<&str> = text.lines().next().unwrap().split('\t').collect();
        let (id_at, compat_at) = (header.iter().position(|h| *h == "variant_id").unwrap(),
            header.iter().position(|h| *h == "zygosity_inheritance_mechanism_compatibility").unwrap());
        let compat = |id: &str| text.lines().skip(1).map(|l| l.split('\t').collect::<Vec<_>>())
            .find(|c| c[id_at] == id).map(|c| c[compat_at].to_string()).unwrap();
        assert_eq!(["P", "Q", "R", "S", "T", "U", "V", "W", "Z"].map(compat),
            ["0.9", "1.0", "0.9", "1.0", "0.9", "1.0", "1.0", "1.0", "1.0"], "{}", text);
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn families_are_ranked() {
        let dir = std::env::temp_dir().join(format!("privasv_rank_{}", std::process::id()));
        std::fs::create_dir_all(dir.join("ph").join("F1_1")).unwrap();
        let f = |n: &str| dir.join(n).to_str().unwrap().to_string();
        let head = "variant_id\tfamily\ttranscript_id\tgene_name\tposterior\tclass\tproband_zygosity\tproband_sex\tchrom_type\t\
            sv_effect\tvariant_inheritance\tvariant_penetrance\taffected_two_copy_carriers\taffected_male_one_copy\t\
            affected_female_one_copy";
        std::fs::write(f("class.tsv"), format!("{}\n\
            A\tF1\tTA\tDOM\t0.9500\tLikely pathogenic\thet\t2\tAUTOSOMAL\tLoF\tdominant\t\t0\tno\tyes\n\
            B\tF1\tTB\tREC\t0.9500\tLikely pathogenic\thet\t2\tAUTOSOMAL\tLoF\trecessive\t\t0\tno\tyes\n\
            C\tF1\tTC\tREC\t0.9500\tLikely pathogenic\thom_or_hemi\t2\tAUTOSOMAL\tLoF\trecessive\t\t1\tno\tno\n\
            D\tF1\tTD\tHI\t0.6000\tUncertain significance\thet\t2\tAUTOSOMAL\tunknown\t\t\t0\tno\tyes\n\
            E\tF1\tTE\tNONE\t0.1000\tUncertain significance\thet\t2\tAUTOSOMAL\tunknown\t\t\t0\tno\tyes\n\
            G\tF2\tTG\tHI\t0.9900\tLikely pathogenic\thet\t1\tAUTOSOMAL\tLoF\tdominant\t\t0\tyes\tno\n", head)).unwrap();
        // named by the proband, one folder below, as priva hpo-gene-ranking writes it; F10 is another family
        std::fs::write(f("ph/F1_1/F1_1.gene_ranked.tsv"), "gene_symbol\ttotal_score\nREC\t8\nDOM\t0.08\n").unwrap();
        std::fs::write(f("ph/F10_1.gene_ranked.tsv"), "gene_symbol\ttotal_score\nDOM\t9\n").unwrap();
        // expression: A's changed coding bases are barely expressed in spleen (0.025: x 0.9); the mean is not read
        std::fs::write(f("expression.tsv"), "record\tvariant_id\ttranscript_id\tpext_mean_max\tpext_Spleen_max\n\
            1\tA\tTA\t0.9\t0.025\n2\tG\tTG\t0.9\t.\n").unwrap();
        let args = |controls: Vec<String>, out: &str, per_family: Option<String>, counts: &str| Args {
            class: vec![f("class.tsv")], controls, control_an_too_small: 10.0, expression: vec![f("expression.tsv")],
            pext_tissues: "Spleen,WholeBlood".to_string(), pext_low_expression_cutoff: 0.1, pext_penalty_floor: 0.8,
            pext_penalty_shape: 0.5, phenotype_genes_dir: Some(f("ph")), dispensable_genes: None, relevant_genes: None,
            out: f(out), per_family_dir: per_family, counts: f(counts) };
        run(args(vec![], "ranked.tsv", Some(f("per_family")), "counts.tsv")).unwrap();
        let text = std::fs::read_to_string(f("ranked.tsv")).unwrap();
        // one prioritized table per family: the header, then that family's rows of the ranked table in rank order
        let header = text.lines().next().unwrap();
        for (family, n) in [("F1", 5), ("F2", 1)] {
            let own = std::fs::read_to_string(per_family_path(&f("per_family"), family)).unwrap();
            let rows: Vec<&str> = text.lines().skip(1).filter(|l| l.split('\t').nth(2) == Some(family)).collect();
            assert_eq!(own.lines().next(), Some(header));
            assert_eq!(own.lines().skip(1).collect::<Vec<_>>(), rows, "{}", family);
            assert_eq!(rows.len(), n);
        }
        assert_eq!(std::fs::read_dir(f("per_family")).unwrap().count(), 2);
        assert_eq!(per_family_path("d/", "F 1/x"), "d/F_1_x_SV_Prioritized.tsv");
        let order: Vec<(String, String)> = text.lines().skip(1).map(|l| {
            let c: Vec<&str> = l.split('\t').collect();
            (c[2].to_string(), c[1].to_string())
        }).collect();
        // F1: C is homozygous in a recessive phenotype gene (0.95 x 1.2), then B (one copy, recessive only:
        // x 0.9 x 1.2), then A (dominant; DOM is the ranking's lowest-scoring gene, so x 1.002 since 0.28.0;
        // low spleen pext x 0.9), D, E
        assert_eq!(order, [("F1", "C"), ("F1", "B"), ("F1", "A"), ("F1", "D"), ("F1", "E"), ("F2", "G")]
            .map(|(a, b)| (a.to_string(), b.to_string())), "{}", text);
        let row = |id: &str| text.lines().find(|l| l.split('\t').nth(1) == Some(id)).unwrap().to_string();
        assert!(row("B").ends_with("\t0.9\t1.0\t1.0\t1.2000\t1\tno\t.\t1.0000"), "{}", row("B"));
        assert!(row("A").ends_with("\t1.0020\t2\tyes\t0.0250\t0.9000") && row("A").contains("\t0.856710\t"), "{}",
            row("A"));
        assert!(row("G").ends_with("\tyes\t.\t1.0000"), "{}", row("G"));
        let c = std::fs::read_to_string(f("counts.tsv")).unwrap();
        for line in ["families\t2", "families_with_a_phenotype_gene_ranking\t1", "pext_column\tpext_Spleen_max",
            "rows_with_the_pext_penalty\t1", "rows_with_the_compatibility_penalty\t1", "per_family_tables\t2"] {
            assert!(c.lines().any(|l| l == line), "{} not in\n{}", line, c);
        }
        // the cohort's own unaffected people: A is carried on 30 of 150 control alleles, far above 5%;
        // C (a homozygous proband) on all 4 control alleles, two homozygotes: common by PriVA's rule
        // alone, but 4 alleles are too few (the user's rule: control_AN at most 10)
        std::fs::write(f("controls.tsv"), "variant_id\tcontrol_AC\tcontrol_AN\tcontrol_AF\tcontrol_nhomalt\n\
            A\t30\t150\t0.200000\t4\nB\t1\t150\t0.006667\t0\nC\t4\t4\t1.000000\t2\n").unwrap();
        run(args(vec![f("controls.tsv")], "ranked2.tsv", None, "counts2.tsv")).unwrap();
        let text = std::fs::read_to_string(f("ranked2.tsv")).unwrap();
        let row = |id: &str| text.lines().find(|l| l.split('\t').nth(1) == Some(id)).unwrap().to_string();
        assert!(row("A").contains("\tyes\t0.5000\t1.0\t"), "{}", row("A"));
        assert!(row("B").contains("\tno\t1.0000\t0.9\t"), "{}", row("B"));
        assert!(row("C").contains("\tno\t1.0000\t1.0\t"), "{}", row("C"));
        let c = std::fs::read_to_string(f("counts2.tsv")).unwrap();
        for line in ["rows_common_in_cohort_controls\t1", "records_with_cohort_control_counts\t3",
            "rows_not_common_because_control_AN_is_too_small\t1", "control_AN_too_small\t10"] {
            assert!(c.lines().any(|l| l == line), "{} not in\n{}", line, c);
        }
        std::fs::remove_dir_all(&dir).ok();
    }
}
