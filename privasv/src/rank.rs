//! PriVA's ranking for SV records, per family (user, 23 November 2026: "Use
//! the PriVA's ranking system to rank the variants per family"; "Based on
//! the matched ACMG criteria, GT, haploinsufficiency, (no pext for now)
//! ... the causal candidate diagnosis for the preliminary round").
//!
//! The order follows PriVA's sort_and_rank_variants (acmg_scoring.py):
//!   sort_index = posterior (PriVA's ACMG_quant_score)
//!     x control_common_index   1, or between 0.01 and 0.5 when the record
//!                              is common in controls: at least 1% by the
//!                              binomial test (chance of at most the seen
//!                              count at exactly 1% above 0.999; for a
//!                              homozygous proband the homozygotes among
//!                              half the allele number); the index is then
//!                              1 minus the lower bound of the frequency
//!                              (Beta posterior, 1st percentile). Controls
//!                              here: the same-allele gnomAD-SV v4.1 site.
//!     x dispensable_gene_index 0.9 for a gene of --dispensable-genes
//!     x gene bonus             the larger of 1.2 for a gene of
//!                              --relevant-genes and the phenotype index
//!                              1 + 0.2 x clip(1 + log10(score / top) / 2,
//!                              0, 1) from the family's phenotype gene
//!                              ranking (a .gene_ranked.tsv of priva
//!                              hpo-gene-ranking in --phenotype-genes-dir
//!                              or one folder below it, named by the
//!                              family or by the family and '_' and more,
//!                              as <family>_1 for a proband)
//!     x compatibility          0.9 when the posterior is above 0.89, no
//!                              affected member has two copies (user, 29
//!                              November 2026; the pedigree filter keeps
//!                              only records an affected member carries),
//!                              the record destroys the gene's product
//!                              (PVS1 met) and one lost copy is not known
//!                              to cause disease in that gene. Class
//!                              tables without the column
//!                              affected_hom_or_hemi_carriers fall back to
//!                              the proband carrying one copy.
//! PriVA's expression factor (pext) is left out (user: "no pext for now").
//! "One lost copy can cause disease" for SV records: the row's inheritance
//! (since privasv 0.17.0 the masks of the row itself, from PriVA's
//! gene-condition hub: the gene's conditions the row's effect reaches; the
//! class table's variant_inheritance and variant_penetrance) is dominant, or
//! the gene is haploinsufficient (ClinGen dosage "sufficient evidence", or
//! gnomAD LOEUF below 0.35: PriVA's own fallback), or on chrX a male proband
//! with an X-linked condition or a female proband with an X-linked dominant
//! one. For the compatibility penalty read over all affected members, chrX
//! counts only an X-linked dominant condition: an affected male carrier is
//! hemizygous, which already counts as two copies and ends the penalty.
//! The class table has one row per record, transcript and family; each
//! row is ranked. Rows are ordered per family by sort_index, then posterior,
//! then record.
//!
//! Candidates, a first mechanical shortlist per family (no phenotype text
//! is read; the phenotype enters only through the gene bonus):
//!   strong                          class pathogenic or likely pathogenic,
//!                                   and the proband's copies fit the gene:
//!                                   two copies (or the single copy of a
//!                                   male's X), or one copy where one lost
//!                                   copy can cause disease
//!   one_allele_in_a_recessive_gene  the same classes, one copy, gene
//!                                   recessive only: a second allele is
//!                                   needed (it may be a small variant)
//!   second_allele_in_trans          as the row above, and a pathogenic or
//!                                   likely pathogenic second allele of the
//!                                   same gene lies on the other copy: an
//!                                   SV record, or a small variant of
//!                                   PriVA's callset (--phase, the
//!                                   second_alleles of sv-phase; user, 29
//!                                   November 2026); the compatibility
//!                                   penalty is then not applied
//!   second_allele_copy_unknown      such a second allele, copy unknown
//!   second_allele_uncertain         only second alleles of uncertain
//!                                   significance, not on the same copy
//!   uncertain_high                  posterior of 0.5 or more, below
//!                                   likely pathogenic
//! and every family's first --top rows are listed whatever their tier.
use crate::io::{create, field, put_str, write_counts, Res, Tsv};
use crate::sv::{lower, upper, Inh};
use crate::text::Tally;
use clap::Args as ClapArgs;
use std::collections::{HashMap, HashSet};
use std::io::Write;

/// The --fields of the nirvana-query call (--section genes) that writes
/// the tables of --genes.
pub const GENE_FIELDS: &str = "gene_name=name,loeuf=gnomAD.loeuf,pli=gnomAD.pLi,\
    haploinsufficiency=clingenDosageSensitivityMap.haploinsufficiency";

#[derive(ClapArgs)]
pub struct Args {
    /// SV class tables of sv-class (one per cohort file)
    #[arg(long, num_args = 1.., required = true)]
    pub class: Vec<String>,
    /// Frequency tables of the frequency step (gnomad_sv_af, _an, _homozygotes)
    #[arg(long, num_args = 1..)]
    pub frequency: Vec<String>,
    /// Gene tables of nirvana-query --section genes (GENE_FIELDS)
    #[arg(long, num_args = 1..)]
    pub genes: Vec<String>,
    /// Tables of cohort-controls: the cohort's own unaffected people per record
    #[arg(long, num_args = 1..)]
    pub controls: Vec<String>,
    /// Folder with the families' .gene_ranked.tsv tables (gene_symbol,
    /// total_score), in it or one folder below, named <family> or <family>_<more>
    #[arg(long)]
    pub phenotype_genes_dir: Option<String>,
    /// Gene names, one per line ('#' lines skipped)
    #[arg(long)]
    pub dispensable_genes: Option<String>,
    #[arg(long)]
    pub relevant_genes: Option<String>,
    /// Table of sv-phase with its second_alleles column (the record's other
    /// variants of the gene in the family's patients, with their copy)
    #[arg(long)]
    pub phase: Option<String>,
    /// How many first rows of each family the candidate table lists
    #[arg(long, default_value_t = 5)]
    pub top: usize,
    #[arg(long)]
    pub out: String,
    #[arg(long)]
    pub out_candidates: String,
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
    let safe: String = family.chars()
        .map(|c| if c.is_ascii_alphanumeric() || matches!(c, '.' | '_' | '-') { c } else { '_' }).collect();
    format!("{}/{}_SV_Prioritized.tsv", dir.trim_end_matches('/'), if safe.is_empty() { "_" } else { &safe })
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

/// PriVA's compute_control_common for one row: common, and the index.
pub fn control_common(af: Option<f64>, an: Option<f64>, homozygotes: Option<f64>, proband_hom: bool) -> (bool, f64) {
    let Some(an) = an.filter(|n| *n > 0.0) else { return (false, 1.0) };
    let ac = af.map(|f| (f * an).round().max(0.0));
    let common = match (proband_hom, homozygotes, ac) {
        (true, Some(h), _) => lower(h.max(0.0) as u64, ((an / 2.0).round().max(1.0)) as u64, 0.01) > 0.999,
        (_, _, Some(c)) => lower(c as u64, an.round().max(1.0) as u64, 0.01) > 0.999,
        _ => false,
    };
    if !common {
        return (false, 1.0);
    }
    let bound = frequency_lower_bound(ac.unwrap_or(0.0) as u64, an as u64);
    (true, (1.0 - bound).clamp(0.01, 0.5))
}

/// PriVA's phenotype gene index from a gene's score and the family's top score.
pub fn phenotype_index(score: f64, top: f64) -> f64 {
    if !(score > 0.0 && top > 0.0) {
        return 1.0;
    }
    1.0 + 0.2 * (1.0 + (score / top).log10() / 2.0).clamp(0.0, 1.0)
}

struct Gene {
    haploinsufficient: bool,
}

pub fn run(a: Args) -> Res<()> {
    let dispensable = gene_list(&a.dispensable_genes)?;
    let relevant = gene_list(&a.relevant_genes)?;
    let mut genes: HashMap<String, Gene> = HashMap::new();
    for p in &a.genes {
        let mut t = Tsv::open(p)?;
        let (g, l, h) = (t.col("gene_name")?, t.col("loeuf")?, t.col("haploinsufficiency")?);
        while let Some(r) = t.row()? {
            let hi = field(&r, h).starts_with("sufficient evidence") || num(field(&r, l)).is_some_and(|x| x < 0.35);
            let e = genes.entry(field(&r, g).to_string()).or_insert(Gene { haploinsufficient: false });
            e.haploinsufficient |= hi;
        }
    }
    // record -> gnomAD-SV frequency, allele number, homozygotes
    let mut controls: HashMap<String, (Option<f64>, Option<f64>, Option<f64>)> = HashMap::new();
    for p in &a.frequency {
        let mut t = Tsv::open(p)?;
        let c: Vec<usize> = ["variant_id", "gnomad_sv_status", "gnomad_sv_af", "gnomad_sv_an", "gnomad_sv_homozygotes"]
            .iter().map(|n| t.col(n)).collect::<Res<Vec<_>>>()?;
        while let Some(r) = t.row()? {
            if field(&r, c[1]) == "matched" {
                controls.insert(field(&r, c[0]).to_string(), (num(field(&r, c[2])), num(field(&r, c[3])), num(field(&r, c[4]))));
            }
        }
    }
    // record -> control_AF, control_AN, control_nhomalt of the cohort's own unaffected people (PriVA's control columns)
    let mut cohort_controls: HashMap<String, (Option<f64>, Option<f64>, Option<f64>)> = HashMap::new();
    for p in &a.controls {
        let mut t = Tsv::open(p)?;
        let c: Vec<usize> = ["variant_id", "control_AF", "control_AN", "control_nhomalt"].iter().map(|n| t.col(n))
            .collect::<Res<Vec<_>>>()?;
        while let Some(r) = t.row()? {
            cohort_controls.insert(field(&r, c[0]).to_string(), (num(field(&r, c[1])), num(field(&r, c[2])), num(field(&r, c[3]))));
        }
    }
    // (record, family, gene) -> the second alleles of sv-phase (phase:kind:class:id entries)
    let mut seconds: HashMap<(String, String, String), String> = HashMap::new();
    if let Some(p) = &a.phase {
        let mut t = Tsv::open(p)?;
        let (ci, cf) = (t.col("variant_id")?, t.col("family")?);
        let need = |e: String| format!("{} (a table of sv-phase 0.17.0 or later is needed)", e);
        let (cg, cs) = (t.col("gene_name").map_err(need)?, t.col("second_alleles").map_err(need)?);
        while let Some(r) = t.row()? {
            let s = field(&r, cs);
            if !s.is_empty() && s != "." {
                seconds.insert((field(&r, ci).to_string(), field(&r, cf).to_string(), field(&r, cg).to_string()),
                    s.to_string());
            }
        }
    }
    // family -> gene -> (score, place), and the family's top score
    let mut phenotype: HashMap<String, (HashMap<String, (f64, usize)>, f64)> = HashMap::new();
    let mut rows: Vec<(Vec<String>, HashMap<String, usize>)> = Vec::new();
    let mut header: Vec<String> = Vec::new();
    for p in &a.class {
        let mut t = Tsv::open(p)?;
        for need in ["variant_id", "family", "gene_name", "PVS1", "posterior", "class", "proband_zygosity", "proband_sex",
            "chrom_type"] {
            t.col(need).map_err(|e| format!("{} (a class table of sv-class 0.5.0 or later is needed)", e))?;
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
                    by.entry(field(&r, g).to_string()).or_insert((x, place));
                }
            }
            phenotype.insert(f, (by, top));
        }
    }
    let mut counts = Tally::default();
    // family -> (sort index, posterior, record, cells)
    let mut by_family: HashMap<String, Vec<(f64, f64, String, Vec<String>, &'static str)>> = HashMap::new();
    for (r, c) in &rows {
        let at = |n: &str| field(r, c[n]);
        let (family, gene, id) = (at("family"), at("gene_name"), at("variant_id"));
        let post = num(at("posterior")).unwrap_or(0.0);
        let zyg = at("proband_zygosity");
        let (het, two) = (zyg == "het", zyg == "hom_or_hemi");
        let male = at("proband_sex") == "1";
        let x = at("chrom_type") == "X";
        // the row's own masks (PriVA's hub; a class table before privasv 0.17.0 has none)
        let cell = |n: &str| c.get(n).map_or("", |i| field(r, *i));
        let inh = &Inh::from_hub(cell("variant_inheritance"), cell("variant_penetrance"), false);
        let hi = genes.get(gene).is_some_and(|g| g.haploinsufficient);
        let one_copy_enough = inh.dominant || hi || (x && male && (inh.xlr || inh.xld)) || (x && !male && inh.xld);
        // The penalty reads every affected member when the class table says how many
        // have two copies (user, 29 November 2026); older tables keep the proband.
        let affected_two = c.get("affected_hom_or_hemi_carriers").and_then(|i| field(r, *i).parse::<u64>().ok());
        let (single_copy, penalty_copy_enough) = match affected_two {
            Some(n) => (n == 0, inh.dominant || hi || (x && inh.xld)),
            None => (het, one_copy_enough),
        };
        let lof = at("PVS1").parse::<u8>().unwrap_or(0) > 0;
        let (af, an, hom) = controls.get(id).copied().unwrap_or((None, None, None));
        let (common_gnomad, index_gnomad) = control_common(af, an, hom, two);
        // PriVA's own source of the control values: the cohort's unaffected people
        let (caf, can, chom) = cohort_controls.get(id).copied().unwrap_or((None, None, None));
        let (common_cohort, index_cohort) = control_common(caf, can, chom, two);
        let (common, common_index) = (common_gnomad || common_cohort, index_gnomad.min(index_cohort));
        let common_source = match (common_gnomad, common_cohort) { (true, true) => "gnomad_sv,cohort",
            (true, false) => "gnomad_sv", (false, true) => "cohort", _ => "." };
        let dispensable_index: f64 = if dispensable.contains(gene) { 0.9 } else { 1.0 };
        let relevant_index: f64 = if relevant.contains(gene) { 1.2 } else { 1.0 };
        let (ph_index, ph_place) = match phenotype.get(family) {
            Some((by, top)) => by.get(gene).map_or((1.0, ".".to_string()), |(s, p)| (phenotype_index(*s, *top), p.to_string())),
            None => (1.0, ".".to_string()),
        };
        // the gene's other variants in this family's patients: (copy, kind, class)
        let second_text = seconds.get(&(id.to_string(), family.to_string(), gene.to_string()));
        let partners: Vec<(&str, &str, &str)> = second_text.map(|s| s.split(';').filter_map(|e| {
            let p: Vec<&str> = e.splitn(4, ':').collect();
            (p.len() == 4).then(|| (p[0], p[1], p[2]))
        }).collect()).unwrap_or_default();
        let likely_second = |copies: &[&str]| partners.iter()
            .any(|(ph, _, cl)| copies.contains(ph) && matches!(*cl, "pathogenic" | "likely_pathogenic"));
        let (second_trans, second_unknown) = (likely_second(&["trans", "both"]), likely_second(&["unknown"]));
        let second_uncertain = partners.iter().any(|(ph, _, cl)| *cl == "uncertain" && *ph != "cis");
        let compatibility =
            if post > 0.89 && single_copy && lof && !penalty_copy_enough && !second_trans { 0.9 } else { 1.0 };
        let sort_index = post * common_index * dispensable_index * relevant_index.max(ph_index) * compatibility;
        let likely = matches!(at("class"), "Pathogenic" | "Likely pathogenic");
        let recessive_only = inh.recessive && !one_copy_enough;
        let tier = if common {
            // seen too often in controls to be the cause, whatever the class
            "common_in_controls"
        } else if likely && (two || (het && one_copy_enough)) {
            "strong"
        } else if likely && het && recessive_only {
            if second_trans {
                "second_allele_in_trans"
            } else if second_unknown {
                "second_allele_copy_unknown"
            } else if second_uncertain {
                "second_allele_uncertain"
            } else {
                "one_allele_in_a_recessive_gene"
            }
        } else if likely {
            "pathogenic_class_gene_mode_unknown"
        } else if post >= 0.5 {
            "uncertain_high"
        } else {
            "low"
        };
        counts.add("rows", 1);
        counts.add(format!("tier:{}", tier), 1);
        counts.add("rows_common_in_controls", common as u64);
        counts.add("rows_common_in_gnomad_sv", common_gnomad as u64);
        counts.add("rows_common_in_cohort_controls", common_cohort as u64);
        counts.add("rows_with_a_phenotype_gene", (ph_place != ".") as u64);
        counts.add("rows_with_the_compatibility_penalty", (compatibility < 1.0) as u64);
        counts.add("rows_with_a_second_allele", second_text.is_some() as u64);
        counts.add("rows_with_a_likely_pathogenic_second_allele_in_trans", second_trans as u64);
        let mut cells = r.clone();
        cells.extend([format!("{:.6}", sort_index), if common { "yes" } else { "no" }.to_string(), format!("{:.4}", common_index),
            common_source.to_string(),
            format!("{:.1}", compatibility), format!("{:.1}", dispensable_index), format!("{:.1}", relevant_index),
            format!("{:.4}", ph_index), ph_place, if hi { "yes" } else { "no" }.to_string(),
            if one_copy_enough { "yes" } else { "no" }.to_string(), tier.to_string(),
            second_text.cloned().unwrap_or_else(|| ".".to_string())]);
        by_family.entry(family.to_string()).or_default().push((sort_index, post, id.to_string(), cells, tier));
    }
    let mut out = create(&a.out)?;
    let mut cand = create(&a.out_candidates)?;
    let mut names: Vec<&str> = vec!["family_rank"];
    names.extend(header.iter().map(String::as_str));
    names.extend(["sort_index", "control_common", "control_common_index", "control_common_source",
        "zygosity_inheritance_compatibility",
        "dispensable_gene_index", "relevant_gene_index", "phenotype_gene_index", "phenotype_gene_place", "haploinsufficient",
        "one_lost_copy_can_cause_disease", "candidate_tier", "second_alleles"]);
    put_str(&mut out, &names)?;
    put_str(&mut cand, &names)?;
    let mut families: Vec<&String> = by_family.keys().collect();
    families.sort();
    counts.add("families", families.len() as u64);
    counts.add("families_with_a_phenotype_gene_ranking", families.iter().filter(|f| phenotype.contains_key(**f)).count() as u64);
    let (mut with_strong, mut with_two_hits) = (0u64, 0u64);
    if let Some(dir) = &a.per_family_dir {
        std::fs::create_dir_all(dir).map_err(|e| format!("{}: {}", dir, e))?;
    }
    for f in families {
        let mut list: Vec<&(f64, f64, String, Vec<String>, &'static str)> = by_family[f].iter().collect();
        list.sort_by(|x, y| y.0.partial_cmp(&x.0).unwrap_or(std::cmp::Ordering::Equal)
            .then(y.1.partial_cmp(&x.1).unwrap_or(std::cmp::Ordering::Equal)).then(x.2.cmp(&y.2)));
        with_strong += list.iter().any(|x| x.4 == "strong") as u64;
        with_two_hits += list.iter().any(|x| x.4 == "second_allele_in_trans") as u64;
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
            if i < a.top || !matches!(row.4, "low" | "common_in_controls") {
                writeln!(cand, "{}", line).map_err(|e| e.to_string())?;
                counts.add("candidate_rows", 1);
            }
        }
        if let Some(mut w) = own {
            w.flush().map_err(|e| e.to_string())?;
        }
    }
    counts.add("families_with_a_strong_candidate", with_strong);
    counts.add("families_with_a_second_allele_in_trans", with_two_hits);
    counts.add("second_allele_tables_read", a.phase.is_some() as u64);
    out.flush().map_err(|e| e.to_string())?;
    cand.flush().map_err(|e| e.to_string())?;
    let mut items = vec![("genes_read".to_string(), genes.len().to_string()),
        ("genes_haploinsufficient".to_string(), genes.values().filter(|g| g.haploinsufficient).count().to_string()),
        ("records_with_a_gnomad_sv_site".to_string(), controls.len().to_string()),
        ("records_with_cohort_control_counts".to_string(), cohort_controls.len().to_string())];
    items.extend(counts.rows());
    write_counts(&a.counts, &items)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn controls_and_phenotype_index() {
        // 3,000 of 100,000 alleles: common at 1%, bound near 2.9%, index capped at 0.5
        let (common, index) = control_common(Some(0.03), Some(100000.0), Some(40.0), false);
        assert!(common && index == 0.5, "{}", index);
        let bound = frequency_lower_bound(3000, 100000);
        assert!(bound > 0.0285 && bound < 0.03, "{}", bound);
        // 60% of alleles: the index is 1 minus the lower bound
        let (common, index) = control_common(Some(0.6), Some(10000.0), None, false);
        assert!(common && index > 0.39 && index < 0.42, "{}", index);
        // rare, or no site: no penalty
        assert_eq!(control_common(Some(0.001), Some(100000.0), Some(0.0), false), (false, 1.0));
        assert_eq!(control_common(None, None, None, false), (false, 1.0));
        // a homozygous proband: homozygotes among half the alleles
        assert!(control_common(Some(0.2), Some(100000.0), Some(4000.0), true).0);
        assert!(!control_common(Some(0.2), Some(100000.0), Some(10.0), true).0);
        // the top gene gets 1.2, a gene at a hundredth of the top score 1.0
        assert!((phenotype_index(5.0, 5.0) - 1.2).abs() < 1e-12);
        assert!((phenotype_index(0.5, 5.0) - 1.1).abs() < 1e-12);
        assert!((phenotype_index(0.05, 5.0) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn penalty_reads_every_affected_member() {
        let dir = std::env::temp_dir().join(format!("privasv_rank_affected_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let f = |n: &str| dir.join(n).to_str().unwrap().to_string();
        let head = "variant_id\tfamily\tgene_name\tPVS1\tposterior\tclass\tproband_zygosity\tproband_sex\tchrom_type\t\
            variant_inheritance\tvariant_penetrance\taffected_hom_or_hemi_carriers";
        // P: only a sibling carries one copy; Q: a sibling has two copies; R: one copy in the
        // proband; S: chrX, only a female sibling carries it, the male proband does not.
        std::fs::write(f("class.tsv"), format!("{}\n\
            P\tF1\tREC\t4\t0.9500\tLikely pathogenic\treference\t2\tAUTOSOMAL\trecessive\t\t0\n\
            Q\tF1\tREC\t4\t0.9500\tLikely pathogenic\thet\t2\tAUTOSOMAL\trecessive\t\t1\n\
            R\tF1\tREC\t4\t0.9500\tLikely pathogenic\thet\t2\tAUTOSOMAL\trecessive\t\t0\n\
            S\tF1\tXR\t4\t0.9500\tLikely pathogenic\treference\t1\tX\tx_linked_recessive\t\t0\n", head)).unwrap();
        std::fs::write(f("genes.tsv"), "gene_name\tloeuf\tpli\thaploinsufficiency\nREC\t1.2\t0\t.\nXR\t1.2\t0\t.\n").unwrap();
        run(Args { class: vec![f("class.tsv")], frequency: vec![], genes: vec![f("genes.tsv")], controls: vec![],
            phenotype_genes_dir: None, dispensable_genes: None, relevant_genes: None, phase: None, top: 2,
            out: f("ranked.tsv"), out_candidates: f("candidates.tsv"), per_family_dir: None, counts: f("counts.tsv") }).unwrap();
        let text = std::fs::read_to_string(f("ranked.tsv")).unwrap();
        let header: Vec<&str> = text.lines().next().unwrap().split('\t').collect();
        let (id_at, compat_at) = (header.iter().position(|h| *h == "variant_id").unwrap(),
            header.iter().position(|h| *h == "zygosity_inheritance_compatibility").unwrap());
        let compat = |id: &str| text.lines().skip(1).map(|l| l.split('\t').collect::<Vec<_>>())
            .find(|c| c[id_at] == id).map(|c| c[compat_at].to_string()).unwrap();
        assert_eq!([compat("P"), compat("Q"), compat("R"), compat("S")], ["0.9", "1.0", "0.9", "0.9"], "{}", text);
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn families_are_ranked_and_shortlisted() {
        let dir = std::env::temp_dir().join(format!("privasv_rank_{}", std::process::id()));
        std::fs::create_dir_all(dir.join("ph").join("F1_1")).unwrap();
        let f = |n: &str| dir.join(n).to_str().unwrap().to_string();
        // each row's inheritance from PriVA's hub (sv-class 0.17.0 carries variant_inheritance, variant_penetrance)
        let head = "variant_id\tfamily\tgene_name\tPVS1\tposterior\tclass\tproband_zygosity\tproband_sex\tchrom_type\t\
            variant_inheritance\tvariant_penetrance";
        std::fs::write(f("class.tsv"), format!("{}\n\
            A\tF1\tDOM\t4\t0.9500\tLikely pathogenic\thet\t2\tAUTOSOMAL\tdominant\t\n\
            B\tF1\tREC\t4\t0.9500\tLikely pathogenic\thet\t2\tAUTOSOMAL\trecessive\t\n\
            C\tF1\tREC\t4\t0.9500\tLikely pathogenic\thom_or_hemi\t2\tAUTOSOMAL\trecessive\t\n\
            D\tF1\tHI\t0\t0.6000\tUncertain significance\thet\t2\tAUTOSOMAL\t\t\n\
            E\tF1\tNONE\t0\t0.1000\tUncertain significance\thet\t2\tAUTOSOMAL\t\t\n\
            G\tF2\tHI\t4\t0.9900\tLikely pathogenic\thet\t1\tAUTOSOMAL\t\t\n", head)).unwrap();
        std::fs::write(f("genes.tsv"), "gene_name\tloeuf\tpli\thaploinsufficiency\nHI\t0.2\t1\t.\nREC\t1.2\t0\t.\n\
            DOM\t0.9\t0\tsufficient evidence suggesting dosage sensitivity is associated with clinical phenotype\n").unwrap();
        std::fs::write(f("freq.tsv"), "variant_id\tgnomad_sv_status\tgnomad_sv_af\tgnomad_sv_an\tgnomad_sv_homozygotes\n\
            C\tmatched\t0.03\t100000\t5\n").unwrap();
        // named by the proband, one folder below, as priva hpo-gene-ranking writes it; F10 is another family
        std::fs::write(f("ph/F1_1/F1_1.gene_ranked.tsv"), "gene_symbol\ttotal_score\nREC\t8\nDOM\t0.08\n").unwrap();
        std::fs::write(f("ph/F10_1.gene_ranked.tsv"), "gene_symbol\ttotal_score\nDOM\t9\n").unwrap();
        run(Args { class: vec![f("class.tsv")], frequency: vec![f("freq.tsv")], genes: vec![f("genes.tsv")], controls: vec![],
            phenotype_genes_dir: Some(f("ph")), dispensable_genes: None,
            relevant_genes: None, phase: None, top: 2, out: f("ranked.tsv"), out_candidates: f("candidates.tsv"),
            per_family_dir: Some(f("per_family")), counts: f("counts.tsv") }).unwrap();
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
        // F1: C is homozygous in a recessive phenotype gene (0.95 x 1.2; its 3% site is not common for a homozygous
        // proband with 5 homozygotes); then B (one copy, recessive only: x 0.9 x 1.2), then A (dominant, no bonus), D, E
        assert_eq!(order, [("F1", "C"), ("F1", "B"), ("F1", "A"), ("F1", "D"), ("F1", "E"), ("F2", "G")]
            .map(|(a, b)| (a.to_string(), b.to_string())), "{}", text);
        // without the last column (second_alleles)
        let row = |id: &str| text.lines().find(|l| l.split('\t').nth(1) == Some(id)).map(|l| l.rsplit_once('\t').unwrap().0)
            .unwrap().to_string();
        assert!(row("C").ends_with("\tstrong") && row("C").starts_with("1\tC\t"), "{}", row("C"));
        assert!(row("B").ends_with("\tno\tno\tone_allele_in_a_recessive_gene") && row("B").contains("\t.\t0.9\t1.0\t1.0\t1.2000\t1\t"), "{}", row("B"));
        assert!(row("A").ends_with("\tyes\tyes\tstrong"), "{}", row("A"));
        assert!(row("D").ends_with("\tyes\tyes\tuncertain_high"), "{}", row("D"));
        assert!(row("G").ends_with("\tstrong"), "{}", row("G"));
        // candidates: every tier above low, and the first two rows of each family
        let cand = std::fs::read_to_string(f("candidates.tsv")).unwrap();
        assert_eq!(cand.lines().count(), 1 + 5, "{}", cand);
        assert!(!cand.contains("\nE\t") && !cand.lines().any(|l| l.split('\t').nth(1) == Some("E")));
        let c = std::fs::read_to_string(f("counts.tsv")).unwrap();
        for line in ["families\t2", "families_with_a_strong_candidate\t2", "tier:strong\t3", "genes_haploinsufficient\t2",
            "families_with_a_phenotype_gene_ranking\t1"] {
            assert!(c.lines().any(|l| l == line), "{} not in\n{}", line, c);
        }
        // the cohort's own unaffected people: A is carried on 30 of 150 control alleles, far above 1%
        std::fs::write(f("controls.tsv"), "variant_id\tcontrol_AC\tcontrol_AN\tcontrol_AF\tcontrol_nhomalt\n\
            A\t30\t150\t0.200000\t4\nB\t1\t150\t0.006667\t0\n").unwrap();
        run(Args { class: vec![f("class.tsv")], frequency: vec![f("freq.tsv")], genes: vec![f("genes.tsv")],
            controls: vec![f("controls.tsv")], phenotype_genes_dir: Some(f("ph")),
            dispensable_genes: None, relevant_genes: None, phase: None, top: 2, out: f("ranked2.tsv"),
            out_candidates: f("candidates2.tsv"), per_family_dir: None, counts: f("counts2.tsv") }).unwrap();
        let text = std::fs::read_to_string(f("ranked2.tsv")).unwrap();
        // without the last column (second_alleles)
        let row = |id: &str| text.lines().find(|l| l.split('\t').nth(1) == Some(id)).map(|l| l.rsplit_once('\t').unwrap().0)
            .unwrap().to_string();
        assert!(row("A").ends_with("\tcommon_in_controls") && row("A").contains("\tyes\t0.5000\tcohort\t"), "{}", row("A"));
        assert!(row("B").ends_with("\tone_allele_in_a_recessive_gene") && row("B").contains("\tno\t1.0000\t.\t"), "{}", row("B"));
        let cand = std::fs::read_to_string(f("candidates2.tsv")).unwrap();
        assert!(!cand.lines().any(|l| l.split('\t').nth(1) == Some("A")), "{}", cand);
        let c = std::fs::read_to_string(f("counts2.tsv")).unwrap();
        for line in ["tier:common_in_controls\t1", "rows_common_in_cohort_controls\t1", "records_with_cohort_control_counts\t2"] {
            assert!(c.lines().any(|l| l == line), "{} not in\n{}", line, c);
        }
        // second alleles of sv-phase: B (one copy in a recessive gene) has a likely pathogenic small variant on the
        // other copy: two hits, no penalty, ranked above C; in F3 the copy is unknown, in F4 only an uncertain one
        std::fs::write(f("class3.tsv"), format!("{}\n\
            B\tF1\tREC\t4\t0.9500\tLikely pathogenic\thet\t2\tAUTOSOMAL\trecessive\t\n\
            C\tF1\tREC\t4\t0.9400\tLikely pathogenic\thom_or_hemi\t2\tAUTOSOMAL\trecessive\t\n\
            B\tF3\tREC\t4\t0.9500\tLikely pathogenic\thet\t2\tAUTOSOMAL\trecessive\t\n\
            B\tF4\tREC\t4\t0.9500\tLikely pathogenic\thet\t2\tAUTOSOMAL\trecessive\t\n\
            B\tF5\tREC\t4\t0.9500\tLikely pathogenic\thet\t2\tAUTOSOMAL\trecessive\t\n", head)).unwrap();
        // sv-phase 0.17.0: one row per record, family and gene
        std::fs::write(f("phase.tsv"), "variant_id\tfamily\tgene_name\tis_pathogenic\tin_cis_pathogenic\tin_trans_pathogenic\t\
            phase_partners\tsecond_alleles\n\
            B\tF1\tREC\tyes\t0\t0\t.\tcis:small:uncertain:chr1:950:C-G;trans:small:likely_pathogenic:chr1:900:A-T\n\
            B\tF3\tREC\tyes\t0\t0\t.\tunknown:small:pathogenic:chr1:900:A-T\n\
            B\tF4\tREC\tyes\t0\t0\t.\tunknown:small:uncertain:chr1:950:C-G\n\
            B\tF5\tREC\tyes\t0\t0\t.\tcis:sv:likely_pathogenic:X\n").unwrap();
        run(Args { class: vec![f("class3.tsv")], frequency: vec![], genes: vec![f("genes.tsv")], controls: vec![],
            phenotype_genes_dir: None, dispensable_genes: None, relevant_genes: None,
            phase: Some(f("phase.tsv")), top: 1, out: f("ranked3.tsv"), out_candidates: f("candidates3.tsv"),
            per_family_dir: None, counts: f("counts3.tsv") }).unwrap();
        let text = std::fs::read_to_string(f("ranked3.tsv")).unwrap();
        let tier = |id: &str, fam: &str| -> (String, String, String) {
            let l = text.lines().find(|l| { let c: Vec<&str> = l.split('\t').collect(); c[1] == id && c[2] == fam }).unwrap();
            let c: Vec<&str> = l.split('\t').collect();
            (c[0].to_string(), c[c.len() - 2].to_string(), c[c.len() - 1].to_string())
        };
        assert_eq!(tier("B", "F1"), ("1".to_string(), "second_allele_in_trans".to_string(),
            "cis:small:uncertain:chr1:950:C-G;trans:small:likely_pathogenic:chr1:900:A-T".to_string()), "{}", text);
        assert_eq!(tier("C", "F1").1, "strong");
        assert_eq!(tier("B", "F3").1, "second_allele_copy_unknown");
        assert_eq!(tier("B", "F4").1, "second_allele_uncertain");
        assert_eq!(tier("B", "F5").1, "one_allele_in_a_recessive_gene");
        let c = std::fs::read_to_string(f("counts3.tsv")).unwrap();
        for line in ["families_with_a_second_allele_in_trans\t1", "rows_with_a_second_allele\t4",
            "rows_with_a_likely_pathogenic_second_allele_in_trans\t1", "rows_with_the_compatibility_penalty\t3"] {
            assert!(c.lines().any(|l| l == line), "{} not in\n{}", line, c);
        }
        std::fs::remove_dir_all(&dir).ok();
    }
}
