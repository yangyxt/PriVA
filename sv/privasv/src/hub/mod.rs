//! The gene-condition hub of PriVA, copied into PriVA-SV (user, 29 November
//! 2026: "I guess you just copy the variant-effect-inheritance/penetrance whole
//! loop of judgment code from PriVA rust bin to PriVASV rust bin and make it a
//! module ... The inference of effect on variants can be another relatively
//! independent module inside the whole decision flow. So in PriVA-SV, you
//! change it with SV adapted code. But for the rest gene-level evidence
//! collection and considerations pls replicate the established ones.").
//!
//! For each SV x transcript row, in order:
//!   1. the consequence (the criteria table's judgement columns);
//!   2. the effect, LoF, in-frame lengthening or unknown (`sv_effect`, PriVA-SV's own module in
//!      the place of PriVA's `infer_query_variant_effect`);
//!   3. the gene's conditions whose mechanism the effect allows, and from them
//!      the row's inheritance and penetrance, with the gene's ClinGen and LOEUF
//!      when no condition names an inheritance (`annotation`, `conditions`,
//!      copied from PriVA);
//!   4. the 13 masks (`masks`, copied from PriVA), which feed every
//!      inheritance-based criterion of sv-class and the ranking.
//! The gene-level evidence (the condition cache, ClinGen dosage, LOEUF, HGNC
//! symbols) is read with PriVA's own files and rules (`resources`) and looked
//! up once per gene. Every file names the PriVA source it is copied from.
pub mod annotation;
pub mod common;
pub mod conditions;
pub mod masks;
pub mod penetrance;
pub mod resources;
pub mod sv_effect;

use crate::io::{create, field, put, put_str, write_counts, Res, Tsv};
use crate::text::Tally;
use annotation::{annotate_row, GeneInputs, HubRow};
use clap::Args as ClapArgs;
use conditions::{condition_cache_mechanism_assertions, gene_has_lof_mechanism_history, ConditionAssertion};
use resources::{load_clingen, load_loeuf, ConditionCache, HgncResolver, OrderedMap};
use serde_json::Value;
use std::collections::HashMap;
use std::io::Write;
use sv_effect::{sv_effect, SvEffect};

/// One gene's looked-up evidence.
struct Gene {
    known: bool,
    assertions: Vec<ConditionAssertion>,
    lof_history: bool,
    scope_review: bool,
    haploinsufficiency_score: Option<i128>,
    loeuf: Option<f64>,
}

/// The hub: PriVA's resources and each gene's evidence, read once.
pub struct Hub {
    resolver: HgncResolver,
    cache: ConditionCache,
    clingen: OrderedMap<Option<i128>>,
    loeuf: OrderedMap<f64>,
    genes: HashMap<String, Gene>,
}

/// PriVA's scope rule for the frequency criteria (`HPO_scope_review_required`
/// of PriVA's HPO table): a gene with a condition kept for review. The rule
/// privasv's gene table used since 22 November 2026.
fn scope_review(gene_record: &Value) -> bool {
    gene_record.get("conditions").and_then(Value::as_object).into_iter().flat_map(|o| o.values())
        .any(|c| c["priva_scope"]["decision"] == "review")
}

impl Hub {
    pub fn load(condition_cache: &str, hgnc_table: &str, clingen_dosage: &str, loeuf_table: &str) -> Res<Hub> {
        let resolver = HgncResolver::load(hgnc_table)?;
        let cache = ConditionCache::read(condition_cache, &resolver)?;
        let clingen = load_clingen(clingen_dosage, &resolver)?;
        let loeuf = load_loeuf(loeuf_table, &resolver)?;
        Ok(Hub { resolver, cache, clingen, loeuf, genes: HashMap::new() })
    }

    /// `hub.resolve_symbol(gene)` (an ambiguous query is warned about and kept).
    pub fn resolve(&self, symbol: &str) -> String {
        self.resolver.resolve(symbol, true)
    }

    fn gene(&mut self, symbol: &str) -> &Gene {
        if !self.genes.contains_key(symbol) {
            let empty = Value::Object(Default::default());
            let record = self.cache.gene(symbol).unwrap_or(&empty);
            let gene = Gene {
                known: self.cache.gene(symbol).is_some(),
                assertions: condition_cache_mechanism_assertions(record),
                lof_history: gene_has_lof_mechanism_history(record),
                scope_review: scope_review(record),
                haploinsufficiency_score: self.clingen.get(symbol).copied().flatten(),
                loeuf: self.loeuf.get(symbol).copied(),
            };
            self.genes.insert(symbol.to_string(), gene);
        }
        &self.genes[symbol]
    }

    /// The hub's columns for one SV x transcript row: the resolved symbol, the
    /// row, whether the gene is in the condition cache, and the gene's scope rule.
    pub fn row(&mut self, gene_name: &str, chromosome: &str, effect: SvEffect) -> (String, HubRow, bool, bool) {
        let symbol = self.resolve(gene_name);
        let gene = self.gene(&symbol);
        let inputs = GeneInputs { assertions: &gene.assertions, lof_history: gene.lof_history,
            haploinsufficiency_score: gene.haploinsufficiency_score, loeuf: gene.loeuf };
        let row = annotate_row(&inputs, &effect.as_effect(), chromosome);
        let (known, review) = (gene.known, gene.scope_review);
        (symbol, row, known, review)
    }
}

/// The hub table's columns: the row's keys, the effect, PriVA's 16 hub
/// columns, and the gene's scope rule and presence in the condition cache.
pub const HUB_COLUMNS: [&str; 23] = ["variant_id", "transcript_id", "gene_name", "hub_symbol", "sv_effect",
    "var_plausible_patho_mechs", "variant_effect", "variant_lof_score", "variant_gof_score", "variant_dn_score",
    "variant_mechanism_exclusive", "variant_exact_mechanisms", "variant_mechanism_applicable",
    "variant_mechanism_uncertain", "variant_condition_ids", "variant_condition_histories", "variant_inheritance",
    "variant_inheritance_basis", "variant_x_linked", "variant_penetrance", "gene_lof_mechanism_history",
    "scope_review_required", "gene_in_condition_cache"];

fn word(b: bool) -> &'static str {
    if b { "true" } else { "false" }
}

#[derive(ClapArgs)]
pub struct Args {
    /// Criteria tables of acmg-criteria (one per cohort file): one row per SV
    /// and transcript, with gene_name, chrom and the judgement columns
    #[arg(long, num_args = 1.., required = true)]
    pub criteria: Vec<String>,
    /// PriVA's hpo_condition_mechanism_cache.json.gz (data/patho_mechanism)
    #[arg(long)]
    pub condition_cache: String,
    /// PriVA's HGNC table (data/hgnc/hgnc_non_alt_loci_set_sha256_890b18743cc8.tsv)
    #[arg(long)]
    pub hgnc_table: String,
    /// PriVA's ClinGen dosage table (data/clingen/gene_dosage_sensitivity.hg19.tsv)
    #[arg(long)]
    pub clingen_dosage: String,
    /// PriVA's LOEUF table (data/loeuf/loeuf_dataset.tsv.gz)
    #[arg(long)]
    pub loeuf_table: String,
    #[arg(long)]
    pub out: String,
    #[arg(long)]
    pub counts: String,
}

/// `privasv mechanism-hub`: the hub's columns for every SV x transcript row of
/// the criteria tables.
pub fn run(a: Args) -> Res<()> {
    let mut hub = Hub::load(&a.condition_cache, &a.hgnc_table, &a.clingen_dosage, &a.loeuf_table)?;
    let mut out = create(&a.out)?;
    put_str(&mut out, &HUB_COLUMNS)?;
    let mut counts = Tally::default();
    for path in &a.criteria {
        let mut t = Tsv::open(path)?;
        let c: Vec<usize> = ["variant_id", "transcript_id", "gene_name", "chrom", "message_state", "tree_frame",
            "tree_length", "stop_codon_state"].iter().map(|n| t.col(n))
            .collect::<Res<Vec<_>>>().map_err(|e| format!("{} (a criteria table of privasv 0.17.0 or later is needed)", e))?;
        while let Some(r) = t.row()? {
            let at = |i: usize| field(&r, c[i]);
            let effect = sv_effect(at(4), at(5), at(6), at(7));
            let gene_name = if at(2) == "." { "" } else { at(2) };
            let (symbol, h, known, review) = hub.row(gene_name, at(3), effect);
            counts.add("rows", 1);
            counts.add(format!("sv_effect:{}", effect.word()), 1);
            counts.add(format!("inheritance_basis:{}", h.inheritance_basis), 1);
            counts.add("rows_with_an_inheritance", (!h.inheritance.is_empty()) as u64);
            counts.add("rows_gene_in_condition_cache", known as u64);
            let e = &h.effect;
            put(&mut out, &[at(0).to_string(), at(1).to_string(), at(2).to_string(), symbol, effect.word().to_string(),
                h.plausible.clone(), e.variant_effect.clone(), e.scores[0].to_string(), e.scores[1].to_string(),
                e.scores[2].to_string(), if e.exclusive { "True" } else { "False" }.to_string(), e.exact.clone(),
                h.applicable.clone(), h.uncertain.clone(), h.condition_ids.clone(), h.condition_histories.clone(),
                h.inheritance.clone(), h.inheritance_basis.to_string(), word(h.x_linked).to_string(), h.penetrance.clone(),
                word(h.gene_lof_mechanism_history).to_string(), word(review).to_string(), word(known).to_string()])?;
        }
    }
    out.flush().map_err(|e| e.to_string())?;
    let mut items = vec![("genes_looked_up".to_string(), hub.genes.len().to_string()),
        ("genes_in_condition_cache".to_string(), hub.genes.values().filter(|g| g.known).count().to_string())];
    items.extend(counts.rows());
    write_counts(&a.counts, &items)
}

/// One row of the hub table, as sv-class and sv-rank read it.
#[derive(Clone, Debug, Default)]
pub struct HubCells {
    pub sv_effect: String,
    pub inheritance: String,
    pub penetrance: String,
    pub inheritance_basis: String,
    pub scope_review: bool,
    pub known: bool,
    /// The conditions that decided the row (PriVA's variant_condition_ids and
    /// variant_condition_histories), shown in the class and family tables
    /// for review (user, 30 November 2026)
    pub condition_ids: String,
    pub condition_histories: String,
}

/// The hub table by (variant_id, transcript_id).
pub fn load_hub_table(paths: &[String]) -> Res<HashMap<(String, String), HubCells>> {
    let mut m = HashMap::new();
    for path in paths {
        let mut t = Tsv::open(path)?;
        let c: Vec<usize> = ["variant_id", "transcript_id", "sv_effect", "variant_inheritance", "variant_penetrance",
            "variant_inheritance_basis", "scope_review_required", "gene_in_condition_cache", "variant_condition_ids",
            "variant_condition_histories"].iter().map(|n| t.col(n))
            .collect::<Res<Vec<_>>>()?;
        while let Some(r) = t.row()? {
            let at = |i: usize| field(&r, c[i]).to_string();
            m.insert((at(0), at(1)), HubCells { sv_effect: at(2), inheritance: at(3), penetrance: at(4),
                inheritance_basis: at(5), scope_review: at(6) == "true", known: at(7) == "true", condition_ids: at(8),
                condition_histories: at(9) });
        }
    }
    Ok(m)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn one_gene_three_effects() {
        let dir = std::env::temp_dir().join(format!("privasv_hub_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = |n: &str| dir.join(n).to_str().unwrap().to_string();
        std::fs::write(p("hgnc.tsv"), "hgnc_id\tsymbol\tprev_symbol\nHGNC:1\tGAIN\tOLDGAIN\nHGNC:2\tHI\t\n").unwrap();
        std::fs::write(p("clingen.tsv"), "#Gene Symbol\tHaploinsufficiency Score\nHI\t3\n").unwrap();
        std::fs::write(p("loeuf.tsv"), "#gene\tcanonical\toe_lof_upper\nGAIN\ttrue\t0.9\nHI\ttrue\t0.9\n").unwrap();
        // GAIN: a dominant condition by gain of function only, and a recessive one without a mechanism
        std::fs::write(p("cache.json"), r#"{"_meta": {"schema_version": "1.2"}, "genes": {
            "GAIN": {"conditions": {
                "OMIM:1": {"priva_scope": {"decision": "include"}, "inheritance": {"modes": ["autosomal_dominant"]},
                    "penetrance": {"statuses": ["complete"]},
                    "pathogenic_mechanisms": {"GOF": {"evidence": [{"source": "G2P_DDG2P",
                        "allelic_requirement": "monoallelic_autosomal", "mechanism_confidence": "high"}]}}},
                "OMIM:2": {"priva_scope": {"decision": "include"}, "inheritance": {"modes": ["autosomal_recessive"]}}}},
            "HI": {"conditions": {
                "OMIM:3": {"priva_scope": {"decision": "include"}, "inheritance": {"modes": ["autosomal_dominant"]},
                    "pathogenic_mechanisms": {"GOF": {"evidence": [{"source": "G2P_DDG2P",
                        "allelic_requirement": "monoallelic_autosomal"}]}}}}}}}"#).unwrap();
        let mut hub = Hub::load(&p("cache.json"), &p("hgnc.tsv"), &p("clingen.tsv"), &p("loeuf.tsv")).unwrap();
        // a loss reaches the recessive condition only (no mechanism stated: unresolved)
        let (symbol, lof, known, _) = hub.row("OLDGAIN", "chr1", SvEffect::Lof);
        assert_eq!((symbol.as_str(), known), ("GAIN", true));
        assert_eq!((lof.inheritance.as_str(), lof.inheritance_basis), ("recessive", "unresolved_condition_history"));
        // an in-frame lengthening (PriVA's "uncertain", user 30 November 2026): every condition, none applicable
        let (_, gof, _, _) = hub.row("GAIN", "chr1", SvEffect::InFrameLengthening);
        assert_eq!(gof.inheritance, "dominant;recessive");
        assert_eq!(gof.penetrance, "complete");
        assert_eq!((gof.applicable.as_str(), gof.uncertain.as_str()), ("", "dominant_GOF;recessive"));
        // unknown: the gene's inheritance for every mechanism
        let (_, unknown, _, _) = hub.row("GAIN", "chr1", SvEffect::Unknown);
        assert_eq!(unknown.inheritance, "dominant;recessive");
        // a loss in a gene whose only condition is a gain of function: the gene's constraint decides (ClinGen 3)
        let (_, hi, _, _) = hub.row("HI", "chr1", SvEffect::Lof);
        assert_eq!((hi.inheritance.as_str(), hi.inheritance_basis), ("dominant", "gene_constraint"));
        // an in-frame lengthening in a gene without any condition: LoF stays possible, so the gene's constraint
        // decides, as for PriVA's "uncertain" (LOF score 1)
        let (_, none, known, _) = hub.row("NOTAGENE", "chr1", SvEffect::InFrameLengthening);
        assert_eq!((none.inheritance.as_str(), none.inheritance_basis, known), ("recessive", "gene_constraint", false));
        // a loss without any condition, on chrX: the constraint's X rule
        let (_, x, _, _) = hub.row("NOTAGENE", "chrX", SvEffect::Lof);
        assert_eq!((x.inheritance.as_str(), x.x_linked), ("x_linked_unspecified", true));
        let m = masks::variant_condition_masks(&gof.inheritance, &gof.penetrance);
        assert!(m.has_dominant && m.has_recessive && m.has_complete_penetrance);
        std::fs::remove_dir_all(&dir).ok();
    }
}
