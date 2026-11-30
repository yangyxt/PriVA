//! Copied from PriVA `rust/src/acmg_step/gene_mechanism_annotation.rs` (branch
//! feature/nextflow-rust-migration at 8839dba), itself converted from
//! `scripts/gene_mechanism_annotation.py`: the per-row chain that writes the
//! hub's 16 columns. Copied: `select_condition_histories_for_variant`,
//! `_classify_variant_applicability`, `_mechanism_profile_tag`,
//! `_compact_profile_tags` and the body of the row loop of
//! `annotate_gene_mechanism_categories`. The variant's own effect is the input
//! `Effect`: in PriVA it comes from `infer_query_variant_effect`; in PriVA-SV
//! from `sv_effect` (the user's design of 29 November 2026).
use super::common::{clean_text, deduplicate_by, exact_mechanisms_from_effect, join_distinct, UNRESOLVED_MECHANISM,
    VARIANT_MECHANISM_SCORE_KEYS};
use super::conditions::{gene_inheritance_from_constraint, normalize_inheritance_histories, normalize_penetrance,
    ConditionAssertion, NON_MENDELIAN_INHERITANCE};

/// The variant's effect as the hub reads it (`QueryEffect` of PriVA): the
/// effect label, the LOF, GOF and DOMINANT_NEGATIVE scores, whether the
/// mechanism is established exclusively, and the exact mechanisms.
#[derive(Clone, Debug, PartialEq)]
pub struct Effect {
    pub variant_effect: String,
    pub scores: [i64; 3],
    pub exclusive: bool,
    pub exact: String,
}

/// One condition history a variant's mechanism reaches.
#[derive(Clone, Debug, PartialEq)]
pub struct History {
    pub mechanism: String,
    pub condition: String,
    pub inheritance: String,
    pub x_linked: bool,
    pub penetrance: &'static str,
}

/// `select_condition_histories_for_variant(assertions, variant_effect=...)`:
/// the histories whose mechanism the variant's effect allows (exact mechanisms,
/// LOF for a predicted loss, all three for an uncertain effect), and every
/// `UNRESOLVED` history; one per normalised inheritance.
pub fn select_condition_histories_for_variant(assertions: &[ConditionAssertion], variant_effect: &str) -> Vec<History> {
    let effect = clean_text(variant_effect);
    let exact = exact_mechanisms_from_effect(&effect);
    let allowed: Vec<String> = if !exact.is_empty() {
        exact
    } else if effect == "predicted_LOF_high_confidence" {
        vec!["LOF".to_owned()]
    } else if effect == "uncertain" {
        VARIANT_MECHANISM_SCORE_KEYS.iter().map(|k| (*k).to_owned()).collect()
    } else {
        Vec::new()
    };
    let mut histories = Vec::new();
    for assertion in assertions {
        let mechanism = clean_text(&assertion.mechanism).to_uppercase();
        if mechanism != UNRESOLVED_MECHANISM && !allowed.contains(&mechanism) {
            continue;
        }
        let context = &assertion.context;
        for (inheritance, x_linked) in
            normalize_inheritance_histories(&assertion.allelic_requirement, &context.hpo_inheritance_modes) {
            let condition =
                if context.hpo_disease_id.is_empty() { &assertion.source_condition_id } else { &context.hpo_disease_id };
            let penetrance_values =
                if context.penetrance_statuses.is_empty() { &context.penetrance_hpo_ids } else { &context.penetrance_statuses };
            histories.push(History { mechanism: mechanism.clone(), condition: clean_text(condition), inheritance,
                x_linked, penetrance: normalize_penetrance(penetrance_values) });
        }
    }
    histories
}

/// `_mechanism_profile_tag(history)`: `<inheritance>_<MECHANISM>` (DN for
/// dominant negative), the inheritance alone for an unresolved mechanism, and
/// nothing for a non-Mendelian inheritance.
fn mechanism_profile_tag(history: &History) -> String {
    let inheritance = clean_text(&history.inheritance);
    if NON_MENDELIAN_INHERITANCE.contains(&inheritance.as_str()) {
        return String::new();
    }
    let mut mechanism = clean_text(&history.mechanism).to_uppercase();
    if mechanism.is_empty() {
        mechanism = "UNRESOLVED".to_owned();
    }
    if mechanism == "UNRESOLVED" {
        return if inheritance.is_empty() { "uncertain".to_owned() } else { inheritance };
    }
    if mechanism == "DOMINANT_NEGATIVE" {
        mechanism = "DN".to_owned();
    }
    if inheritance.is_empty() { mechanism } else { format!("{}_{}", inheritance, mechanism) }
}

/// `_compact_profile_tags(histories)`: the distinct tags, without a bare
/// inheritance or a bare mechanism that a qualified tag already names, and
/// without `uncertain`.
fn compact_profile_tags(histories: &[History]) -> Vec<String> {
    let mut tags: Vec<String> = Vec::new();
    for history in histories {
        let tag = mechanism_profile_tag(history);
        if !tag.is_empty() && !tags.contains(&tag) {
            tags.push(tag);
        }
    }
    const INHERITANCE_VALUES: [&str; 7] = ["x_linked_recessive", "x_linked_dominant", "x_linked_unspecified",
        "mitochondrial", "recessive", "dominant", "y_linked"];
    let split = |tag: &str| -> (String, String) {
        for inheritance in INHERITANCE_VALUES {
            if let Some(mechanism) = tag.strip_prefix(&format!("{}_", inheritance)) {
                return (inheritance.to_owned(), mechanism.to_owned());
            }
        }
        (String::new(), String::new())
    };
    let mut inheritance_with_mechanism: Vec<String> = Vec::new();
    let mut qualified_mechanisms: Vec<String> = Vec::new();
    for tag in &tags {
        let (inheritance, mechanism) = split(tag);
        if !mechanism.is_empty() {
            inheritance_with_mechanism.push(inheritance);
            qualified_mechanisms.push(mechanism);
        }
    }
    tags.into_iter()
        .filter(|t| !inheritance_with_mechanism.contains(t) && !qualified_mechanisms.contains(t) && t != "uncertain")
        .collect()
}

/// What `_classify_variant_applicability` returns, each a `;`-joined text.
#[derive(Clone, Debug, PartialEq)]
pub struct Applicability {
    pub plausible: String,
    pub applicable: String,
    pub uncertain: String,
}

/// `_classify_variant_applicability(histories, scores)`: a history whose
/// mechanism the variant scores 2 is applicable, any other uncertain.
fn classify_variant_applicability(histories: &[History], scores: [i64; 3]) -> Applicability {
    let mut applicable: Vec<String> = Vec::new();
    let mut uncertain: Vec<String> = Vec::new();
    for history in histories {
        let mechanism = clean_text(&history.mechanism).to_uppercase();
        let score = VARIANT_MECHANISM_SCORE_KEYS.iter().position(|k| *k == mechanism).map_or(0, |i| scores[i]);
        let established = mechanism != UNRESOLVED_MECHANISM && score == 2;
        let tag = mechanism_profile_tag(history);
        if tag.is_empty() {
            continue;
        }
        let target = if established { &mut applicable } else { &mut uncertain };
        if !target.contains(&tag) {
            target.push(tag);
        }
    }
    Applicability { plausible: compact_profile_tags(histories).join(";"), applicable: applicable.join(";"),
        uncertain: uncertain.join(";") }
}

/// The hub's columns for one row: `var_plausible_patho_mechs` and the 15
/// `VARIANT_MECHANISM_OUTPUT_COLUMNS`.
#[derive(Clone, Debug, PartialEq)]
pub struct HubRow {
    pub plausible: String,
    pub effect: Effect,
    pub applicable: String,
    pub uncertain: String,
    pub condition_ids: String,
    pub condition_histories: String,
    pub inheritance: String,
    pub inheritance_basis: &'static str,
    pub x_linked: bool,
    pub penetrance: String,
    pub gene_lof_mechanism_history: bool,
}

/// The gene-level inputs of one row, looked up once per gene: the gene's
/// assertions, its loss-of-function history, its ClinGen haploinsufficiency
/// score and its LOEUF.
pub struct GeneInputs<'a> {
    pub assertions: &'a [ConditionAssertion],
    pub lof_history: bool,
    pub haploinsufficiency_score: Option<i128>,
    pub loeuf: Option<f64>,
}

/// The body of the row loop of `annotate_gene_mechanism_categories`, for one
/// row: the histories the effect reaches, their applicability, and the
/// variant's inheritance and penetrance, with the gene's constraint when no
/// history names an inheritance.
pub fn annotate_row(gene: &GeneInputs, effect: &Effect, chromosome: &str) -> HubRow {
    let histories = deduplicate_by(select_condition_histories_for_variant(gene.assertions, &effect.variant_effect),
        |h| (clean_text(&h.mechanism), clean_text(&h.condition), clean_text(&h.inheritance), h.x_linked,
            clean_text(h.penetrance)));
    let applicability = classify_variant_applicability(&histories, effect.scores);
    let lowered = clean_text(chromosome).to_lowercase();
    let row_chromosome = lowered.strip_prefix("chr").unwrap_or(&lowered).to_string();
    let mut matched_inheritance: Vec<String> = Vec::new();
    for history in &histories {
        if !history.inheritance.is_empty() && !matched_inheritance.contains(&history.inheritance) {
            matched_inheritance.push(history.inheritance.clone());
        }
    }
    let mut matched_x_linked = row_chromosome == "x" || histories.iter().any(|h| h.x_linked);
    let basis;
    if !matched_inheritance.is_empty() {
        let mechanisms: Vec<String> = histories.iter().map(|h| clean_text(&h.mechanism).to_uppercase()).collect();
        let known = mechanisms.iter().any(|m| m != UNRESOLVED_MECHANISM);
        let unresolved = mechanisms.iter().any(|m| m == UNRESOLVED_MECHANISM);
        basis = if known && unresolved {
            "matched_and_unresolved_history"
        } else if unresolved {
            "unresolved_condition_history"
        } else {
            "matched_history"
        };
    } else if !histories.is_empty() || effect.scores[0] >= 1 {
        // a condition matched without an inheritance, or none matched for a
        // plausibly loss-of-function variant: the gene's constraint fills in
        let inferred = gene_inheritance_from_constraint(gene.haploinsufficiency_score, gene.loeuf, chromosome);
        if !inferred.is_empty() {
            matched_inheritance = vec![inferred.to_owned()];
        }
        matched_x_linked = inferred.starts_with("x_");
        basis = "gene_constraint";
    } else {
        matched_x_linked = row_chromosome == "x";
        basis = "mechanism_mismatch";
    }
    let entries: Vec<String> = histories.iter().filter(|h| !h.condition.is_empty()).map(|h| {
        let mechanism = if h.mechanism == "DOMINANT_NEGATIVE" { "DN" } else { h.mechanism.as_str() };
        let inheritance = if h.inheritance.is_empty() { "unknown" } else { h.inheritance.as_str() };
        [h.condition.as_str(), mechanism, inheritance, h.penetrance].join("|")
    }).collect();
    HubRow {
        plausible: applicability.plausible,
        effect: effect.clone(),
        applicable: applicability.applicable,
        uncertain: applicability.uncertain,
        condition_ids: join_distinct(histories.iter().map(|h| h.condition.as_str()).filter(|c| !c.is_empty())),
        condition_histories: join_distinct(entries.iter().map(String::as_str)),
        inheritance: matched_inheritance.join(";"),
        inheritance_basis: basis,
        x_linked: matched_x_linked,
        penetrance: join_distinct(histories.iter().map(|h| h.penetrance).filter(|p| !p.is_empty())),
        gene_lof_mechanism_history: gene.lof_history,
    }
}
