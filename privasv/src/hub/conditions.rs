//! Copied from PriVA `rust/src/acmg_step/gene_mechanism_conditions.rs` (branch
//! feature/nextflow-rust-migration at 8839dba), itself converted from
//! `scripts/gene_mechanism_conditions.py`: the condition cache's assertions,
//! inheritance and penetrance normalisation. The functions on the hub's path:
//! `condition_cache_context`, `condition_cache_mechanism_assertions` (with
//! `_hpo_allelic_requirements` and `_condition_allelic_requirements`),
//! `normalize_inheritance`, `normalize_inheritance_histories`,
//! `gene_has_lof_mechanism_history`, `gene_inheritance_from_constraint` and
//! `normalize_penetrance`. The rules are PriVA's line by line; where PriVA
//! raises Python's error on a value of the wrong kind, the value is read as
//! missing here.
use super::common::{clean_json, clean_text, deduplicate_by, truthy, CANONICAL_MECHANISMS, CONDITION_MECHANISM_SOURCES,
    HPO_CACHE_INHERITANCE_LABELS, UNRESOLVED_MECHANISM};
use serde_json::Value;
use std::collections::BTreeSet;
use std::rc::Rc;

/// Inheritance values that are germline but not single-gene.
pub const NON_MENDELIAN_INHERITANCE: [&str; 4] = ["non_mendelian", "polygenic", "digenic", "oligogenic"];
const X_LINKED_INHERITANCE: [&str; 3] = ["x_linked_recessive", "x_linked_dominant", "x_linked_unspecified"];

// ------------------------------------------------------------- JSON access as Python reads it

/// `value if isinstance(value, dict) else None`.
fn dict_or_none(value: Option<&Value>) -> Option<&Value> {
    value.filter(|v| v.is_object())
}

/// `for item in (value or [])` over a list; anything else gives nothing.
fn items_or_empty(value: Option<&Value>) -> &[Value] {
    match value {
        Some(Value::Array(items)) => items,
        _ => &[],
    }
}

/// `for item in (value or []) if isinstance(item, dict)`.
fn dicts_or_empty(value: Option<&Value>) -> Vec<&Value> {
    items_or_empty(value).iter().filter(|v| v.is_object()).collect()
}

/// The items of a dict sorted by key (`sorted(d.items())`).
fn sorted_items(value: &Value) -> Vec<(&String, &Value)> {
    let mut items: Vec<(&String, &Value)> = value.as_object().map_or(Vec::new(), |o| o.iter().collect());
    items.sort_by(|a, b| a.0.cmp(b.0));
    items
}

// ------------------------------------------------------------------------------- the context

/// What `condition_cache_context` returns for an included condition: the
/// fields the hub's assertions and histories read.
#[derive(Clone, Debug)]
pub struct ConditionContext {
    pub hpo_disease_id: String,
    pub mondo_id: String,
    pub hpo_inheritance_modes: Vec<String>,
    pub penetrance_statuses: Vec<String>,
    pub penetrance_hpo_ids: Vec<String>,
}

/// `HPO_CACHE_INHERITANCE_LABELS.get(mode, mode)`.
fn inheritance_label(mode: String) -> String {
    match HPO_CACHE_INHERITANCE_LABELS.iter().find(|(key, _)| *key == mode) {
        Some((_, label)) => (*label).to_owned(),
        None => mode,
    }
}

/// `condition_cache_context(condition_key, condition)`: `None` for a condition
/// outside the germline `include` scope.
pub fn condition_cache_context(condition_key: &str, condition: &Value) -> Option<ConditionContext> {
    let scope = dict_or_none(condition.get("priva_scope"))?;
    if clean_json(scope.get("decision")).to_lowercase() != "include" {
        return None;
    }
    let identifiers = dict_or_none(condition.get("identifiers"));
    let mondo_id = match identifiers.and_then(|i| i.get("MONDO")) {
        Some(Value::Array(ids)) if !ids.is_empty() => clean_json(Some(&ids[0])),
        _ => String::new(),
    };
    let inheritance = dict_or_none(condition.get("inheritance"));
    let mut hpo_inheritance_modes = Vec::new();
    for mode in items_or_empty(inheritance.and_then(|i| i.get("modes"))) {
        let cleaned = clean_json(Some(mode));
        if !cleaned.is_empty() {
            hpo_inheritance_modes.push(inheritance_label(cleaned));
        }
    }
    let penetrance = dict_or_none(condition.get("penetrance"));
    let mut penetrance_hpo_ids: Vec<String> = Vec::new();
    for assertion in dicts_or_empty(penetrance.and_then(|p| p.get("assertions"))) {
        if clean_json(assertion.get("source")).to_uppercase() != "HPO" {
            continue;
        }
        for hpo_id in items_or_empty(assertion.get("hpo_ids")) {
            let cleaned = clean_json(Some(hpo_id));
            if !cleaned.is_empty() && !penetrance_hpo_ids.contains(&cleaned) {
                penetrance_hpo_ids.push(cleaned);
            }
        }
    }
    let mut penetrance_statuses = Vec::new();
    for status in items_or_empty(penetrance.and_then(|p| p.get("statuses"))) {
        let cleaned = clean_json(Some(status));
        if !cleaned.is_empty() {
            penetrance_statuses.push(cleaned.to_lowercase());
        }
    }
    Some(ConditionContext { hpo_disease_id: clean_text(condition_key), mondo_id, hpo_inheritance_modes,
        penetrance_statuses, penetrance_hpo_ids })
}

// ----------------------------------------------------------------------------- the assertions

/// One record of `condition_cache_mechanism_assertions`: the condition's
/// context and the assertion's own fields (all of PriVA's record is kept,
/// also the fields the hub does not read).
#[derive(Clone, Debug)]
#[allow(dead_code)]
pub struct ConditionAssertion {
    pub context: Rc<ConditionContext>,
    pub source: String,
    pub source_record_id: String,
    pub source_condition_id: String,
    pub disease: String,
    pub mechanism: String,
    pub assertion_basis: String,
    pub mechanism_raw: String,
    pub allelic_requirement: String,
    pub confidence: String,
    pub mechanism_confidence: String,
    pub disease_confidence: String,
}

/// `_hpo_allelic_requirements`: HPO inheritance labels as the compact allelic
/// requirements, sorted as `sorted(set)` gives them.
fn hpo_allelic_requirements(labels: &[String]) -> BTreeSet<String> {
    let has = |label: &str| labels.iter().any(|l| clean_text(l) == label);
    let mut requirements = BTreeSet::new();
    let mut add = |r: &str| {
        requirements.insert(r.to_owned());
    };
    if has("Autosomal recessive inheritance") {
        add("biallelic_autosomal");
    }
    if has("Pseudoautosomal recessive inheritance") {
        add("recessive");
    }
    if has("X-linked recessive inheritance") {
        add("x_linked_recessive");
    }
    if has("X-linked dominant inheritance") {
        add("x_linked_dominant");
    }
    if has("X-linked inheritance") {
        add("x_linked_unspecified");
    }
    if has("Autosomal dominant inheritance") || has("Autosomal dominant inheritance with maternal imprinting") {
        add("monoallelic_autosomal");
    }
    if has("Y-linked inheritance") {
        add("monoallelic_Y_hemizygous");
    }
    if has("Mitochondrial inheritance") {
        add("mitochondrial");
    }
    requirements
}

/// `_condition_allelic_requirements(condition, hpo_inheritance_modes)`: the
/// requirements of the modes and of every evidence entry of every block.
fn condition_allelic_requirements(condition: &Value, labels: &[String]) -> BTreeSet<String> {
    let mut requirements = hpo_allelic_requirements(labels);
    for (_, block) in condition.get("pathogenic_mechanisms").and_then(Value::as_object).into_iter().flatten() {
        if !block.is_object() {
            continue;
        }
        for evidence in dicts_or_empty(block.get("evidence")) {
            let requirement = clean_json(evidence.get("allelic_requirement"));
            if !requirement.is_empty() {
                requirements.insert(requirement);
            }
        }
    }
    requirements
}

/// `condition_cache_mechanism_assertions(gene_record)`: every included
/// condition's mechanism assertions (one per allelic requirement), or one
/// `UNRESOLVED` history per requirement for a condition without a usable
/// mechanism; repeats dropped.
pub fn condition_cache_mechanism_assertions(gene_record: &Value) -> Vec<ConditionAssertion> {
    let mut assertions: Vec<ConditionAssertion> = Vec::new();
    let Some(conditions) = gene_record.get("conditions").filter(|c| c.is_object()) else { return assertions };
    for (condition_key, condition) in sorted_items(conditions) {
        if !condition.is_object() {
            continue;
        }
        let Some(context) = condition_cache_context(condition_key, condition) else { continue };
        let context = Rc::new(context);
        let mut emitted = false;
        if let Some(blocks) = condition.get("pathogenic_mechanisms").filter(|b| b.is_object()) {
            for (mechanism_key, block) in sorted_items(blocks) {
                let mechanism = clean_text(mechanism_key).to_uppercase();
                if !CANONICAL_MECHANISMS.contains(&mechanism.as_str()) || !block.is_object() {
                    continue;
                }
                for evidence in dicts_or_empty(block.get("evidence")) {
                    let source = clean_json(evidence.get("source"));
                    if !CONDITION_MECHANISM_SOURCES.contains(&source.as_str()) {
                        continue;
                    }
                    // `next(...)` stops at the first identifier that is not a MONDO id.
                    let mut source_condition_id = None;
                    for identifier in items_or_empty(evidence.get("condition_identifiers")) {
                        let cleaned = clean_json(Some(identifier));
                        if !cleaned.is_empty() && !cleaned.to_uppercase().starts_with("MONDO:") {
                            source_condition_id = Some(cleaned);
                            break;
                        }
                    }
                    let source_condition_id = source_condition_id.unwrap_or_else(|| clean_text(condition_key));
                    let requirement = clean_json(evidence.get("allelic_requirement"));
                    let mut requirements: Vec<String> = if requirement.is_empty() {
                        condition_allelic_requirements(condition, &context.hpo_inheritance_modes).into_iter().collect()
                    } else {
                        vec![requirement]
                    };
                    if requirements.is_empty() {
                        requirements.push(String::new());
                    }
                    for effective_requirement in requirements {
                        let mut disease = clean_json(evidence.get("condition_label"));
                        if disease.is_empty() {
                            disease = clean_json(condition.get("label"));
                        }
                        let confidence = clean_json(evidence.get("mechanism_confidence"));
                        assertions.push(ConditionAssertion {
                            context: Rc::clone(&context),
                            source: source.clone(),
                            source_record_id: clean_json(evidence.get("source_record_id")),
                            source_condition_id: source_condition_id.clone(),
                            disease,
                            mechanism: mechanism.clone(),
                            assertion_basis: clean_json(evidence.get("assertion_basis")),
                            mechanism_raw: clean_json(evidence.get("mechanism_raw")),
                            allelic_requirement: effective_requirement,
                            mechanism_confidence: confidence.clone(),
                            confidence,
                            disease_confidence: clean_json(evidence.get("disease_confidence")),
                        });
                        emitted = true;
                    }
                }
            }
        }
        if emitted {
            continue;
        }
        let mut requirements: Vec<String> =
            condition_allelic_requirements(condition, &context.hpo_inheritance_modes).into_iter().collect();
        if requirements.is_empty() {
            requirements.push(String::new());
        }
        for requirement in requirements {
            assertions.push(ConditionAssertion {
                context: Rc::clone(&context),
                source: "HPO_condition_history".to_owned(),
                source_record_id: clean_text(condition_key),
                source_condition_id: clean_text(condition_key),
                disease: clean_json(condition.get("label")),
                mechanism: UNRESOLVED_MECHANISM.to_owned(),
                assertion_basis: "condition_without_explicit_mechanism".to_owned(),
                mechanism_raw: String::new(),
                allelic_requirement: requirement,
                confidence: "condition_without_explicit_mechanism".to_owned(),
                mechanism_confidence: String::new(),
                disease_confidence: String::new(),
            });
        }
    }
    // ASSERTION_IDENTITY_FIELDS, each through `_clean`
    deduplicate_by(assertions, |a| {
        [&a.source, &a.source_record_id, &a.source_condition_id, &a.context.mondo_id, &a.disease, &a.mechanism,
            &a.allelic_requirement, &a.confidence].map(|f| clean_text(f))
    })
}

// ------------------------------------------------------------------------------ inheritance

/// `_INHERITANCE_LABEL_TO_KEY.get(mode, mode)` of a lower-cased mode.
fn inheritance_key(lowered: String) -> String {
    match HPO_CACHE_INHERITANCE_LABELS.iter().find(|(_, label)| label.to_lowercase() == lowered) {
        Some((key, _)) => (*key).to_owned(),
        None => lowered,
    }
}

/// `normalize_inheritance(allelic_requirement, hpo_inheritance_modes)`: one
/// inheritance value and whether it is X-linked.
pub fn normalize_inheritance(allelic_requirement: &str, modes: &[String]) -> (String, bool) {
    let requirement = clean_text(allelic_requirement).to_lowercase();
    let modes: Vec<String> = modes.iter().map(|m| clean_text(m)).filter(|m| !m.is_empty())
        .map(|m| inheritance_key(m.to_lowercase())).collect();
    let x_linked = X_LINKED_INHERITANCE.contains(&requirement.as_str()) || requirement.starts_with("monoallelic_x")
        || modes.iter().any(|m| m.starts_with("x_linked"));
    let mendelian: Vec<&String> = modes.iter().filter(|m| !NON_MENDELIAN_INHERITANCE.contains(&m.as_str())).collect();
    if mendelian.is_empty() {
        if let Some(mode) = modes.iter().find(|m| NON_MENDELIAN_INHERITANCE.contains(&m.as_str())) {
            return (mode.clone(), x_linked);
        }
    }
    let answer = |value: &str, x: bool| (value.to_owned(), x);
    let r = requirement.as_str();
    if r == "recessive" || r.starts_with("biallelic_") {
        return answer("recessive", x_linked);
    }
    if r == "x_linked_recessive" {
        return answer("x_linked_recessive", true);
    }
    if r == "x_linked_dominant" || r == "monoallelic_x_heterozygous" {
        return answer("x_linked_dominant", true);
    }
    if r == "x_linked_unspecified" || r.starts_with("monoallelic_x") {
        return answer("x_linked_unspecified", true);
    }
    if r == "dominant" {
        return answer("dominant", x_linked);
    }
    if r == "mitochondrial" {
        return answer("mitochondrial", false);
    }
    if r == "y_linked" || r.starts_with("monoallelic_y") {
        return answer("y_linked", false);
    }
    if r.starts_with("monoallelic_") {
        return answer("dominant", x_linked);
    }
    for mode in mendelian {
        match mode.as_str() {
            "autosomal_recessive" | "pseudoautosomal_recessive" => return answer("recessive", x_linked),
            "x_linked_recessive" => return answer("x_linked_recessive", true),
            "x_linked_dominant" => return answer("x_linked_dominant", true),
            "x_linked" => return answer("x_linked_unspecified", true),
            "autosomal_dominant" | "autosomal_dominant_maternal_imprinting" => return answer("dominant", x_linked),
            "mitochondrial" => return answer("mitochondrial", false),
            "y_linked" => return answer("y_linked", false),
            _ => {}
        }
    }
    (String::new(), x_linked)
}

/// `normalize_inheritance_histories(allelic_requirement, hpo_inheritance_modes)`:
/// every inheritance category the requirement and each mode state, repeats
/// dropped, or one fallback pair.
pub fn normalize_inheritance_histories(allelic_requirement: &str, modes: &[String]) -> Vec<(String, bool)> {
    let mut normalized = Vec::new();
    if !clean_text(allelic_requirement).is_empty() {
        normalized.push(normalize_inheritance(allelic_requirement, &[]));
    }
    for mode in modes {
        if !clean_text(mode).is_empty() {
            normalized.push(normalize_inheritance("", std::slice::from_ref(mode)));
        }
    }
    let mut values: Vec<(String, bool)> = Vec::new();
    for value in normalized {
        if !value.0.is_empty() && !values.contains(&value) {
            values.push(value);
        }
    }
    if !values.is_empty() {
        return values;
    }
    let fallback = normalize_inheritance(allelic_requirement, modes);
    if !fallback.0.is_empty() || fallback.1 {
        vec![fallback]
    } else {
        vec![(String::new(), false)]
    }
}

/// `gene_has_lof_mechanism_history(gene_record)`: whether an included
/// condition of the gene has a curated LOF assertion (ClinGen's only with
/// sufficient evidence).
pub fn gene_has_lof_mechanism_history(gene_record: &Value) -> bool {
    for condition in gene_record.get("conditions").and_then(Value::as_object).into_iter().flat_map(|o| o.values()) {
        let decision = condition.get("priva_scope").filter(|s| truthy(s)).and_then(|s| s.get("decision"));
        if !matches!(decision, Some(Value::String(text)) if text == "include") {
            continue;
        }
        let Some(lof) = condition.get("pathogenic_mechanisms").filter(|m| truthy(m)).and_then(|m| m.get("LOF"))
            .filter(|l| truthy(l)) else { continue };
        for evidence in items_or_empty(lof.get("evidence")) {
            if !matches!(evidence.get("assertion_basis"), Some(Value::String(text)) if text == "curated") {
                continue;
            }
            if clean_json(evidence.get("source")) == "ClinGen_haploinsufficiency"
                && clean_json(evidence.get("mechanism_confidence")) != "sufficient_evidence" {
                continue;
            }
            return true;
        }
    }
    false
}

/// `gene_inheritance_from_constraint(symbol, clingen=..., loeuf=..., chromosome=...)`:
/// the inheritance read from the gene's ClinGen haploinsufficiency score and
/// LOEUF when no condition states one.
pub fn gene_inheritance_from_constraint(haploinsufficiency_score: Option<i128>, loeuf: Option<f64>, chromosome: &str)
    -> &'static str {
    let lowered = clean_text(chromosome).to_lowercase();
    let normalized = lowered.strip_prefix("chr").unwrap_or(&lowered);
    let haploinsufficient = haploinsufficiency_score == Some(3);
    if normalized == "x" {
        return if haploinsufficient { "x_linked_dominant" } else { "x_linked_unspecified" };
    }
    if normalized == "y" {
        return if haploinsufficient { "y_linked" } else { "" };
    }
    let constrained = loeuf.is_some_and(|v| !v.is_nan() && v < 0.35);
    if haploinsufficient || constrained { "dominant" } else { "recessive" }
}

/// `normalize_penetrance(values)` of a list of texts.
pub fn normalize_penetrance(values: &[String]) -> &'static str {
    super::penetrance::normalize_penetrance(values)
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    fn modes(items: &[&str]) -> Vec<String> {
        items.iter().map(|s| s.to_string()).collect()
    }

    #[test]
    fn inheritance_normalisation() {
        assert_eq!(normalize_inheritance("biallelic_autosomal", &[]), ("recessive".into(), false));
        assert_eq!(normalize_inheritance("monoallelic_autosomal", &[]), ("dominant".into(), false));
        assert_eq!(normalize_inheritance("monoallelic_X_hemizygous", &[]), ("x_linked_unspecified".into(), true));
        assert_eq!(normalize_inheritance("monoallelic_X_heterozygous", &[]), ("x_linked_dominant".into(), true));
        assert_eq!(normalize_inheritance("", &modes(&["Autosomal dominant inheritance"])), ("dominant".into(), false));
        assert_eq!(normalize_inheritance("", &modes(&["X-linked inheritance"])), ("x_linked_unspecified".into(), true));
        assert_eq!(normalize_inheritance("", &modes(&["Polygenic inheritance"])), ("polygenic".into(), false));
        assert_eq!(normalize_inheritance_histories("", &modes(&["Autosomal dominant inheritance",
            "Autosomal recessive inheritance"])), [("dominant".to_string(), false), ("recessive".to_string(), false)]);
        assert_eq!(normalize_inheritance_histories("", &[]), [(String::new(), false)]);
        assert_eq!(gene_inheritance_from_constraint(Some(3), None, "chr1"), "dominant");
        assert_eq!(gene_inheritance_from_constraint(None, Some(0.2), "1"), "dominant");
        assert_eq!(gene_inheritance_from_constraint(None, Some(0.9), "chr2"), "recessive");
        assert_eq!(gene_inheritance_from_constraint(Some(3), None, "chrX"), "x_linked_dominant");
        assert_eq!(gene_inheritance_from_constraint(None, None, "X"), "x_linked_unspecified");
        assert_eq!(gene_inheritance_from_constraint(None, None, "chrY"), "");
    }

    #[test]
    fn assertions_and_history() {
        let gene = json!({"conditions": {
            "OMIM:2": {"priva_scope": {"decision": "include"}, "label": "B",
                "inheritance": {"modes": ["autosomal_recessive"]}},
            "OMIM:1": {"priva_scope": {"decision": "include"}, "label": "A",
                "inheritance": {"modes": ["autosomal_dominant", "autosomal_recessive"]},
                "pathogenic_mechanisms": {
                    "GOF": {"evidence": [{"source": "G2P_DDG2P", "allelic_requirement": "monoallelic_autosomal",
                        "mechanism_confidence": "high", "assertion_basis": "curated"}]},
                    "LOF": {"evidence": [{"source": "ClinGen_haploinsufficiency", "mechanism_confidence": "little_evidence",
                        "assertion_basis": "curated"}, {"source": "someone_else"}]}}},
            "OMIM:3": {"priva_scope": {"decision": "review"}, "inheritance": {"modes": ["autosomal_dominant"]}}}});
        let a = condition_cache_mechanism_assertions(&gene);
        let shown: Vec<(String, String, String)> = a.iter()
            .map(|x| (x.context.hpo_disease_id.clone(), x.mechanism.clone(), x.allelic_requirement.clone())).collect();
        // sorted condition keys; GOF before LOF; ClinGen with little evidence is a LOF assertion here (only the gene
        // gate asks for sufficient evidence); a LOF entry without a requirement takes every requirement of the
        // condition; the review condition is out of scope; a condition without a mechanism is UNRESOLVED
        assert_eq!(shown, [
            ("OMIM:1".into(), "GOF".into(), "monoallelic_autosomal".into()),
            ("OMIM:1".into(), "LOF".into(), "biallelic_autosomal".into()),
            ("OMIM:1".into(), "LOF".into(), "monoallelic_autosomal".into()),
            ("OMIM:2".into(), "UNRESOLVED".into(), "biallelic_autosomal".into()),
        ]);
        // the gate's history: ClinGen needs sufficient evidence
        assert!(!gene_has_lof_mechanism_history(&gene));
        let strong = json!({"conditions": {"c": {"priva_scope": {"decision": "include"}, "pathogenic_mechanisms":
            {"LOF": {"evidence": [{"source": "G2P_DDG2P", "assertion_basis": "curated"}]}}}}});
        assert!(gene_has_lof_mechanism_history(&strong));
    }
}
