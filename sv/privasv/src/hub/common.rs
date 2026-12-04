//! Copied from PriVA `rust/src/acmg_step/gene_mechanism_common.rs` (branch
//! feature/nextflow-rust-migration at 8839dba), itself converted from
//! `scripts/gene_mechanism_common.py`: the constants and text helpers the
//! gene-condition hub shares. Only the hub's own helpers are copied; the
//! pandas-parity plumbing (Python error kinds, dtype refusals) is left out, so
//! a malformed value is read as missing instead of raising Python's error.
use serde_json::Value;
use std::collections::HashSet;
use std::hash::Hash;

/// The fields of the HGNC table the local resolver looks a query up in, best first.
pub const LOOKUP_FIELD_PRIORITY: [&str; 9] = ["symbol", "hgnc_id", "ensembl_gene_id", "entrez_id", "prev_symbol",
    "alias_symbol", "refseq_accession", "uniprot_ids", "mane_select"];

pub const CANONICAL_MECHANISMS: [&str; 4] = ["LOF", "GOF", "DOMINANT_NEGATIVE", "TRIPLOSENSITIVITY"];
pub const UNRESOLVED_MECHANISM: &str = "UNRESOLVED";
/// Mechanisms an exact allele call can establish exclusively.
pub const EXACT_SEQUENCE_MECHANISMS: [&str; 3] = ["GOF", "DOMINANT_NEGATIVE", "LOF"];
pub const VARIANT_MECHANISM_SCORE_KEYS: [&str; 3] = ["LOF", "GOF", "DOMINANT_NEGATIVE"];
/// Every source that may state a condition's mechanism.
pub const CONDITION_MECHANISM_SOURCES: [&str; 5] = ["G2P_DDG2P", "Orphadata", "ClinGen_haploinsufficiency",
    "GoFCards_exact+ClinVar_VCV", "deduced_from_inheritance"];
pub const HPO_CONDITION_MECHANISM_SCHEMA_VERSION: &str = "1.2";

/// The condition cache's inheritance keys and the HPO labels they stand for.
pub const HPO_CACHE_INHERITANCE_LABELS: [(&str, &str); 13] = [
    ("autosomal_dominant", "Autosomal dominant inheritance"),
    ("autosomal_recessive", "Autosomal recessive inheritance"),
    ("x_linked", "X-linked inheritance"),
    ("x_linked_recessive", "X-linked recessive inheritance"),
    ("x_linked_dominant", "X-linked dominant inheritance"),
    ("non_mendelian", "Non-Mendelian inheritance"),
    ("mitochondrial", "Mitochondrial inheritance"),
    ("y_linked", "Y-linked inheritance"),
    ("polygenic", "Polygenic inheritance"),
    ("oligogenic", "Oligogenic inheritance"),
    ("digenic", "Digenic inheritance"),
    ("autosomal_dominant_maternal_imprinting", "Autosomal dominant inheritance with maternal imprinting"),
    ("pseudoautosomal_recessive", "Pseudoautosomal recessive inheritance"),
];

/// The 15 per-row columns the hub writes after `var_plausible_patho_mechs`, in order
/// (PriVA's list; the hub table writes them in this order after its keys).
#[allow(dead_code)]
pub const VARIANT_MECHANISM_OUTPUT_COLUMNS: [&str; 15] = ["variant_effect", "variant_lof_score", "variant_gof_score",
    "variant_dn_score", "variant_mechanism_exclusive", "variant_exact_mechanisms", "variant_mechanism_applicable",
    "variant_mechanism_uncertain", "variant_condition_ids", "variant_condition_histories", "variant_inheritance",
    "variant_inheritance_basis", "variant_x_linked", "variant_penetrance", "gene_lof_mechanism_history"];

/// Python's `str.isspace` for one character (also the separators U+001C to U+001F).
pub fn py_is_space(c: char) -> bool {
    c.is_whitespace() || ('\u{1c}'..='\u{1f}').contains(&c)
}

/// Python's `str.strip()`.
pub fn python_strip(text: &str) -> &str {
    text.trim_matches(py_is_space)
}

/// `_clean` of a text: the stripped text, or `""` for the spellings `nan`,
/// `none` and `<na>` in any case.
pub fn clean_text(text: &str) -> String {
    let text = python_strip(text);
    if ["", "nan", "none", "<na>"].iter().any(|word| text.eq_ignore_ascii_case(word)) {
        String::new()
    } else {
        text.to_owned()
    }
}

/// `str(value)` of a JSON scalar as Python writes it.
fn python_str(value: &Value) -> String {
    match value {
        Value::Null => String::new(),
        Value::Bool(true) => "True".to_owned(),
        Value::Bool(false) => "False".to_owned(),
        Value::Number(n) if n.is_i64() || n.is_u64() => n.to_string(),
        Value::Number(n) => {
            let x = n.as_f64().unwrap_or(f64::NAN);
            if x.is_nan() {
                "nan".to_owned()
            } else if x.fract() == 0.0 && x.abs() < 1e16 {
                format!("{:.1}", x)
            } else {
                format!("{}", x)
            }
        }
        Value::String(s) => s.clone(),
        // a list or dict where the cache holds text: read as missing
        Value::Array(_) | Value::Object(_) => String::new(),
    }
}

/// `_clean(value)` of a JSON value (`None` for an absent key).
pub fn clean_json(value: Option<&Value>) -> String {
    value.map_or(String::new(), |v| clean_text(&python_str(v)))
}

/// Python truthiness of a JSON value.
pub fn truthy(value: &Value) -> bool {
    match value {
        Value::Null => false,
        Value::Bool(b) => *b,
        Value::Number(n) => n.as_f64().is_some_and(|x| x != 0.0),
        Value::String(s) => !s.is_empty(),
        Value::Array(a) => !a.is_empty(),
        Value::Object(o) => !o.is_empty(),
    }
}

/// `_normalize_sequence_mechanism` of a cleaned text: runs of characters other
/// than `A-Z` and `0-9` (after upper-casing) become one `_`, outer `_` dropped,
/// then the aliases.
pub fn normalize_sequence_mechanism(cleaned: &str) -> String {
    let upper = cleaned.to_uppercase();
    let mut token = String::with_capacity(upper.len());
    let mut in_gap = false;
    for c in upper.chars() {
        if c.is_ascii_uppercase() || c.is_ascii_digit() {
            token.push(c);
            in_gap = false;
        } else if !in_gap {
            token.push('_');
            in_gap = true;
        }
    }
    match token.trim_matches('_') {
        "GAIN_OF_FUNCTION" | "ACTIVATING" => "GOF".to_owned(),
        "DN" | "DOMINANTNEGATIVE" => "DOMINANT_NEGATIVE".to_owned(),
        other => other.to_owned(),
    }
}

/// `_exact_mechanisms_from_effect`: the exact mechanisms an `exact_known_...`
/// effect names, without repeats.
pub fn exact_mechanisms_from_effect(cleaned_effect: &str) -> Vec<String> {
    let Some(rest) = cleaned_effect.strip_prefix("exact_known_") else { return Vec::new() };
    let mut mechanisms: Vec<String> = Vec::new();
    for token in rest.split('+') {
        let mechanism = normalize_sequence_mechanism(&clean_text(token));
        if EXACT_SEQUENCE_MECHANISMS.contains(&mechanism.as_str()) && !mechanisms.contains(&mechanism) {
            mechanisms.push(mechanism);
        }
    }
    mechanisms
}

/// `_split_multi`: the stripped, non-empty parts between `|`.
pub fn split_multi(cleaned: &str) -> Vec<String> {
    cleaned.split('|').map(python_strip).filter(|p| !p.is_empty()).map(str::to_owned).collect()
}

/// `float(text)` of a cleaned text, `None` where Python raises ValueError.
fn python_float(text: &str) -> Option<f64> {
    let t = text.to_ascii_lowercase();
    match t.as_str() {
        "inf" | "+inf" | "infinity" | "+infinity" => Some(f64::INFINITY),
        "-inf" | "-infinity" => Some(f64::NEG_INFINITY),
        "nan" | "+nan" | "-nan" => Some(f64::NAN),
        _ => text.replace('_', "").parse::<f64>().ok().filter(|_| !text.starts_with('_') && !text.ends_with('_')),
    }
}

/// `_safe_int`: `int(float(text))` of the cleaned value, `None` when it is
/// empty, not a number, NaN or infinite.
pub fn safe_int(text: &str) -> Option<i128> {
    let text = clean_text(text);
    if text.is_empty() {
        return None;
    }
    let number = python_float(&text)?;
    if !number.is_finite() || number.trunc().abs() >= 1.7e38 {
        return None;
    }
    Some(number.trunc() as i128)
}

/// `_safe_float`: `float(text)` of the cleaned value, NaN when it is empty or not a number.
pub fn safe_float(text: &str) -> f64 {
    let text = clean_text(text);
    if text.is_empty() {
        return f64::NAN;
    }
    python_float(&text).unwrap_or(f64::NAN)
}

/// `_deduplicate_by(records, fields)`: the first record of each key, in order.
pub fn deduplicate_by<T, K: Hash + Eq>(records: Vec<T>, key: impl Fn(&T) -> K) -> Vec<T> {
    let mut seen: HashSet<K> = HashSet::new();
    records.into_iter().filter(|r| seen.insert(key(r))).collect()
}

/// `dict.fromkeys(values)` joined by `;`.
pub fn join_distinct<'a>(values: impl Iterator<Item = &'a str>) -> String {
    let mut seen: Vec<&str> = Vec::new();
    for value in values {
        if !seen.contains(&value) {
            seen.push(value);
        }
    }
    seen.join(";")
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    #[test]
    fn cleaning_and_mechanism_names() {
        assert_eq!(clean_text("  NaN "), "");
        assert_eq!(clean_text(" <NA>"), "");
        assert_eq!(clean_text(" LOF\u{1f}"), "LOF");
        assert_eq!(clean_json(Some(&json!(true))), "True");
        assert_eq!(clean_json(Some(&json!(3))), "3");
        assert_eq!(clean_json(Some(&json!(null))), "");
        assert_eq!(normalize_sequence_mechanism("gain-of-function"), "GOF");
        assert_eq!(normalize_sequence_mechanism("dn"), "DOMINANT_NEGATIVE");
        assert_eq!(exact_mechanisms_from_effect("exact_known_DOMINANT_NEGATIVE+GOF"), ["DOMINANT_NEGATIVE", "GOF"]);
        assert_eq!(exact_mechanisms_from_effect("exact_known_LOF"), ["LOF"]);
        assert!(exact_mechanisms_from_effect("uncertain").is_empty());
        assert_eq!(safe_int(" 3 "), Some(3));
        assert_eq!(safe_int("30.0"), Some(30));
        assert_eq!(safe_int("Not yet evaluated"), None);
        assert!(safe_float("").is_nan());
        assert_eq!(safe_float("0.21"), 0.21);
        assert_eq!(split_multi(" A| |B "), ["A", "B"]);
    }
}
