//! Copied from PriVA `rust/src/hpo_penetrance.rs` (branch
//! feature/nextflow-rust-migration at 8839dba), the Rust version of
//! `scripts/hpo_penetrance.py`: the binary penetrance vocabulary shared by
//! PriVA's observation-based ACMG criteria.
//!
//! A condition is `complete` (explicit complete or high penetrance) or
//! `incomplete` (explicit incomplete, moderate or low penetrance, or late
//! onset; incomplete wins over complete); an empty string means no usable
//! penetrance assertion. Age-dependent penetrance and variable expressivity are
//! deliberately not mapped.
use super::common::{py_is_space, python_strip};

/// HPO terms with a binary penetrance status: complete penetrance, high
/// penetrance, explicit incomplete, moderate and low penetrance, late onset.
pub const PENETRANCE_STATUS_BY_TERM: [(&str, &str); 6] = [
    ("HP:0034950", "complete"),
    ("HP:4000158", "complete"),
    ("HP:0003829", "incomplete"),
    ("HP:4000159", "incomplete"),
    ("HP:4000160", "incomplete"),
    ("HP:0003584", "incomplete"),
];

fn penetrance_status(term: &str) -> Option<&'static str> {
    PENETRANCE_STATUS_BY_TERM.iter().find(|(id, _)| *id == term).map(|(_, s)| *s)
}

/// The script's `_as_values` for a list: items kept whole, stripped, empty ones dropped.
fn as_values(items: &[&str]) -> Vec<String> {
    items.iter().map(|p| python_strip(p)).filter(|p| !p.is_empty()).map(str::to_owned).collect()
}

fn resolve_statuses<S: AsRef<str>>(statuses: &[S]) -> &'static str {
    let normalized: Vec<String> = statuses.iter().map(|s| python_strip(s.as_ref()).to_lowercase())
        .filter(|s| !s.is_empty()).collect();
    if normalized.iter().any(|s| s == "incomplete") {
        "incomplete"
    } else if normalized.iter().any(|s| s == "complete" || s == "high") {
        "complete"
    } else {
        ""
    }
}

fn normalize_penetrance_hpo_ids(items: &[&str]) -> &'static str {
    let mut ids: Vec<String> = as_values(items).into_iter().map(|v| v.to_uppercase())
        .filter(|v| penetrance_status(v).is_some()).collect();
    ids.sort();
    ids.dedup();
    let statuses: Vec<&str> = ids.iter().filter_map(|id| penetrance_status(id)).collect();
    resolve_statuses(&statuses)
}

/// Controlled source text such as G2P cross-cutting modifiers.
fn normalize_penetrance_text(items: &[&str]) -> &'static str {
    let joined = as_values(items).join(" ; ").to_lowercase().replace('_', "-");
    let mut text = String::with_capacity(joined.len());
    let mut in_space = false;
    for c in joined.chars() {
        if py_is_space(c) {
            if !in_space {
                text.push(' ');
            }
            in_space = true;
        } else {
            text.push(c);
            in_space = false;
        }
    }
    let incomplete = ["incomplete penetrance", "moderate penetrance", "low penetrance", "late onset"];
    if incomplete.iter().any(|phrase| text.contains(phrase)) {
        "incomplete"
    } else if text.contains("complete penetrance") || text.contains("high penetrance") {
        "complete"
    } else {
        ""
    }
}

/// `normalize_penetrance_values` of a list: cache statuses, HPO IDs or
/// controlled raw values; `unknown` is no assertion.
pub fn normalize_penetrance(values: &[String]) -> &'static str {
    let items: Vec<&str> = values.iter().map(String::as_str).collect();
    let raw = as_values(&items);
    let statuses: Vec<String> = raw.iter().map(|v| v.to_lowercase()).collect();
    let direct = resolve_statuses(&statuses);
    let raw: Vec<&str> = raw.iter().map(String::as_str).collect();
    resolve_statuses(&[direct, normalize_penetrance_hpo_ids(&raw), normalize_penetrance_text(&raw)])
}

#[cfg(test)]
mod tests {
    use super::*;

    fn list(items: &[&str]) -> Vec<String> {
        items.iter().map(|s| s.to_string()).collect()
    }

    #[test]
    fn penetrance_as_in_priva() {
        // PriVA's own cases (hpo_penetrance.rs tests), through the list form the hub uses
        assert_eq!(normalize_penetrance(&list(&["High", "unknown"])), "complete");
        assert_eq!(normalize_penetrance(&list(&["unknown"])), "");
        assert_eq!(normalize_penetrance(&list(&["hp:0003829"])), "incomplete");
        assert_eq!(normalize_penetrance(&list(&["HP:0034950", "HP:0003829"])), "incomplete");
        assert_eq!(normalize_penetrance(&list(&["HP:4000158"])), "complete");
        assert_eq!(normalize_penetrance(&list(&["Low  Penetrance"])), "incomplete");
        assert_eq!(normalize_penetrance(&list(&["late_onset"])), "");
        assert_eq!(normalize_penetrance(&list(&["incomplete"])), "incomplete");
        assert_eq!(normalize_penetrance(&[]), "");
    }
}
