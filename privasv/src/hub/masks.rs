//! Copied from PriVA `rust/src/acmg_variant_mechanism/variant_condition_masks.rs`
//! (branch feature/nextflow-rust-migration at 8839dba), itself `_variant_condition_masks`
//! of `scripts/acmg_variant_mechanism.py`: the 13 per-row inheritance and
//! penetrance masks every inheritance-based criterion reads, from the hub's
//! `variant_inheritance` and `variant_penetrance`.

/// The masks' names, in PriVA's order (the fields of `Masks`).
#[allow(dead_code)]
pub const NAMES: [&str; 13] = ["has_recessive", "has_dominant", "has_x_linked_recessive", "has_x_linked_dominant",
    "has_x_linked_unspecified", "has_y_linked", "has_mitochondrial", "has_dominant_like", "has_mendelian",
    "has_non_monogenic", "has_non_mendelian", "has_incomplete_penetrance", "has_complete_penetrance"];

/// One row's masks.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Masks {
    pub has_recessive: bool,
    pub has_dominant: bool,
    pub has_x_linked_recessive: bool,
    pub has_x_linked_dominant: bool,
    pub has_x_linked_unspecified: bool,
    pub has_y_linked: bool,
    pub has_mitochondrial: bool,
    pub has_dominant_like: bool,
    pub has_mendelian: bool,
    pub has_non_monogenic: bool,
    pub has_non_mendelian: bool,
    pub has_incomplete_penetrance: bool,
    pub has_complete_penetrance: bool,
}

/// Exactly `(?:^|;)TOKEN(?:;|$)`, with Python's non-MULTILINE `$` also
/// accepting the position before one final line feed. No whitespace stripping.
fn has_token(value: &str, token: &str) -> bool {
    let mut parts = value.split(';').peekable();
    while let Some(part) = parts.next() {
        if part == token || (parts.peek().is_none() && part.strip_suffix('\n') == Some(token)) {
            return true;
        }
    }
    false
}

/// `variant_condition_masks` of one row: the inheritance and penetrance texts
/// lower-cased, then each token.
pub fn variant_condition_masks(variant_inheritance: &str, variant_penetrance: &str) -> Masks {
    let inheritance = variant_inheritance.to_lowercase();
    let penetrance = variant_penetrance.to_lowercase();
    let t = |token: &str| has_token(&inheritance, token);
    let (recessive, dominant, xlr, xld, xlu, y, mito) = (t("recessive"), t("dominant"), t("x_linked_recessive"),
        t("x_linked_dominant"), t("x_linked_unspecified"), t("y_linked"), t("mitochondrial"));
    Masks {
        has_recessive: recessive,
        has_dominant: dominant,
        has_x_linked_recessive: xlr,
        has_x_linked_dominant: xld,
        has_x_linked_unspecified: xlu,
        has_y_linked: y,
        has_mitochondrial: mito,
        has_dominant_like: dominant || xld || y || mito,
        has_mendelian: recessive || dominant || xlr || xld || xlu || y || mito,
        has_non_monogenic: t("polygenic") || t("digenic") || t("oligogenic"),
        has_non_mendelian: t("non_mendelian"),
        has_incomplete_penetrance: has_token(&penetrance, "incomplete"),
        has_complete_penetrance: has_token(&penetrance, "complete"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn masks_from_tokens() {
        let m = variant_condition_masks("dominant;recessive", "complete");
        assert!(m.has_dominant && m.has_recessive && m.has_dominant_like && m.has_mendelian && m.has_complete_penetrance);
        assert!(!m.has_x_linked_dominant && !m.has_incomplete_penetrance && !m.has_non_monogenic);
        // tokens are whole: x_linked_recessive is not recessive
        let x = variant_condition_masks("x_linked_recessive", "incomplete;complete");
        assert!(x.has_x_linked_recessive && !x.has_recessive && !x.has_dominant_like && x.has_mendelian);
        assert!(x.has_incomplete_penetrance && x.has_complete_penetrance);
        let p = variant_condition_masks("polygenic", "");
        assert!(p.has_non_monogenic && !p.has_mendelian);
        assert_eq!(variant_condition_masks("", ""), Masks::default());
        // one final line feed is accepted, as Python's `$`
        assert!(variant_condition_masks("dominant\n", "").has_dominant);
    }
}
