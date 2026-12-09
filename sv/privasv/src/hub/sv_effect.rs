//! The SV effect: PriVA-SV's own module in the hub's decision flow, in the
//! place of PriVA's `infer_query_variant_effect` (gene_mechanism_variants.rs),
//! which reads VEP and LOFTEE columns a structural variant does not have.
//!
//! The user's design (29 November 2026): "each variant should have a
//! simplified inference, of LoF, GoF, DN or unknown. By default all SVs are
//! LoF, only the protein level inframe elongations are considered possbility
//! for GoF, DN is not our consideration here. For some SV types like BND we
//! cant evaluate whether it is inframe of frameshift or whether decay, we just
//! put unknown. Which means we will adopt the gene's inheritance for whatever
//! pathogenic mechanism it bundled with."
//!
//! The user's correction (30 November 2026): "GoF, is only a possible effect
//! for these inframe indel SVs, LoF is also possible. Without explicit protein
//! level effect match, you cant simply predict GOF. NOBODY can predict GOF
//! without experiments." From 29 November to then, privasv 0.17.0 to 0.21.0
//! (eb3c72a) called such a row a known gain of function (PriVA's
//! exact_known_GOF), which shut out every loss-of-function condition: my
//! misreading of "considered possbility for GoF".
//!
//! Read from the judgement columns of one SV x transcript row of the criteria
//! table:
//!   unknown               the consequence could not be judged: message_state
//!                         not_assessed (all breakends, a row nmd_projector
//!                         could not project, a lost start codon without a
//!                         search) or not_recognised, or no row
//!   in_frame_lengthening  a changed message in frame (tree_frame in_frame)
//!                         whose protein is longer (tree_length elongation) or
//!                         whose stop codon is read through or lost: loss and
//!                         gain of function both possible, neither known
//!   LoF                   every other row (the default), a frameshift that
//!                         runs past the stop codon included
//! No SV row is ever a known gain of function or a known dominant negative:
//! PriVA gives those only on an explicit protein-level match (its curated
//! allele lists), which SV rows do not have.
//!
//! In PriVA's terms (so that PriVA's hub selection runs unchanged). PriVA's
//! infer_query_variant_effect calls a variant "uncertain" when there is no
//! decay-predicted truncation, no curated allele match and no other
//! loss-of-function evidence; the user chose that label for in-frame
//! lengthening on 30 November 2026:
//!   LoF                   exact_known_LOF, scores LOF 2, GOF 0, DN 0, exclusive
//!   in_frame_lengthening  uncertain, scores 1, 1, 1 (every mechanism possible)
//!   unknown               uncertain, scores 1, 1, 1 (every mechanism possible)
use priva_tabular::gene_condition_hub::QueryEffect;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SvEffect {
    Lof,
    InFrameLengthening,
    Unknown,
}

impl SvEffect {
    pub fn word(self) -> &'static str {
        match self {
            SvEffect::Lof => "LoF",
            SvEffect::InFrameLengthening => "in_frame_lengthening",
            SvEffect::Unknown => "unknown",
        }
    }

    /// The effect named by `word` (the class table's sv_effect column), or none
    /// (".": no hub row).
    pub fn from_word(word: &str) -> Option<SvEffect> {
        match word {
            "LoF" => Some(SvEffect::Lof),
            "in_frame_lengthening" => Some(SvEffect::InFrameLengthening),
            "unknown" => Some(SvEffect::Unknown),
            _ => None,
        }
    }

    /// The effect as PriVA's hub reads it (PriVA's `QueryEffect`; the evidence
    /// texts stay empty, as the hub writes none of them).
    pub fn as_effect(self) -> QueryEffect {
        let (effect, scores, exclusive, exact) = match self {
            SvEffect::Lof => ("exact_known_LOF", [2, 0, 0], true, "LOF"),
            SvEffect::InFrameLengthening | SvEffect::Unknown => ("uncertain", [1, 1, 1], false, ""),
        };
        QueryEffect { variant_effect: effect.into(), variant_lof_score: scores[0], variant_gof_score: scores[1],
            variant_dn_score: scores[2], variant_mechanism_exclusive: exclusive, variant_exact_mechanisms: exact.into(),
            ..QueryEffect::default() }
    }
}

/// The effect of one SV x transcript row from its judgement columns
/// (criteria.rs: message_state, tree_frame, tree_length, stop_codon_state).
pub fn sv_effect(message_state: &str, tree_frame: &str, tree_length: &str, stop_codon_state: &str) -> SvEffect {
    match message_state {
        "not_assessed" | "not_recognised" | "" | "." => SvEffect::Unknown,
        "changed" if tree_frame == "in_frame"
            && (tree_length == "elongation" || matches!(stop_codon_state, "read_through" | "none_in_frame")) => {
            SvEffect::InFrameLengthening
        }
        _ => SvEffect::Lof,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_users_effect_rules() {
        // unknown where the consequence could not be judged (every breakend row is not_assessed)
        assert_eq!(sv_effect("not_assessed", "none", "none", ""), SvEffect::Unknown);
        assert_eq!(sv_effect("not_recognised", "", "", ""), SvEffect::Unknown);
        assert_eq!(sv_effect(".", ".", ".", "."), SvEffect::Unknown);
        // a protein-level in-frame lengthening, or the stop codon read through or lost in frame: loss and gain of
        // function both possible (user, 30 November 2026), PriVA's "uncertain"
        assert_eq!(sv_effect("changed", "in_frame", "elongation", "kept"), SvEffect::InFrameLengthening);
        assert_eq!(sv_effect("changed", "in_frame", "none", "read_through"), SvEffect::InFrameLengthening);
        assert_eq!(sv_effect("changed", "in_frame", "none", "none_in_frame"), SvEffect::InFrameLengthening);
        // every other row is LoF: shorter or same length in frame, frameshift (also one running past the stop
        // codon), no protein, the whole transcript deleted, no normal message, unchanged
        for (m, f, l, s) in [("changed", "in_frame", "truncation", "kept"), ("changed", "in_frame", "substitution", "kept"),
            ("changed", "frameshift", "truncation", "new"), ("changed", "frameshift", "elongation", "read_through"),
            ("no_protein", "", "", ""), ("whole_transcript_deleted", "", "", ""), ("no_message", "", "", ""),
            ("unchanged", "none", "none", "kept")] {
            assert_eq!(sv_effect(m, f, l, s), SvEffect::Lof, "{} {} {} {}", m, f, l, s);
        }
        // no SV row is a known gain of function: in-frame lengthening is PriVA's "uncertain", as unknown is
        let scores = |e: &QueryEffect| [e.variant_lof_score, e.variant_gof_score, e.variant_dn_score];
        let e = SvEffect::InFrameLengthening.as_effect();
        assert_eq!((e.variant_effect.as_str(), scores(&e), e.variant_mechanism_exclusive), ("uncertain", [1, 1, 1], false));
        assert_eq!(scores(&SvEffect::Unknown.as_effect()), [1, 1, 1]);
        let lof = SvEffect::Lof.as_effect();
        assert_eq!((lof.variant_effect.as_str(), scores(&lof), lof.variant_exact_mechanisms.as_str()),
            ("exact_known_LOF", [2, 0, 0], "LOF"));
        assert_eq!(SvEffect::from_word("in_frame_lengthening"), Some(SvEffect::InFrameLengthening));
        assert_eq!(SvEffect::from_word("GoF"), None);
    }
}
