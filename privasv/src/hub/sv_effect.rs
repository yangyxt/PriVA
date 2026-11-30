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
//! Read from the judgement columns of one SV x transcript row of the criteria
//! table:
//!   unknown  the consequence could not be judged: message_state not_assessed
//!            (all breakends, a row nmd_projector could not project, a lost
//!            start codon without a search) or not_recognised, or no row
//!   GoF      a protein-level in-frame elongation: a changed message in frame
//!            (tree_frame in_frame) whose protein is longer (tree_length
//!            elongation) or whose stop codon is read through or lost (the
//!            protein extended, its length not always known)
//!   LoF      every other row (the default), a frameshift that runs past the
//!            stop codon included
//! Dominant negative is never given.
//!
//! In PriVA's terms (so that the hub's copied selection runs unchanged):
//!   LoF      exact_known_LOF, scores LOF 2, GOF 0, DN 0, exclusive, exact LOF
//!   GoF      exact_known_GOF, scores 0, 2, 0, exclusive, exact GOF
//!   unknown  uncertain, scores 1, 1, 1 (every mechanism allowed)
use super::annotation::Effect;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SvEffect {
    Lof,
    Gof,
    Unknown,
}

impl SvEffect {
    pub fn word(self) -> &'static str {
        match self {
            SvEffect::Lof => "LoF",
            SvEffect::Gof => "GoF",
            SvEffect::Unknown => "unknown",
        }
    }

    /// The effect named by `word` (the class table's sv_effect column), or none
    /// (".": no hub row).
    pub fn from_word(word: &str) -> Option<SvEffect> {
        match word {
            "LoF" => Some(SvEffect::Lof),
            "GoF" => Some(SvEffect::Gof),
            "unknown" => Some(SvEffect::Unknown),
            _ => None,
        }
    }

    /// The effect as PriVA's hub reads it.
    pub fn as_effect(self) -> Effect {
        match self {
            SvEffect::Lof => Effect { variant_effect: "exact_known_LOF".into(), scores: [2, 0, 0], exclusive: true,
                exact: "LOF".into() },
            SvEffect::Gof => Effect { variant_effect: "exact_known_GOF".into(), scores: [0, 2, 0], exclusive: true,
                exact: "GOF".into() },
            SvEffect::Unknown => Effect { variant_effect: "uncertain".into(), scores: [1, 1, 1], exclusive: false,
                exact: String::new() },
        }
    }
}

/// The effect of one SV x transcript row from its judgement columns
/// (criteria.rs: message_state, tree_frame, tree_length, stop_codon_state).
pub fn sv_effect(message_state: &str, tree_frame: &str, tree_length: &str, stop_codon_state: &str) -> SvEffect {
    match message_state {
        "not_assessed" | "not_recognised" | "" | "." => SvEffect::Unknown,
        "changed" if tree_frame == "in_frame"
            && (tree_length == "elongation" || matches!(stop_codon_state, "read_through" | "none_in_frame")) => {
            SvEffect::Gof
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
        // a protein-level in-frame elongation, or the stop codon read through or lost in frame: GoF
        assert_eq!(sv_effect("changed", "in_frame", "elongation", "kept"), SvEffect::Gof);
        assert_eq!(sv_effect("changed", "in_frame", "none", "read_through"), SvEffect::Gof);
        assert_eq!(sv_effect("changed", "in_frame", "none", "none_in_frame"), SvEffect::Gof);
        // every other row is LoF: shorter or same length in frame, frameshift (also one running past the stop
        // codon), no protein, the whole transcript deleted, no normal message, unchanged
        for (m, f, l, s) in [("changed", "in_frame", "truncation", "kept"), ("changed", "in_frame", "substitution", "kept"),
            ("changed", "frameshift", "truncation", "new"), ("changed", "frameshift", "elongation", "read_through"),
            ("no_protein", "", "", ""), ("whole_transcript_deleted", "", "", ""), ("no_message", "", "", ""),
            ("unchanged", "none", "none", "kept")] {
            assert_eq!(sv_effect(m, f, l, s), SvEffect::Lof, "{} {} {} {}", m, f, l, s);
        }
        assert_eq!(SvEffect::Gof.as_effect().variant_effect, "exact_known_GOF");
        assert_eq!(SvEffect::Unknown.as_effect().scores, [1, 1, 1]);
    }
}
