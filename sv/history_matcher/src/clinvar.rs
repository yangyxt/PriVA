//! ClinVar classification group and review stars, the confidence of a
//! history entry. Same mapping as the pipeline's earlier count scripts.

/// Classification group from ClinVar's aggregate classification text.
/// Underscores (VCF spelling) and spaces (summary table) are both read.
pub fn group(text: &str) -> &'static str {
    let t = text.replace('_', " ").to_lowercase();
    if t.contains("conflicting") {
        "conflicting"
    } else if t.contains("pathogenic") && !t.contains("benign") {
        "pathogenic_or_likely"
    } else if t.contains("benign") && !t.contains("pathogenic") {
        "benign_or_likely"
    } else if t.contains("uncertain") && !t.contains("pathogenic") {
        "uncertain"
    } else {
        "other"
    }
}

/// Review stars from ClinVar's review status.
pub fn stars(review: &str) -> u8 {
    let r = review.replace('_', " ").to_lowercase();
    let r = r.trim();
    match r {
        "practice guideline" => 4,
        "reviewed by expert panel" => 3,
        "criteria provided, multiple submitters, no conflicts" => 2,
        "criteria provided, single submitter" => 1,
        "criteria provided, conflicting classifications" => 1,
        _ => 0,
    }
}

use std::collections::HashSet;

/// The classification groups, in the order summaries report them.
pub const GROUPS: [&str; 5] =
    ["pathogenic_or_likely", "benign_or_likely", "uncertain", "conflicting", "other"];

/// Keeps a group: an empty list or "all" keeps every group (the default:
/// every classification is matched, user 2026-11-16).
pub fn keep(groups: &HashSet<&str>, group: &str) -> bool {
    groups.is_empty() || groups.contains("all") || groups.contains(group)
}

/// What one query row met: entries per classification group, and for the
/// pathogenic and the benign group the strongest relation and the most
/// stars among its entries.
pub struct Tally {
    pub counts: [u64; 5],
    /// (relation strength, stars, relation) for pathogenic, then benign
    pub best: [(i32, i64, &'static str); 2],
}

impl Default for Tally {
    fn default() -> Self {
        Tally { counts: [0; 5], best: [(-1, -1, "."); 2] }
    }
}

impl Tally {
    pub fn add(&mut self, group: &str, strength: i32, stars: i64, relation: &'static str) {
        let i = GROUPS.iter().position(|g| *g == group).unwrap_or(4);
        self.counts[i] += 1;
        if i < 2 {
            let b = &mut self.best[i];
            if strength > b.0 || (strength == b.0 && stars > b.1) {
                *b = (strength, stars, relation);
            }
        }
    }

    pub fn total(&self) -> u64 {
        self.counts.iter().sum()
    }

    /// Header names; `relation` adds the best relation of each side.
    pub fn columns(relation: bool) -> Vec<&'static str> {
        let mut c = vec!["entries", "pathogenic_entries", "benign_entries", "uncertain_entries",
                         "conflicting_entries", "other_entries"];
        if relation {
            c.extend(["best_pathogenic_relation", "best_pathogenic_stars",
                      "best_benign_relation", "best_benign_stars"]);
        } else {
            c.extend(["best_pathogenic_stars", "best_benign_stars"]);
        }
        c
    }

    pub fn fields(&self, relation: bool) -> Vec<String> {
        let mut f: Vec<String> = std::iter::once(self.total())
            .chain(self.counts.iter().copied())
            .map(|n| n.to_string())
            .collect();
        for b in &self.best {
            if relation {
                f.push(b.2.to_string());
            }
            f.push(if b.1 < 0 { ".".to_string() } else { b.1.to_string() });
        }
        f
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn groups_from_both_spellings() {
        assert_eq!(group("Pathogenic/Likely_pathogenic"), "pathogenic_or_likely");
        assert_eq!(group("Likely pathogenic, low penetrance"), "pathogenic_or_likely");
        assert_eq!(group("Conflicting_classifications_of_pathogenicity"), "conflicting");
        assert_eq!(group("Benign/Likely benign"), "benign_or_likely");
        assert_eq!(group("Uncertain significance"), "uncertain");
        assert_eq!(group("not provided"), "other");
    }

    #[test]
    fn group_filter_and_tally() {
        let all: HashSet<&str> = HashSet::new();
        assert!(keep(&all, "benign_or_likely"));
        let named: HashSet<&str> = ["all"].into_iter().collect();
        assert!(keep(&named, "uncertain"));
        let p: HashSet<&str> = ["pathogenic_or_likely"].into_iter().collect();
        assert!(!keep(&p, "benign_or_likely"));
        let mut t = Tally::default();
        t.add("pathogenic_or_likely", 2, 1, "same_event");
        t.add("pathogenic_or_likely", 6, 0, "same_variant");
        t.add("benign_or_likely", 6, 2, "same_variant");
        t.add("uncertain", 6, 1, "same_variant");
        assert_eq!(t.fields(true), vec!["4", "2", "1", "1", "0", "0",
            "same_variant", "0", "same_variant", "2"]);
        assert_eq!(t.fields(false), vec!["4", "2", "1", "1", "0", "0", "0", "2"]);
    }

    #[test]
    fn stars_from_both_spellings() {
        assert_eq!(stars("criteria_provided,_multiple_submitters,_no_conflicts"), 2);
        assert_eq!(stars("criteria provided, single submitter"), 1);
        assert_eq!(stars("reviewed_by_expert_panel"), 3);
        assert_eq!(stars("practice guideline"), 4);
        assert_eq!(stars("no assertion criteria provided"), 0);
    }
}
