//! Genotypes as PriVA's pedigree filter reads them (pysam GT tuples).
pub type Gt = Vec<Option<u32>>;

pub fn parse(s: &str) -> Option<Gt> {
    if s.is_empty() || s == "." {
        return None;
    }
    Some(s.split(|c| c == '/' || c == '|').map(|a| a.parse::<u32>().ok()).collect())
}

/// is_variant_carrier: an alternative allele is present.
pub fn carrier(g: &Option<Gt>) -> bool {
    match g {
        Some(g) => g.iter().any(|a| matches!(a, Some(x) if *x >= 1)),
        None => false,
    }
}

/// is_homozygous_or_hemizygous: one distinct allele, called, not 0.
pub fn hom_or_hemi(g: &Option<Gt>) -> bool {
    match g {
        Some(g) => match g.first() {
            Some(Some(a)) if *a != 0 => g.iter().all(|x| *x == Some(*a)),
            _ => false,
        },
        None => false,
    }
}

/// PriVA's copy count for the ranking's one-copy penalty (acmg_scoring.rs,
/// pedigree copies: the number of '1' characters in the genotype text): how
/// often allele 1 appears. "0/1" and a male's single "1" are one copy,
/// "1/1" two; a missing genotype none.
pub fn allele_one_copies(g: &Option<Gt>) -> usize {
    g.as_ref().map_or(0, |g| g.iter().filter(|a| **a == Some(1)).count())
}

/// _genotype_exists: every allele called.
pub fn complete(g: &Option<Gt>) -> bool {
    match g {
        Some(g) => !g.is_empty() && g.iter().all(|a| a.is_some()),
        None => false,
    }
}

/// _has_variant: complete and holding allele 1 (or another alternative).
pub fn has_variant(g: &Option<Gt>) -> bool {
    complete(g) && carrier(g)
}

/// het, hom_or_hemi, reference, or missing.
pub fn zygosity(g: &Option<Gt>) -> &'static str {
    if !complete(g) && !carrier(g) {
        "missing"
    } else if hom_or_hemi(g) {
        "hom_or_hemi"
    } else if carrier(g) {
        "het"
    } else {
        "reference"
    }
}

/// A genotype built from a copy number against the expected copies:
/// loss records carry when CN is below, gain records when above;
/// all copies lost, or two or more extra (one extra on a single-copy
/// chromosome), count as homozygous or hemizygous.
pub fn from_copy_number(cn: Option<f64>, expected: u32, loss: bool) -> Option<Gt> {
    let cn = cn?;
    let e = expected as f64;
    let carrier = if loss { cn < e - 0.5 } else { cn > e + 0.5 };
    let hom = if loss {
        cn < 0.5
    } else if expected <= 1 {
        cn > e + 0.5
    } else {
        cn > e + 1.5
    };
    let ploidy = expected.max(1) as usize;
    if hom && carrier {
        Some(vec![Some(1); ploidy])
    } else if carrier {
        let mut g = vec![Some(0); ploidy.max(2)];
        g[ploidy.max(2) - 1] = Some(1);
        Some(g)
    } else {
        Some(vec![Some(0); ploidy])
    }
}
