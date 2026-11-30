//! sv-phase: whether a record lies on the same copy of a gene as a
//! pathogenic variant of the same patient (cis) or on the other copy
//! (trans), for PriVA's BP2 and PM3 (rust/src/acmg_step/determine_phase.rs
//! at dd377a6f: Genotype::parse, determine_phase_with, phase_from_haplotypes,
//! phase_with_parents, create_variants, determine_cis_trans_relationships;
//! the criteria themselves, bp2_pm3_criteria_with, are in sv-class).
//!
//! PriVA's rules, unchanged:
//!   - partners are formed inside one gene, per patient (every affected
//!     person of the family who is in a VCF); only a patient's carried
//!     variants take part;
//!   - only a variant that is NOT itself pathogenic gets a phase, against
//!     each pathogenic variant of the gene; the last partner in variant ID
//!     order decides;
//!   - both on a single-copy chromosome of the patient: cis;
//!   - both genotypes written with '|': cis when the alternative allele is
//!     in the same place, trans when crossed, both when one is 1|1 (PriVA
//!     does not read phase sets);
//!   - otherwise from the parents: all four parental genotypes must be
//!     complete; both variants from the same parent: cis; from different
//!     parents: trans; anything else: unknown;
//!   - a family where no patient has a parent in the pedigree and no
//!     genotype is written with '|' gets no phase at all.
//!
//! What is new for SV records:
//!   - "pathogenic" is PVS1 at any strength or PS3 (PriVA: a loss-of-
//!     function flag, PS1 with PS3, or PVS1; SV records have no PS1);
//!   - the SV records of all cohort files phase against each other (give
//!     every class table and every VCF), and, with --small-variants, against
//!     the pathogenic small variants of the same people. A small-variant
//!     table is PriVA's family table: variant_id, chrom, the gene column
//!     (SYMBOL), is_pathogenic, and one genotype column per person;
//!   - the gene of an SV record is the gene of its class row;
//!   - a carrier call that failed its filter is read as missing, as in the
//!     family step; a genotype PriVA would stop on (one allele on an
//!     autosome) is read as missing.
//!
//! Second alleles (user, 29 November 2026: "pls allow an argument to input
//! SNV callset (the output from PriVA after ACMG criteria assign). Then for
//! some in-trans or in cis evaluations, pls consider that small callset as
//! well"), for the ranking's recessive genes: for every SV record whose
//! class is pathogenic or likely pathogenic, the other variants of the same
//! gene each patient of the family carries, with the copy they lie on:
//!   - other SV records of class pathogenic or likely pathogenic;
//!   - small variants whose ACMG_class (PriVA's final class,
//!     --small-variant-class-column) is pathogenic, likely pathogenic or
//!     uncertain significance;
//!   - the copy by the same rules as above; a family without parents or
//!     phased genotypes still gets its pairs, with the copy unknown.
//! Written as the column second_alleles: phase:kind:class:id entries with
//! ';' between them (the id last, as a small variant's id holds ':').
//! BP2 and PM3 do not read it; sv-rank does.
use crate::controls::calls;
use crate::io::{create, field, put_str, write_counts, Res, Tsv};
use crate::ped::{Ped, Person};
use crate::text::Tally;
use crate::vcf::{Rec, Vcf};
use clap::Args as ClapArgs;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::io::Write;

#[derive(ClapArgs)]
pub struct Args {
    /// Class tables of sv-class (made without --phase)
    #[arg(long, num_args = 1.., required = true)]
    pub class: Vec<String>,
    /// VCFs holding the genotypes of the classed records
    #[arg(long, num_args = 1.., required = true)]
    pub vcf: Vec<String>,
    #[arg(long)]
    pub ped: String,
    /// PriVA's family tables of small variants of the same people
    #[arg(long, num_args = 1..)]
    pub small_variants: Vec<String>,
    /// Their column with the gene name the class tables use
    #[arg(long, default_value = "SYMBOL")]
    pub small_variant_gene_column: String,
    /// Their column with PriVA's ACMG class, for the second alleles (a table
    /// without it gives second alleles only from its is_pathogenic rows)
    #[arg(long, default_value = "ACMG_class")]
    pub small_variant_class_column: String,
    /// Read carrier calls that failed their filter as called
    #[arg(long)]
    pub keep_failed_calls: bool,
    #[arg(long)]
    pub out: String,
    #[arg(long)]
    pub counts: String,
}

/// PriVA's Genotype.
#[derive(Clone, Debug, PartialEq)]
pub struct Genotype {
    allele1: Option<String>,
    allele2: Option<String>,
    phased: bool,
    hemizygous: bool,
}

impl Genotype {
    fn new(a: Option<&str>, b: Option<&str>, phased: bool, hemizygous: bool) -> Genotype {
        Genotype { allele1: a.map(String::from), allele2: b.map(String::from), phased, hemizygous }
    }

    /// PriVA's Genotype.parse; `male` is the person's sex, `chromosome` the
    /// text of the CHROM column.
    pub fn parse(gt: &str, male: bool, chromosome: &str) -> Genotype {
        let missing = Genotype::new(None, None, false, false);
        if gt.is_empty() || [".", "./.", ".|."].contains(&gt) {
            return missing;
        }
        let delimiter = if gt.contains('|') { '|' } else { '/' };
        let alleles: Vec<&str> = gt.split(delimiter).collect();
        if (male && chromosome.contains('X')) || chromosome.contains('Y') || chromosome.contains('M') {
            if alleles.len() == 1 {
                return Genotype::new(Some(alleles[0]), Some(alleles[0]), true, true);
            }
            if alleles.len() > 2 {
                return missing;
            }
            let (a, b) = (alleles[0], alleles[1]);
            return if a == "." {
                Genotype::new(Some(b), Some(b), true, true)
            } else if b == "." || a == b {
                Genotype::new(Some(a), Some(a), true, true)
            } else if alleles.contains(&"1") {
                Genotype::new(Some("1"), Some("1"), true, true)
            } else {
                missing
            };
        }
        if alleles.len() != 2 {
            return missing;
        }
        let allele = |t: &'static str| t;
        let _ = allele;
        let pick = |t: &str| if t == "." { None } else { Some(t.to_string()) };
        Genotype { allele1: pick(alleles[0]), allele2: pick(alleles[1]), phased: delimiter == '|', hemizygous: false }
    }

    pub fn has_alt(&self) -> bool {
        self.allele1.as_deref() == Some("1") || self.allele2.as_deref() == Some("1")
    }

    fn full(&self) -> bool {
        if self.hemizygous { self.allele1.is_some() || self.allele2.is_some() } else { self.allele1.is_some() && self.allele2.is_some() }
    }
}

/// One variant of one patient.
#[derive(Clone, Debug)]
pub struct Variant {
    pub id: String,
    pub chromosome: String,
    pub patient: Genotype,
    pub father: Option<Genotype>,
    pub mother: Option<Genotype>,
}

impl Variant {
    /// PriVA's determine_phase_with: cis, trans, both or unknown.
    pub fn phase_with(&self, other: &Variant) -> &'static str {
        if self.chromosome != other.chromosome || !self.patient.has_alt() || !other.patient.has_alt() {
            return "unknown";
        }
        if self.patient.hemizygous && other.patient.hemizygous {
            return "cis";
        }
        if self.patient.phased && other.patient.phased {
            return self.from_haplotypes(other);
        }
        self.with_parents(other)
    }

    fn from_haplotypes(&self, other: &Variant) -> &'static str {
        let hom = |g: &Genotype| g.allele1.as_deref() == Some("1") && g.allele2.as_deref() == Some("1");
        if hom(&self.patient) || hom(&other.patient) {
            return "both";
        }
        let (mine, theirs) = (&self.patient, &other.patient);
        if mine.allele1 == theirs.allele1 || mine.allele2 == theirs.allele2 {
            "cis"
        } else if mine.allele1 == theirs.allele2 || mine.allele2 == theirs.allele1 {
            "trans"
        } else {
            // PriVA stops here (a genotype with a third allele)
            "unknown"
        }
    }

    fn with_parents(&self, other: &Variant) -> &'static str {
        let (Some(sf), Some(sm), Some(of), Some(om)) = (&self.father, &self.mother, &other.father, &other.mother)
            else { return "unknown" };
        if !(sf.full() && sm.full() && of.full() && om.full()) {
            return "unknown";
        }
        let (s_f, s_m, o_f, o_m) = (sf.has_alt(), sm.has_alt(), of.has_alt(), om.has_alt());
        if (!s_f && !s_m) || (!o_f && !o_m) {
            return "unknown";
        }
        match (s_f, s_m, o_f, o_m) {
            (true, false, true, false) | (false, true, false, true) => "cis",
            (true, false, false, true) | (false, true, true, false) => "trans",
            _ => "unknown",
        }
    }
}

/// A record of a VCF: its chromosome and every sample's genotype text.
struct Record {
    chrom: String,
    file: usize,
    gts: Vec<String>,
}

/// A small variant of one family table: pathogenic by PriVA's flag (the
/// partners of BP2 and PM3), or kept by its class as a possible second
/// allele.
struct Small {
    id: String,
    chrom: String,
    gts: HashMap<String, String>,
    flagged: bool,
    class: &'static str,
}

fn truth(text: &str) -> bool {
    matches!(text.to_ascii_lowercase().as_str(), "true" | "1" | "yes" | "1.0")
}

/// A class text (PriVA's ACMG_class, or the class of sv-class) as one word:
/// pathogenic, likely_pathogenic, uncertain, benign or other.
pub fn class_word(text: &str) -> &'static str {
    let t = text.to_ascii_lowercase();
    if t.contains("benign") {
        "benign"
    } else if t.contains("conflicting") || t.contains("uncertain") || t == "vus" {
        "uncertain"
    } else if t.contains("likely") && t.contains("pathogenic") {
        "likely_pathogenic"
    } else if t.contains("pathogenic") {
        "pathogenic"
    } else {
        "other"
    }
}

pub fn pathogenic_class(word: &str) -> bool {
    matches!(word, "pathogenic" | "likely_pathogenic")
}

fn named(id: &str) -> Option<&str> {
    if id.is_empty() || id == "0" { None } else { Some(id) }
}

pub fn run(a: Args) -> Res<()> {
    let ped = Ped::read(&a.ped)?;
    let mut counts = Tally::default();
    // family -> gene -> (record, pathogenic, class); and the rows to write, in table order. Since privasv 0.17.0
    // the class table has one row per record, transcript and family: a record is kept once per gene, pathogenic
    // when any of its rows of the gene is, with its most severe class among them
    let mut by_family: BTreeMap<String, BTreeMap<String, Vec<(String, bool, &'static str)>>> = BTreeMap::new();
    let mut rows: Vec<(String, String, String, bool)> = Vec::new();
    let mut row_of: HashMap<(String, String, String), usize> = HashMap::new();
    let mut wanted: HashSet<String> = HashSet::new();
    // (family, gene) of the records of class pathogenic or likely pathogenic: where second alleles are looked for
    let mut second_genes: HashSet<(String, String)> = HashSet::new();
    let severity = |c: &str| match c { "pathogenic" => 3, "likely_pathogenic" => 2, "uncertain" => 1, _ => 0 };
    for path in &a.class {
        let mut t = Tsv::open(path)?;
        let c: Vec<usize> = ["variant_id", "family", "gene_name", "PVS1", "PS3"].iter().map(|n| t.col(n))
            .collect::<Res<Vec<_>>>()?;
        let ck = t.col("class").ok();
        while let Some(r) = t.row()? {
            let number = |i: usize| field(&r, c[i]).parse::<u8>().unwrap_or(0);
            let pathogenic = number(3) != 0 || number(4) != 0;
            let (id, family, gene) = (field(&r, c[0]).to_string(), field(&r, c[1]).to_string(), field(&r, c[2]));
            let class = ck.map_or("other", |k| class_word(field(&r, k)));
            counts.add("class_rows", 1);
            counts.add("class_rows_pathogenic", pathogenic as u64);
            if !gene.is_empty() && gene != "." {
                let list = by_family.entry(family.clone()).or_default().entry(gene.to_string()).or_default();
                match list.iter_mut().find(|(x, _, _)| *x == id) {
                    Some(entry) => {
                        entry.1 |= pathogenic;
                        if severity(class) > severity(entry.2) {
                            entry.2 = class;
                        }
                    }
                    None => list.push((id.clone(), pathogenic, class)),
                }
                if pathogenic_class(class) {
                    second_genes.insert((family.clone(), gene.to_string()));
                }
            }
            wanted.insert(id.clone());
            let key = (id.clone(), family.clone(), gene.to_string());
            match row_of.get(&key) {
                Some(i) => rows[*i].3 |= pathogenic,
                None => {
                    row_of.insert(key, rows.len());
                    rows.push((id, family, gene.to_string(), pathogenic));
                }
            }
        }
    }
    counts.add("genes_with_a_pathogenic_class_record", second_genes.len() as u64);
    // the genotypes of those records
    let mut records: HashMap<String, Record> = HashMap::new();
    let mut columns: Vec<HashMap<String, usize>> = Vec::new();
    for (file, path) in a.vcf.iter().enumerate() {
        let mut vcf = Vcf::open(path)?;
        columns.push(vcf.samples.iter().enumerate().map(|(i, s)| (s.clone(), i)).collect());
        while let Some(line) = vcf.next_line()? {
            let r = Rec::parse(&line)?;
            let id = r.id();
            if !wanted.contains(&id) {
                continue;
            }
            let gts = calls(&r, vcf.samples.len(), a.keep_failed_calls).into_iter().map(String::from).collect();
            records.insert(id, Record { chrom: r.chrom().to_string(), file, gts });
        }
    }
    counts.add("classed_records_found_in_a_vcf", records.len() as u64);
    counts.add("classed_records_not_in_a_vcf", wanted.iter().filter(|id| !records.contains_key(*id)).count() as u64);
    // small variants: family -> gene -> variants. PriVA's pathogenic ones (is_pathogenic) are BP2's and PM3's
    // partners; those of class pathogenic, likely pathogenic or uncertain in a gene where the family has an SV
    // record of class pathogenic or likely pathogenic are kept as second alleles
    let mut small: HashMap<String, HashMap<String, Vec<Small>>> = HashMap::new();
    counts.add("small_variant_tables", a.small_variants.len() as u64);
    counts.add("small_variants_pathogenic", 0);
    counts.add("small_variant_rows_kept_as_second_alleles", 0);
    for path in &a.small_variants {
        let mut t = Tsv::open(path)?;
        let (ci, cc, cg, cp) = (t.col("variant_id")?, t.col("chrom")?, t.col(&a.small_variant_gene_column)?,
            t.col("is_pathogenic")?);
        let ck = t.col(&a.small_variant_class_column).ok();
        if ck.is_none() {
            counts.add("small_variant_tables_without_a_class_column", 1);
        }
        let people: Vec<(usize, String)> = t.header.iter().enumerate()
            .filter(|(_, name)| ped.person(name).is_some()).map(|(i, n)| (i, n.clone())).collect();
        let families: HashSet<String> = people.iter().filter_map(|(_, id)| ped.person(id)).map(|p| p.family.clone()).collect();
        if families.len() != 1 {
            return Err(format!("{}: the genotype columns belong to {} families of the pedigree, one is expected",
                path, families.len()));
        }
        let family = families.into_iter().next().unwrap_or_default();
        // the genes where this family has an SV record of class pathogenic or likely pathogenic
        let genes_here: HashSet<&str> =
            second_genes.iter().filter(|(f, _)| *f == family).map(|(_, g)| g.as_str()).collect();
        while let Some(r) = t.row()? {
            let flagged = truth(field(&r, cp));
            let gene = field(&r, cg);
            let class = ck.map_or("other", |k| class_word(field(&r, k)));
            let second = genes_here.contains(gene)
                && (flagged || matches!(class, "pathogenic" | "likely_pathogenic" | "uncertain"));
            if !flagged && !second {
                continue;
            }
            counts.add("small_variants_pathogenic", flagged as u64);
            counts.add("small_variant_rows_kept_as_second_alleles", second as u64);
            let gts = people.iter().map(|(i, id)| (id.clone(), field(&r, *i).split(':').next().unwrap_or(".").to_string())).collect();
            small.entry(family.clone()).or_default().entry(gene.to_string()).or_default()
                .push(Small { id: field(&r, ci).to_string(), chrom: field(&r, cc).to_string(), gts, flagged, class });
        }
    }
    // (record, family, gene) -> patients in cis, in trans, and what decided
    let mut found: HashMap<(String, String, String), (u64, u64, Vec<String>)> = HashMap::new();
    let in_a_vcf = |id: &str| columns.iter().any(|c| c.contains_key(id));
    for (family, genes) in &by_family {
        let patients: Vec<&Person> = ped.members(family).into_iter().filter(|p| p.phenotype == "2" && in_a_vcf(&p.id)).collect();
        let text = |id: &str, rec: &Record| -> Option<String> {
            columns[rec.file].get(id).map(|i| rec.gts[*i].clone())
        };
        let with_parent = patients.iter().any(|p| named(&p.father).is_some() || named(&p.mother).is_some());
        let written_phased = || genes.values().flatten().take(50).filter_map(|(id, _, _)| records.get(id))
            .any(|rec| patients.iter().any(|p| text(&p.id, rec).is_some_and(|g| g.contains('|'))));
        if !(with_parent || written_phased()) {
            counts.add("families_without_parents_or_phased_genotypes", 1);
            continue;
        }
        counts.add("families_assessed", 1);
        for (gene, list) in genes {
            let tiny = small.get(family).and_then(|g| g.get(gene));
            for p in &patients {
                let male = p.sex == "1";
                let parent = |id: &str, parent_male: bool, chrom: &str, get: &dyn Fn(&str) -> Option<String>| -> Option<Genotype> {
                    named(id).and_then(get).map(|g| Genotype::parse(&g, parent_male, chrom))
                };
                // every variant of the gene the patient carries: (variant, pathogenic, kind)
                let mut variants: Vec<(Variant, bool, &'static str)> = Vec::new();
                for (id, pathogenic, _) in list {
                    let Some(rec) = records.get(id) else { continue };
                    let Some(g) = text(&p.id, rec) else { continue };
                    let patient = Genotype::parse(&g, male, &rec.chrom);
                    if !patient.has_alt() {
                        continue;
                    }
                    let get = |who: &str| text(who, rec);
                    variants.push((Variant { id: id.clone(), chromosome: rec.chrom.clone(), patient,
                        father: parent(&p.father, true, &rec.chrom, &get), mother: parent(&p.mother, false, &rec.chrom, &get) },
                        *pathogenic, "sv"));
                }
                for s in tiny.into_iter().flatten().filter(|s| s.flagged) {
                    let Some(g) = s.gts.get(&p.id) else { continue };
                    let patient = Genotype::parse(g, male, &s.chrom);
                    if !patient.has_alt() {
                        continue;
                    }
                    let get = |who: &str| s.gts.get(who).cloned();
                    variants.push((Variant { id: s.id.clone(), chromosome: s.chrom.clone(), patient,
                        father: parent(&p.father, true, &s.chrom, &get), mother: parent(&p.mother, false, &s.chrom, &get) },
                        true, "small"));
                }
                variants.sort_by(|x, y| x.0.id.cmp(&y.0.id));
                variants.dedup_by(|x, y| x.0.id == y.0.id);
                let mut decided: HashMap<&str, (&'static str, &str, &'static str)> = HashMap::new();
                for (partner, pathogenic, kind) in &variants {
                    if !pathogenic {
                        continue;
                    }
                    for (own, own_pathogenic, own_kind) in &variants {
                        if *own_pathogenic || *own_kind != "sv" {
                            continue;
                        }
                        decided.insert(&own.id, (own.phase_with(partner), &partner.id, kind));
                    }
                }
                for (id, (phase, partner, kind)) in decided {
                    let e = found.entry((id.to_string(), family.clone(), gene.clone())).or_default();
                    e.0 += matches!(phase, "cis" | "both") as u64;
                    e.1 += matches!(phase, "trans" | "both") as u64;
                    e.2.push(format!("{}:{}:{}", phase, kind, partner));
                    counts.add(format!("patient_pairs:{}:{}_partner", phase, kind), 1);
                }
            }
        }
    }
    // second alleles: for each record of class pathogenic or likely pathogenic, the gene's other likely
    // pathogenic or pathogenic SV records and its small variants of class pathogenic, likely pathogenic or
    // uncertain that a patient also carries, with the copy (in every family, also without parents: then the
    // copy is unknown)
    let mut second: HashMap<(String, String, String), BTreeSet<String>> = HashMap::new();
    for (family, genes) in &by_family {
        let patients: Vec<&Person> = ped.members(family).into_iter().filter(|p| p.phenotype == "2" && in_a_vcf(&p.id)).collect();
        let text = |id: &str, rec: &Record| -> Option<String> {
            columns[rec.file].get(id).map(|i| rec.gts[*i].clone())
        };
        for (gene, list) in genes {
            if !list.iter().any(|(_, _, c)| pathogenic_class(c)) {
                continue;
            }
            let tiny = small.get(family).and_then(|g| g.get(gene));
            for p in &patients {
                let male = p.sex == "1";
                let parent = |id: &str, parent_male: bool, chrom: &str, get: &dyn Fn(&str) -> Option<String>| -> Option<Genotype> {
                    named(id).and_then(get).map(|g| Genotype::parse(&g, parent_male, chrom))
                };
                // every variant of the gene the patient carries: (variant, kind, class)
                let mut carried: Vec<(Variant, &'static str, &'static str)> = Vec::new();
                for (id, _, class) in list {
                    let Some(rec) = records.get(id) else { continue };
                    let Some(g) = text(&p.id, rec) else { continue };
                    let patient = Genotype::parse(&g, male, &rec.chrom);
                    if !patient.has_alt() {
                        continue;
                    }
                    let get = |who: &str| text(who, rec);
                    carried.push((Variant { id: id.clone(), chromosome: rec.chrom.clone(), patient,
                        father: parent(&p.father, true, &rec.chrom, &get), mother: parent(&p.mother, false, &rec.chrom, &get) },
                        "sv", class));
                }
                for s in tiny.into_iter().flatten() {
                    let Some(g) = s.gts.get(&p.id) else { continue };
                    let patient = Genotype::parse(g, male, &s.chrom);
                    if !patient.has_alt() {
                        continue;
                    }
                    let get = |who: &str| s.gts.get(who).cloned();
                    let class = if s.class == "other" && s.flagged { "pathogenic" } else { s.class };
                    carried.push((Variant { id: s.id.clone(), chromosome: s.chrom.clone(), patient,
                        father: parent(&p.father, true, &s.chrom, &get), mother: parent(&p.mother, false, &s.chrom, &get) },
                        "small", class));
                }
                carried.sort_by(|x, y| x.0.id.cmp(&y.0.id));
                carried.dedup_by(|x, y| x.0.id == y.0.id);
                for (own, own_kind, own_class) in &carried {
                    if *own_kind != "sv" || !pathogenic_class(own_class) {
                        continue;
                    }
                    for (partner, kind, class) in &carried {
                        if partner.id == own.id || (*kind == "sv" && !pathogenic_class(class))
                            || !matches!(*class, "pathogenic" | "likely_pathogenic" | "uncertain") {
                            continue;
                        }
                        let phase = own.phase_with(partner);
                        if second.entry((own.id.clone(), family.clone(), gene.clone())).or_default()
                            .insert(format!("{}:{}:{}:{}", phase, kind, class, partner.id)) {
                            counts.add(format!("second_allele_pairs:{}:{}:{}", phase, kind, class), 1);
                        }
                    }
                }
            }
        }
    }
    let mut out = create(&a.out)?;
    put_str(&mut out, &["variant_id", "family", "gene_name", "is_pathogenic", "in_cis_pathogenic", "in_trans_pathogenic",
        "phase_partners", "second_alleles"])?;
    for name in ["rows", "rows_in_cis_with_a_pathogenic_variant", "rows_in_trans_with_a_pathogenic_variant",
        "rows_with_a_second_allele", "rows_with_a_likely_pathogenic_second_allele_in_trans"] {
        counts.add(name, 0);
    }
    for (id, family, gene, pathogenic) in rows {
        let key = (id.clone(), family.clone(), gene.clone());
        let (cis, trans, mut partners) = found.remove(&key).unwrap_or_default();
        partners.sort();
        let seconds = second.get(&key);
        let in_trans = seconds.is_some_and(|s| s.iter().any(|e| {
            let p: Vec<&str> = e.splitn(4, ':').collect();
            matches!(p[0], "trans" | "both") && pathogenic_class(p.get(2).copied().unwrap_or(""))
        }));
        put_str(&mut out, &[&id, &family, &gene, if pathogenic { "yes" } else { "no" }, &cis.to_string(), &trans.to_string(),
            &if partners.is_empty() { ".".to_string() } else { partners.join(";") },
            &seconds.map_or(".".to_string(), |s| s.iter().cloned().collect::<Vec<_>>().join(";"))])?;
        counts.add("rows", 1);
        counts.add("rows_in_cis_with_a_pathogenic_variant", (cis > 0) as u64);
        counts.add("rows_in_trans_with_a_pathogenic_variant", (trans > 0) as u64);
        counts.add("rows_with_a_second_allele", seconds.is_some() as u64);
        counts.add("rows_with_a_likely_pathogenic_second_allele_in_trans", in_trans as u64);
    }
    out.flush().map_err(|e| e.to_string())?;
    write_counts(&a.counts, &counts.rows())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    fn v(id: &str, chrom: &str, patient: &str, father: Option<&str>, mother: Option<&str>, male: bool) -> Variant {
        Variant { id: id.into(), chromosome: chrom.into(), patient: Genotype::parse(patient, male, chrom),
            father: father.map(|g| Genotype::parse(g, true, chrom)), mother: mother.map(|g| Genotype::parse(g, false, chrom)) }
    }

    #[test]
    fn phase_rules() {
        // from the parents: one from each parent is trans, both from the father cis
        let a = v("a", "chr1", "0/1", Some("0/1"), Some("0/0"), false);
        let b = v("b", "chr1", "0/1", Some("0/0"), Some("0/1"), false);
        let c = v("c", "chr1", "0/1", Some("0/1"), Some("0/0"), false);
        assert_eq!(a.phase_with(&b), "trans");
        assert_eq!(a.phase_with(&c), "cis");
        // a missing parental genotype, or a variant in both parents: unknown
        assert_eq!(a.phase_with(&v("d", "chr1", "0/1", Some("./."), Some("0/1"), false)), "unknown");
        assert_eq!(a.phase_with(&v("e", "chr1", "0/1", Some("0/1"), Some("0/1"), false)), "unknown");
        assert_eq!(a.phase_with(&v("f", "chr1", "0/1", None, Some("0/1"), false)), "unknown");
        // another chromosome, or the patient does not carry one of them
        assert_eq!(a.phase_with(&v("g", "chr2", "0/1", Some("0/0"), Some("0/1"), false)), "unknown");
        assert_eq!(a.phase_with(&v("h", "chr1", "0/0", Some("0/0"), Some("0/1"), false)), "unknown");
        // genotypes written with '|'
        let p = v("p", "chr1", "0|1", None, None, false);
        assert_eq!(p.phase_with(&v("q", "chr1", "1|0", None, None, false)), "trans");
        assert_eq!(p.phase_with(&v("r", "chr1", "0|1", None, None, false)), "cis");
        assert_eq!(p.phase_with(&v("s", "chr1", "1|1", None, None, false)), "both");
        // a male patient's X: both on the single copy
        let x = v("x", "chrX", "1", None, None, true);
        assert_eq!(x.phase_with(&v("y", "chrX", "0/1", None, None, true)), "cis");
        assert!(!Genotype::parse("./.", false, "chr1").has_alt());
        assert!(!Genotype::parse("1", false, "chr1").has_alt());
    }

    #[test]
    fn sv_records_against_each_other_and_small_variants() {
        let dir = std::env::temp_dir().join(format!("privasv_phase_{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let f = |n: &str| dir.join(n).to_string_lossy().into_owned();
        fs::write(f("ped"), "F1 child father mother 2 2\nF1 father 0 0 1 1\nF1 mother 0 0 2 1\nF2 solo 0 0 1 2\n").unwrap();
        let head = "variant_id\tfamily\tgene_name\tPVS1\tPS3\n";
        // G1: LOF from the father (pathogenic), VUS from the mother: trans. G2: a VUS with a pathogenic small variant
        // from the same parent: cis. G3: a VUS alone. F2 has no parents and unphased genotypes. Since privasv 0.17.0
        // one class row per transcript: VUS also touches G4, where it has no partner, and LOF has two G1 rows
        fs::write(f("class.tsv"), format!("{}LOF\tF1\tG1\t4\t0\nLOF\tF1\tG1\t0\t0\nVUS\tF1\tG1\t0\t0\nVUS\tF1\tG4\t0\t0\n\
            VUS2\tF1\tG2\t0\t0\nALONE\tF1\tG3\t0\t0\nLOF\tF2\tG1\t4\t0\nVUS\tF2\tG1\t0\t0\n", head)).unwrap();
        fs::write(f("in.vcf"), "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tchild\tfather\tmother\tsolo\n\
            chr1\t100\tLOF\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=200\tGT\t0/1\t0/1\t0/0\t0/1\n\
            chr1\t300\tVUS\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=400\tGT\t0/1\t0/0\t0/1\t0/1\n\
            chr2\t500\tVUS2\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=600\tGT\t0/1\t0/0\t0/1\t0/0\n\
            chr3\t700\tALONE\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=800\tGT\t0/1\t0/1\t0/0\t0/0\n").unwrap();
        fs::write(f("small.tsv"), "variant_id\tchrom\tSYMBOL\tis_pathogenic\tchild\tfather\tmother\n\
            chr2:900:A-T\tchr2\tG2\tTrue\t0/1:30\t0/0:40\t0/1:35\n\
            chr2:950:C-G\tchr2\tG2\tFalse\t0/1:30\t0/1:40\t0/0:35\n").unwrap();
        run(Args { class: vec![f("class.tsv")], vcf: vec![f("in.vcf")], ped: f("ped"), small_variants: vec![f("small.tsv")],
            small_variant_gene_column: "SYMBOL".into(), small_variant_class_column: "ACMG_class".into(),
            keep_failed_calls: false, out: f("out.tsv"), counts: f("counts.tsv") }).unwrap();
        let out = fs::read_to_string(f("out.tsv")).unwrap();
        let row = |id: &str, fam: &str, gene: &str| out.lines()
            .find(|l| l.starts_with(&format!("{}\t{}\t{}\t", id, fam, gene))).unwrap().to_string();
        // no class column in these class tables: no second alleles; one row per record, family and gene (LOF's two
        // G1 rows give one, pathogenic as one of them is)
        assert_eq!(row("LOF", "F1", "G1"), "LOF\tF1\tG1\tyes\t0\t0\t.\t.");
        assert_eq!(out.lines().filter(|l| l.starts_with("LOF\tF1\t")).count(), 1, "{}", out);
        assert_eq!(row("VUS", "F1", "G1"), "VUS\tF1\tG1\tno\t0\t1\ttrans:sv:LOF\t.");
        assert_eq!(row("VUS", "F1", "G4"), "VUS\tF1\tG4\tno\t0\t0\t.\t.");
        assert_eq!(row("VUS2", "F1", "G2"), "VUS2\tF1\tG2\tno\t1\t0\tcis:small:chr2:900:A-T\t.");
        assert_eq!(row("ALONE", "F1", "G3"), "ALONE\tF1\tG3\tno\t0\t0\t.\t.");
        assert_eq!(row("VUS", "F2", "G1"), "VUS\tF2\tG1\tno\t0\t0\t.\t.");
        let counts = fs::read_to_string(f("counts.tsv")).unwrap();
        for line in ["families_assessed\t1", "families_without_parents_or_phased_genotypes\t1", "small_variants_pathogenic\t1",
            "rows_in_trans_with_a_pathogenic_variant\t1", "rows_in_cis_with_a_pathogenic_variant\t1"] {
            assert!(counts.lines().any(|l| l == line), "{} not in\n{}", line, counts);
        }
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn second_alleles_from_sv_records_and_small_variants() {
        let dir = std::env::temp_dir().join(format!("privasv_second_{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let f = |n: &str| dir.join(n).to_string_lossy().into_owned();
        fs::write(f("ped"), "F1 child father mother 2 2\nF1 father 0 0 1 1\nF1 mother 0 0 2 1\nF2 solo 0 0 1 2\n").unwrap();
        // G1 in F1: a likely pathogenic SV from the father; a likely pathogenic small variant from the mother (trans),
        // an uncertain one from the father (cis), a benign one (not listed). G2 in F2 (no parents): a pathogenic SV
        // and a likely pathogenic small variant, copy unknown. G3: an uncertain SV alone gets nothing.
        fs::write(f("class.tsv"), "variant_id\tfamily\tgene_name\tPVS1\tPS3\tclass\n\
            LP1\tF1\tG1\t4\t0\tLikely pathogenic\nLP2\tF2\tG2\t4\t0\tPathogenic\nUS3\tF1\tG3\t0\t0\tUncertain significance\n").unwrap();
        fs::write(f("in.vcf"), "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tchild\tfather\tmother\tsolo\n\
            chr1\t100\tLP1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=200\tGT\t0/1\t0/1\t0/0\t0/0\n\
            chr2\t100\tLP2\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=200\tGT\t0/0\t0/0\t0/0\t0/1\n\
            chr3\t100\tUS3\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=200\tGT\t0/1\t0/0\t0/1\t0/0\n").unwrap();
        fs::write(f("small_f1.tsv"), "variant_id\tchrom\tSYMBOL\tis_pathogenic\tACMG_class\tchild\tfather\tmother\n\
            chr1:900:A-T\tchr1\tG1\tFalse\tLikely_pathogenic\t0/1:30\t0/0:40\t0/1:35\n\
            chr1:950:C-G\tchr1\tG1\tFalse\tUncertain_significance\t0/1:30\t0/1:40\t0/0:35\n\
            chr1:990:G-A\tchr1\tG1\tFalse\tLikely_benign\t0/1:30\t0/1:40\t0/0:35\n\
            chr3:900:A-T\tchr3\tG3\tFalse\tLikely_pathogenic\t0/1:30\t0/1:40\t0/0:35\n").unwrap();
        fs::write(f("small_f2.tsv"), "variant_id\tchrom\tSYMBOL\tis_pathogenic\tACMG_class\tsolo\n\
            chr2:500:G-A\tchr2\tG2\tFalse\tLikely_pathogenic\t0/1:30\n").unwrap();
        run(Args { class: vec![f("class.tsv")], vcf: vec![f("in.vcf")], ped: f("ped"),
            small_variants: vec![f("small_f1.tsv"), f("small_f2.tsv")], small_variant_gene_column: "SYMBOL".into(),
            small_variant_class_column: "ACMG_class".into(), keep_failed_calls: false, out: f("out.tsv"),
            counts: f("counts.tsv") }).unwrap();
        let out = fs::read_to_string(f("out.tsv")).unwrap();
        let second = |id: &str, fam: &str| out.lines().find(|l| l.starts_with(&format!("{}\t{}\t", id, fam))).unwrap()
            .rsplit('\t').next().unwrap().to_string();
        assert_eq!(second("LP1", "F1"), "cis:small:uncertain:chr1:950:C-G;trans:small:likely_pathogenic:chr1:900:A-T");
        assert_eq!(second("LP2", "F2"), "unknown:small:likely_pathogenic:chr2:500:G-A");
        assert_eq!(second("US3", "F1"), ".");
        let counts = fs::read_to_string(f("counts.tsv")).unwrap();
        for line in ["rows_with_a_second_allele\t2", "rows_with_a_likely_pathogenic_second_allele_in_trans\t1",
            "small_variant_rows_kept_as_second_alleles\t3"] {
            assert!(counts.lines().any(|l| l == line), "{} not in\n{}", line, counts);
        }
        assert_eq!(class_word("Likely_pathogenic"), "likely_pathogenic");
        assert_eq!(class_word("Conflicting_classifications_of_pathogenicity"), "uncertain");
        assert_eq!(class_word("Likely pathogenic"), "likely_pathogenic");
        assert_eq!(class_word("Benign/Likely_benign"), "benign");
        fs::remove_dir_all(&dir).unwrap();
    }
}
