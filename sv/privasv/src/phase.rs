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
//!   - "pathogenic", for SV rows and small variants alike, is PVS1, PS1 or
//!     PS3 at strong or very strong (--partner-min-strength, 3; user, 1
//!     December 2026: "PS3 >= 3 | PS1 >= 3 | PVS1 >= 3, I guess this logic
//!     is fine to define pathogenic used for BP2 and PM3."). It replaces
//!     PriVA's own mask (a loss-of-function flag, PS1 & PS3, or PVS1 at any
//!     strength: written in May 2025 when the three were yes or no, never
//!     changed when PriVA graded them 0 to 4 in June 2025), so PriVA's
//!     is_pathogenic column is no longer read. A small variant's strengths
//!     come from its ACMG_criteria text, read as PriVA's
//!     translate_strength_level reads it;
//!   - the SV records of all cohort files phase against each other (give
//!     every class table and every VCF), and, with --small-variants, against
//!     the pathogenic small variants of the same people. A small-variant
//!     table is PriVA's family table: variant_id, chrom, the gene column
//!     (SYMBOL), ACMG_criteria, and one genotype column per person;
//!   - the gene of an SV record is the gene of its class row;
//!   - a carrier call that failed its filter is read as missing, as in the
//!     family step; a genotype PriVA would stop on (one allele on an
//!     autosome) is read as missing.
//!
//! Partner tables (user, 1 December 2026: "I approve this architecture";
//! PriVA's rust/src/acmg_step/partner_table.rs has the same format and rules):
//!   - --partner-table-out writes the pathogenic SV rows (the partner rule
//!     above), one row per record, family and transcript, with every
//!     person's genotype, for PriVA's BP2 and PM3; written here, before
//!     sv-class gives BP2 and PM3, so that neither pipeline waits for the
//!     other's score;
//!   - --partner-tables reads PriVA's partner tables (its pathogenic small
//!     variants, PVS1, PS1 or PS3 strong or above, or a ClinGen row of a
//!     pathogenic or likely pathogenic verdict) in place of
//!     --small-variants. A small variant pairs with an SV record that is
//!     not pathogenic when the two share a transcript (Ensembl ID without
//!     version), on the record's rows of that transcript's gene. Phase, in
//!     this order: a variant inside a deletion the patient carries on one
//!     copy (0/1) lies on the other copy (trans); both on a single-copy
//!     chromosome: cis; two phased genotypes only within one phase set
//!     (SV genotypes carry none, so never across the two callsets);
//!     otherwise the parents. These pairs join the record's own: in cis
//!     with one partner and in trans with another is "both".
use crate::controls::calls;
use crate::io::{create, field, put_str, write_counts, Res, Tsv};
use crate::ped::{Ped, Person};
use crate::text::Tally;
use crate::vcf::{Rec, Vcf};
use clap::Args as ClapArgs;
use std::collections::{BTreeMap, HashMap, HashSet};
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
    /// PriVA's partner tables (its pathogenic small variants, one row per
    /// variant and transcript), in place of --small-variants
    #[arg(long, num_args = 1..)]
    pub partner_tables: Vec<String>,
    /// Write the pathogenic SV rows as a partner table for PriVA's BP2 and PM3
    #[arg(long)]
    pub partner_table_out: Option<String>,
    /// Read carrier calls that failed their filter as called
    #[arg(long)]
    pub keep_failed_calls: bool,
    /// The lowest strength of PVS1, PS1 or PS3 (1 supporting, 2 moderate, 3
    /// strong, 4 very strong) that makes an SV row or a small variant a
    /// pathogenic partner (user, 1 December 2026)
    #[arg(long, default_value_t = 3)]
    pub partner_min_strength: u8,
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

/// A record of a VCF: its chromosome, span and every sample's genotype text.
struct Record {
    chrom: String,
    file: usize,
    gts: Vec<String>,
    span: Span,
}

/// The reference bases a variant changes and its kind, as PriVA's partner
/// tables write them: a deletion's deleted bases (without the base before
/// them), an insertion's base it follows.
#[derive(Clone, Debug, PartialEq)]
pub struct Span {
    pub start: u64,
    pub end: u64,
    pub kind: String,
}

/// The span of an SV record from its type, POS and END (POS is the base
/// before the event for symbolic and sequence-resolved deletions alike).
pub fn record_span(sv_type: &str, pos: u64, end: u64) -> Span {
    let (start, end, kind) = match sv_type {
        "DEL" => (pos + 1, end.max(pos + 1), "deletion"),
        "INS" => (pos, pos, "insertion"),
        "DUP" => (pos + 1, end.max(pos + 1), "duplication"),
        "INV" => (pos + 1, end.max(pos + 1), "inversion"),
        "BND" => (pos, pos, "breakend"),
        _ => (pos, end.max(pos), "other"),
    };
    Span { start, end, kind: kind.to_string() }
}

/// One variant of one of PriVA's partner tables.
struct SmallPartner {
    id: String,
    chrom: String,
    span: Span,
    transcripts: HashSet<String>,
    gts: HashMap<String, String>,
}

/// The columns every partner table starts with (PriVA's PARTNER_COLUMNS).
pub const PARTNER_COLUMNS: [&str; 11] = ["callset", "family", "variant_id", "chrom", "start", "end", "variant_type",
    "gene_id", "gene_symbol", "transcript_id", "pathogenic_basis"];

/// An Ensembl ID without its version.
fn bare(id: &str) -> &str {
    id.split('.').next().unwrap_or(id)
}

/// One copy of a deletion: one '1' and one '0', not on a single-copy chromosome.
fn one_copy(g: &Genotype) -> bool {
    !g.hemizygous && matches!((g.allele1.as_deref(), g.allele2.as_deref()), (Some("0"), Some("1")) | (Some("1"), Some("0")))
}

/// The phase of an SV record and a small variant of the same patient (PriVA's
/// partner_table::pair_phase): the inside-deletion rule, then a single-copy
/// chromosome, then the parents (phased genotypes of the two callers carry no
/// common phase set).
pub fn cross_phase(own: &Variant, own_span: &Span, other: &Variant, other_span: &Span) -> &'static str {
    if own.chromosome != other.chromosome || !own.patient.has_alt() || !other.patient.has_alt() {
        return "unknown";
    }
    for (deletion, deletion_gt, inner) in [(other_span, &other.patient, own_span), (own_span, &own.patient, other_span)] {
        if deletion.kind == "deletion" && deletion.start <= inner.start && inner.end <= deletion.end {
            return if one_copy(deletion_gt) { "trans" } else { "unknown" };
        }
    }
    if own.patient.hemizygous && other.patient.hemizygous {
        return "cis";
    }
    own.with_parents(other)
}

/// Two phase calls of one variant joined: cis with one partner and trans with
/// another is "both".
pub fn join_phases(first: Option<&'static str>, second: &'static str) -> &'static str {
    let flags = |p: &str| (matches!(p, "cis" | "both"), matches!(p, "trans" | "both"));
    let (a_cis, a_trans) = first.map(flags).unwrap_or((false, false));
    let (b_cis, b_trans) = flags(second);
    match (a_cis || b_cis, a_trans || b_trans) {
        (true, true) => "both",
        (true, false) => "cis",
        (false, true) => "trans",
        (false, false) => first.unwrap_or(second),
    }
}

/// PriVA's partner tables: family -> its pathogenic small variants.
fn read_partner_tables(paths: &[String], counts: &mut Tally) -> Res<HashMap<String, Vec<SmallPartner>>> {
    let mut out: HashMap<String, Vec<SmallPartner>> = HashMap::new();
    let mut at: HashMap<(String, String), usize> = HashMap::new();
    for path in paths {
        let mut t = Tsv::open(path)?;
        let c: Vec<usize> = PARTNER_COLUMNS.iter().map(|n| t.col(n)).collect::<Res<Vec<_>>>()?;
        let samples: Vec<(String, usize)> = t.header.iter().enumerate()
            .filter_map(|(i, n)| n.strip_suffix("_GT").map(|s| (s.to_string(), i))).collect();
        while let Some(r) = t.row()? {
            let family = field(&r, c[1]).to_string();
            let id = field(&r, c[2]).to_string();
            let number = |i: usize| -> Res<u64> {
                field(&r, c[i]).parse::<u64>().map_err(|_| format!("{}: {} is not a position", path, PARTNER_COLUMNS[i]).into())
            };
            let list = out.entry(family.clone()).or_default();
            let index = match at.get(&(family.clone(), id.clone())) {
                Some(i) => *i,
                None => {
                    list.push(SmallPartner {
                        id: id.clone(),
                        chrom: field(&r, c[3]).to_string(),
                        span: Span { start: number(4)?, end: number(5)?, kind: field(&r, c[6]).to_string() },
                        transcripts: HashSet::new(),
                        gts: samples.iter().map(|(s, i)| (s.clone(), field(&r, *i).to_string())).collect(),
                    });
                    counts.add("small_variants_pathogenic", 1);
                    at.insert((family, id), list.len() - 1);
                    list.len() - 1
                }
            };
            let tx = bare(field(&r, c[9]));
            if !tx.is_empty() && tx != "." {
                list[index].transcripts.insert(tx.to_string());
            }
        }
    }
    Ok(out)
}

/// A pathogenic small variant of one family table (PVS1, PS1 or PS3 at
/// the partner strength): a partner of BP2 and PM3.
struct Small {
    id: String,
    chrom: String,
    gts: HashMap<String, String>,
}

fn truth(text: &str) -> bool {
    matches!(text.to_ascii_lowercase().as_str(), "true" | "1" | "yes" | "1.0")
}

/// The strength of one criterion in PriVA's ACMG_criteria text, as PriVA's
/// translate_strength_level reads it (acmg_scoring/translate_strength_level.rs):
/// 0 when absent; the bare name is the default strength of its second letter
/// (V 4, S 3, M 2, P 1, A 5); else the first ';'-separated entry starting
/// with the name gives its strength after '_' (Supporting 1, Moderate 2,
/// Strong 3, Very Strong or Very 4, Stand Alone, Stand or Standalone 5).
pub fn criterion_strength(name: &str, summary: &str) -> Res<u8> {
    if summary.is_empty() || summary == "." || !summary.contains(name) {
        return Ok(0);
    }
    let entries: Vec<&str> = summary.split(';').collect();
    if entries.contains(&name) {
        return match name.chars().nth(1) {
            Some('V') => Ok(4),
            Some('S') => Ok(3),
            Some('M') => Ok(2),
            Some('P') => Ok(1),
            Some('A') => Ok(5),
            _ => Err(format!("criterion name {} has no strength letter", name).into()),
        };
    }
    let Some(entry) = entries.iter().find(|e| e.starts_with(name)) else { return Ok(0) };
    match entry.split('_').nth(1) {
        Some("Supporting") => Ok(1),
        Some("Moderate") => Ok(2),
        Some("Strong") => Ok(3),
        Some("Very Strong") | Some("Very") | Some("VeryStrong") => Ok(4),
        Some("Stand Alone") | Some("Stand") | Some("Standalone") => Ok(5),
        other => Err(format!("criterion {}: strength {:?} in '{}' is not one of PriVA's", name, other, entry).into()),
    }
}

fn named(id: &str) -> Option<&str> {
    if id.is_empty() || id == "0" { None } else { Some(id) }
}

pub fn run(a: Args) -> Res<()> {
    let min = a.partner_min_strength;
    if !(1..=4).contains(&min) {
        return Err("partner_min_strength must be 1 (supporting) to 4 (very strong)".into());
    }
    let ped = Ped::read(&a.ped)?;
    let mut counts = Tally::default();
    counts.add(format!("partner_min_strength_{}", min), 1);
    // family -> gene -> (record, pathogenic); and the rows to write, in table order. Since privasv 0.17.0 the
    // class table has one row per record, transcript and family: a record is kept once per gene, pathogenic when
    // any of its rows of the gene is
    let mut by_family: BTreeMap<String, BTreeMap<String, Vec<(String, bool)>>> = BTreeMap::new();
    let mut rows: Vec<(String, String, String, bool)> = Vec::new();
    let mut row_of: HashMap<(String, String, String), usize> = HashMap::new();
    let mut wanted: HashSet<String> = HashSet::new();
    if !a.partner_tables.is_empty() && !a.small_variants.is_empty() {
        return Err("give PriVA's partner tables (--partner-tables) or its family tables (--small-variants), not both".into());
    }
    // (record, family, gene) -> the record's transcripts of that gene; and the pathogenic class rows, for the
    // partner table written for PriVA
    let mut transcripts_of: HashMap<(String, String, String), HashSet<String>> = HashMap::new();
    let mut partner_rows: Vec<[String; 5]> = Vec::new();
    for path in &a.class {
        let mut t = Tsv::open(path)?;
        let c: Vec<usize> = ["variant_id", "family", "gene_name", "PVS1", "PS1", "PS3"].iter().map(|n| t.col(n))
            .collect::<Res<Vec<_>>>()?;
        let (ct, cgid) = (t.col("transcript_id").ok(), t.col("gene_id").ok());
        while let Some(r) = t.row()? {
            let number = |i: usize| field(&r, c[i]).parse::<u8>().unwrap_or(0);
            let pathogenic = [3, 4, 5].iter().any(|i| number(*i) >= min);
            let transcript = ct.map(|i| bare(field(&r, i)).to_string()).unwrap_or_default();
            if !transcript.is_empty() && transcript != "." {
                transcripts_of.entry((field(&r, c[0]).to_string(), field(&r, c[1]).to_string(), field(&r, c[2]).to_string()))
                    .or_default().insert(transcript.clone());
            }
            if pathogenic {
                let basis: Vec<String> = [("PVS1", 3), ("PS1", 4), ("PS3", 5)].iter().filter(|(_, i)| number(*i) >= min)
                    .map(|(n, i)| format!("{}={}", n, number(*i))).collect();
                partner_rows.push([field(&r, c[0]).to_string(), field(&r, c[1]).to_string(),
                    cgid.map(|i| bare(field(&r, i)).to_string()).unwrap_or_else(|| ".".to_string()),
                    field(&r, c[2]).to_string(), format!("{}\t{}", transcript, basis.join(";"))]);
            }
            counts.add("class_rows_below_partner_strength",
                ([3, 4, 5].iter().any(|i| number(*i) != 0) && !pathogenic) as u64);
            let (id, family, gene) = (field(&r, c[0]).to_string(), field(&r, c[1]).to_string(), field(&r, c[2]));
            counts.add("class_rows", 1);
            counts.add("class_rows_pathogenic", pathogenic as u64);
            if !gene.is_empty() && gene != "." {
                let list = by_family.entry(family.clone()).or_default().entry(gene.to_string()).or_default();
                match list.iter_mut().find(|(x, _)| *x == id) {
                    Some(entry) => entry.1 |= pathogenic,
                    None => list.push((id.clone(), pathogenic)),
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
            let span = record_span(&r.sv_type(), r.pos(), r.end());
            records.insert(id, Record { chrom: r.chrom().to_string(), file, gts, span });
        }
    }
    counts.add("classed_records_found_in_a_vcf", records.len() as u64);
    counts.add("classed_records_not_in_a_vcf", wanted.iter().filter(|id| !records.contains_key(*id)).count() as u64);
    // the partner table for PriVA: the pathogenic SV rows with every person's genotype (one file for the cohort)
    if let Some(path) = &a.partner_table_out {
        let people: Vec<&Person> = ped.persons.iter().filter(|p| columns.iter().any(|c| c.contains_key(&p.id))).collect();
        let mut out = create(path)?;
        let mut header: Vec<String> = PARTNER_COLUMNS.iter().map(|n| n.to_string()).collect();
        for p in &people {
            header.push(format!("{}_GT", p.id));
            header.push(format!("{}_PS", p.id));
        }
        writeln!(out, "{}", header.join("\t")).map_err(|e| e.to_string())?;
        let mut written = 0u64;
        for [id, family, gene_id, gene, rest] in &partner_rows {
            let Some(rec) = records.get(id) else { continue };
            let (transcript, basis) = rest.split_once('\t').unwrap_or(("", ""));
            let mut f = vec!["structural_variant".to_string(), family.clone(), id.clone(), rec.chrom.clone(),
                rec.span.start.to_string(), rec.span.end.to_string(), rec.span.kind.clone(), gene_id.clone(), gene.clone(),
                if transcript.is_empty() { ".".to_string() } else { transcript.to_string() }, basis.to_string()];
            for p in &people {
                f.push(columns[rec.file].get(&p.id).map(|i| rec.gts[*i].clone()).unwrap_or_else(|| ".".to_string()));
                f.push(".".to_string());
            }
            writeln!(out, "{}", f.join("\t")).map_err(|e| e.to_string())?;
            written += 1;
        }
        out.flush().map_err(|e| e.to_string())?;
        counts.add("partner_table_rows_written", written);
    }
    let partners = read_partner_tables(&a.partner_tables, &mut counts)?;
    counts.add("partner_tables", a.partner_tables.len() as u64);
    // small variants: family -> gene -> the pathogenic ones (PVS1, PS1 or PS3 at the partner strength, from
    // ACMG_criteria), BP2's and PM3's partners. PriVA's is_pathogenic is only counted against it, when present
    let mut small: HashMap<String, HashMap<String, Vec<Small>>> = HashMap::new();
    counts.add("small_variant_tables", a.small_variants.len() as u64);
    counts.add("small_variants_pathogenic", 0);
    counts.add("small_variant_rows_priva_flag_but_below_partner_strength", 0);
    counts.add("small_variant_rows_partner_without_priva_flag", 0);
    for path in &a.small_variants {
        let mut t = Tsv::open(path)?;
        let (ci, cc, cg, ca) = (t.col("variant_id")?, t.col("chrom")?, t.col(&a.small_variant_gene_column)?,
            t.col("ACMG_criteria")?);
        let priva_flag = t.col("is_pathogenic").ok();
        let people: Vec<(usize, String)> = t.header.iter().enumerate()
            .filter(|(_, name)| ped.person(name).is_some()).map(|(i, n)| (i, n.clone())).collect();
        let families: HashSet<String> = people.iter().filter_map(|(_, id)| ped.person(id)).map(|p| p.family.clone()).collect();
        if families.len() != 1 {
            return Err(format!("{}: the genotype columns belong to {} families of the pedigree, one is expected",
                path, families.len()));
        }
        let family = families.into_iter().next().unwrap_or_default();
        while let Some(r) = t.row()? {
            let summary = field(&r, ca);
            let mut pathogenic = false;
            for name in ["PVS1", "PS1", "PS3"] {
                pathogenic |= criterion_strength(name, summary).map_err(|e| format!("{}: {}", path, e))? >= min;
            }
            if let Some(cp) = priva_flag {
                let flagged = truth(field(&r, cp));
                counts.add("small_variant_rows_priva_flag_but_below_partner_strength", (flagged && !pathogenic) as u64);
                counts.add("small_variant_rows_partner_without_priva_flag", (pathogenic && !flagged) as u64);
            }
            if !pathogenic {
                continue;
            }
            let gene = field(&r, cg);
            counts.add("small_variants_pathogenic", 1);
            let gts = people.iter().map(|(i, id)| (id.clone(), field(&r, *i).split(':').next().unwrap_or(".").to_string())).collect();
            small.entry(family.clone()).or_default().entry(gene.to_string()).or_default()
                .push(Small { id: field(&r, ci).to_string(), chrom: field(&r, cc).to_string(), gts });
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
        let written_phased = || genes.values().flatten().take(50).filter_map(|(id, _)| records.get(id))
            .any(|rec| patients.iter().any(|p| text(&p.id, rec).is_some_and(|g| g.contains('|'))));
        let family_partners = partners.get(family);
        if !(with_parent || written_phased()) {
            counts.add("families_without_parents_or_phased_genotypes", 1);
            if family_partners.is_none() {
                continue;
            }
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
                for (id, pathogenic) in list {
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
                for s in tiny.into_iter().flatten() {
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
                if with_parent || written_phased() {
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
                }
                // record -> (phase, what decided)
                let mut joined: BTreeMap<String, (&'static str, Vec<String>)> = BTreeMap::new();
                for (id, (phase, partner, kind)) in decided {
                    joined.insert(id.to_string(), (phase, vec![format!("{}:{}:{}", phase, kind, partner)]));
                    counts.add(format!("patient_pairs:{}:{}_partner", phase, kind), 1);
                }
                // PriVA's partners sharing a transcript of this gene with a record that is not pathogenic
                for small in family_partners.into_iter().flatten() {
                    let Some(g) = small.gts.get(&p.id) else { continue };
                    let patient = Genotype::parse(g, male, &small.chrom);
                    if !patient.has_alt() {
                        continue;
                    }
                    let get = |who: &str| small.gts.get(who).cloned();
                    let other = Variant { id: small.id.clone(), chromosome: small.chrom.clone(), patient,
                        father: parent(&p.father, true, &small.chrom, &get), mother: parent(&p.mother, false, &small.chrom, &get) };
                    for (own, own_pathogenic, own_kind) in &variants {
                        if *own_pathogenic || *own_kind != "sv" {
                            continue;
                        }
                        let shares = transcripts_of.get(&(own.id.clone(), family.clone(), gene.clone()))
                            .is_some_and(|t| !t.is_disjoint(&small.transcripts));
                        let Some(rec) = records.get(&own.id) else { continue };
                        if !shares || rec.chrom != small.chrom {
                            continue;
                        }
                        let phase = cross_phase(own, &rec.span, &other, &small.span);
                        let e = joined.entry(own.id.clone()).or_insert((phase, Vec::new()));
                        e.0 = join_phases(if e.1.is_empty() { None } else { Some(e.0) }, phase);
                        e.1.push(format!("{}:small:{}", phase, small.id));
                        counts.add(format!("patient_pairs:{}:small_partner_table", phase), 1);
                    }
                }
                for (id, (phase, what)) in joined {
                    let e = found.entry((id, family.clone(), gene.clone())).or_default();
                    e.0 += matches!(phase, "cis" | "both") as u64;
                    e.1 += matches!(phase, "trans" | "both") as u64;
                    e.2.extend(what);
                }
            }
        }
    }
    let mut out = create(&a.out)?;
    put_str(&mut out, &["variant_id", "family", "gene_name", "is_pathogenic", "in_cis_pathogenic", "in_trans_pathogenic",
        "phase_partners"])?;
    for name in ["rows", "rows_in_cis_with_a_pathogenic_variant", "rows_in_trans_with_a_pathogenic_variant"] {
        counts.add(name, 0);
    }
    for (id, family, gene, pathogenic) in rows {
        let key = (id.clone(), family.clone(), gene.clone());
        let (cis, trans, mut partners) = found.remove(&key).unwrap_or_default();
        partners.sort();
        put_str(&mut out, &[&id, &family, &gene, if pathogenic { "yes" } else { "no" }, &cis.to_string(), &trans.to_string(),
            &if partners.is_empty() { ".".to_string() } else { partners.join(";") }])?;
        counts.add("rows", 1);
        counts.add("rows_in_cis_with_a_pathogenic_variant", (cis > 0) as u64);
        counts.add("rows_in_trans_with_a_pathogenic_variant", (trans > 0) as u64);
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
        let head = "variant_id\tfamily\tgene_name\tPVS1\tPS1\tPS3\n";
        // G1: LOF from the father (pathogenic), VUS from the mother: trans. G2: a VUS with a pathogenic small variant
        // from the same parent: cis. G3: a VUS alone. F2 has no parents and unphased genotypes. Since privasv 0.17.0
        // one class row per transcript: VUS also touches G4, where it has no partner, and LOF has two G1 rows
        // MOD: PVS1 moderate (2), from the father as LOF; below the partner minimum 3 it is no partner and gets a phase
        // SAA: PS1 strong (3) alone in G5, a partner by the user's rule
        fs::write(f("class.tsv"), format!("{}LOF\tF1\tG1\t4\t0\t0\nLOF\tF1\tG1\t0\t0\t0\nVUS\tF1\tG1\t0\t0\t0\nVUS\tF1\tG4\t0\t0\t0\n\
            VUS2\tF1\tG2\t0\t0\t0\nALONE\tF1\tG3\t0\t0\t0\nLOF\tF2\tG1\t4\t0\t0\nVUS\tF2\tG1\t0\t0\t0\nMOD\tF1\tG1\t2\t0\t0\n\
            SAA\tF1\tG5\t0\t3\t0\n", head)).unwrap();
        fs::write(f("in.vcf"), "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tchild\tfather\tmother\tsolo\n\
            chr1\t100\tLOF\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=200\tGT\t0/1\t0/1\t0/0\t0/1\n\
            chr1\t1000\tMOD\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=1100\tGT\t0/1\t0/1\t0/0\t0/0\n\
            chr1\t300\tVUS\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=400\tGT\t0/1\t0/0\t0/1\t0/1\n\
            chr2\t500\tVUS2\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=600\tGT\t0/1\t0/0\t0/1\t0/0\n\
            chr3\t700\tALONE\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=800\tGT\t0/1\t0/1\t0/0\t0/0\n").unwrap();
        // small variants: PVS1 at its default strength (very strong) is a partner; PS3 moderate is not, though PriVA
        // flags it; a PM2-only variant is neither
        fs::write(f("small.tsv"), "variant_id\tchrom\tSYMBOL\tACMG_criteria\tis_pathogenic\tchild\tfather\tmother\n\
            chr2:900:A-T\tchr2\tG2\tPVS1;PM2_Supporting\tTrue\t0/1:30\t0/0:40\t0/1:35\n\
            chr2:950:C-G\tchr2\tG2\tPS3_Moderate;PM2_Supporting\tTrue\t0/1:30\t0/1:40\t0/0:35\n\
            chr2:970:G-A\tchr2\tG2\tPM2_Supporting\tFalse\t0/1:30\t0/1:40\t0/0:35\n").unwrap();
        let args = |min: u8, out: &str, counts: &str| Args { class: vec![f("class.tsv")], vcf: vec![f("in.vcf")], ped: f("ped"),
            small_variants: vec![f("small.tsv")], small_variant_gene_column: "SYMBOL".into(),
            partner_tables: vec![], partner_table_out: None,
            keep_failed_calls: false, partner_min_strength: min, out: f(out), counts: f(counts) };
        assert!(run(args(0, "bad.tsv", "bad_counts.tsv")).is_err());
        run(args(3, "out.tsv", "counts.tsv")).unwrap();
        let out = fs::read_to_string(f("out.tsv")).unwrap();
        let row = |id: &str, fam: &str, gene: &str| out.lines()
            .find(|l| l.starts_with(&format!("{}\t{}\t{}\t", id, fam, gene))).unwrap().to_string();
        // one row per record, family and gene (LOF's two G1 rows give one, pathogenic as one of them is)
        assert_eq!(row("LOF", "F1", "G1"), "LOF\tF1\tG1\tyes\t0\t0\t.");
        assert_eq!(out.lines().filter(|l| l.starts_with("LOF\tF1\t")).count(), 1, "{}", out);
        assert_eq!(row("VUS", "F1", "G1"), "VUS\tF1\tG1\tno\t0\t1\ttrans:sv:LOF");
        assert_eq!(row("VUS", "F1", "G4"), "VUS\tF1\tG4\tno\t0\t0\t.");
        assert_eq!(row("VUS2", "F1", "G2"), "VUS2\tF1\tG2\tno\t1\t0\tcis:small:chr2:900:A-T");
        assert_eq!(row("ALONE", "F1", "G3"), "ALONE\tF1\tG3\tno\t0\t0\t.");
        assert_eq!(row("VUS", "F2", "G1"), "VUS\tF2\tG1\tno\t0\t0\t.");
        // PVS1 moderate is below the minimum 3: no partner itself, and in cis with LOF (both from the father)
        assert_eq!(row("MOD", "F1", "G1"), "MOD\tF1\tG1\tno\t1\t0\tcis:sv:LOF");
        assert!(row("SAA", "F1", "G5").starts_with("SAA\tF1\tG5\tyes\t"), "{}", out);
        let counts = fs::read_to_string(f("counts.tsv")).unwrap();
        for line in ["families_assessed\t1", "families_without_parents_or_phased_genotypes\t1", "small_variants_pathogenic\t1",
            "rows_in_trans_with_a_pathogenic_variant\t1", "rows_in_cis_with_a_pathogenic_variant\t2",
            "class_rows_below_partner_strength\t1", "partner_min_strength_3\t1",
            "small_variant_rows_priva_flag_but_below_partner_strength\t1", "small_variant_rows_partner_without_priva_flag\t0"] {
            assert!(counts.lines().any(|l| l == line), "{} not in\n{}", line, counts);
        }
        // with the minimum 1 (any strength) MOD is a partner and gets no phase
        run(args(1, "out1.tsv", "counts1.tsv")).unwrap();
        let out1 = fs::read_to_string(f("out1.tsv")).unwrap();
        assert!(out1.lines().any(|l| l.starts_with("MOD\tF1\tG1\tyes\t0\t0\t")), "{}", out1);
        // PriVA's strength text, read as translate_strength_level reads it
        assert_eq!(criterion_strength("PVS1", "PVS1;PM2_Supporting").unwrap(), 4);
        assert_eq!(criterion_strength("PVS1", "PVS1_Strong;PM2").unwrap(), 3);
        assert_eq!(criterion_strength("PS3", "PS3_Moderate").unwrap(), 2);
        assert_eq!(criterion_strength("PS1", "PM2;PS1").unwrap(), 3);
        assert_eq!(criterion_strength("PS3", "PS3_Very Strong").unwrap(), 4);
        assert_eq!(criterion_strength("PS1", "PM2_Supporting").unwrap(), 0);
        assert_eq!(criterion_strength("PS1", "").unwrap(), 0);
        assert!(criterion_strength("PS3", "PS3_Odd").is_err());
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn partner_tables_pair_by_transcript_and_the_inside_deletion_rule() {
        let dir = std::env::temp_dir().join(format!("privasv_partner_{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let f = |n: &str| dir.join(n).to_string_lossy().into_owned();
        // F1 has parents; F2 has none, where only the inside-deletion rule can decide
        fs::write(f("ped"), "F1 child father mother 2 2\nF1 father 0 0 1 1\nF1 mother 0 0 2 1\nF2 solo 0 0 1 2\n").unwrap();
        fs::write(f("class.tsv"), "variant_id\tfamily\ttranscript_id\tgene_name\tgene_id\tPVS1\tPS1\tPS3\n\
            DEL1\tF1\tENST1.3\tG1\tENSG1.2\t0\t0\t0\n\
            DEL2\tF2\tENST1.3\tG1\tENSG1.2\t0\t0\t0\n\
            LOF\tF1\tENST2.1\tG2\tENSG2.1\t4\t0\t3\n\
            OTHER\tF1\tENST9.1\tG1\tENSG1.2\t0\t0\t0\n").unwrap();
        fs::write(f("in.vcf"), "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tchild\tfather\tmother\tsolo\n\
            chr1\t100\tDEL1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=200\tGT\t0/1\t0/1\t0/0\t0/0\n\
            chr1\t100\tDEL2\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=200\tGT\t0/0\t0/0\t0/0\t0/1\n\
            chr2\t500\tLOF\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=600\tGT\t0/1\t0/1\t0/0\t0/0\n\
            chr1\t5000\tOTHER\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=5100\tGT\t0/1\t0/1\t0/0\t0/0\n").unwrap();
        // PriVA's partners: F1's from the mother outside DEL1 (trans by the parents), F2's inside DEL2 (trans by
        // position); OTHER shares no transcript with them
        let head = PARTNER_COLUMNS.join("\t");
        fs::write(f("small_partners.tsv"), format!("{head}\tchild_GT\tchild_PS\tfather_GT\tfather_PS\tmother_GT\tmother_PS\tsolo_GT\tsolo_PS\n\
            small_variant\tF1\tchr1:300:C-T\tchr1\t300\t300\tSNV\tENSG1\tG1\tENST1\tPVS1=4\t0/1\t.\t0/0\t.\t0/1\t.\t.\t.\n\
            small_variant\tF2\tchr1:150:A-G\tchr1\t150\t150\tSNV\tENSG1\tG1\tENST1\tClinGen=Pathogenic\t.\t.\t.\t.\t.\t.\t1/1\t.\n")).unwrap();
        let args = Args { class: vec![f("class.tsv")], vcf: vec![f("in.vcf")], ped: f("ped"), small_variants: vec![],
            small_variant_gene_column: "SYMBOL".into(), partner_tables: vec![f("small_partners.tsv")],
            partner_table_out: Some(f("sv_partners.tsv")), keep_failed_calls: false, partner_min_strength: 3,
            out: f("out.tsv"), counts: f("counts.tsv") };
        run(args).unwrap();
        let out = fs::read_to_string(f("out.tsv")).unwrap();
        let row = |id: &str, fam: &str| out.lines().find(|l| l.starts_with(&format!("{}\t{}\t", id, fam))).unwrap().to_string();
        assert_eq!(row("DEL1", "F1"), "DEL1\tF1\tG1\tno\t0\t1\ttrans:small:chr1:300:C-T");
        assert_eq!(row("DEL2", "F2"), "DEL2\tF2\tG1\tno\t0\t1\ttrans:small:chr1:150:A-G");
        assert_eq!(row("OTHER", "F1"), "OTHER\tF1\tG1\tno\t0\t0\t.");
        // the SV partner table: LOF only, its deleted bases, every person's genotype
        let partners = fs::read_to_string(f("sv_partners.tsv")).unwrap();
        let lines: Vec<&str> = partners.lines().collect();
        assert_eq!(lines.len(), 2, "{}", partners);
        assert_eq!(lines[1], "structural_variant\tF1\tLOF\tchr2\t501\t600\tdeletion\tENSG2\tG2\tENST2\tPVS1=4;PS3=3\t\
            0/1\t.\t0/1\t.\t0/0\t.\t0/0\t.");
        // the same two calls, with both arguments refused together
        let both = Args { class: vec![f("class.tsv")], vcf: vec![f("in.vcf")], ped: f("ped"), small_variants: vec![f("x")],
            small_variant_gene_column: "SYMBOL".into(), partner_tables: vec![f("small_partners.tsv")], partner_table_out: None,
            keep_failed_calls: false, partner_min_strength: 3, out: f("o2.tsv"), counts: f("c2.tsv") };
        assert!(run(both).is_err());
        assert_eq!(record_span("DEL", 100, 200), Span { start: 101, end: 200, kind: "deletion".into() });
        assert_eq!(join_phases(Some("cis"), "trans"), "both");
        fs::remove_dir_all(&dir).unwrap();
    }
}
