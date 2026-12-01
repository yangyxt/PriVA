//! Rust only: the ClinGen override of one transcript row, and BP2 and PM3 across the
//! small-variant and the structural-variant callsets (user, 1 December 2026: "I approve
//! this architecture", on the drawn flow of both pipelines).
//!
//! - ClinGen first. Before any criterion is assigned, the rows ClinGen curated are found:
//!   for each variant of ClinGen's Evidence Repository, the row of ClinGen's own
//!   transcript (the row of ClinGen's gene whose HGVSc names ClinGen's c. change; the
//!   canonical one when several do), else the gene's canonical row ("If no transcript
//!   info, then just override the canonical transcript consequence row"), else the
//!   variant's first row. Only that row takes ClinGen's criteria; every other row of the
//!   variant keeps PriVA's own. ClinGen's rows stay out of the criteria PriVA assigns,
//!   except BP2 and PM3, where the stronger of ClinGen's strength and the family's wins
//!   (never the sum).
//! - The partner table. Before BP2 and PM3 each pipeline writes its pathogenic partners
//!   (user rule, 1 December 2026: PVS1, PS1 or PS3 at strong or very strong; a ClinGen row
//!   when ClinGen's verdict is pathogenic or likely pathogenic), one row per variant and
//!   transcript, with the family's genotypes and phase sets. Written after the score
//!   instead, each pipeline's BP2 and PM3 would wait for the other's score, which waits
//!   for its own BP2 and PM3.
//! - BP2 and PM3 read the other pipeline's partner table beside their own rows. A pair of
//!   one of the step's own variants (not itself pathogenic) and a partner shares a
//!   transcript (Ensembl ID without version). Its phase, in this order: a variant that
//!   lies inside a deletion the patient carries on one copy is on the other copy (trans);
//!   two genotypes on one copy of chrX of a boy are in cis; two phased genotypes are
//!   compared only within one phase set (the same PS, given in both); otherwise the
//!   parents decide. The pairs across callsets are added to the step's own pairs, never
//!   replacing them: a variant in cis with one partner and in trans with another is
//!   `both`.
//!
//! Only pathogenic rows go into a partner table: a variant that is no partner can never
//! give BP2 or PM3 to a variant of the other callset, and the family tables of small
//! variants hold millions of rows.
use super::acmg_pp1_bs4_bp2_pm3_family::PARTNER_MIN_STRENGTH;
use super::acmg_ps2_pm6_denovo::{family_rows, python_str};
use super::determine_phase::{Genotype, PatientInfo, Variant};
use crate::acmg_scoring::create_criteria_summary::create_criteria_summary;
use crate::acmg_scoring::translate_strength_level::translate_strength_level;
use crate::cli::{Result, invalid};
use crate::pandas_table::{Cell, Column, Table};
use std::collections::{BTreeSet, HashMap, HashSet};
use std::io::Write;
use std::path::Path;

/// The columns every partner table starts with; then `<sample>_GT` and `<sample>_PS` for
/// each person of the family.
pub(crate) const PARTNER_COLUMNS: [&str; 11] = [
    "callset",
    "family",
    "variant_id",
    "chrom",
    "start",
    "end",
    "variant_type",
    "gene_id",
    "gene_symbol",
    "transcript_id",
    "pathogenic_basis",
];

/// ClinGen's verdicts that make a ClinGen row a partner.
const PARTNER_ASSERTIONS: [&str; 2] = ["pathogenic", "likely pathogenic"];

fn text_of(cell: Cell<'_>) -> String {
    python_str(cell).unwrap_or_default()
}

/// An Ensembl ID without its version (`ENST00000367770.8` -> `ENST00000367770`).
pub(crate) fn without_version(id: &str) -> &str {
    id.split('.').next().unwrap_or(id)
}

// ------------------------------------------------------------------------------ ClinGen

/// One curated variant of ClinGen's Evidence Repository, as `priva clingen-map targets`
/// writes it.
#[derive(Clone, Debug, Default, PartialEq)]
pub(crate) struct ClingenTarget {
    /// HGNC symbol of the curated gene.
    pub(crate) gene: String,
    /// ClinGen's RefSeq transcript with version (`NM_000277.2`), empty for a genomic name.
    pub(crate) transcript: String,
    /// ClinGen's c. change on that transcript (`c.1A>G`), empty for a genomic name.
    pub(crate) hgvsc: String,
    /// ClinGen's verdict (`Pathogenic`, `Likely Pathogenic`, ...); empty when unknown.
    pub(crate) assertion: String,
    /// ClinGen's applied evidence codes (met), as the Evidence Repository writes them.
    pub(crate) codes: String,
}

/// The table `priva clingen-map targets` writes: variant_id, gene, transcript, hgvsc,
/// assertion, codes (tab-separated, one header line).
pub(crate) fn read_clingen_targets(path: &Path) -> Result<HashMap<String, ClingenTarget>> {
    let text = std::fs::read_to_string(path)
        .map_err(|error| invalid(format!("clingen_targets {}: {error}", path.display())))?;
    let mut lines = text.lines();
    let header: Vec<&str> = lines
        .next()
        .ok_or_else(|| invalid(format!("clingen_targets {}: empty", path.display())))?
        .split('\t')
        .collect();
    let index = |name: &str| {
        header.iter().position(|column| *column == name).ok_or_else(|| {
            invalid(format!(
                "clingen_targets {}: no column {name}",
                path.display()
            ))
        })
    };
    let columns = [
        index("variant_id")?,
        index("gene")?,
        index("transcript")?,
        index("hgvsc")?,
        index("assertion")?,
        index("codes")?,
    ];
    let mut targets = HashMap::new();
    for line in lines.filter(|line| !line.is_empty()) {
        let fields: Vec<&str> = line.split('\t').collect();
        let get = |at: usize| fields.get(columns[at]).copied().unwrap_or("").to_owned();
        targets.insert(
            get(0),
            ClingenTarget {
                gene: get(1),
                transcript: get(2),
                hgvsc: get(3),
                assertion: get(4),
                codes: get(5),
            },
        );
    }
    Ok(targets)
}

/// The parts of the Evidence Repository's `Variation` name: transcript, gene and c.
/// change of `NM_000277.2(PAH):c.1A>G (p.Met1Val)`; three empty texts for a genomic
/// name such as `NC_000019.10:g.11089334A>G`.
pub(crate) fn parse_variation(name: &str) -> (String, String, String) {
    let name = name.trim();
    let (Some(open), Some(close)) = (name.find('('), name.find("):")) else {
        return Default::default();
    };
    if open > close || !name[..open].contains('_') {
        return Default::default();
    }
    let transcript = name[..open].to_owned();
    let gene = name[open + 1..close].to_owned();
    let change = name[close + 2..]
        .split_whitespace()
        .next()
        .unwrap_or("")
        .to_owned();
    if !change.starts_with("c.") && !change.starts_with("n.") {
        return (transcript, gene, String::new());
    }
    (transcript, gene, change)
}

/// One row the ClinGen override replaces.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct ClingenRow {
    /// ClinGen's codes as PriVA's criteria summary writes them (`PVS1;PM2_Supporting`).
    pub(crate) summary: String,
    /// ClinGen's verdict, when the targets table gives it.
    pub(crate) assertion: Option<String>,
}

impl ClingenRow {
    /// The strength of one criterion in ClinGen's codes (0 when not met).
    pub(crate) fn strength(&self, criterion: &str) -> Result<i64> {
        translate_strength_level(criterion, Some(&self.summary))
            .map_err(|error| invalid(format!("ClinGen codes {:?}: {}: {}", self.summary, error.0, error.1)))
    }

    /// Whether the row is a partner of BP2 and PM3: ClinGen's verdict pathogenic or likely
    /// pathogenic; without a verdict, PVS1, PS1 or PS3 strong or above in ClinGen's codes.
    pub(crate) fn is_partner(&self) -> Result<bool> {
        Ok(match &self.assertion {
            Some(verdict) => PARTNER_ASSERTIONS.contains(&verdict.trim().to_lowercase().as_str()),
            None => {
                self.strength("PVS1")? >= PARTNER_MIN_STRENGTH
                    || self.strength("PS1")? >= PARTNER_MIN_STRENGTH
                    || self.strength("PS3")? >= PARTNER_MIN_STRENGTH
            }
        })
    }
}

/// The row of each curated variant that ClinGen's criteria replace, by row number.
/// `lookup` gives ClinGen's entry of a variant ID (the targets table, or the ClinGen map
/// with codes only).
pub(crate) fn clingen_rows(
    table: &Table,
    lookup: &dyn Fn(&str) -> Option<ClingenTarget>,
) -> Result<HashMap<usize, ClingenRow>> {
    let ids = table.column("variant_id")?;
    let mut groups: Vec<(String, Vec<usize>)> = Vec::new();
    let mut seen: HashMap<String, usize> = HashMap::new();
    for row in 0..table.rows {
        let Cell::Text(id) = ids.cell(row) else {
            continue;
        };
        match seen.get(id) {
            Some(at) => groups[*at].1.push(row),
            None => {
                seen.insert(id.to_owned(), groups.len());
                groups.push((id.to_owned(), vec![row]));
            }
        }
    }
    let cell = |name: &str, row: usize| -> String {
        table
            .column_index(name)
            .map(|index| text_of(table.cell(index, row)))
            .unwrap_or_default()
    };
    let mut chosen = HashMap::new();
    for (id, rows) in groups {
        let Some(target) = lookup(&id) else {
            continue;
        };
        let Some(summary) = create_criteria_summary(&[], Some(&target.codes))
            .map_err(|error| invalid(format!("ClinGen codes of {id}: {}: {}", error.0, error.1)))?
        else {
            continue;
        };
        let mut candidates: Vec<usize> = rows.clone();
        if !target.gene.is_empty() {
            let of_gene: Vec<usize> = rows
                .iter()
                .copied()
                .filter(|row| cell("SYMBOL", *row) == target.gene)
                .collect();
            if !of_gene.is_empty() {
                candidates = of_gene;
            }
        }
        let canonical = |row: &&usize| cell("CANONICAL", **row) == "YES";
        let matches: Vec<usize> = if target.hgvsc.is_empty() {
            Vec::new()
        } else {
            candidates
                .iter()
                .copied()
                .filter(|row| {
                    let hgvsc = cell("HGVSc", *row);
                    hgvsc.rsplit(':').next() == Some(target.hgvsc.as_str())
                })
                .collect()
        };
        let pool = if matches.is_empty() { &candidates } else { &matches };
        let row = *pool.iter().find(canonical).unwrap_or(&pool[0]);
        chosen.insert(
            row,
            ClingenRow {
                summary,
                assertion: (!target.assertion.trim().is_empty()).then(|| target.assertion.clone()),
            },
        );
    }
    Ok(chosen)
}

/// A criterion column with the ClinGen rows replaced by ClinGen's strength; unchanged
/// when no row is replaced.
pub(crate) fn with_clingen(
    column: Column,
    name: &str,
    rows: &HashMap<usize, ClingenRow>,
) -> Result<Column> {
    if rows.is_empty() {
        return Ok(column);
    }
    let mut values = strengths(&column, name)?;
    for (row, clingen) in rows {
        values[*row] = clingen.strength(name)?;
    }
    Ok(Column::Int(values))
}

/// The strengths of a criterion column (integers, or booleans as 0 and 1).
pub(crate) fn strengths(column: &Column, name: &str) -> Result<Vec<i64>> {
    match column {
        Column::Int(values) => Ok(values.clone()),
        Column::Bool(values) => Ok(values.iter().map(|flag| i64::from(*flag)).collect()),
        other => Err(invalid(format!(
            "criterion {name} is a {} column",
            other.dtype_name()
        ))),
    }
}

// ------------------------------------------------------------------------------ spans

/// The reference bases a variant changes, and its kind: for a deletion the deleted bases
/// (without the base before them), for an insertion the base it follows.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Span {
    pub(crate) start: i64,
    pub(crate) end: i64,
    pub(crate) kind: String,
}

/// The span of a VCF allele pair.
pub(crate) fn allele_span(pos: i64, reference: &str, alternate: &str) -> Span {
    let (r, a) = (reference.len() as i64, alternate.len() as i64);
    let span = |start: i64, end: i64, kind: &str| Span {
        start,
        end,
        kind: kind.to_owned(),
    };
    if r == 1 && a == 1 {
        span(pos, pos, "SNV")
    } else if r > a && reference.starts_with(alternate) {
        span(pos + a, pos + r - 1, "deletion")
    } else if a > r && alternate.starts_with(reference) {
        span(pos + r - 1, pos + r - 1, "insertion")
    } else {
        span(pos, pos + r - 1, "other")
    }
}

// ------------------------------------------------------------------------------ writing

/// Writes the step's partners: the rows marked pathogenic, with their basis. Returns the
/// number of rows written.
pub(crate) fn write_partner_table(
    path: &Path,
    table: &Table,
    ped: Option<&Table>,
    family: Option<&str>,
    callset: &str,
    pathogenic: &[bool],
    basis: &[String],
) -> Result<usize> {
    let members: Vec<String> = match (ped, family) {
        (Some(ped), Some(family)) => {
            let ids = ped.column("IndividualID")?;
            family_rows(ped, family)?
                .into_iter()
                .filter_map(|row| python_str(ids.cell(row)))
                .filter(|id| table.has_column(id))
                .collect()
        }
        _ => Vec::new(),
    };
    let mut out = std::io::BufWriter::new(std::fs::File::create(path)?);
    let mut header: Vec<String> = PARTNER_COLUMNS.iter().map(|name| (*name).to_owned()).collect();
    for member in &members {
        header.push(format!("{member}_GT"));
        header.push(format!("{member}_PS"));
    }
    writeln!(out, "{}", header.join("\t"))?;
    let text = |name: &str, row: usize| -> String {
        table
            .column_index(name)
            .map(|index| text_of(table.cell(index, row)))
            .filter(|value| !value.is_empty())
            .unwrap_or_else(|| ".".to_owned())
    };
    let mut written = 0;
    for row in (0..table.rows).filter(|row| pathogenic[*row]) {
        let pos: i64 = text("pos", row)
            .parse()
            .map_err(|_| invalid(format!("partner table: row {row} has no integer pos")))?;
        let span = allele_span(pos, &text("ref", row), &text("alt", row));
        let mut fields = vec![
            callset.to_owned(),
            family.unwrap_or(".").to_owned(),
            text("variant_id", row),
            text("chrom", row),
            span.start.to_string(),
            span.end.to_string(),
            span.kind,
            without_version(&text("Gene", row)).to_owned(),
            text("SYMBOL", row),
            without_version(&text("Feature", row)).to_owned(),
            basis[row].clone(),
        ];
        for member in &members {
            fields.push(text(member, row));
            fields.push(text(&format!("{member}_PS"), row));
        }
        writeln!(out, "{}", fields.join("\t"))?;
        written += 1;
    }
    out.flush()?;
    Ok(written)
}

/// Why a row is a partner: `ClinGen=<verdict>` for a ClinGen row, else the criteria at
/// strong or above (`PVS1=4;PS3=3`); empty for a row that is no partner.
pub(crate) fn partner_basis(
    pvs1: &[i64],
    ps1: &[i64],
    ps3: &[i64],
    clingen: &HashMap<usize, ClingenRow>,
) -> Result<(Vec<bool>, Vec<String>)> {
    let rows = pvs1.len();
    let mut partner = vec![false; rows];
    let mut basis = vec![String::new(); rows];
    for row in 0..rows {
        if let Some(curated) = clingen.get(&row) {
            if curated.is_partner()? {
                partner[row] = true;
                basis[row] = match &curated.assertion {
                    Some(verdict) => format!("ClinGen={verdict}"),
                    None => format!("ClinGen codes {}", curated.summary),
                };
            }
            continue;
        }
        let met: Vec<String> = [("PVS1", pvs1[row]), ("PS1", ps1[row]), ("PS3", ps3[row])]
            .iter()
            .filter(|(_, strength)| *strength >= PARTNER_MIN_STRENGTH)
            .map(|(name, strength)| format!("{name}={strength}"))
            .collect();
        if !met.is_empty() {
            partner[row] = true;
            basis[row] = met.join(";");
        }
    }
    Ok((partner, basis))
}

// ------------------------------------------------------------------------------ reading

/// One variant of another callset's partner table.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Partner {
    pub(crate) callset: String,
    pub(crate) variant_id: String,
    pub(crate) chrom: String,
    pub(crate) span: Span,
    pub(crate) transcripts: HashSet<String>,
    pub(crate) basis: String,
    /// Each person's genotype and phase set ("." when not given).
    pub(crate) genotypes: HashMap<String, (String, String)>,
}

/// The partners of `family` in the given partner tables (rows of other families are
/// skipped).
pub(crate) fn read_partner_tables(paths: &[String], family: Option<&str>) -> Result<Vec<Partner>> {
    let mut partners: Vec<Partner> = Vec::new();
    let mut at: HashMap<(String, String), usize> = HashMap::new();
    for path in paths.iter().filter(|path| !path.trim().is_empty()) {
        let text = std::fs::read_to_string(path.trim())
            .map_err(|error| invalid(format!("partner table {path}: {error}")))?;
        let mut lines = text.lines();
        let Some(head) = lines.next() else {
            continue;
        };
        let header: Vec<&str> = head.split('\t').collect();
        let index = |name: &str| {
            header
                .iter()
                .position(|column| *column == name)
                .ok_or_else(|| invalid(format!("partner table {path}: no column {name}")))
        };
        let columns: Vec<usize> = PARTNER_COLUMNS
            .iter()
            .map(|name| index(name))
            .collect::<Result<_>>()?;
        let samples: Vec<(String, usize, Option<usize>)> = header
            .iter()
            .enumerate()
            .filter_map(|(gt, name)| {
                let sample = name.strip_suffix("_GT")?;
                let ps = header.iter().position(|other| *other == format!("{sample}_PS"));
                Some((sample.to_owned(), gt, ps))
            })
            .collect();
        for line in lines.filter(|line| !line.is_empty()) {
            let fields: Vec<&str> = line.split('\t').collect();
            let get = |at: usize| fields.get(at).copied().unwrap_or("").to_owned();
            let field = |name: usize| get(columns[name]);
            let row_family = field(1);
            if let Some(family) = family
                && !row_family.is_empty()
                && row_family != "."
                && row_family != family
            {
                continue;
            }
            let number = |at: usize| -> Result<i64> {
                field(at).parse().map_err(|_| {
                    invalid(format!("partner table {path}: {} is not an integer", PARTNER_COLUMNS[at]))
                })
            };
            let key = (field(0), field(2));
            let index = match at.get(&key) {
                Some(index) => *index,
                None => {
                    let genotypes = samples
                        .iter()
                        .map(|(sample, gt, ps)| {
                            (
                                sample.clone(),
                                (get(*gt), ps.map(get).unwrap_or_else(|| ".".to_owned())),
                            )
                        })
                        .collect();
                    partners.push(Partner {
                        callset: field(0),
                        variant_id: field(2),
                        chrom: field(3),
                        span: Span {
                            start: number(4)?,
                            end: number(5)?,
                            kind: field(6),
                        },
                        transcripts: HashSet::new(),
                        basis: field(10),
                        genotypes,
                    });
                    at.insert(key, partners.len() - 1);
                    partners.len() - 1
                }
            };
            let transcript = field(9);
            if !transcript.is_empty() && transcript != "." {
                partners[index]
                    .transcripts
                    .insert(without_version(&transcript).to_owned());
            }
        }
    }
    Ok(partners)
}

// ------------------------------------------------------------------------------ phase

fn phase_set(value: &str) -> Option<&str> {
    let value = value.trim();
    (!value.is_empty() && value != ".").then_some(value)
}

/// One copy of a deletion: a genotype with one `1` and one `0` (not on a single-copy
/// chromosome).
fn one_copy(gt: &Genotype) -> bool {
    !gt.is_hemizygous
        && matches!(
            (gt.allele1.as_deref(), gt.allele2.as_deref()),
            (Some("0"), Some("1")) | (Some("1"), Some("0"))
        )
}

/// The phase of two variants of one patient from two callsets (`cis`, `trans`, `both`
/// or `unknown`).
pub(crate) fn pair_phase(
    own: &Variant,
    own_span: &Span,
    own_ps: Option<&str>,
    other: &Variant,
    other_span: &Span,
    other_ps: Option<&str>,
) -> &'static str {
    if own.chromosome != other.chromosome
        || !own.patient_gt.has_alt()
        || !other.patient_gt.has_alt()
    {
        return "unknown";
    }
    // A variant inside a deletion the patient carries on one copy lies on the other copy
    // (user, 1 December 2026).
    for (deletion, deletion_gt, inner) in [
        (other_span, &other.patient_gt, own_span),
        (own_span, &own.patient_gt, other_span),
    ] {
        if deletion.kind == "deletion" && deletion.start <= inner.start && inner.end <= deletion.end {
            return if one_copy(deletion_gt) { "trans" } else { "unknown" };
        }
    }
    if own.patient_gt.is_hemizygous && other.patient_gt.is_hemizygous {
        return "cis";
    }
    // Phased genotypes of two callers are compared only within one phase set.
    if own.patient_gt.is_phased
        && other.patient_gt.is_phased
        && own_ps.is_some()
        && own_ps == other_ps
    {
        return own.phase_from_haplotypes(other).unwrap_or("unknown");
    }
    own.phase_with_parents(other)
}

/// Per patient the phase of each of the step's own variants against other callsets'
/// partners (variant ID -> phase), and per row the pairs made.
pub(crate) type CrossPhases = (Vec<HashMap<String, &'static str>>, Vec<Option<String>>);

/// Joins two phase calls of one variant: a variant in cis with one partner and in trans
/// with another is `both`.
pub(crate) fn join_phases(first: Option<&'static str>, second: &'static str) -> &'static str {
    let flags = |phase: &str| (matches!(phase, "cis" | "both"), matches!(phase, "trans" | "both"));
    let (a_cis, a_trans) = first.map(flags).unwrap_or((false, false));
    let (b_cis, b_trans) = flags(second);
    match (a_cis || b_cis, a_trans || b_trans) {
        (true, true) => "both",
        (true, false) => "cis",
        (false, true) => "trans",
        (false, false) => first.unwrap_or(second),
    }
}

/// The phase of each of the step's own variants (not pathogenic) against the partners of
/// other callsets, per patient (variant ID -> phase), and per row the pairs made
/// (`patient:phase:callset:partner`, joined by `;`).
pub(crate) fn cross_callset_phases(
    table: &Table,
    pathogenic: &[bool],
    patients: &[PatientInfo],
    partners: &[Partner],
) -> Result<CrossPhases> {
    let rows = table.rows;
    let mut found: Vec<HashMap<String, &'static str>> = vec![HashMap::new(); patients.len()];
    let mut pairs: Vec<Option<String>> = vec![None; rows];
    if partners.is_empty() {
        return Ok((found, pairs));
    }
    let ids = table.column("variant_id")?;
    let mut groups: Vec<(String, Vec<usize>)> = Vec::new();
    let mut seen: HashMap<String, usize> = HashMap::new();
    for row in 0..rows {
        let Cell::Text(id) = ids.cell(row) else {
            continue;
        };
        match seen.get(id) {
            Some(at) => groups[*at].1.push(row),
            None => {
                seen.insert(id.to_owned(), groups.len());
                groups.push((id.to_owned(), vec![row]));
            }
        }
    }
    let text = |name: &str, row: usize| -> String {
        table
            .column_index(name)
            .map(|index| text_of(table.cell(index, row)))
            .unwrap_or_default()
    };
    let genotype = |id: &str, row: usize, gender: &str, chrom: &str| -> Result<Option<Genotype>> {
        if !table.has_column(id) {
            return Ok(None);
        }
        let value = text(id, row);
        if value.is_empty() {
            return Ok(None);
        }
        Genotype::parse(&value, gender, chrom).map(Some)
    };
    for (variant_id, group) in groups {
        if group.iter().any(|row| pathogenic[*row]) {
            continue;
        }
        let first = group[0];
        let chrom = text("chrom", first);
        let transcripts: HashSet<String> = group
            .iter()
            .map(|row| without_version(&text("Feature", *row)).to_owned())
            .filter(|id| !id.is_empty())
            .collect();
        let candidates: Vec<&Partner> = partners
            .iter()
            .filter(|partner| {
                partner.chrom == chrom && !partner.transcripts.is_disjoint(&transcripts)
            })
            .collect();
        if candidates.is_empty() {
            continue;
        }
        let Ok(pos) = text("pos", first).parse::<i64>() else {
            continue;
        };
        let span = allele_span(pos, &text("ref", first), &text("alt", first));
        let mut made: BTreeSet<String> = BTreeSet::new();
        for (index, info) in patients.iter().enumerate() {
            let Some(patient_gt) = genotype(&info.patient_id, first, info.gender, &chrom)? else {
                continue;
            };
            if !patient_gt.has_alt() {
                continue;
            }
            let parent = |id: &Option<String>, gender: &str| -> Result<Option<Genotype>> {
                match id.as_deref().filter(|id| !id.is_empty()) {
                    Some(id) => genotype(id, first, gender, &chrom),
                    None => Ok(None),
                }
            };
            let own = Variant {
                variant_id: variant_id.clone(),
                chromosome: chrom.clone(),
                patient_gt,
                father_gt: parent(&info.father_id, "male")?,
                mother_gt: parent(&info.mother_id, "female")?,
            };
            let own_ps_text = text(&format!("{}_PS", info.patient_id), first);
            let own_ps = phase_set(&own_ps_text);
            let mut phase: Option<&'static str> = None;
            for partner in &candidates {
                let side = |id: &Option<String>, gender: &str| -> Result<Option<Genotype>> {
                    let Some(id) = id.as_deref().filter(|id| !id.is_empty()) else {
                        return Ok(None);
                    };
                    match partner.genotypes.get(id) {
                        Some((gt, _)) if !gt.is_empty() && gt != "." => {
                            Genotype::parse(gt, gender, &chrom).map(Some)
                        }
                        _ => Ok(None),
                    }
                };
                let Some(patient_gt) = side(&Some(info.patient_id.clone()), info.gender)? else {
                    continue;
                };
                let other = Variant {
                    variant_id: partner.variant_id.clone(),
                    chromosome: partner.chrom.clone(),
                    patient_gt,
                    father_gt: side(&info.father_id, "male")?,
                    mother_gt: side(&info.mother_id, "female")?,
                };
                if !other.patient_gt.has_alt() {
                    continue;
                }
                let other_ps = partner
                    .genotypes
                    .get(&info.patient_id)
                    .and_then(|(_, ps)| phase_set(ps));
                let call = pair_phase(&own, &span, own_ps, &other, &partner.span, other_ps);
                phase = Some(join_phases(phase, call));
                made.insert(format!(
                    "{}:{call}:{}:{}",
                    info.patient_id, partner.callset, partner.variant_id
                ));
            }
            if let Some(phase) = phase {
                found[index].insert(variant_id.clone(), phase);
            }
        }
        if !made.is_empty() {
            let joined = made.into_iter().collect::<Vec<_>>().join(";");
            for row in &group {
                pairs[*row] = Some(joined.clone());
            }
        }
    }
    Ok((found, pairs))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pandas_table::TextColumn;

    fn texts(values: &[&str]) -> Column {
        Column::Text(TextColumn::from(
            values.iter().map(|value| Some((*value).to_owned())).collect::<Vec<_>>(),
        ))
    }

    fn table(columns: Vec<(&str, Column)>) -> Table {
        let rows = columns[0].1.len();
        Table {
            names: columns.iter().map(|(name, _)| (*name).to_owned()).collect(),
            columns: columns.into_iter().map(|(_, column)| column).collect(),
            rows,
        }
    }

    #[test]
    fn variation_names_give_transcript_gene_and_change() {
        assert_eq!(
            parse_variation("NM_000277.2(PAH):c.1A>G (p.Met1Val)"),
            ("NM_000277.2".into(), "PAH".into(), "c.1A>G".into())
        );
        assert_eq!(
            parse_variation("NC_000019.10:g.11089334A>G"),
            (String::new(), String::new(), String::new())
        );
    }

    #[test]
    fn the_clingen_row_is_the_transcript_row_else_the_canonical_row() {
        let rows = table(vec![
            ("variant_id", texts(&["1:10:A-G", "1:10:A-G", "1:10:A-G", "1:20:C-T", "1:20:C-T"])),
            ("SYMBOL", texts(&["PAH", "PAH", "OTHER", "PAH", "PAH"])),
            ("HGVSc", texts(&["ENST1.1:c.5A>G", "ENST2.3:c.1A>G", "ENST3.1:c.1A>G", "ENST1.1:c.9C>T", "ENST2.3:c.7C>T"])),
            ("CANONICAL", texts(&["YES", "", "YES", "", "YES"])),
        ]);
        let lookup = |id: &str| -> Option<ClingenTarget> {
            let codes = "PVS1,PM2_Supporting".to_owned();
            match id {
                "1:10:A-G" => Some(ClingenTarget {
                    gene: "PAH".into(),
                    transcript: "NM_000277.2".into(),
                    hgvsc: "c.1A>G".into(),
                    assertion: "Pathogenic".into(),
                    codes,
                }),
                "1:20:C-T" => Some(ClingenTarget { gene: "PAH".into(), codes, ..Default::default() }),
                _ => None,
            }
        };
        let chosen = clingen_rows(&rows, &lookup).unwrap();
        let mut keys: Vec<usize> = chosen.keys().copied().collect();
        keys.sort();
        // ClinGen's c. change picks row 1 (not the canonical row 0, nor another gene's row 2);
        // without a change the gene's canonical row 4
        assert_eq!(keys, vec![1, 4]);
        assert_eq!(chosen[&1].summary, "PVS1;PM2_Supporting");
        assert_eq!(chosen[&1].strength("PVS1").unwrap(), 4);
        assert_eq!(chosen[&1].strength("PM2").unwrap(), 1);
        assert!(chosen[&1].is_partner().unwrap());
        // no verdict: PVS1 very strong in ClinGen's codes makes the partner
        assert!(chosen[&4].is_partner().unwrap());
    }

    #[test]
    fn spans_mark_deleted_bases() {
        assert_eq!(allele_span(100, "ACGT", "A"), Span { start: 101, end: 103, kind: "deletion".into() });
        assert_eq!(allele_span(100, "A", "AT"), Span { start: 100, end: 100, kind: "insertion".into() });
        assert_eq!(allele_span(100, "A", "G").kind, "SNV");
    }

    fn variant(id: &str, gt: &str, father: Option<&str>, mother: Option<&str>) -> Variant {
        let parse = |text: &str, gender: &str| Genotype::parse(text, gender, "chr1").unwrap();
        Variant {
            variant_id: id.into(),
            chromosome: "chr1".into(),
            patient_gt: parse(gt, "female"),
            father_gt: father.map(|text| parse(text, "male")),
            mother_gt: mother.map(|text| parse(text, "female")),
        }
    }

    #[test]
    fn a_variant_inside_a_one_copy_deletion_is_in_trans() {
        let small = variant("small", "1/1", None, None);
        let deletion = variant("del", "0/1", None, None);
        let inside = Span { start: 150, end: 150, kind: "SNV".into() };
        let deleted = Span { start: 101, end: 200, kind: "deletion".into() };
        assert_eq!(pair_phase(&small, &inside, None, &deletion, &deleted, None), "trans");
        // the deletion as the step's own variant, the small variant as the partner
        assert_eq!(pair_phase(&deletion, &deleted, None, &small, &inside, None), "trans");
        // on both copies: the reads contradict, no call
        let both = variant("del", "1/1", None, None);
        assert_eq!(pair_phase(&small, &inside, None, &both, &deleted, None), "unknown");
        // outside the deletion: the parents decide (none here)
        let outside = Span { start: 250, end: 250, kind: "SNV".into() };
        assert_eq!(pair_phase(&small, &outside, None, &deletion, &deleted, None), "unknown");
    }

    #[test]
    fn phased_genotypes_count_only_within_one_phase_set() {
        let a = variant("a", "0|1", Some("0/0"), Some("0/0"));
        let b = variant("b", "1|0", Some("0/0"), Some("0/0"));
        let (sa, sb) = (
            Span { start: 1, end: 1, kind: "SNV".into() },
            Span { start: 5, end: 5, kind: "SNV".into() },
        );
        assert_eq!(pair_phase(&a, &sa, Some("7"), &b, &sb, Some("7")), "trans");
        // other phase sets (two callers): the parents decide, and here they cannot
        assert_eq!(pair_phase(&a, &sa, Some("7"), &b, &sb, Some("9")), "unknown");
        // the parents decide: a from the father, b from the mother
        let a = variant("a", "0/1", Some("0/1"), Some("0/0"));
        let b = variant("b", "0/1", Some("0/0"), Some("0/1"));
        assert_eq!(pair_phase(&a, &sa, None, &b, &sb, None), "trans");
    }

    #[test]
    fn joined_phases_keep_both_calls() {
        assert_eq!(join_phases(None, "trans"), "trans");
        assert_eq!(join_phases(Some("cis"), "trans"), "both");
        assert_eq!(join_phases(Some("trans"), "unknown"), "trans");
        assert_eq!(join_phases(Some("unknown"), "unknown"), "unknown");
    }

    #[test]
    fn partner_tables_round_trip_and_pair_by_transcript() {
        let dir = std::env::temp_dir().join(format!("priva_partner_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let ped = table(vec![
            ("#FamilyID", texts(&["F1", "F1", "F1"])),
            ("IndividualID", texts(&["kid", "dad", "mom"])),
            ("PaternalID", texts(&["dad", "0", "0"])),
            ("MaternalID", texts(&["mom", "0", "0"])),
            ("Sex", texts(&["2", "1", "2"])),
            ("Phenotype", texts(&["2", "1", "1"])),
        ]);
        // the other callset: a pathogenic deletion of chr1:101-200 from the father
        let sv = table(vec![
            ("variant_id", texts(&["chr1:100:A-<DEL>"])),
            ("chrom", texts(&["chr1"])),
            ("pos", Column::Int(vec![100])),
            ("ref", texts(&["ACGTACGTAC"])),
            ("alt", texts(&["A"])),
            ("Gene", texts(&["ENSG1.4"])),
            ("SYMBOL", texts(&["G1"])),
            ("Feature", texts(&["ENST1.2"])),
            ("kid", texts(&["0/1"])),
            ("dad", texts(&["0/1"])),
            ("mom", texts(&["0/0"])),
        ]);
        let path = dir.join("sv.partner.tsv");
        let written = write_partner_table(
            &path,
            &sv,
            Some(&ped),
            Some("F1"),
            "structural_variant",
            &[true],
            &["PVS1=4".to_owned()],
        )
        .unwrap();
        assert_eq!(written, 1);
        let partners = read_partner_tables(&[path.display().to_string()], Some("F1")).unwrap();
        assert_eq!(partners.len(), 1);
        assert_eq!(partners[0].span, Span { start: 101, end: 109, kind: "deletion".into() });
        assert!(partners[0].transcripts.contains("ENST1"));
        // own small variants: one outside the deletion from the mother (trans by the
        // parents), one in another transcript (no pair)
        let own = table(vec![
            ("variant_id", texts(&["chr1:300:C-T", "chr1:400:G-A"])),
            ("chrom", texts(&["chr1", "chr1"])),
            ("pos", Column::Int(vec![300, 400])),
            ("ref", texts(&["C", "G"])),
            ("alt", texts(&["T", "A"])),
            ("Feature", texts(&["ENST1.5", "ENST9.1"])),
            ("kid", texts(&["0/1", "0/1"])),
            ("dad", texts(&["0/0", "0/0"])),
            ("mom", texts(&["0/1", "0/1"])),
        ]);
        let patients = vec![PatientInfo {
            patient_id: "kid".into(),
            gender: "female",
            father_id: Some("dad".into()),
            mother_id: Some("mom".into()),
        }];
        let (found, pairs) = cross_callset_phases(&own, &[false, false], &patients, &partners).unwrap();
        assert_eq!(found[0].get("chr1:300:C-T"), Some(&"trans"));
        assert_eq!(found[0].get("chr1:400:G-A"), None);
        assert_eq!(
            pairs[0].as_deref(),
            Some("kid:trans:structural_variant:chr1:100:A-<DEL>")
        );
        assert_eq!(pairs[1], None);
        std::fs::remove_dir_all(&dir).ok();
    }
}
