//! `scripts/acmg_criteria_assign.py` (711 lines on main): the ACMG step's orchestrator, as
//! `priva acmg-assign` with the Python option names.
//!
//! - The command line is the script's argparse parser: the same options (with `--pp1_vcf` and
//!   `--pp1_ped`, forwarded to PP1, and the branch's `--ranking_binary`, accepted and not needed
//!   once the step is Rust), defaults, the `store_true` flag `--ignore_clingen_override`, the
//!   `type=float` and `type=int` conversions of every occurrence, and exit status 2 for a usage
//!   error. A number written with non-ASCII digits or spaces, which Python's `float()` and
//!   `int()` may read, is refused with exit 1. One option is Rust's own: `--clinvar_pm5_index`,
//!   the index of confident pathogenic ClinVar protein changes the owner's PM5 rules read
//!   (built by `priva acmg-step acmg_ps1_pm5_known_variant build_pm5_index`); without it the
//!   step stops at PS1/PM5. Another is `--no_family_segregation`, for the family filter's
//!   mosaic callset: the criteria read from the family's genotypes (PS2, PM6, PP1, PM3, BP2,
//!   BS4) are not given and the ranking's penalty that reads the patients' copies is off
//!   (user decision, 30 November 2026).
//! - `run_step` is `ACMG_criteria_assign` in the script's order: the table read and
//!   de-duplicated, `vep_consq_interpret`, the AlphaMissense mean scores, the pedigree (with the
//!   headerless fallback) and its proband, `Gene_avg_AM_score` and `variant_id`, the exact-allele
//!   columns, the hub, then the criteria, the PM2/BS1 audit columns, the criteria matrix
//!   (`<table without its last suffix>.acmg.tsv`, written before the posterior), the posterior,
//!   the ranking, and the table written over the input. A failure after the matrix is written
//!   leaves the matrix and the untouched input table, as in Python.
//! - Every criterion is the converted function of its thread: the hub (T2), the ClinVar
//!   dictionaries, the gene summary, PVS1 and PS1/PM5 (T4), the criteria of T3, T5, T6 and T7,
//!   `stats` (T5) and the ranking (T3). PM5 differs from Python on purpose (the owner's rules
//!   of 2026-10-30); everything else reproduces the script.
//! - `read_ped`, `proband`, `am_score_dict`, `transcript_to_gene_map`, `gene_avg_am_score`,
//!   `variant_id` and `frequency_audit` are the script's inline code; refused where pandas'
//!   behaviour depends on odd column types (noted at each).
use super::acmg_bs2_bp5_observation::{bp5_criteria, bs2_criteria};
use super::acmg_consequence::vep_consq_interpret;
use super::acmg_pm1_pp2_bp1_missense::{PValues, pm1_criteria, pp2_bp1_criteria};
use super::acmg_pm2_bs1_ba1_frequency::{ba1_criteria, bs1_criteria, pm2_criteria};
use super::acmg_pm4_bp3_protein_length::pm4_bp3_criteria;
use super::acmg_pm5_residue_rules::{CuratedGainOfFunction, Pm5Index};
use super::acmg_pp1_bs4_bp2_pm3_family::{bp2_pm3_criteria_across, bs4_criteria, pp1_criteria};
use super::acmg_pp3_bp4_bp7_insilico::pandas_masks::python_str;
use super::acmg_pp3_bp4_bp7_insilico::{SPLICEAI2_PP3_SCORE, bp7_criteria, pp3_bp4_criteria};
use super::acmg_ps1_pm5_known_variant::{
    ClinvarKnownVariants, ps1_pm5_criteria, table_transcripts,
};
use super::acmg_ps2_pm6_denovo::ps2_pm6_criteria;
use super::acmg_ps3_bs3_pp5_bp6_reported::{pp5_bp6_criteria, ps3_bs3_criteria};
use super::acmg_pvs1_null_variant::{
    IntolerantDomains, Pvs1Arguments, pvs1_criteria, summarize_clinvar_gene_pathogenicity,
    transcript_gene_map,
};
use super::acmg_scoring::{
    RankingOptions, SPLICEAI2_KEEP_SCORE, posterior_columns, sort_and_rank_variants,
    summarize_acmg_criteria,
};
use super::acmg_variant_mechanism::{annotate_exact_nonlof_variants, variant_condition_masks};
use super::partner_table::{
    ClingenRow, ClingenTarget, clingen_rows, partner_basis, read_clingen_targets,
    read_partner_tables, strengths, with_clingen, write_partner_table,
};
use crate::acmg_scoring::create_criteria_summary::create_criteria_summary;
use crate::cache_convert::clingen_map::ClingenCache;
use super::gene_mechanism_annotation::annotate_gene_mechanism_categories;
use super::gene_mechanism_common::clean;
use super::gene_mechanism_resources::{GeneMechanismHub, HubPaths};
use super::types::{
    AcmgError, HarnessCall, MATRIX_AUDIT_COLUMNS, StepArguments, StepOutput, SymbolResolver,
    not_converted,
};
use crate::cache_convert::clinvar_gene_stat::ClinvarGeneCache;
use crate::cli::{Result, invalid};
use crate::json_text::Json;
use crate::pandas_polars;
use crate::pandas_table::{
    Cell, Column, Header, ObjectValue, ReadOptions, Table, UseColumns, read_table, read_table_with,
    write_table,
};
use crate::protein_domain_mapping::data_directory;
use crate::python_args::{self, parse_long_option_occurrences};
use crate::python_text::{parse_float, python_int};
use crate::spliceai_cutoffs::{Cutoffs, SPLICEAI2, cutoffs_for_config};
use crate::yaml_config::{ConfigValue, Parsed, Scalar, parse_config};
use std::collections::HashMap;
use std::path::{Path, PathBuf};

// ------------------------------------------------------------------------------ command line

/// How an option is converted (`type=str`, `type=float`, `type=int`, `action="store_true"`).
#[derive(Clone, Copy, PartialEq)]
enum Kind {
    Text,
    Float,
    Int,
    Flag,
}

/// The parser's options in the order the script adds them (argparse lists ambiguous
/// prefixes and missing required options in this order); `true` marks a required one.
const OPTIONS: [(&str, Kind, bool); 39] = [
    ("anno_table", Kind::Text, true),
    ("am_score_table", Kind::Text, true),
    ("ped_table", Kind::Text, false),
    ("fam_name", Kind::Text, false),
    ("clinvar_patho_af_stat", Kind::Text, true),
    ("clinvar_patho_exon_af_stat", Kind::Text, true),
    ("clinvar_aa_dict_pkl", Kind::Text, true),
    ("clinvar_splice_dict_pkl", Kind::Text, true),
    ("interpro_entry_map_pkl", Kind::Text, true),
    ("intolerant_domains_pkl", Kind::Text, true),
    ("gene_dosage_sensitivity", Kind::Text, true),
    ("am_intol_domains_tsv", Kind::Text, true),
    ("pm1_regions_pkl", Kind::Text, true),
    ("clinvar_gene_stat_pkl", Kind::Text, true),
    ("tranx_exon_domain_map_pkl", Kind::Text, true),
    ("am_score_vcf", Kind::Text, false),
    ("alt_disease_vcf", Kind::Text, false),
    ("clingen_map_pkl", Kind::Text, false),
    ("ignore_clingen_override", Kind::Flag, false),
    ("mavedb_metadata_tsv", Kind::Text, false),
    ("pp1_vcf", Kind::Text, false),
    ("pp1_ped", Kind::Text, false),
    ("cds_fasta_path", Kind::Text, false),
    ("pext_tissues", Kind::Text, false),
    ("pext_low_expression_cutoff", Kind::Float, false),
    ("pext_penalty_floor", Kind::Float, false),
    ("pext_penalty_shape", Kind::Float, false),
    ("repeat_region_file", Kind::Text, true),
    ("gnomAD_extreme_rare_threshold", Kind::Float, false),
    ("expected_incidence", Kind::Float, false),
    ("relevant_gene_list", Kind::Text, false),
    ("dispensable_gene_list", Kind::Text, false),
    ("hpo_condition_mechanism_json", Kind::Text, false),
    ("gene_nonlof_mechanism_json", Kind::Text, false),
    ("threads", Kind::Int, false),
    ("config", Kind::Text, false),
    ("ranking_binary", Kind::Text, false),
    // Rust only: the confident pathogenic ClinVar protein changes PM5's rules read.
    ("clinvar_pm5_index", Kind::Text, false),
    // Rust only: no criteria from the family's genotypes (the mosaic callset).
    ("no_family_segregation", Kind::Flag, false),
];

/// The argparse usage line under the program name `priva acmg-assign`.
fn usage() -> String {
    let mut parts = vec!["usage: priva acmg-assign [-h]".to_owned()];
    for (name, kind, required) in OPTIONS {
        let option = match kind {
            Kind::Flag => format!("--{name}"),
            _ => format!("--{name} {}", name.to_uppercase()),
        };
        parts.push(if required {
            option
        } else {
            format!("[{option}]")
        });
    }
    parts.join(" ")
}

/// Why the command line is not run.
#[derive(Debug, PartialEq)]
pub(crate) enum ArgumentError {
    /// `-h`/`--help`: the usage is printed and the program ends with status 0.
    Help,
    /// An argparse error: usage and message on stderr, exit status 2.
    Usage(String),
    /// A number Python may read but this parser does not: exit status 1.
    Refused(String),
}

/// A value of an option after argparse's conversion.
#[derive(Clone, Debug, PartialEq)]
enum Converted {
    Text(String),
    Float(f64),
    Int(i64),
    Flag,
}

fn convert(name: &str, kind: Kind, value: &str) -> std::result::Result<Converted, ArgumentError> {
    let refuse = |what: &str| {
        ArgumentError::Refused(format!(
            "refused (not reproduced): argument --{name}: {value:?} holds a non-ASCII \
             character, which Python's {what}() may read as a number"
        ))
    };
    match kind {
        Kind::Text => Ok(Converted::Text(value.to_owned())),
        Kind::Flag => Ok(Converted::Flag),
        Kind::Float => match parse_float(value) {
            Some(number) => Ok(Converted::Float(number)),
            None if !value.is_ascii() => Err(refuse("float")),
            None => Err(ArgumentError::Usage(format!(
                "argument --{name}: invalid float value: '{value}'"
            ))),
        },
        Kind::Int => match python_int(value) {
            Some(number) => i64::try_from(number).map(Converted::Int).map_err(|_| {
                ArgumentError::Refused(format!(
                    "refused (not reproduced): argument --{name}: {value} is beyond 64 bits"
                ))
            }),
            None if !value.is_ascii() => Err(refuse("int")),
            None => Err(ArgumentError::Usage(format!(
                "argument --{name}: invalid int value: '{value}'"
            ))),
        },
    }
}

/// A default under the repository's `data/` folder (`PRIVA_DATA_DIR`, else the source tree's).
fn data_file(parts: &[&str]) -> String {
    let mut path: PathBuf = data_directory();
    for part in parts {
        path.push(part);
    }
    path.to_string_lossy().into_owned()
}

/// `parser.parse_args(args)` of the script.
pub(crate) fn parse_arguments(
    args: &[String],
) -> std::result::Result<StepArguments, ArgumentError> {
    let names: Vec<&str> = OPTIONS
        .iter()
        .filter(|(_, kind, _)| *kind != Kind::Flag)
        .map(|(name, _, _)| *name)
        .collect();
    let flags: Vec<&str> = OPTIONS
        .iter()
        .filter(|(_, kind, _)| *kind == Kind::Flag)
        .map(|(name, _, _)| *name)
        .collect();
    let occurrences = match parse_long_option_occurrences(args, &names, &flags) {
        Ok(Some(occurrences)) => occurrences,
        Ok(None) => return Err(ArgumentError::Help),
        Err(message) => return Err(ArgumentError::Usage(message)),
    };
    // argparse converts every occurrence in command-line order; the last one is kept.
    let mut values: HashMap<&str, Converted> = HashMap::new();
    let mut refusal = None;
    for (name, value) in &occurrences {
        let (option, kind, _) = OPTIONS
            .iter()
            .find(|(option, _, _)| option == name)
            .expect("the parser only returns known options");
        match convert(option, *kind, value) {
            Ok(converted) => {
                values.insert(option, converted);
            }
            Err(ArgumentError::Refused(message)) => {
                refusal.get_or_insert(message);
            }
            Err(error) => return Err(error),
        }
    }
    let missing: Vec<&str> = OPTIONS
        .iter()
        .filter(|(name, _, required)| *required && !values.contains_key(name))
        .map(|(name, _, _)| *name)
        .collect();
    if !missing.is_empty() {
        let given: HashMap<String, String> = HashMap::new();
        let message =
            python_args::require_options(&given, &missing).expect_err("the options are missing");
        return Err(ArgumentError::Usage(message));
    }
    if let Some(message) = refusal {
        return Err(ArgumentError::Refused(message));
    }
    let text = |name: &str| match values.get(name) {
        Some(Converted::Text(value)) => Some(value.clone()),
        _ => None,
    };
    let float = |name: &str, default: f64| match values.get(name) {
        Some(Converted::Float(value)) => *value,
        _ => default,
    };
    let required = |name: &str| text(name).expect("checked above");
    Ok(StepArguments {
        anno_table: required("anno_table"),
        am_score_table: required("am_score_table"),
        ped_table: text("ped_table"),
        fam_name: text("fam_name"),
        clinvar_patho_af_stat: required("clinvar_patho_af_stat"),
        clinvar_patho_exon_af_stat: required("clinvar_patho_exon_af_stat"),
        clinvar_aa_dict_pkl: required("clinvar_aa_dict_pkl"),
        clinvar_splice_dict_pkl: required("clinvar_splice_dict_pkl"),
        interpro_entry_map_pkl: required("interpro_entry_map_pkl"),
        intolerant_domains_pkl: required("intolerant_domains_pkl"),
        gene_dosage_sensitivity: required("gene_dosage_sensitivity"),
        am_intol_domains_tsv: required("am_intol_domains_tsv"),
        pm1_regions_pkl: required("pm1_regions_pkl"),
        clinvar_gene_stat_pkl: required("clinvar_gene_stat_pkl"),
        tranx_exon_domain_map_pkl: required("tranx_exon_domain_map_pkl"),
        am_score_vcf: text("am_score_vcf"),
        alt_disease_vcf: text("alt_disease_vcf"),
        clingen_map_pkl: text("clingen_map_pkl"),
        ignore_clingen_override: values.contains_key("ignore_clingen_override"),
        mavedb_metadata_tsv: text("mavedb_metadata_tsv"),
        pp1_vcf: text("pp1_vcf").unwrap_or_default(),
        pp1_ped: text("pp1_ped").unwrap_or_default(),
        cds_fasta_path: text("cds_fasta_path"),
        pext_tissues: text("pext_tissues").unwrap_or_default(),
        pext_low_expression_cutoff: float("pext_low_expression_cutoff", 0.1),
        pext_penalty_floor: float("pext_penalty_floor", 0.8),
        pext_penalty_shape: float("pext_penalty_shape", 0.5),
        repeat_region_file: required("repeat_region_file"),
        gnomad_extreme_rare_threshold: float("gnomAD_extreme_rare_threshold", 0.0001),
        expected_incidence: float("expected_incidence", 0.0001),
        relevant_gene_list: text("relevant_gene_list"),
        dispensable_gene_list: Some(
            text("dispensable_gene_list")
                .unwrap_or_else(|| data_file(&["dispensable_genes", "dispensable_gene_list.txt"])),
        ),
        hpo_condition_mechanism_json: text("hpo_condition_mechanism_json").unwrap_or_else(|| {
            data_file(&["patho_mechanism", "hpo_condition_mechanism_cache.json.gz"])
        }),
        gene_nonlof_mechanism_json: text("gene_nonlof_mechanism_json").unwrap_or_else(|| {
            data_file(&[
                "patho_mechanism",
                "gene_nonlof_mechanism_curated_assertions.json.gz",
            ])
        }),
        threads: match values.get("threads") {
            Some(Converted::Int(value)) => *value,
            _ => 10,
        },
        ranking_binary: text("ranking_binary"),
        config: text("config"),
        clinvar_pm5_index: text("clinvar_pm5_index"),
        no_family_segregation: values.contains_key("no_family_segregation"),
    })
}

// ------------------------------------------------------------------------------ the readers

const PED_NAMES: [&str; 6] = [
    "#FamilyID",
    "IndividualID",
    "PaternalID",
    "MaternalID",
    "Sex",
    "Phenotype",
];

/// The pedigree as the step reads it: `read_table(dtype=str, keep_default_na=False)`, and
/// when that has no `#FamilyID` column, again without a header, the first six fields named
/// `#FamilyID IndividualID PaternalID MaternalID Sex Phenotype`.
pub(crate) fn read_ped(path: &str) -> Result<Table> {
    let text_options = ReadOptions {
        all_text: true,
        keep_default_na: false,
        ..ReadOptions::default()
    };
    let first = read_table_with(Path::new(path), &text_options)?;
    if first.has_column("#FamilyID") {
        return Ok(first);
    }
    read_table_with(
        Path::new(path),
        &ReadOptions {
            header: Header::Names(PED_NAMES.iter().map(|name| (*name).to_owned()).collect()),
            use_columns: Some(UseColumns::Positions((0..6).collect())),
            ..text_options
        },
    )
}

/// The family's first affected member (`Phenotype == "2"`), or Python's ValueError.
pub(crate) fn proband(ped: &Table, fam_name: Option<&str>) -> Result<String> {
    let families = ped.column("#FamilyID")?;
    let phenotypes = ped.column("Phenotype")?;
    let individuals = ped.column("IndividualID")?;
    let found = (0..ped.rows).find(|row| {
        fam_name.is_some_and(|name| families.cell(*row) == Cell::Text(name))
            && phenotypes.cell(*row) == Cell::Text("2")
    });
    match found.map(|row| individuals.cell(row)) {
        Some(Cell::Text(individual)) => Ok(individual.to_owned()),
        Some(_) => Err(invalid(
            "refused (not reproduced): a pedigree read as text has a value that is not text",
        )),
        None => Err(Box::new(AcmgError::new(
            "ValueError",
            format!(
                "No affected individual found for family {}",
                fam_name.unwrap_or("None")
            ),
        ))),
    }
}

/// The text values of a column that must be text (missing values allowed or not).
fn text_column<'a>(
    table: &'a Table,
    name: &str,
    missing_allowed: bool,
) -> Result<Vec<Option<&'a str>>> {
    let column = table.column(name)?;
    let Column::Text(values) = column else {
        return Err(invalid(format!(
            "refused (not reproduced): {name} is a pandas {} column of other values than text",
            column.dtype_name()
        )));
    };
    if !missing_allowed && values.any_value_missing() {
        return Err(invalid(format!(
            "refused (not reproduced): {name} has a missing value (Python keys a dict by NaN)"
        )));
    }
    Ok(values.iter().collect())
}

/// `dict(zip(am_score_df['transcript'], am_score_df['mean_am_pathogenicity']))` (the last
/// duplicate wins). Transcripts must be text and the scores floats.
pub(crate) fn am_score_dict(am_scores: &Table) -> Result<HashMap<String, f64>> {
    if am_scores.rows == 0 {
        am_scores.column("transcript")?;
        am_scores.column("mean_am_pathogenicity")?;
        return Ok(HashMap::new());
    }
    let transcripts = text_column(am_scores, "transcript", false)?;
    let scores = am_scores.column("mean_am_pathogenicity")?;
    let Column::Float(scores) = scores else {
        return Err(invalid(format!(
            "refused (not reproduced): mean_am_pathogenicity is a pandas {} column",
            scores.dtype_name()
        )));
    };
    Ok(transcripts
        .into_iter()
        .zip(scores)
        .map(|(transcript, score)| (transcript.unwrap_or_default().to_owned(), *score))
        .collect())
}

/// `dict(zip(anno_df['Feature'], anno_df['Gene']))`: each transcript in the order of its
/// first row, with the gene of its last row; `None` is NaN (one key, as pandas' NaN object).
pub(crate) fn transcript_to_gene_map(
    table: &Table,
) -> Result<Vec<(Option<String>, Option<String>)>> {
    let features = text_column(table, "Feature", true)?;
    let genes = text_column(table, "Gene", true)?;
    let mut order: Vec<(Option<String>, Option<String>)> = Vec::new();
    let mut place: HashMap<Option<&str>, usize> = HashMap::new();
    for (feature, gene) in features.into_iter().zip(genes) {
        match place.get(&feature) {
            Some(index) => order[*index].1 = gene.map(str::to_owned),
            None => {
                place.insert(feature, order.len());
                order.push((feature.map(str::to_owned), gene.map(str::to_owned)));
            }
        }
    }
    Ok(order)
}

/// `{g: am_score_dict[t] for t, g in transcript_to_gene_map.items() if t in am_score_dict}`.
pub(crate) fn gene_to_am_score_map(
    transcript_to_gene: &[(Option<String>, Option<String>)],
    am_scores: &HashMap<String, f64>,
) -> HashMap<Option<String>, f64> {
    let mut map = HashMap::new();
    for (transcript, gene) in transcript_to_gene {
        if let Some(score) = transcript.as_ref().and_then(|t| am_scores.get(t)) {
            map.insert(gene.clone(), *score);
        }
    }
    map
}

/// `anno_df["Gene"].map(gene_to_am_score_map)`: a float column, NaN where the gene has no
/// score (a NaN gene finds a NaN key, as in pandas' index).
pub(crate) fn gene_avg_am_score(
    table: &Table,
    map: &HashMap<Option<String>, f64>,
) -> Result<Column> {
    let genes = text_column(table, "Gene", true)?;
    Ok(Column::Float(
        genes
            .into_iter()
            .map(|gene| {
                map.get(&gene.map(str::to_owned))
                    .copied()
                    .unwrap_or(f64::NAN)
            })
            .collect(),
    ))
}

/// `anno_df["chrom"] + ":" + anno_df["pos"].astype(str) + ":" + anno_df["ref"] + "-" +
/// anno_df["alt"]`: missing where `chrom`, `ref` or `alt` is missing (pandas skips missing
/// values in `object` arithmetic; a `ref` or `alt` column of only missing values, read as
/// float64, makes every id missing). A `chrom` column that is not text, or a `ref` or `alt`
/// column of numbers, fails with Python's TypeError.
pub(crate) fn variant_id(table: &Table) -> Result<Column> {
    let type_error = |name: &str, column: &Column| -> Box<dyn std::error::Error> {
        Box::new(AcmgError::new(
            "TypeError",
            format!(
                "{name} is a pandas {} column: + with text fails",
                column.dtype_name()
            ),
        ))
    };
    // `+` on an object column of text and NaN, or a column of only missing values.
    let parts = |name: &str| -> Result<Vec<Option<&str>>> {
        let column = table.column(name)?;
        match column {
            Column::Text(values) => Ok(values.iter().collect()),
            Column::Float(values)
                if name != "chrom" && values.iter().all(|value| value.is_nan()) =>
            {
                Ok(vec![None; values.len()])
            }
            Column::Int(_) | Column::Float(_) | Column::Bool(_) => Err(type_error(name, column)),
            other => Err(invalid(format!(
                "refused (not reproduced): {name} is a pandas {} column of other values than text",
                other.dtype_name()
            ))),
        }
    };
    let chrom = parts("chrom")?;
    let pos = table.column("pos")?;
    if matches!(
        pos,
        Column::Object(_) | Column::NullableInt(_) | Column::NullableBool(_)
    ) {
        return Err(invalid(format!(
            "refused (not reproduced): pos is a pandas {} column",
            pos.dtype_name()
        )));
    }
    let reference = parts("ref")?;
    let alternate = parts("alt")?;
    Ok(Column::Text(
        (0..table.rows)
            .map(|row| match (chrom[row], reference[row], alternate[row]) {
                (Some(chrom), Some(reference), Some(alternate)) => Some(format!(
                    "{chrom}:{}:{reference}-{alternate}",
                    python_str(pos.cell(row))
                )),
                _ => None,
            })
            .collect(),
    ))
}

/// The integer values of a criterion array (numpy int64).
fn int_values(column: &Column, what: &str) -> Result<Vec<i64>> {
    match column {
        Column::Int(values) => Ok(values.clone()),
        other => Err(invalid(format!(
            "refused (not reproduced): {what} is a {} array where integers are expected",
            other.dtype_name()
        ))),
    }
}

/// The values of a boolean array (numpy bool).
fn bool_values(column: &Column, what: &str) -> Result<Vec<bool>> {
    match column {
        Column::Bool(values) => Ok(values.clone()),
        other => Err(invalid(format!(
            "refused (not reproduced): {what} is a {} array where booleans are expected",
            other.dtype_name()
        ))),
    }
}

/// `array > 0` of a criterion (an int64 or bool array).
fn positive(column: &Column, what: &str) -> Result<Vec<bool>> {
    match column {
        Column::Int(values) => Ok(values.iter().map(|value| *value > 0).collect()),
        Column::Bool(values) => Ok(values.clone()),
        other => Err(invalid(format!(
            "refused (not reproduced): {what} is a {} array",
            other.dtype_name()
        ))),
    }
}

/// The PM2 back-down for the disease-incidence BS1 route and the five audit columns
/// (script lines 412-431): `(PM2 after the back-down, [(audit column, 0/1 values)])`.
pub(crate) fn frequency_audit(
    pm2: &[i64],
    bs1: &Column,
    disease_incidence_bs1: &[bool],
    gene_pathogenic_af_bs1: &[bool],
    gene_pathogenic_af_blocked_by_pm2: &[bool],
) -> Result<(Vec<i64>, Vec<(&'static str, Column)>)> {
    let rows = pm2.len();
    if [
        bs1.len(),
        disease_incidence_bs1.len(),
        gene_pathogenic_af_bs1.len(),
        gene_pathogenic_af_blocked_by_pm2.len(),
    ]
    .iter()
    .any(|length| *length != rows)
    {
        return Err(invalid(
            "refused (not reproduced): the PM2 and BS1 arrays differ in length",
        ));
    }
    let backdown: Vec<bool> = (0..rows)
        .map(|row| pm2[row] > 0 && disease_incidence_bs1[row])
        .collect();
    let pm2_after: Vec<i64> = (0..rows)
        .map(|row| if backdown[row] { 0 } else { pm2[row] })
        .collect();
    let bs1_positive = positive(bs1, "BS1")?;
    let conflicts: Vec<bool> = (0..rows)
        .map(|row| pm2_after[row] > 0 && bs1_positive[row])
        .collect();
    let as_int = |flags: &[bool]| Column::Int(flags.iter().map(|flag| i64::from(*flag)).collect());
    let audit = vec![
        (MATRIX_AUDIT_COLUMNS[0], as_int(disease_incidence_bs1)),
        (MATRIX_AUDIT_COLUMNS[1], as_int(gene_pathogenic_af_bs1)),
        (
            MATRIX_AUDIT_COLUMNS[2],
            as_int(gene_pathogenic_af_blocked_by_pm2),
        ),
        (MATRIX_AUDIT_COLUMNS[3], as_int(&backdown)),
        (MATRIX_AUDIT_COLUMNS[4], as_int(&conflicts)),
    ];
    Ok((pm2_after, audit))
}

/// `".".join(anno_table.split(".")[:-1]) + ".acmg.tsv"`: the whole path text is split, so a
/// dot in a folder name counts too, and a name without a dot gives `.acmg.tsv`.
pub(crate) fn matrix_path(anno_table: &str) -> String {
    let parts: Vec<&str> = anno_table.split('.').collect();
    format!("{}.acmg.tsv", parts[..parts.len() - 1].join("."))
}

/// Writes a criterion function's table columns in its order (`df[name] = values`).
fn apply_columns(table: &mut Table, output: &StepOutput) -> Result<()> {
    for (name, column) in &output.columns {
        if column.len() != table.rows {
            return Err(invalid(format!(
                "the column {name} has {} values for {} rows",
                column.len(),
                table.rows
            )));
        }
        table.set_column(name, column.clone());
    }
    Ok(())
}

fn criterion(output: &StepOutput, name: &str) -> Result<Column> {
    output
        .criterion(name)
        .cloned()
        .ok_or_else(|| invalid(format!("the criterion function returned no {name}")))
}

fn passed_on(output: &StepOutput, name: &str) -> Result<Column> {
    output
        .passed_on(name)
        .cloned()
        .ok_or_else(|| invalid(format!("the criterion function passed on no {name}")))
}

/// `np.array([0] * len(anno_df))`.
fn zeros(rows: usize) -> Column {
    Column::Int(vec![0; rows])
}

// ------------------------------------------------------------------------------ the step

/// The assembly PM5's gain-of-function lookup gives the curated allele matcher: the
/// configuration's `assembly`, else `hg38` (the PM5 index is built from GRCh38 ClinVar).
fn pm5_assembly(config: Option<&str>) -> String {
    let text = config
        .filter(|path| !path.is_empty())
        .and_then(|path| std::fs::read_to_string(path).ok());
    if let Some(text) = text
        && let Ok(Parsed::Mapping(document)) = parse_config(&text)
        && let Some(ConfigValue::Scalar(Scalar::Str(assembly))) = document.get("assembly")
        && !assembly.trim().is_empty()
    {
        return assembly.trim().to_owned();
    }
    "hg38".to_owned()
}

/// The family's gene ranking for the phenotype gene bonus: the configuration's
/// `phenotype_gene_ranking`, a `<sample>.gene_ranked.tsv` of `hpo-gene-ranking rank-genes`
/// for the proband's HPO terms. A Rust-only revision with no Python option: without the
/// key, or with an empty or null value, the step ranks as the Python script does. A path
/// that is not a file is refused, so a requested bonus is never left out quietly.
fn phenotype_gene_ranking(config: Option<&str>) -> Result<Option<String>> {
    let text = config
        .filter(|path| !path.is_empty())
        .and_then(|path| std::fs::read_to_string(path).ok());
    let Some(text) = text else {
        return Ok(None);
    };
    let Ok(Parsed::Mapping(document)) = parse_config(&text) else {
        return Ok(None);
    };
    let path = match document.get("phenotype_gene_ranking") {
        None | Some(ConfigValue::Scalar(Scalar::Null)) => return Ok(None),
        Some(ConfigValue::Scalar(Scalar::Str(path))) => path.trim(),
        Some(_) => return Err(invalid("phenotype_gene_ranking: expected a path")),
    };
    if path.is_empty() || path == "null" {
        return Ok(None);
    }
    if !Path::new(path).is_file() {
        return Err(invalid(format!(
            "phenotype_gene_ranking: {path} is not a file"
        )));
    }
    Ok(Some(path.to_owned()))
}

/// Rust only: the cross-callset settings a task writes into the step's configuration
/// (user, 1 December 2026): `clingen_targets` (the table of `priva clingen-map targets`:
/// ClinGen's transcript, change and verdict per curated variant), `partner_tables` (other
/// callsets' partner tables, joined by commas), `partner_table_out` (where the step writes
/// its own partners before BP2 and PM3) and `partner_only` (stop after writing them).
#[derive(Debug, Default)]
struct CrossCallset {
    clingen_targets: Option<String>,
    partner_tables: Vec<String>,
    partner_table_out: Option<String>,
    partner_only: bool,
}

fn cross_callset(config: Option<&str>) -> Result<CrossCallset> {
    let text = config
        .filter(|path| !path.is_empty())
        .and_then(|path| std::fs::read_to_string(path).ok());
    let Some(text) = text else {
        return Ok(CrossCallset::default());
    };
    let Ok(Parsed::Mapping(document)) = parse_config(&text) else {
        return Ok(CrossCallset::default());
    };
    let value = |key: &str| -> Result<Option<String>> {
        match document.get(key) {
            None | Some(ConfigValue::Scalar(Scalar::Null)) => Ok(None),
            Some(ConfigValue::Scalar(Scalar::Str(text))) => {
                let text = text.trim();
                Ok((!text.is_empty() && text != "null").then(|| text.to_owned()))
            }
            Some(ConfigValue::Scalar(Scalar::Bool(flag))) => Ok(Some(flag.to_string())),
            Some(_) => Err(invalid(format!("{key}: expected a text value"))),
        }
    };
    let file = |key: &str, path: String| -> Result<String> {
        if Path::new(&path).is_file() {
            Ok(path)
        } else {
            Err(invalid(format!("{key}: {path} is not a file")))
        }
    };
    let clingen_targets = match value("clingen_targets")? {
        Some(path) => Some(file("clingen_targets", path)?),
        None => None,
    };
    let partner_tables = match value("partner_tables")? {
        Some(paths) => paths
            .split(',')
            .map(str::trim)
            .filter(|path| !path.is_empty())
            .map(|path| file("partner_tables", path.to_owned()))
            .collect::<Result<Vec<_>>>()?,
        None => Vec::new(),
    };
    let partner_only = matches!(value("partner_only")?.as_deref(), Some("true" | "True"));
    let partner_table_out = value("partner_table_out")?;
    if partner_only && partner_table_out.is_none() {
        return Err(invalid("partner_only needs partner_table_out"));
    }
    Ok(CrossCallset {
        clingen_targets,
        partner_tables,
        partner_table_out,
        partner_only,
    })
}

/// The ClinGen rows of the table (user, 1 December 2026): with `clingen_targets`, the row
/// of ClinGen's transcript; with the ClinGen map alone (codes, no transcript), the gene's
/// canonical row.
fn find_clingen_rows(
    table: &Table,
    args: &StepArguments,
    cross: &CrossCallset,
) -> Result<HashMap<usize, ClingenRow>> {
    if let Some(path) = &cross.clingen_targets {
        let targets = read_clingen_targets(Path::new(path))?;
        let lookup = |id: &str| targets.get(id).cloned();
        return clingen_rows(table, &lookup);
    }
    let path = args
        .clingen_map_pkl
        .as_deref()
        .filter(|path| !path.is_empty() && Path::new(path).exists());
    let Some(path) = path else {
        return Err(Box::new(AcmgError::new(
            "FileNotFoundError",
            format!(
                "ClinGen override is enabled but the evidence map is missing: {}. Build it \
                 with scripts/prepare_clingen_map.py, or pass apply_clingen_override=False to \
                 benchmark PriVA against ClinGen-curated variants.",
                match args.clingen_map_pkl.as_deref() {
                    Some(text) => format!("'{text}'"),
                    None => "None".to_owned(),
                }
            ),
        )));
    };
    let cache = ClingenCache::open(path)?;
    let lookup = |id: &str| {
        cache.get(id).flatten().map(|codes| ClingenTarget {
            codes: codes.to_owned(),
            ..Default::default()
        })
    };
    clingen_rows(table, &lookup)
}

/// A family criterion of the ClinGen rows: the stronger of ClinGen's strength and the
/// family's (user, 1 December 2026: "Take the larger"; never the sum).
fn stronger_with_clingen(
    column: Column,
    name: &str,
    rows: &HashMap<usize, ClingenRow>,
) -> Result<Column> {
    if rows.is_empty() {
        return Ok(column);
    }
    let mut values = strengths(&column, name)?;
    for (row, clingen) in rows {
        values[*row] = values[*row].max(clingen.strength(name)?);
    }
    Ok(Column::Int(values))
}

/// The criteria text of a ClinGen row: ClinGen's codes, with BP2 or PM3 written at the
/// family's strength where the family's is the stronger.
fn clingen_summary(clingen: &ClingenRow, family: &[(&str, i64)]) -> Result<String> {
    let mut entries: Vec<String> = clingen.summary.split(';').map(str::to_owned).collect();
    for &(name, strength) in family {
        if strength <= clingen.strength(name)? {
            continue;
        }
        entries.retain(|entry| entry.split('_').next() != Some(name));
        if let Some(label) = create_criteria_summary(&[(name, strength)], None)
            .map_err(|error| invalid(format!("{}: {}", error.0, error.1)))?
        {
            entries.push(label);
        }
    }
    Ok(entries.join(";"))
}

/// The resolver handed to `annotate_exact_nonlof_variants` when no row has a symbol, where
/// Python builds no hub and the function returns before matching.
struct NoSymbols;

impl SymbolResolver for NoSymbols {
    fn resolve_symbol(&self, _gene_symbol: Cell<'_>) -> Result<String> {
        Err(invalid("no HGNC resolver: the table has no gene symbol"))
    }

    fn try_resolve_symbol(&self, gene_symbol: Cell<'_>) -> String {
        clean(Some(gene_symbol))
    }
}

/// `ACMG_criteria_assign(...)` with the parsed command line, in the script's order; the
/// final table, which is also written over the input.
pub(crate) fn run_step(args: &StepArguments, cutoffs: &Cutoffs) -> Result<Table> {
    // Read before the criteria so that a wrong path stops the step at once.
    let phenotype_gene_ranking = phenotype_gene_ranking(args.config.as_deref())?;
    let read = read_table(Path::new(&args.anno_table))?;
    let kept = pandas_polars::drop_duplicates_first(&read, None)?;
    // PVS1 reads its LoF gate by pandas index label, which drop_duplicates() leaves gapped.
    let row_labels: Option<Vec<i64>> =
        (kept.len() != read.rows).then(|| kept.iter().map(|row| *row as i64).collect());
    let mut table = if kept.len() == read.rows {
        read
    } else {
        // Column by column, so the table is not held twice.
        read.into_rows(&kept)
    };
    eprintln!(
        "INFO: {} rows after drop_duplicates() of {}",
        table.rows, args.anno_table
    );
    vep_consq_interpret(&mut table, args.threads)?;

    let am_scores = read_table(Path::new(&args.am_score_table))?;
    // The proband is looked up for its ValueError; PVS1 no longer reads its genotype column.
    let ped = match args.ped_table.as_deref() {
        Some(path) if !path.is_empty() => {
            let ped = read_ped(path)?;
            proband(&ped, args.fam_name.as_deref())?;
            Some(ped)
        }
        _ => None,
    };
    let family = match (&ped, args.fam_name.as_deref()) {
        (Some(ped), Some(fam_name)) => Some((ped, fam_name)),
        _ => None,
    };

    let am_score_dict = am_score_dict(&am_scores)?;
    let transcript_to_gene = transcript_to_gene_map(&table)?;
    let gene_scores = gene_to_am_score_map(&transcript_to_gene, &am_score_dict);
    // Both ClinVar dictionaries, for the table's transcripts (`Feature.astype(str)`).
    let transcripts = table_transcripts(&table)?;
    let known = ClinvarKnownVariants::load(
        &args.clinvar_aa_dict_pkl,
        &args.clinvar_splice_dict_pkl,
        Some(&transcripts),
    )?;
    let pathogenic_genes =
        summarize_clinvar_gene_pathogenicity(&transcript_gene_map(&table)?, &known);
    let gene_avg = gene_avg_am_score(&table, &gene_scores)?;
    table.set_column("Gene_avg_AM_score", gene_avg);
    let variant_ids = variant_id(&table)?;
    table.set_column("variant_id", variant_ids);
    // `annotate_exact_nonlof_variants` builds `GeneMechanismHub(mechanism_json=...,
    // use_hgnc_package=False)` (which reads the HGNC table) only when a row has a symbol.
    let needs_hub = table.column_index("SYMBOL").is_some_and(|index| {
        (0..table.rows).any(|row| !clean(Some(table.cell(index, row))).is_empty())
    });
    let mut hub = if needs_hub {
        Some(GeneMechanismHub::new(HubPaths::default())?)
    } else {
        None
    };
    let resolver: &dyn SymbolResolver = match &hub {
        Some(hub) => hub,
        None => &NoSymbols,
    };
    annotate_exact_nonlof_variants(&mut table, None, &args.gene_nonlof_mechanism_json, resolver)?;

    // The script maps the file into memory and unpickles it; a `.gz` name maps the
    // compressed bytes, which fail to unpickle (refused here).
    let intolerant_domains = IntolerantDomains::load(&args.intolerant_domains_pkl)?;

    // `annotate_gene_mechanism_categories(anno_df, condition_cache=..., symbol_col="SYMBOL",
    // use_hgnc_package=False)`: the other hub files are the repository's.
    table = annotate_gene_mechanism_categories(
        table,
        HubPaths {
            condition_cache: args.hpo_condition_mechanism_json.clone(),
            ..HubPaths::default()
        },
        "SYMBOL",
        "var_plausible_patho_mechs",
    )?;
    table.column("variant_effect")?;

    // ClinGen first (user, 1 December 2026): the one row of each curated variant whose
    // criteria ClinGen's replace, found before any criterion is assigned.
    let cross = cross_callset(args.config.as_deref())?;
    if cross.partner_table_out.is_some() && args.no_family_segregation {
        return Err(invalid(
            "the mosaic callset has no BP2 and PM3, so it writes no partner table",
        ));
    }
    let clingen = if args.ignore_clingen_override {
        HashMap::new()
    } else {
        find_clingen_rows(&table, args, &cross)?
    };
    eprintln!("INFO: {} rows take ClinGen's criteria", clingen.len());

    let pvs1_output = pvs1_criteria(
        &table,
        &Pvs1Arguments {
            clinvar_patho_exon_af_stat: &args.clinvar_patho_exon_af_stat,
            interpro_entry_map_pkl: &args.interpro_entry_map_pkl,
            clinvar_pathogenic_genes: &pathogenic_genes,
            gene_dosage_sensitivity: Some(&args.gene_dosage_sensitivity),
            nonlof_mechanism_json: Some(&args.gene_nonlof_mechanism_json),
            intolerant_domains: &intolerant_domains,
            tranx_exon_domain_map_pkl: Some(&args.tranx_exon_domain_map_pkl),
            cds_fasta_path: args.cds_fasta_path.as_deref(),
            row_labels: row_labels.as_deref(),
        },
    )?;
    apply_columns(&mut table, &pvs1_output)?;
    let pvs1 = criterion(&pvs1_output, "PVS1")?;
    let pvs1_values = int_values(&pvs1, "pvs1_criteria")?;
    let locate_intol_domains = passed_on(&pvs1_output, "locate_intol_domains")?;
    table.set_column("span_functional_domains", locate_intol_domains.clone());
    let locate_intol_domains = bool_values(&locate_intol_domains, "locate_intol_domains")?;

    let ps3_bs3 = ps3_bs3_criteria(&table, args.mavedb_metadata_tsv.as_deref())?;
    apply_columns(&mut table, &ps3_bs3)?;
    let clinvar_patho = bool_values(&passed_on(&ps3_bs3, "clinvar_patho")?, "clinvar_patho")?;
    let clinvar_benign = bool_values(&passed_on(&ps3_bs3, "clinvar_benign")?, "clinvar_benign")?;

    // PS1 is Python's; PM5 follows the owner's Rust-only rules over the PM5 index, with gain of
    // function from the non-LoF mechanism cache through the hub's HGNC resolver.
    let pm5_index_path = args.clinvar_pm5_index.as_deref().ok_or_else(|| {
        invalid(
            "refused: PM5's rules need --clinvar_pm5_index (built by priva acmg-step \
             acmg_ps1_pm5_known_variant build_pm5_index from the VEP-annotated ClinVar VCF)",
        )
    })?;
    let pm5_index = Pm5Index::read(pm5_index_path, &transcripts)?;
    if hub.is_none() {
        hub = Some(GeneMechanismHub::new(HubPaths::default())?);
    }
    let mut gain_of_function = CuratedGainOfFunction::new(
        &args.gene_nonlof_mechanism_json,
        hub.as_ref().expect("built above"),
        &pm5_assembly(args.config.as_deref()),
    );
    let ps1_pm5 = ps1_pm5_criteria(
        &table,
        &known,
        &pm5_index,
        &mut gain_of_function,
        &clinvar_patho,
        &pvs1_values,
        args.threads,
        cutoffs.known_pathogenic_comparison,
    )?;
    drop(gain_of_function);
    drop((pm5_index, known, hub));
    apply_columns(&mut table, &ps1_pm5)?;

    let (ps2, pm6) = match family {
        Some((ped, fam_name)) => {
            let output = ps2_pm6_criteria(&table, ped, fam_name)?;
            (criterion(&output, "PS2")?, criterion(&output, "PM6")?)
        }
        None => {
            eprintln!("WARNING: No ped_table provided, skip the PS2 and PM6 criteria");
            (zeros(table.rows), zeros(table.rows))
        }
    };

    let truncation_lost_functional_domain = bool_values(
        &passed_on(&pvs1_output, "truncation_lost_functional_domain")?,
        "truncation_lost_functional_domain",
    )?;
    let pm1 = pm1_criteria(
        &table,
        &pvs1_values,
        &locate_intol_domains,
        &truncation_lost_functional_domain,
        &args.pm1_regions_pkl,
    )?;
    let loc_intol_domain = bool_values(&passed_on(&pm1, "loc_intol_domain")?, "loc_intol_domain")?;

    let pm4_bp3 = pm4_bp3_criteria(
        &table,
        &pvs1_values,
        &args.repeat_region_file,
        &loc_intol_domain,
    )?;
    apply_columns(&mut table, &pm4_bp3)?;

    let clinvar_gene_stat = ClinvarGeneCache::open(&args.clinvar_gene_stat_pkl)?;
    let pp2_bp1 = pp2_bp1_criteria(
        &table,
        &clinvar_gene_stat,
        &args.am_intol_domains_tsv,
        &PValues::Scipy,
    )?;
    drop(clinvar_gene_stat);

    // The PP3 SpliceAI score is on SpliceAI2's scale; SpliceAI v1 scores keep Python's PP3.
    let pp3_bp4 = pp3_bp4_criteria(
        &table,
        Some(&pvs1_values),
        cutoffs.no_splicing_impact,
        (*cutoffs == SPLICEAI2).then_some(SPLICEAI2_PP3_SCORE),
    )?;
    let pp5_bp6 = pp5_bp6_criteria(&table, &clinvar_patho, &clinvar_benign)?;

    let ba1 = ba1_criteria(&table)?;
    apply_columns(&mut table, &ba1)?;
    let pm2_output = pm2_criteria(
        &table,
        &args.clinvar_patho_af_stat,
        &args.clinvar_patho_exon_af_stat,
        args.gnomad_extreme_rare_threshold,
    )?;
    apply_columns(&mut table, &pm2_output)?;
    let pm2_before = int_values(&criterion(&pm2_output, "PM2")?, "pm2_criteria")?;
    let bs1_output = bs1_criteria(&table, args.expected_incidence, Some(&pm2_before))?;
    apply_columns(&mut table, &bs1_output)?;
    let bs1 = criterion(&bs1_output, "BS1")?;
    let component =
        |name: &str| -> Result<Vec<bool>> { bool_values(&passed_on(&bs1_output, name)?, name) };
    let (pm2_values, audit) = frequency_audit(
        &pm2_before,
        &bs1,
        &component("disease_incidence_bs1")?,
        &component("gene_pathogenic_af_bs1")?,
        &component("gene_pathogenic_af_blocked_by_pm2")?,
    )?;
    for (name, column) in &audit {
        table.set_column(name, column.clone());
    }
    let pm2 = Column::Int(pm2_values.clone());

    let bs2 = bs2_criteria(&table, &pm2_values)?;
    apply_columns(&mut table, &bs2)?;
    let pp1 = pp1_criteria(&table, &args.pp1_vcf, &args.pp1_ped)?;
    let bs4 = match family {
        Some((ped, fam_name)) => criterion(&bs4_criteria(&table, ped, fam_name)?, "BS4")?,
        None => {
            eprintln!("WARNING: No ped_table provided, skip the BS4 criteria");
            zeros(table.rows)
        }
    };
    let bp5 = match args.alt_disease_vcf.as_deref() {
        Some(vcf) if !vcf.is_empty() => {
            // Python's process pool size; `vep_consq_interpret` has refused fewer than one.
            let processes = usize::try_from(args.threads).map_err(|_| invalid("threads"))?;
            let output = bp5_criteria(&table, vcf, processes)?;
            apply_columns(&mut table, &output)?;
            criterion(&output, "BP5")?
        }
        _ => zeros(table.rows),
    };
    let bp7 = bp7_criteria(&table)?;
    let ps1 = criterion(&ps1_pm5, "PS1")?;
    let ps3 = criterion(&ps3_bs3, "PS3")?;

    // The mosaic callset: no criterion read from the family's genotypes (user decision,
    // 30 November 2026). The other criteria and the classification are unchanged.
    let rows = table.rows;
    let segregation = |column: Column| {
        if args.no_family_segregation {
            zeros(rows)
        } else {
            column
        }
    };
    if args.no_family_segregation {
        eprintln!(
            "INFO: --no_family_segregation: PS2, PM6, PP1, PM3, BP2 and BS4 are not given, and the ranking does not read the patients' copies"
        );
    }
    // Every criterion but BP2 and PM3; the ClinGen rows take ClinGen's strengths.
    let mut criteria: Vec<(&str, Column)> = vec![
        ("PVS1", pvs1),
        ("PS1", ps1),
        ("PS2", segregation(ps2)),
        ("PS3", ps3),
        ("PS4", zeros(rows)),
        ("PM1", criterion(&pm1, "PM1")?),
        ("PM2", pm2),
        ("PM4", criterion(&pm4_bp3, "PM4")?),
        ("PM5", criterion(&ps1_pm5, "PM5")?),
        ("PM6", segregation(pm6)),
        ("PP1", segregation(criterion(&pp1, "PP1")?)),
        ("PP2", criterion(&pp2_bp1, "PP2")?),
        ("PP3", criterion(&pp3_bp4, "PP3")?),
        ("PP4", zeros(rows)),
        ("PP5", criterion(&pp5_bp6, "PP5")?),
        ("BA1", criterion(&ba1, "BA1")?),
        ("BS1", bs1),
        ("BS2", criterion(&bs2, "BS2")?),
        ("BS3", criterion(&ps3_bs3, "BS3")?),
        ("BS4", segregation(bs4)),
        ("BP1", criterion(&pp2_bp1, "BP1")?),
        ("BP3", criterion(&pm4_bp3, "BP3")?),
        ("BP4", criterion(&pp3_bp4, "BP4")?),
        ("BP5", bp5),
        ("BP6", criterion(&pp5_bp6, "BP6")?),
        ("BP7", criterion(&bp7, "BP7")?),
    ];
    for (name, column) in criteria.iter_mut() {
        let own = std::mem::replace(column, Column::Int(Vec::new()));
        *column = with_clingen(own, name, &clingen)?;
    }
    let assigned = |name: &str| -> Result<Column> {
        criteria
            .iter()
            .find(|(criterion, _)| *criterion == name)
            .map(|(_, column)| column.clone())
            .ok_or_else(|| invalid(format!("criterion {name} not assigned")))
    };
    let (pvs1, ps1, ps3, pm2) = (
        assigned("PVS1")?,
        assigned("PS1")?,
        assigned("PS3")?,
        assigned("PM2")?,
    );

    // The partners of BP2 and PM3 (user, 1 December 2026): PVS1, PS1 or PS3 at strong or
    // above; a ClinGen row by ClinGen's verdict. Written before BP2 and PM3, so that the
    // other callset's step can read them.
    let (partner, basis) = partner_basis(
        &strengths(&pvs1, "PVS1")?,
        &strengths(&ps1, "PS1")?,
        &strengths(&ps3, "PS3")?,
        &clingen,
    )?;
    if let Some(path) = &cross.partner_table_out {
        let written = write_partner_table(
            Path::new(path),
            &table,
            ped.as_ref(),
            args.fam_name.as_deref(),
            "small_variant",
            &partner,
            &basis,
        )?;
        eprintln!("INFO: partner table written to {path}: {written} rows");
        if cross.partner_only {
            eprintln!("INFO: partner_only: the step stops before BP2 and PM3");
            return Ok(table);
        }
    }
    let partners = read_partner_tables(&cross.partner_tables, args.fam_name.as_deref())?;
    if !cross.partner_tables.is_empty() {
        eprintln!(
            "INFO: {} partners of other callsets from {} partner tables",
            partners.len(),
            cross.partner_tables.len()
        );
    }
    let (bp2, pm3) = match family {
        Some((ped, _)) => {
            let output = bp2_pm3_criteria_across(
                &table,
                ped,
                &pm2,
                &pvs1,
                &ps1,
                &ps3,
                &variant_condition_masks,
                Some(&partner),
                &partners,
            )?;
            apply_columns(&mut table, &output)?;
            (criterion(&output, "BP2")?, criterion(&output, "PM3")?)
        }
        None => {
            eprintln!("WARNING: No ped_table provided, skip the BP2 and PM3 criteria");
            (zeros(table.rows), zeros(table.rows))
        }
    };
    let bp2 = stronger_with_clingen(segregation(bp2), "BP2", &clingen)?;
    let pm3 = stronger_with_clingen(segregation(pm3), "PM3", &clingen)?;
    let family_strengths = (strengths(&bp2, "BP2")?, strengths(&pm3, "PM3")?);
    criteria.push(("PM3", pm3));
    criteria.push(("BP2", bp2));
    // ClinGen's criteria are in the ClinGen rows already: no override here any more.
    let mut matrix = summarize_acmg_criteria(&mut table, &criteria, None, false)?;
    drop(criteria);
    let mut verdicts: Vec<Option<String>> = vec![None; rows];
    if !clingen.is_empty() {
        let summary = table.column("ACMG_criteria")?;
        let mut texts: Vec<Option<String>> = (0..rows)
            .map(|row| match summary.cell(row) {
                Cell::Text(text) => Some(text.to_owned()),
                _ => None,
            })
            .collect();
        for (row, curated) in &clingen {
            texts[*row] = Some(clingen_summary(
                curated,
                &[
                    ("BP2", family_strengths.0[*row]),
                    ("PM3", family_strengths.1[*row]),
                ],
            )?);
            verdicts[*row] = Some(
                curated
                    .assertion
                    .clone()
                    .unwrap_or_else(|| "ClinGen codes".to_owned()),
            );
        }
        table.set_column("ACMG_criteria", Column::Text(texts.into()));
    }
    // Which rows took ClinGen's criteria, with ClinGen's verdict.
    table.set_column("clingen_verdict", Column::Text(verdicts.into()));
    for name in MATRIX_AUDIT_COLUMNS {
        let column = table.column(name)?.clone();
        matrix.set_column(name, column);
    }
    let output_matrix = matrix_path(&args.anno_table);
    write_table(Path::new(&output_matrix), &matrix)?;
    eprintln!("INFO: criteria matrix written to {output_matrix}");

    let (scores, classes) = posterior_columns(&matrix)?;
    drop(matrix);
    table.set_column("ACMG_quant_score", scores);
    table.set_column("ACMG_class", classes);

    let options = RankingOptions {
        pext_tissues: &args.pext_tissues,
        pext_low_expression_cutoff: args.pext_low_expression_cutoff,
        pext_penalty_floor: args.pext_penalty_floor,
        pext_penalty_shape: args.pext_penalty_shape,
        relevant_gene_list: args.relevant_gene_list.as_deref(),
        dispensable_gene_list: args.dispensable_gene_list.as_deref(),
        phenotype_gene_ranking: phenotype_gene_ranking.as_deref(),
        keep_listed_genes: true,
        // The cutoff is on SpliceAI2's scale; SpliceAI v1 scores keep Python's rows.
        spliceai_keep_score: (*cutoffs == SPLICEAI2).then_some(SPLICEAI2_KEEP_SCORE),
        ignore_patient_copies: args.no_family_segregation,
        // PriVA's scope: a protein change, splice or 5' UTR effect, or a high SpliceAI
        // score (user decision, 30 November 2026).
        in_scope_only: true,
    };
    let ranked = sort_and_rank_variants(table, ped.as_ref(), args.fam_name.as_deref(), &options)?;
    write_table(Path::new(&args.anno_table), &ranked)?;
    eprintln!("INFO: annotated table written to {}", args.anno_table);
    Ok(ranked)
}

/// The step's exit for an error: Python's uncaught exception ends with status 1.
fn fail(error: impl std::fmt::Display) -> ! {
    eprintln!("priva acmg-assign: {error}");
    std::process::exit(1)
}

/// `priva acmg-assign`: the converted `acmg_criteria_assign.py` command line.
pub(crate) fn dispatch(args: &[String]) -> Result<()> {
    let parsed = match parse_arguments(args) {
        Ok(parsed) => parsed,
        Err(ArgumentError::Help) => {
            println!("{}", usage());
            return Ok(());
        }
        Err(ArgumentError::Usage(message)) => {
            eprintln!("{}", usage());
            eprintln!("priva acmg-assign: error: {message}");
            std::process::exit(2);
        }
        Err(ArgumentError::Refused(message)) => fail(message),
    };
    // `cutoffs_for_config(args.config)` is an argument of the call, so it runs first.
    let cutoffs = match cutoffs_for_config(parsed.config.as_deref().map(Path::new)) {
        Ok(cutoffs) => cutoffs,
        Err(failure) => fail(format!("SpliceAI cutoffs: {failure:?}")),
    };
    match run_step(&parsed, &cutoffs) {
        Ok(_) => Ok(()),
        Err(error) => fail(error),
    }
}

// ------------------------------------------------------------------------------ harness

fn text_option<'a>(options: &'a Json, name: &str) -> Result<&'a str> {
    options
        .get(name)
        .and_then(Json::as_str)
        .ok_or_else(|| invalid(format!("options need the text {name:?}")))
}

fn argv_option(options: &Json) -> Result<Vec<String>> {
    match options.get("argv") {
        Some(Json::Array(items)) => items
            .iter()
            .map(|item| {
                item.as_str()
                    .map(str::to_owned)
                    .ok_or_else(|| invalid("argv holds texts"))
            })
            .collect(),
        _ => Err(invalid("options need \"argv\": [...]")),
    }
}

fn one_row(names: Vec<String>, values: Vec<ObjectValue>) -> Table {
    Table {
        names,
        columns: values
            .into_iter()
            .map(|value| Column::Object(vec![value]))
            .collect(),
        rows: 1,
    }
}

/// `vars(parser.parse_args(argv))` as a one-row frame (the option names, in the parser's
/// order), or `__error` = `usage` / `help` where argparse exits.
fn parsed_frame(argv: &[String]) -> Result<Table> {
    let parsed = match parse_arguments(argv) {
        Ok(parsed) => parsed,
        Err(ArgumentError::Help) => {
            return Ok(one_row(
                vec!["__error".into()],
                vec![ObjectValue::Text("help".into())],
            ));
        }
        Err(ArgumentError::Usage(_)) => {
            return Ok(one_row(
                vec!["__error".into()],
                vec![ObjectValue::Text("usage".into())],
            ));
        }
        Err(ArgumentError::Refused(message)) => return Err(invalid(message)),
    };
    let text = |value: &Option<String>| match value {
        Some(text) => ObjectValue::Text(text.clone()),
        None => ObjectValue::None,
    };
    let given = |value: &str| ObjectValue::Text(value.to_owned());
    let values: Vec<(&str, ObjectValue)> = vec![
        ("anno_table", given(&parsed.anno_table)),
        ("am_score_table", given(&parsed.am_score_table)),
        ("ped_table", text(&parsed.ped_table)),
        ("fam_name", text(&parsed.fam_name)),
        (
            "clinvar_patho_af_stat",
            given(&parsed.clinvar_patho_af_stat),
        ),
        (
            "clinvar_patho_exon_af_stat",
            given(&parsed.clinvar_patho_exon_af_stat),
        ),
        ("clinvar_aa_dict_pkl", given(&parsed.clinvar_aa_dict_pkl)),
        (
            "clinvar_splice_dict_pkl",
            given(&parsed.clinvar_splice_dict_pkl),
        ),
        (
            "interpro_entry_map_pkl",
            given(&parsed.interpro_entry_map_pkl),
        ),
        (
            "intolerant_domains_pkl",
            given(&parsed.intolerant_domains_pkl),
        ),
        (
            "gene_dosage_sensitivity",
            given(&parsed.gene_dosage_sensitivity),
        ),
        ("am_intol_domains_tsv", given(&parsed.am_intol_domains_tsv)),
        ("pm1_regions_pkl", given(&parsed.pm1_regions_pkl)),
        (
            "clinvar_gene_stat_pkl",
            given(&parsed.clinvar_gene_stat_pkl),
        ),
        (
            "tranx_exon_domain_map_pkl",
            given(&parsed.tranx_exon_domain_map_pkl),
        ),
        ("am_score_vcf", text(&parsed.am_score_vcf)),
        ("alt_disease_vcf", text(&parsed.alt_disease_vcf)),
        ("clingen_map_pkl", text(&parsed.clingen_map_pkl)),
        (
            "ignore_clingen_override",
            ObjectValue::Bool(parsed.ignore_clingen_override),
        ),
        ("mavedb_metadata_tsv", text(&parsed.mavedb_metadata_tsv)),
        ("pp1_vcf", given(&parsed.pp1_vcf)),
        ("pp1_ped", given(&parsed.pp1_ped)),
        ("cds_fasta_path", text(&parsed.cds_fasta_path)),
        ("pext_tissues", given(&parsed.pext_tissues)),
        (
            "pext_low_expression_cutoff",
            ObjectValue::Float(parsed.pext_low_expression_cutoff),
        ),
        (
            "pext_penalty_floor",
            ObjectValue::Float(parsed.pext_penalty_floor),
        ),
        (
            "pext_penalty_shape",
            ObjectValue::Float(parsed.pext_penalty_shape),
        ),
        ("repeat_region_file", given(&parsed.repeat_region_file)),
        (
            "gnomAD_extreme_rare_threshold",
            ObjectValue::Float(parsed.gnomad_extreme_rare_threshold),
        ),
        (
            "expected_incidence",
            ObjectValue::Float(parsed.expected_incidence),
        ),
        ("relevant_gene_list", text(&parsed.relevant_gene_list)),
        ("dispensable_gene_list", text(&parsed.dispensable_gene_list)),
        (
            "hpo_condition_mechanism_json",
            given(&parsed.hpo_condition_mechanism_json),
        ),
        (
            "gene_nonlof_mechanism_json",
            given(&parsed.gene_nonlof_mechanism_json),
        ),
        ("threads", ObjectValue::Int(parsed.threads)),
        ("config", text(&parsed.config)),
        ("ranking_binary", text(&parsed.ranking_binary)),
        ("clinvar_pm5_index", text(&parsed.clinvar_pm5_index)),
        (
            "no_family_segregation",
            ObjectValue::Bool(parsed.no_family_segregation),
        ),
    ];
    let (names, values) = values
        .into_iter()
        .map(|(name, value)| (name.to_owned(), value))
        .unzip();
    Ok(one_row(names, values))
}

/// `priva acmg-step acmg_criteria_assign <function>`:
///
/// - `parse_args`, option `argv`: `vars(args)` as one row (defaults that point into `data/`
///   are the data folder's), or `__error`;
/// - `read_ped`, option `ped_table`: the pedigree frame; `proband`, options `ped_table` and
///   `fam_name` (text or null): a frame of `proband`;
/// - `gene_avg_am_score`, option `am_score_table`, on the input table: a frame of
///   `Gene_avg_AM_score`;
/// - `variant_id`, on the input table: a frame of `variant_id`;
/// - `frequency_audit`, on a frame of `PM2`, `BS1`, `disease_incidence_bs1`,
///   `gene_pathogenic_af_bs1`, `gene_pathogenic_af_blocked_by_pm2`: a frame of `PM2` after the
///   back-down and the five audit columns;
/// - `ACMG_criteria_assign`, option `argv`: the whole step; the result is the final table (also
///   written over `--anno_table`, with the matrix beside it).
pub(crate) fn run_harness(function: &str, call: &HarnessCall) -> Result<Table> {
    let options = &call.options;
    let single = |name: &str, column: Column| Table {
        names: vec![name.to_owned()],
        rows: column.len(),
        columns: vec![column],
    };
    match function {
        "parse_args" => parsed_frame(&argv_option(options)?),
        "read_ped" => read_ped(text_option(options, "ped_table")?),
        "proband" => {
            let ped = read_ped(text_option(options, "ped_table")?)?;
            let fam_name = options.get("fam_name").and_then(Json::as_str);
            Ok(single(
                "proband",
                Column::Text(vec![Some(proband(&ped, fam_name)?)].into()),
            ))
        }
        "gene_avg_am_score" => {
            let am_scores = read_table(Path::new(text_option(options, "am_score_table")?))?;
            let dict = am_score_dict(&am_scores)?;
            let pairs = transcript_to_gene_map(&call.table)?;
            let map = gene_to_am_score_map(&pairs, &dict);
            Ok(single(
                "Gene_avg_AM_score",
                gene_avg_am_score(&call.table, &map)?,
            ))
        }
        "variant_id" => Ok(single("variant_id", variant_id(&call.table)?)),
        "frequency_audit" => {
            let table = &call.table;
            let flags = |name: &str| bool_values(table.column(name)?, name);
            let (pm2, audit) = frequency_audit(
                &int_values(table.column("PM2")?, "PM2")?,
                table.column("BS1")?,
                &flags("disease_incidence_bs1")?,
                &flags("gene_pathogenic_af_bs1")?,
                &flags("gene_pathogenic_af_blocked_by_pm2")?,
            )?;
            let mut out = single("PM2", Column::Int(pm2));
            for (name, column) in audit {
                out.set_column(name, column);
            }
            Ok(out)
        }
        "ACMG_criteria_assign" => {
            let argv = argv_option(options)?;
            let parsed = match parse_arguments(&argv) {
                Ok(parsed) => parsed,
                Err(error) => return Err(invalid(format!("the command line fails: {error:?}"))),
            };
            let cutoffs = cutoffs_for_config(parsed.config.as_deref().map(Path::new))
                .map_err(|failure| invalid(format!("SpliceAI cutoffs: {failure:?}")))?;
            run_step(&parsed, &cutoffs)
        }
        _ => Err(not_converted("acmg_criteria_assign", function)),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn strings(items: &[&str]) -> Vec<String> {
        items.iter().map(|item| (*item).to_owned()).collect()
    }

    fn required_args() -> Vec<String> {
        let mut args = Vec::new();
        for (name, _, required) in OPTIONS {
            if required {
                args.push(format!("--{name}"));
                args.push(format!("{name}.value"));
            }
        }
        args
    }

    #[test]
    fn the_command_line_follows_argparse() {
        let parsed = parse_arguments(&required_args()).unwrap();
        assert_eq!(parsed.anno_table, "anno_table.value");
        assert_eq!(parsed.threads, 10);
        assert_eq!(parsed.gnomad_extreme_rare_threshold, 0.0001);
        assert!(!parsed.ignore_clingen_override);
        assert!(!parsed.no_family_segregation);
        assert_eq!(parsed.ped_table, None);
        assert_eq!(parsed.pp1_vcf, "");
        let mut args = required_args();
        args.extend(strings(&[
            "--ignore",
            "--threads",
            " +4 ",
            "--expected_incidence=1e-5",
            "--pp1_vcf",
            "fam.vcf.gz",
            "--pp1_ped",
            "fam.ped",
            "--ranking_binary",
            "priva",
            "--no_family_segregation",
        ]));
        let parsed = parse_arguments(&args).unwrap();
        assert!(parsed.no_family_segregation);
        assert!(parsed.ignore_clingen_override);
        assert_eq!(parsed.threads, 4);
        assert_eq!(parsed.expected_incidence, 1e-5);
        assert_eq!(parsed.pp1_vcf, "fam.vcf.gz");
        assert_eq!(parsed.ranking_binary.as_deref(), Some("priva"));
        // Every occurrence is converted, also one a later occurrence replaces.
        let mut args = required_args();
        args.extend(strings(&["--threads", "x", "--threads", "4"]));
        assert!(matches!(
            parse_arguments(&args),
            Err(ArgumentError::Usage(_))
        ));
        let mut args = required_args();
        args.extend(strings(&[
            "--gnomAD_extreme_rare_threshold",
            "--threads",
            "4",
        ]));
        assert!(matches!(
            parse_arguments(&args),
            Err(ArgumentError::Usage(_))
        ));
        let mut args = required_args();
        args.extend(strings(&["--threads", "４"]));
        assert!(matches!(
            parse_arguments(&args),
            Err(ArgumentError::Refused(_))
        ));
        assert_eq!(
            parse_arguments(&strings(&["--anno_table", "a"])),
            Err(ArgumentError::Usage(
                "the following arguments are required: --am_score_table, \
                 --clinvar_patho_af_stat, --clinvar_patho_exon_af_stat, --clinvar_aa_dict_pkl, \
                 --clinvar_splice_dict_pkl, --interpro_entry_map_pkl, --intolerant_domains_pkl, \
                 --gene_dosage_sensitivity, --am_intol_domains_tsv, --pm1_regions_pkl, \
                 --clinvar_gene_stat_pkl, --tranx_exon_domain_map_pkl, --repeat_region_file"
                    .to_owned()
            ))
        );
        assert_eq!(parse_arguments(&strings(&["-h"])), Err(ArgumentError::Help));
    }

    #[test]
    fn the_matrix_path_splits_the_whole_path_text() {
        assert_eq!(matrix_path("/a/b/fam.tsv"), "/a/b/fam.acmg.tsv");
        assert_eq!(matrix_path("/a.b/fam"), "/a.acmg.tsv");
        assert_eq!(matrix_path("fam"), ".acmg.tsv");
        assert_eq!(matrix_path("fam.x.tsv"), "fam.x.acmg.tsv");
    }

    #[test]
    fn the_frequency_audit_backs_pm2_down() {
        let (pm2, audit) = frequency_audit(
            &[2, 1, 0, 2],
            &Column::Int(vec![1, 0, 1, 1]),
            &[true, false, true, false],
            &[false, true, false, false],
            &[false, false, true, false],
        )
        .unwrap();
        assert_eq!(pm2, vec![0, 1, 0, 2]);
        assert_eq!(audit[3].1, Column::Int(vec![1, 0, 0, 0]));
        assert_eq!(audit[4].1, Column::Int(vec![0, 0, 0, 1]));
    }

    #[test]
    fn the_am_scores_map_through_transcripts_to_genes() {
        let text = |values: &[Option<&str>]| {
            Column::Text(
                values
                    .iter()
                    .map(|value| value.map(str::to_owned))
                    .collect(),
            )
        };
        let table = Table {
            names: vec!["Feature".into(), "Gene".into()],
            columns: vec![
                text(&[Some("T1"), Some("T2"), Some("T1"), None, Some("T3")]),
                text(&[Some("G1"), Some("G2"), Some("G9"), Some("G3"), None]),
            ],
            rows: 5,
        };
        let pairs = transcript_to_gene_map(&table).unwrap();
        assert_eq!(pairs[0], (Some("T1".into()), Some("G9".into())));
        assert_eq!(pairs.len(), 4);
        let am = HashMap::from([("T1".to_owned(), 0.5), ("T3".to_owned(), 0.25)]);
        let map = gene_to_am_score_map(&pairs, &am);
        let Column::Float(values) = gene_avg_am_score(&table, &map).unwrap() else {
            panic!("a float column");
        };
        // G1 lost T1 to G9; the NaN gene finds T3's score through the NaN key.
        assert!(values[0].is_nan());
        assert!(values[1].is_nan());
        assert_eq!(values[2], 0.5);
        assert!(values[3].is_nan());
        assert_eq!(values[4], 0.25);
    }
}
