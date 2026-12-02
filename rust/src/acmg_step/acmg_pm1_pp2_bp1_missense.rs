//! `scripts/acmg_pm1_pp2_bp1_missense.py` (307 lines): PM1, PP2 and BP1.
//!
//! `pm1_criteria` is `PM1_criteria` with `locate_pm1_region`; `pp2_bp1_criteria` is
//! `PP2_BP1_criteria` with `analyze_bp1_pp2`. The per-gene PP2 test calls SciPy's
//! `chi2_contingency` (Yates-corrected) or `fisher_exact(alternative="greater")` on a 2x2 table
//! of counts; those are `stats::chi2_contingency_2x2` and `stats::fisher_exact_greater` (thread
//! T5). The p-value source is a parameter (`PValues`), so the comparison harness can hand in the
//! p-values SciPy gives until `stats` lands; the step uses `PValues::Scipy`.
//!
//! Python runs the genes in a process pool (`imap_unordered`) and keys the results by each
//! entry's `ensembl_id`; two genes whose entries name one `ensembl_id` with different results
//! would make the outcome depend on completion order, and are refused.
use super::acmg_pp3_bp4_bp7_insilico::harness_options;
use super::acmg_pp3_bp4_bp7_insilico::pandas_masks::{
    Mask, numeric_column, python_str_filled, strengths, text_contains, text_values,
};
use super::stats;
use super::types::{HarnessCall, StepOutput, not_converted};
use crate::cache_convert::clinvar_gene_stat::{ClinvarGeneCache, GeneRef};
use crate::cache_convert::pm1_regions::Pm1RegionCache;
use crate::cli::{Result, invalid};
use crate::pandas_table::{Cell, Column, Table, read_table};
use std::collections::HashMap;
use std::path::Path;

/// The protein position `locate_pm1_region` reads from `Protein_position`: the digits before
/// the first `/`, or `None` (no position).
fn protein_position(cell: Option<Cell<'_>>) -> Result<Option<i64>> {
    let text = match cell {
        // `row.get('Protein_position', '')` of an absent column, or a falsy value.
        None | Some(Cell::Missing) | Some(Cell::Bool(_)) | Some(Cell::Float(_)) => return Ok(None),
        Some(Cell::Int(0)) => return Ok(None),
        Some(Cell::Int(number)) => number.to_string(),
        Some(Cell::Text(text)) => text.to_owned(),
    };
    let position = text.split('/').next().unwrap_or("");
    if position.is_empty()
        || position
            .bytes()
            .any(|byte| byte.is_ascii() && !byte.is_ascii_digit())
    {
        return Ok(None);
    }
    if !position.is_ascii() {
        return Err(invalid(format!(
            "Protein_position {text:?}: str.isdigit() and int() of non-ASCII digits are not reproduced"
        )));
    }
    position
        .parse::<i64>()
        .map(Some)
        .map_err(|_| invalid(format!("Protein_position {text:?} is beyond 64 bits")))
}

/// `locate_pm1_region(row, hcseeker_hotspots, rmc_constrained)`: `(in_hcseeker, in_rmc)`.
fn locate_pm1_region(
    feature: Option<Cell<'_>>,
    protein: Option<Cell<'_>>,
    regions: &Pm1RegionCache,
) -> Result<(bool, bool)> {
    let Some(position) = protein_position(protein)? else {
        return Ok((false, false));
    };
    // `row.get('Feature', '')`; no non-text value can match the archive's text keys.
    let transcript = match feature {
        None => "",
        Some(Cell::Text(text)) => text,
        _ => return Ok((false, false)),
    };
    Ok((
        regions.contains_hcseeker(transcript, position),
        regions.contains_rmc(transcript, position),
    ))
}

/// `PM1_criteria(df, pvs1_criteria, loc_intol_domain, clinvar_patho, pm1_regions_pkl)`: PM1
/// (strength 2), and `loc_intol_domain` passed on unchanged (PM4/BP3 reads it).
///
/// Rust only (user decision of 2 December 2026): a frameshift or stop-gained variant also gets
/// PM1 when `truncation_lost_functional_domain` (from PVS1) says it loses a well-established
/// functional domain, under the same PVS1 gate (PVS1 below moderate). Python dropped PM1 for
/// truncating variants on 16 August 2026.
pub(crate) fn pm1_criteria(
    table: &Table,
    pvs1_criteria: &[i64],
    loc_intol_domain: &[bool],
    truncation_lost_functional_domain: &[bool],
    pm1_regions_pkl: &str,
) -> Result<StepOutput> {
    let rows = table.rows;
    if pvs1_criteria.len() != rows
        || loc_intol_domain.len() != rows
        || truncation_lost_functional_domain.len() != rows
    {
        return Err(invalid(
            "pvs1_criteria and loc_intol_domain must cover every row",
        ));
    }
    let missense = text_contains(table, "Consequence", None, &["missense_variant"])?.remove(0);
    // `missense_damaging` only reaches the log, but its columns are read (and can raise) here.
    text_values(table, "am_class", Some(""))?;
    numeric_column(table, "PrimateAI")?;
    let am_pathogenicity = numeric_column(table, "am_pathogenicity")?;
    let primateai = numeric_column(table, "PrimateAI")?;
    let am_says_benign = text_contains(table, "am_class", Some(""), &["benign"])?
        .remove(0)
        .or(&Mask::Plain(
            am_pathogenicity
                .iter()
                .map(|value| *value < 0.564)
                .collect(),
        ));
    let primateai_not_damaging =
        Mask::Plain(primateai.iter().map(|value| !(*value >= 0.8)).collect());
    let missense_benign = am_says_benign.and(&primateai_not_damaging);

    let regions = Pm1RegionCache::open(pm1_regions_pkl)?;
    let feature = table.column_index("Feature");
    let protein = table.column_index("Protein_position");
    let mut hcseeker_hit = Vec::with_capacity(rows);
    let mut rmc_hit = Vec::with_capacity(rows);
    for row in 0..rows {
        let (in_hcseeker, in_rmc) = locate_pm1_region(
            feature.map(|index| table.columns[index].cell(row)),
            protein.map(|index| table.columns[index].cell(row)),
            &regions,
        )?;
        hcseeker_hit.push(in_hcseeker);
        rmc_hit.push(in_rmc);
    }

    // `df["Consequence"].fillna("").astype(str)` then two literal searches.
    let consequence_text = python_str_filled(table.column("Consequence")?, "Consequence", "")?;
    let indels = Mask::Plain(
        consequence_text
            .iter()
            .map(|text| text.contains("inframe_deletion") || text.contains("inframe_insertion"))
            .collect(),
    );
    let eligible = missense.and(&missense_benign.invert()?).or(&indels);
    let pm1 = Mask::Plain(hcseeker_hit)
        .and(&eligible)
        .or(&Mask::Plain(rmc_hit).and(&eligible))
        .or(&Mask::Plain(loc_intol_domain.to_vec()).and(&eligible))
        .or(&Mask::Plain(truncation_lost_functional_domain.to_vec()))
        .and(&Mask::Plain(
            pvs1_criteria.iter().map(|value| *value < 2).collect(),
        ));
    Ok(StepOutput {
        criteria: vec![("PM1", Column::Int(strengths(&pm1, 2)?))],
        passed_on: vec![(
            "loc_intol_domain".to_owned(),
            Column::Bool(loc_intol_domain.to_vec()),
        )],
        ..StepOutput::default()
    })
}

/// Which SciPy test `analyze_bp1_pp2` runs on its 2x2 table.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Pp2Test {
    ChiSquare,
    Fisher,
}

/// Where the PP2 p-values come from: SciPy's functions in `stats` (the step), or p-values
/// supplied by the comparison harness, keyed by the test and the table.
pub(crate) enum PValues {
    Scipy,
    Supplied(HashMap<(bool, [i64; 4]), f64>),
}

impl PValues {
    fn pvalue(&self, test: Pp2Test, table: [[i64; 2]; 2]) -> Result<f64> {
        match self {
            PValues::Scipy => Ok(match test {
                Pp2Test::ChiSquare => stats::chi2_contingency_2x2(table).1,
                Pp2Test::Fisher => stats::fisher_exact_greater(table).1,
            }),
            PValues::Supplied(values) => {
                let key = (
                    test == Pp2Test::ChiSquare,
                    [table[0][0], table[0][1], table[1][0], table[1][1]],
                );
                values.get(&key).copied().ok_or_else(|| {
                    invalid(format!("no p-value supplied for {test:?} on {table:?}"))
                })
            }
        }
    }
}

/// `len(left & union(any_of))` on sorted pooled variant IDs from the same archive.
fn intersection_count(left: &[rkyv::Archived<u32>], any_of: &[&[rkyv::Archived<u32>]]) -> usize {
    left.iter()
        .filter(|item| {
            any_of.iter().any(|set| {
                set.binary_search_by_key(&item.to_native(), |value| value.to_native())
                    .is_ok()
            })
        })
        .count()
}

fn difference_count(left: &[rkyv::Archived<u32>], right: &[rkyv::Archived<u32>]) -> usize {
    left.len() - intersection_count(left, &[right])
}

/// `analyze_bp1_pp2(gene_stat_dict)`: `(ensembl_id, (pp2_granted, bp1_granted))`; the
/// The typed schema guarantees a text `ensembl_id`; absent lookup keys are handled by callers.
pub(crate) fn analyze_bp1_pp2(
    stat: &GeneRef<'_>,
    pvalues: &PValues,
) -> Result<(Option<String>, (bool, bool))> {
    let gene = Some(stat.ensembl_id.to_owned());
    let patho = stat.sets.clinvar_pathogenic.as_slice();
    let total_patho = patho.len();
    if total_patho == 0 {
        return Ok((gene, (false, false)));
    }
    let large = stat.sets.large_aachange.as_slice();
    let nmd = stat.sets.putative_nmd_variants.as_slice();
    let patho_large_aa_nmd = intersection_count(patho, &[large, nmd]);
    let bp1_granted = patho_large_aa_nmd as f64 / total_patho as f64 >= 0.7;

    let small = stat.sets.small_aachange.as_slice();
    let patho_small = intersection_count(patho, &[small]) as i64;
    let patho_large = intersection_count(patho, &[large]) as i64;
    let non_patho_small = difference_count(small, patho) as i64;
    let non_patho_large = difference_count(large, patho) as i64;
    let table = [
        [patho_small, patho_large],
        [non_patho_small, non_patho_large],
    ];
    let total_count = patho_small + patho_large + non_patho_small + non_patho_large;
    let min_cell = patho_small
        .min(patho_large)
        .min(non_patho_small)
        .min(non_patho_large);
    let pp2_fraction = patho_small as f64 / total_patho as f64;
    let pp2_granted = if total_count >= 5
        && table.iter().all(|row| row[0] + row[1] > 0)
        && (0..2).all(|column| table[0][column] + table[1][column] > 0)
    {
        let test = if total_count >= 20 && min_cell >= 5 {
            Pp2Test::ChiSquare
        } else {
            Pp2Test::Fisher
        };
        let pvalue = pvalues.pvalue(test, table)?;
        // `min(pvalue, 0.99999)` keeps a NaN p-value.
        let pvalue = if 0.99999 < pvalue { 0.99999 } else { pvalue };
        pvalue > 0.05 && pp2_fraction >= 0.4
    } else {
        pp2_fraction >= 0.5
    };
    Ok((gene, (pp2_granted, bp1_granted)))
}

/// The table's genes in `df['Gene'].dropna().unique()` order, as dict keys (text only: no
/// other kind of value can match the text keys of the statistics and of the results).
fn gene_results(
    table: &Table,
    clinvar_stats: &ClinvarGeneCache,
    pvalues: &PValues,
) -> Result<HashMap<String, (bool, bool)>> {
    let genes = table.column("Gene")?;
    let mut results: HashMap<String, (bool, bool)> = HashMap::new();
    let mut seen = std::collections::HashSet::new();
    for row in 0..table.rows {
        let Cell::Text(gene) = genes.cell(row) else {
            continue;
        };
        if !seen.insert(gene) {
            continue;
        }
        let stat = clinvar_stats.get(gene);
        let (key, result) = match stat {
            Some(stat) => analyze_bp1_pp2(&stat, pvalues)?,
            None => (Some(gene.to_owned()), (false, false)),
        };
        let Some(key) = key else {
            continue;
        };
        if let Some(previous) = results.insert(key.clone(), result)
            && previous != result
        {
            return Err(invalid(format!(
                "two genes' ClinVar statistics name ensembl_id {key} with different PP2/BP1 \
                 results; Python keeps whichever finishes last"
            )));
        }
    }
    Ok(results)
}

/// `PP2_BP1_criteria(df, clinvar_stats_dict, am_intol_domains_tsv)`: PP2 and BP1 (strength 1).
pub(crate) fn pp2_bp1_criteria(
    table: &Table,
    clinvar_stats: &ClinvarGeneCache,
    am_intol_domains_tsv: &str,
    pvalues: &PValues,
) -> Result<StepOutput> {
    let results = gene_results(table, clinvar_stats, pvalues)?;
    let genes = table.column("Gene")?;
    let gene_result = |row: usize| match genes.cell(row) {
        Cell::Text(gene) => results.get(gene).copied().unwrap_or((false, false)),
        _ => (false, false),
    };
    let gene_pp2 = Mask::Plain((0..table.rows).map(|row| gene_result(row).0).collect());
    let gene_bp1 = Mask::Plain((0..table.rows).map(|row| gene_result(row).1).collect());
    // `str.contains('missense_variant', na=False)`.
    let is_missense = text_contains(table, "Consequence", None, &["missense_variant"])?
        .remove(0)
        .fillna(false);
    let pp2 = gene_pp2.and(&is_missense);
    let bp1 = gene_bp1.and(&is_missense);

    let domains = read_table(Path::new(am_intol_domains_tsv))?;
    let domain_texts = text_values(&domains, "domain", None)?;
    let tolerant = domains.column("is_more_tolerant")?;
    if matches!(
        tolerant,
        Column::Object(_) | Column::NullableBool(_) | Column::NullableInt(_)
    ) {
        return Err(invalid(
            "is_more_tolerant is a mixed or nullable column; .any() is not reproduced there",
        ));
    }
    // `groupby(Ensembl_Gene_ID)` then `is_more_tolerant.any()` per gene (missing values skipped).
    let mut any_tolerant: HashMap<String, bool> = HashMap::new();
    for (row, domain) in domain_texts.iter().enumerate() {
        let Some(domain) = domain else {
            continue;
        };
        let gene = domain.split(':').next().unwrap_or("").to_owned();
        let truthy = match tolerant.cell(row) {
            Cell::Missing => false,
            Cell::Bool(flag) => flag,
            Cell::Int(number) => number != 0,
            Cell::Float(number) => number != 0.0,
            Cell::Text(text) => !text.is_empty(),
        };
        *any_tolerant.entry(gene).or_insert(false) |= truthy;
    }
    let pp2_am = Mask::Plain(
        (0..table.rows)
            .map(|row| match genes.cell(row) {
                Cell::Text(gene) => any_tolerant.get(gene).is_some_and(|tolerant| !tolerant),
                _ => false,
            })
            .collect(),
    );
    let gene_am = numeric_column(table, "Gene_avg_AM_score")?;
    let pp2_gene_am = Mask::Plain(
        gene_am
            .iter()
            .map(|value| if value.is_nan() { 0.0 } else { *value } > 0.564)
            .collect(),
    );
    let pp2 = pp2.or(&pp2_am).or(&pp2_gene_am).and(&is_missense);
    Ok(StepOutput {
        criteria: vec![
            ("PP2", Column::Int(strengths(&pp2, 1)?)),
            ("BP1", Column::Int(strengths(&bp1, 1)?)),
        ],
        ..StepOutput::default()
    })
}

/// The harness's `pvalues` option: `[[test, a, b, c, d, p_bits], ...]` with `test` "chi_square"
/// or "fisher" and the p-value as the hex text of its 64 bits.
fn supplied_pvalues(options: &crate::json_text::Json) -> Result<PValues> {
    use crate::json_text::Json;
    let Some(Json::Array(entries)) = options.get("pvalues") else {
        return Ok(PValues::Scipy);
    };
    let mut values = HashMap::new();
    for entry in entries {
        let Json::Array(items) = entry else {
            return Err(invalid("each p-value entry is a list"));
        };
        let (Some(Json::Str(test)), Some(Json::Str(bits))) = (items.first(), items.get(5)) else {
            return Err(invalid("a p-value entry is [test, a, b, c, d, p bits]"));
        };
        let mut cells = [0i64; 4];
        for (position, cell) in cells.iter_mut().enumerate() {
            let Some(Json::Int(number)) = items.get(position + 1) else {
                return Err(invalid("table cells must be integers"));
            };
            *cell = i64::try_from(*number).map_err(|_| invalid("table cell beyond 64 bits"))?;
        }
        let pvalue = f64::from_bits(
            u64::from_str_radix(bits, 16).map_err(|_| invalid("p-value bits must be hex"))?,
        );
        values.insert((test == "chi_square", cells), pvalue);
    }
    Ok(PValues::Supplied(values))
}

/// `priva acmg-step acmg_pm1_pp2_bp1_missense <function>`:
///
/// - `PM1_criteria`, options `pvs1_criteria` (ints), `loc_intol_domain` (booleans),
///   `pm1_regions_pkl`: a frame of `PM1` and `loc_intol_domain`;
/// - `PP2_BP1_criteria`, options `clinvar_gene_stat_pkl`, `am_intol_domains_tsv`, `pvalues`
///   (optional): a frame of `PP2`, `BP1`;
/// - `analyze_bp1_pp2`, options `clinvar_gene_stat_pkl`, `pvalues`: for each text of the input
///   column `Gene`, `analyze_bp1_pp2(stats.get(gene, {"ensembl_id": gene}))` as columns
///   `ensembl_id`, `pp2`, `bp1`.
pub(crate) fn run_harness(function: &str, call: &HarnessCall) -> Result<Table> {
    let table = &call.table;
    let options = &call.options;
    match function {
        "PM1_criteria" => {
            let pvs1 = harness_options::int_list(options, "pvs1_criteria")?
                .ok_or_else(|| invalid("option pvs1_criteria is required"))?;
            let loc = harness_options::bool_list(options, "loc_intol_domain")?
                .ok_or_else(|| invalid("option loc_intol_domain is required"))?;
            let path = harness_options::required_text(options, "pm1_regions_pkl")?;
            // Rust only; without the option no truncating variant gets PM1, as in Python.
            let lost = harness_options::bool_list(options, "truncation_lost_functional_domain")?
                .unwrap_or_else(|| vec![false; table.rows]);
            let output = pm1_criteria(table, &pvs1, &loc, &lost, path)?;
            let mut columns: Vec<(String, Column)> = output
                .criteria
                .iter()
                .map(|(name, values)| ((*name).to_owned(), values.clone()))
                .collect();
            columns.extend(output.passed_on.iter().cloned());
            Ok(harness_options::frame(columns, table.rows))
        }
        "PP2_BP1_criteria" => {
            let stats = ClinvarGeneCache::open(harness_options::required_text(
                options,
                "clinvar_gene_stat_pkl",
            )?)?;
            let tsv = harness_options::required_text(options, "am_intol_domains_tsv")?;
            let output = pp2_bp1_criteria(table, &stats, tsv, &supplied_pvalues(options)?)?;
            Ok(harness_options::criteria_frame(&output, table.rows))
        }
        "analyze_bp1_pp2" => {
            let stats = ClinvarGeneCache::open(harness_options::required_text(
                options,
                "clinvar_gene_stat_pkl",
            )?)?;
            let pvalues = supplied_pvalues(options)?;
            let genes = table.column("Gene")?;
            let mut ids = Vec::new();
            let mut pp2 = Vec::new();
            let mut bp1 = Vec::new();
            for row in 0..table.rows {
                let Cell::Text(gene) = genes.cell(row) else {
                    return Err(invalid("analyze_bp1_pp2 cases name text genes"));
                };
                let stat = stats.get(gene);
                let (id, (granted_pp2, granted_bp1)) = match stat {
                    Some(stat) => analyze_bp1_pp2(&stat, &pvalues)?,
                    None => (Some(gene.to_owned()), (false, false)),
                };
                ids.push(id);
                pp2.push(granted_pp2);
                bp1.push(granted_bp1);
            }
            Ok(harness_options::frame(
                vec![
                    ("ensembl_id".into(), Column::Text(ids.into())),
                    ("pp2".into(), Column::Bool(pp2)),
                    ("bp1".into(), Column::Bool(bp1)),
                ],
                table.rows,
            ))
        }
        _ => Err(not_converted("acmg_pm1_pp2_bp1_missense", function)),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn protein_positions_follow_python_isdigit() {
        assert_eq!(
            protein_position(Some(Cell::Text("12/300"))).unwrap(),
            Some(12)
        );
        assert_eq!(protein_position(Some(Cell::Text("007"))).unwrap(), Some(7));
        assert_eq!(
            protein_position(Some(Cell::Text("12-14/300"))).unwrap(),
            None
        );
        assert_eq!(protein_position(Some(Cell::Text("?-5/300"))).unwrap(), None);
        assert_eq!(protein_position(Some(Cell::Text("-"))).unwrap(), None);
        assert_eq!(protein_position(Some(Cell::Int(5))).unwrap(), Some(5));
        assert_eq!(protein_position(Some(Cell::Int(0))).unwrap(), None);
        assert_eq!(protein_position(Some(Cell::Float(5.0))).unwrap(), None);
        assert_eq!(protein_position(None).unwrap(), None);
        assert!(protein_position(Some(Cell::Text("\u{0661}2"))).is_err());
    }

    fn gene_cache() -> ClinvarGeneCache {
        use crate::cache_convert::clinvar_gene_stat::{ClinvarGeneStat, Gene, SCHEMA, VariantSets};
        let root = ClinvarGeneStat {
            provenance: vec![],
            variants: vec!["a".into(), "b".into()],
            genes: vec!["G".into()],
            entries: vec![Gene {
                ensembl_id: "G".into(),
                gene_symbol: "G".into(),
                domains: vec![],
                transcripts: vec![],
                sets: VariantSets {
                    clinvar_variants: vec![0, 1],
                    clinvar_pathogenic: vec![0, 1],
                    clinvar_not_pathogenic: vec![],
                    putative_nmd_variants: vec![],
                    small_aachange: vec![1],
                    large_aachange: vec![0],
                    no_aachange: vec![],
                },
            }],
        };
        let path =
            std::env::temp_dir().join(format!("priva_pp2_native_{}.rkyv", std::process::id()));
        crate::rust_cache::write_cache(
            &path,
            SCHEMA,
            &rkyv::to_bytes::<rkyv::rancor::Error>(&root).unwrap(),
        )
        .unwrap();
        ClinvarGeneCache::open(path.to_str().unwrap()).unwrap()
    }

    #[test]
    fn pp2_fraction_branch_needs_no_statistics() {
        let cache = gene_cache();
        // 2 pathogenic: 1 small, 1 large; under five counted, so the fraction decides PP2.
        let result =
            analyze_bp1_pp2(&cache.get("G").unwrap(), &PValues::Supplied(HashMap::new())).unwrap();
        assert_eq!(result, (Some("G".to_owned()), (true, false)));
    }

    #[test]
    fn pm1_mmap_lookup_keeps_position_parsing_and_nontext_missingness() {
        use crate::cache_convert::pm1_regions::{PM1_REGIONS_PKL, Pm1Regions, TranscriptResidues};
        let root = Pm1Regions {
            provenance: vec![],
            das_intolerant_domains: vec![],
            metadata: vec![],
            hcseeker_hotspots: vec![TranscriptResidues {
                transcript: "ENST1".into(),
                residues: vec![7],
            }],
            rmc_constrained: vec![TranscriptResidues {
                transcript: "ENST2".into(),
                residues: vec![9],
            }],
        };
        let path =
            std::env::temp_dir().join(format!("priva_pm1_native_{}.rkyv", std::process::id()));
        crate::rust_cache::write_cache(
            &path,
            PM1_REGIONS_PKL,
            &rkyv::to_bytes::<rkyv::rancor::Error>(&root).unwrap(),
        )
        .unwrap();
        let cache = Pm1RegionCache::open(path.to_str().unwrap()).unwrap();
        assert_eq!(
            locate_pm1_region(Some(Cell::Text("ENST1")), Some(Cell::Text("7/100")), &cache)
                .unwrap(),
            (true, false)
        );
        assert_eq!(
            locate_pm1_region(Some(Cell::Text("ENST2")), Some(Cell::Int(9)), &cache).unwrap(),
            (false, true)
        );
        assert_eq!(
            locate_pm1_region(Some(Cell::Text("ENST1")), Some(Cell::Float(7.0)), &cache).unwrap(),
            (false, false)
        );
        assert_eq!(
            locate_pm1_region(Some(Cell::Missing), Some(Cell::Int(7)), &cache).unwrap(),
            (false, false)
        );
        assert_eq!(
            locate_pm1_region(Some(Cell::Int(1)), Some(Cell::Int(7)), &cache).unwrap(),
            (false, false)
        );
    }

    #[test]
    fn pm1_scores_truncations_that_lose_a_functional_domain_without_pvs1() {
        use crate::cache_convert::pm1_regions::{PM1_REGIONS_PKL, Pm1Regions};
        let root = Pm1Regions {
            provenance: vec![],
            das_intolerant_domains: vec![],
            metadata: vec![],
            hcseeker_hotspots: vec![],
            rmc_constrained: vec![],
        };
        let path =
            std::env::temp_dir().join(format!("priva_pm1_truncation_{}.rkyv", std::process::id()));
        crate::rust_cache::write_cache(
            &path,
            PM1_REGIONS_PKL,
            &rkyv::to_bytes::<rkyv::rancor::Error>(&root).unwrap(),
        )
        .unwrap();
        let text = |values: &[&str]| {
            Column::Text(
                values
                    .iter()
                    .map(|value| Some((*value).to_owned()))
                    .collect(),
            )
        };
        // Rows: a frameshift losing a functional domain; one losing none; a stop gained losing
        // one but with PVS1 very strong; a damaging missense in an intolerant domain.
        let table = Table {
            names: [
                "Consequence",
                "am_class",
                "PrimateAI",
                "am_pathogenicity",
                "Feature",
                "Protein_position",
            ]
            .iter()
            .map(|name| (*name).to_owned())
            .collect(),
            columns: vec![
                text(&[
                    "frameshift_variant",
                    "frameshift_variant",
                    "stop_gained",
                    "missense_variant",
                ]),
                text(&["", "", "", "likely_pathogenic"]),
                Column::Float(vec![f64::NAN, f64::NAN, f64::NAN, 0.9]),
                Column::Float(vec![f64::NAN, f64::NAN, f64::NAN, 0.9]),
                text(&["ENST1"; 4]),
                text(&["96/178"; 4]),
            ],
            rows: 4,
        };
        let output = pm1_criteria(
            &table,
            &[0, 0, 4, 0],
            &[false, false, false, true],
            &[true, false, true, false],
            path.to_str().unwrap(),
        )
        .unwrap();
        assert_eq!(
            output.criterion("PM1"),
            Some(&Column::Int(vec![2, 0, 0, 2]))
        );
        std::fs::remove_file(path).unwrap();
    }
}
