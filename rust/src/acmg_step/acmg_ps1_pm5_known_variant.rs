//! `scripts/acmg_ps1_pm5_known_variant.py` (288 lines): PS1 and PM5 from the ClinVar amino-acid and
//! splice dictionaries.
//!
//! `ps1_pm5_criteria` is `PS1_PM5_criteria`, `check_splice_pathogenic` the per-row splice
//! fallback. PS1 is Python's. PM5 follows the owner's rules of 30 October 2026, which apply to
//! Rust only (`acmg_pm5_residue_rules`), so it differs from Python's PM5 on purpose. The two ClinVar caches are read once by `ClinvarKnownVariants::load` (the step
//! loads them once and shares them with `summarize_clinvar_gene_pathogenicity` of PVS1).
//!
//! The checked, mapped archives supply typed values directly to the facts the
//! criteria ask of them, for the transcripts of the table only: PS1/PM5 look a transcript up by
//! the table's `Feature`, and the gene summary only counts transcripts the table maps to a gene.
//! Every amino-acid entry retains its original ASCII check. Archive shapes and
//! pooled-text indexes are checked when each map opens; pickle inputs are refused.
use super::acmg_pm5_residue_rules::{
    ChangeKind, CuratedGainOfFunction, GainOfFunction, ListedGainOfFunction, Pm5Entry, Pm5Index,
    ProteinChange, build_pm5_index, pm5_rule, protein_change,
};
use super::acmg_pp3_bp4_bp7_insilico::harness_options;
use super::acmg_pp3_bp4_bp7_insilico::pandas_masks::{high_confidence_review, python_str};
use super::gene_mechanism_resources::harness_resolver;
#[cfg(test)]
use super::pickle_dict_stream::{Item, TextDict, visit_top_level_dict};
use super::types::{AcmgError, HarnessCall, StepOutput, not_converted};
use crate::cache_convert::clinvar_splice_stat::typed::{
    Cache as SpliceCache, Record as TypedSpliceRecord,
};
use crate::cache_convert::clinvar_splice_stat::{ArchivedSpliceRecord, ClinvarSpliceCache};
use crate::cache_convert::{ArchivedAaTranscript, ClinvarAaCache};
use crate::cli::{Result, invalid};
use crate::pandas_table::{Cell, Column, ObjectValue, Table};
use crate::python_text::{parse_float, python_strip};
use crate::splicing_var_analysis::parse_hgvsc_splice_position;
use std::collections::{HashMap, HashSet};
use std::rc::Rc;

/// The default `high_confidence_status` of PS1_PM5_criteria and
/// summarize_clinvar_gene_pathogenicity: ClinVar review statuses and their stars.
pub(crate) fn review_stars(status: &str) -> i64 {
    match status {
        "practice_guideline" => 4,
        "reviewed_by_expert_panel" => 3,
        "criteria_provided,_multiple_submitters,_no_conflicts" => 2,
        _ => 0,
    }
}

/// `qualifies(clnsig, revstat)` of summarize_clinvar_gene_pathogenicity: CLNSIG split on
/// `, / | ;` holds `pathogenic` or `likely_pathogenic` (case and white space aside), and the
/// review status has two stars or more. The texts are ASCII (checked when decoding).
pub(crate) fn gene_level_pathogenic(clnsig: &str, revstat: &str) -> bool {
    let tokens = clnsig
        .split([',', '/', '|', ';'])
        .map(|token| python_strip(token));
    let listed = tokens.filter(|token| !token.is_empty()).any(|token| {
        token.eq_ignore_ascii_case("pathogenic") || token.eq_ignore_ascii_case("likely_pathogenic")
    });
    listed && review_stars(revstat) >= 2
}

/// What PS1, PM5 and the gene summary need of one transcript of the amino-acid dict.
#[derive(Debug, Default, PartialEq, Eq)]
struct AminoAcidTranscript {
    /// Some entry passes the gene summary's test.
    gene_level_pathogenic: bool,
    /// The protein position keys (`p in clinvar_aa_dict[f]`).
    positions: HashSet<Rc<str>>,
    /// `(position, HGVSp)` of high-confidence pathogenic entries (`ps1_set`).
    same_change: HashSet<(Rc<str>, Rc<str>)>,
}

/// One record of the splice dict, as check_splice_pathogenic reads it.
#[derive(Clone, Debug, PartialEq, Eq)]
struct SpliceRecord {
    chrom: Rc<str>,
    pos: i64,
    /// `abs(len(ref) - len(alt))`, at least 1 (lengths in code points).
    length_change: Option<i64>,
    hgvsc: Option<Rc<str>>,
    exon: Option<Rc<str>>,
    intron: Option<Rc<str>>,
    clinvar_sig: Rc<str>,
    /// `splice_ai.get(name)` for DS_AG, DS_AL, DS_DG, DS_DL (`None`: absent).
    delta_scores: [Option<Rc<str>>; 4],
}

#[derive(Debug, Default, PartialEq, Eq)]
struct SpliceTranscript {
    gene_level_pathogenic: bool,
    records: Vec<SpliceRecord>,
}

/// The two ClinVar dictionaries, decoded for the transcripts of one table.
#[derive(Debug, Default)]
pub(crate) struct ClinvarKnownVariants {
    /// `len(clinvar_aa_dict)` and `len(clinvar_splice_dict)` (for the logs).
    pub(crate) amino_acid_transcripts: usize,
    pub(crate) splice_transcripts: usize,
    amino_acid: HashMap<String, AminoAcidTranscript>,
    splice: HashMap<String, SpliceTranscript>,
}

const DELTA_SCORE_NAMES: [&str; 4] = [
    "SpliceAI_pred_DS_AG",
    "SpliceAI_pred_DS_AL",
    "SpliceAI_pred_DS_DG",
    "SpliceAI_pred_DS_DL",
];

fn odd_shape(file: &str, transcript: &str, what: &str) -> Box<dyn std::error::Error> {
    invalid(format!(
        "{file}: transcript {transcript}: {what}; the ClinVar dictionaries are read for the \
         installed shape only"
    ))
}

#[cfg(test)]
fn text_list(item: Option<&Item>) -> Option<Vec<Rc<str>>> {
    match item? {
        Item::List(items) => items
            .borrow()
            .iter()
            .map(|item| item.as_str().cloned())
            .collect(),
        _ => None,
    }
}

#[cfg(test)]
fn dict_of(item: &Item) -> Option<std::cell::Ref<'_, TextDict>> {
    match item {
        Item::Dict(dict) => Some(dict.borrow()),
        _ => None,
    }
}

impl ClinvarKnownVariants {
    /// Opens the checked amino-acid and splice archives, keeping the
    /// transcripts in `transcripts` (the table's `Feature` values as `astype(str)` gives them),
    /// or every transcript for `None`.
    pub(crate) fn load(
        clinvar_aa_dict_pkl: &str,
        clinvar_splice_dict_pkl: &str,
        transcripts: Option<&HashSet<String>>,
    ) -> Result<ClinvarKnownVariants> {
        let wanted = |transcript: &str| transcripts.is_none_or(|kept| kept.contains(transcript));
        let mut known = ClinvarKnownVariants::default();
        // Every amino-acid entry is decoded: PS1_PM5_criteria reads them all.
        let amino_acid = ClinvarAaCache::open(clinvar_aa_dict_pkl)?;
        known.amino_acid_transcripts = amino_acid.len();
        for transcript in amino_acid.keys() {
            let transcript = transcript.as_str();
            let keep = wanted(transcript);
            let decoded = decode_archived_amino_acid_transcript(
                clinvar_aa_dict_pkl,
                transcript,
                &amino_acid,
                amino_acid.get(transcript).unwrap(),
                keep,
            )?;
            if keep {
                known.amino_acid.insert(transcript.to_owned(), decoded);
            }
        }
        let splice = SpliceCache::open(clinvar_splice_dict_pkl)?;
        known.splice_transcripts = splice.len();
        for transcript in splice.keys().iter().filter(|key| wanted(key.as_str())) {
            let transcript = transcript.as_str();
            let decoded = match &splice {
                SpliceCache::V1(cache) => decode_archived_splice_transcript(
                    clinvar_splice_dict_pkl,
                    transcript,
                    cache,
                    cache.get(transcript).unwrap(),
                )?,
                SpliceCache::V2(_) => {
                    decode_typed_splice_transcript(splice.plain(transcript).unwrap())
                }
            };
            known.splice.insert(transcript.to_owned(), decoded);
        }
        Ok(known)
    }

    /// Whether some record of `transcript` passes the gene summary's test, in the amino-acid
    /// dict (`None` when the transcript is not in it) and in the splice dict.
    pub(crate) fn gene_level_pathogenic(&self, transcript: &str) -> (Option<bool>, Option<bool>) {
        (
            self.amino_acid
                .get(transcript)
                .map(|found| found.gene_level_pathogenic),
            self.splice
                .get(transcript)
                .map(|found| found.gene_level_pathogenic),
        )
    }
}

/// One transcript of the amino-acid dict:
/// `{protein_pos: {hgvsp: {"CLNSIG": [str], "CLNREVSTAT": [str]}}}`. Every transcript is
/// checked (PS1_PM5_criteria reads them all); the facts are gathered only when `keep` is set.
#[cfg(test)]
fn decode_amino_acid_transcript(
    file: &str,
    transcript: &str,
    value: &Item,
    keep: bool,
) -> Result<AminoAcidTranscript> {
    let odd = |what: &str| odd_shape(file, transcript, what);
    let positions = dict_of(value).ok_or_else(|| odd("the value is not a dict"))?;
    let mut decoded = AminoAcidTranscript::default();
    for (position, variants) in &positions.entries {
        if keep {
            decoded.positions.insert(position.clone());
        }
        let variants = dict_of(variants).ok_or_else(|| odd("a position maps to a non-dict"))?;
        for (hgvsp, entry) in &variants.entries {
            let entry = dict_of(entry).ok_or_else(|| odd("an HGVSp maps to a non-dict"))?;
            let (Some(significances), Some(statuses)) = (
                text_list(entry.get("CLNSIG")),
                text_list(entry.get("CLNREVSTAT")),
            ) else {
                return Err(odd("an entry lacks CLNSIG or CLNREVSTAT lists of text"));
            };
            if !significances
                .iter()
                .chain(&statuses)
                .all(|text| text.is_ascii())
            {
                return Err(odd("an entry holds non-ASCII CLNSIG or CLNREVSTAT text"));
            }
            let pairs = || significances.iter().zip(&statuses);
            if !keep {
                continue;
            }
            if pairs().any(|(significance, status)| gene_level_pathogenic(significance, status)) {
                decoded.gene_level_pathogenic = true;
            }
            let high_confidence = pairs().any(|(significance, status)| {
                let stars = review_stars(status);
                (significance.contains("Pathogenic") && stars >= 2)
                    || (&**significance == "Likely_pathogenic" && stars >= 3)
            });
            if high_confidence {
                decoded
                    .same_change
                    .insert((position.clone(), hgvsp.clone()));
            }
        }
    }
    Ok(decoded)
}

/// The same PS1 and gene-summary facts, read directly from the checked typed archive.
/// The original all-transcript ASCII check remains; only requested facts are copied out.
fn decode_archived_amino_acid_transcript(
    file: &str,
    transcript: &str,
    cache: &ClinvarAaCache,
    positions: &ArchivedAaTranscript,
    keep: bool,
) -> Result<AminoAcidTranscript> {
    let mut decoded = AminoAcidTranscript::default();
    for position in positions.positions.iter() {
        let protein_pos: Rc<str> = Rc::from(position.protein_pos.as_str());
        if keep {
            decoded.positions.insert(protein_pos.clone());
        }
        for change in position.changes.iter() {
            if !change
                .clnsig
                .iter()
                .chain(change.clnrevstat.iter())
                .all(|id| cache.text(id).is_ascii())
            {
                return Err(odd_shape(
                    file,
                    transcript,
                    "an entry holds non-ASCII CLNSIG or CLNREVSTAT text",
                ));
            }
            if !keep {
                continue;
            }
            let pairs = || {
                change
                    .clnsig
                    .iter()
                    .zip(change.clnrevstat.iter())
                    .map(|(sig, review)| (cache.text(sig), cache.text(review)))
            };
            if pairs().any(|(sig, review)| gene_level_pathogenic(sig, review)) {
                decoded.gene_level_pathogenic = true;
            }
            if pairs().any(|(sig, review)| {
                let stars = review_stars(review);
                (sig.contains("Pathogenic") && stars >= 2)
                    || (sig == "Likely_pathogenic" && stars >= 3)
            }) {
                decoded
                    .same_change
                    .insert((protein_pos.clone(), Rc::from(change.hgvsp.as_str())));
            }
        }
    }
    Ok(decoded)
}

/// One transcript of the splice dict: a list of records with the eleven fields
/// `chrom, pos, ref, alt, exon, intron, hgvsc, consequence, clinvar_sig, clinvar_review,
/// splice_ai`.
#[cfg(test)]
fn decode_splice_transcript(
    file: &str,
    transcript: &str,
    value: &Item,
) -> Result<SpliceTranscript> {
    let odd = |what: &str| odd_shape(file, transcript, what);
    let Item::List(records) = value else {
        return Err(odd("the value is not a list"));
    };
    let mut decoded = SpliceTranscript::default();
    for record in records.borrow().iter() {
        let record = dict_of(record).ok_or_else(|| odd("a record is not a dict"))?;
        let text = |name: &str| -> Result<Rc<str>> {
            match record.get(name) {
                Some(Item::Str(text)) if text.is_ascii() => Ok(text.clone()),
                _ => Err(odd(&format!("a record's {name} is not ASCII text"))),
            }
        };
        let pos = match record.get("pos") {
            Some(Item::Int(number)) => *number,
            _ => return Err(odd("a record's pos is not an int")),
        };
        let splice_ai = record
            .get("splice_ai")
            .and_then(dict_of)
            .ok_or_else(|| odd("a record's splice_ai is not a dict"))?;
        let mut delta_scores: [Option<Rc<str>>; 4] = Default::default();
        for (slot, name) in delta_scores.iter_mut().zip(DELTA_SCORE_NAMES) {
            *slot = match splice_ai.get(name) {
                None => None,
                Some(Item::Str(text)) if text.is_ascii() => Some(text.clone()),
                Some(_) => return Err(odd("a SpliceAI delta score is not ASCII text")),
            };
        }
        let (reference, alternative) = (text("ref")?, text("alt")?);
        let change = (reference.len() as i64 - alternative.len() as i64).abs();
        let (clinvar_sig, clinvar_review) = (text("clinvar_sig")?, text("clinvar_review")?);
        text("consequence")?;
        if record.len() != 11 {
            return Err(odd("a record has other fields than the eleven expected"));
        }
        if gene_level_pathogenic(&clinvar_sig, &clinvar_review) {
            decoded.gene_level_pathogenic = true;
        }
        decoded.records.push(SpliceRecord {
            chrom: text("chrom")?,
            pos,
            length_change: Some(if change == 0 { 1 } else { change }),
            hgvsc: Some(text("hgvsc")?),
            exon: Some(text("exon")?),
            intron: Some(text("intron")?),
            clinvar_sig,
            delta_scores,
        });
    }
    Ok(decoded)
}

/// Copies only the requested transcript's facts; list order, duplicate records,
/// absent SpliceAI scores and the original ASCII/type assumptions stay unchanged.
fn decode_archived_splice_transcript(
    file: &str,
    transcript: &str,
    cache: &ClinvarSpliceCache,
    records: &rkyv::vec::ArchivedVec<ArchivedSpliceRecord>,
) -> Result<SpliceTranscript> {
    let odd = |what: &str| odd_shape(file, transcript, what);
    let text = |value: &str, name: &str| -> Result<Rc<str>> {
        if value.is_ascii() {
            Ok(Rc::from(value))
        } else {
            Err(odd(&format!("a record's {name} is not ASCII text")))
        }
    };
    let score_indices = DELTA_SCORE_NAMES.map(|name| {
        cache
            .splice_ai_names()
            .iter()
            .position(|key| key.as_str() == name)
    });
    let mut decoded = SpliceTranscript::default();
    for record in records.iter() {
        let mut delta_scores: [Option<Rc<str>>; 4] = Default::default();
        for (slot, index) in delta_scores.iter_mut().zip(score_indices) {
            if let Some(index) = index.filter(|_| !record.splice_ai.is_empty()) {
                let value = cache.text(&record.splice_ai[index]);
                if !value.is_ascii() {
                    return Err(odd("a SpliceAI delta score is not ASCII text"));
                }
                *slot = Some(Rc::from(value));
            }
        }
        let reference = text(record.reference.as_str(), "ref")?;
        let alternative = text(record.alternative.as_str(), "alt")?;
        let change = (reference.len() as i64 - alternative.len() as i64).abs();
        let clinvar_sig = text(cache.text(&record.clinvar_sig), "clinvar_sig")?;
        let clinvar_review = text(cache.text(&record.clinvar_review), "clinvar_review")?;
        text(cache.text(&record.consequence), "consequence")?;
        if gene_level_pathogenic(&clinvar_sig, &clinvar_review) {
            decoded.gene_level_pathogenic = true;
        }
        decoded.records.push(SpliceRecord {
            chrom: text(cache.text(&record.chrom), "chrom")?,
            pos: record.pos.to_native(),
            length_change: Some(if change == 0 { 1 } else { change }),
            hgvsc: Some(text(record.hgvsc.as_str(), "hgvsc")?),
            exon: Some(text(cache.text(&record.exon), "exon")?),
            intron: Some(text(cache.text(&record.intron), "intron")?),
            clinvar_sig,
            delta_scores,
        });
    }
    Ok(decoded)
}

/// The source supports missing fields and partial score dictionaries. Keep the
/// nullable ALT failure deferred until the matching record reaches len(alt).
/// A missing HGVSc reaches the original parser as a non-string and yields None.
fn decode_typed_splice_transcript(records: Vec<TypedSpliceRecord>) -> SpliceTranscript {
    let mut decoded = SpliceTranscript::default();
    for record in records {
        decoded.gene_level_pathogenic |=
            gene_level_pathogenic(&record.clinvar_sig, &record.clinvar_review);
        let length_change = record.alternative.as_ref().map(|alt| {
            (record.reference.chars().count() as i64 - alt.chars().count() as i64)
                .abs()
                .max(1)
        });
        let delta_scores = DELTA_SCORE_NAMES.map(|name| {
            record
                .splice_ai
                .iter()
                .find(|(key, _)| key == name)
                .map(|(_, value)| Rc::from(value.as_str()))
        });
        decoded.records.push(SpliceRecord {
            chrom: Rc::from(record.chrom),
            pos: record.pos,
            length_change,
            hgvsc: record.hgvsc.map(Rc::from),
            exon: record.exon.map(Rc::from),
            intron: record.intron.map(Rc::from),
            clinvar_sig: Rc::from(record.clinvar_sig),
            delta_scores,
        });
    }
    decoded
}

// ------------------------------------------------------------------ check_splice_pathogenic

/// A value of the row dict `df.iloc[...].to_dict('records')` hands check_splice_pathogenic.
fn row_value<'a>(table: &'a Table, name: &str, row: usize) -> Option<Cell<'a>> {
    table
        .column_index(name)
        .map(|index| table.columns[index].cell(row))
}

/// Whether that value is Python's `None` (an `object` column can hold it; `Cell::Missing`
/// does not tell it from NaN).
fn python_none(table: &Table, name: &str, row: usize) -> bool {
    match table.column_index(name).map(|index| &table.columns[index]) {
        Some(Column::Object(values)) => matches!(values[row], ObjectValue::None),
        _ => false,
    }
}

fn key_error(name: &str) -> Box<dyn std::error::Error> {
    Box::new(AcmgError::new("KeyError", format!("'{name}'")))
}

/// `abs(value)` of a SpliceAI delta score cell (NaN for an absent column).
fn delta_score(cell: Option<Cell<'_>>, name: &str) -> Result<f64> {
    match cell {
        None | Some(Cell::Missing) => Ok(f64::NAN),
        Some(Cell::Float(value)) => Ok(value.abs()),
        Some(Cell::Int(value)) => Ok((value as f64).abs()),
        Some(Cell::Bool(flag)) => Ok(f64::from(u8::from(flag))),
        Some(Cell::Text(_)) => Err(Box::new(AcmgError::new(
            "TypeError",
            format!("bad operand type for abs(): 'str' ({name})"),
        ))),
    }
}

/// `str(value)`.
fn str_of(cell: Cell<'_>) -> String {
    python_str(cell)
}

/// `len(value)` of `row["ref"]` / `row["alt"]`.
fn text_length(cell: Cell<'_>, name: &str) -> Result<i64> {
    match cell {
        Cell::Text(text) => Ok(text.chars().count() as i64),
        _ => Err(Box::new(AcmgError::new(
            "TypeError",
            format!(
                "object of type '{}' has no len() ({name})",
                python_type(cell)
            ),
        ))),
    }
}

fn python_type(cell: Cell<'_>) -> &'static str {
    match cell {
        Cell::Missing | Cell::Float(_) => "float",
        Cell::Text(_) => "str",
        Cell::Int(_) => "int",
        Cell::Bool(_) => "bool",
    }
}

/// `int(row["pos"])`.
fn int_of(cell: Cell<'_>, name: &str) -> Result<i64> {
    match cell {
        Cell::Int(value) => Ok(value),
        Cell::Bool(flag) => Ok(i64::from(flag)),
        Cell::Float(value) if value.is_finite() && value.abs() < 9.0e18 => Ok(value.trunc() as i64),
        Cell::Missing => Err(Box::new(AcmgError::new(
            "ValueError",
            format!("cannot convert float NaN to integer ({name})"),
        ))),
        _ => Err(invalid(format!(
            "int() of {name} = {cell:?} is not reproduced"
        ))),
    }
}

/// The Python exception a group 2 helper reports as `"<type>: <message>"`; a message of
/// another form is a refusal.
pub(super) fn python_exception(message: &str) -> Box<dyn std::error::Error> {
    let Some((kind, text)) = message.split_once(": ") else {
        return invalid(message.to_owned());
    };
    let kind: &'static str = match kind {
        "ValueError" => "ValueError",
        "TypeError" => "TypeError",
        "IndexError" => "IndexError",
        "KeyError" => "KeyError",
        "AttributeError" => "AttributeError",
        "ZeroDivisionError" => "ZeroDivisionError",
        _ => return invalid(message.to_owned()),
    };
    Box::new(AcmgError::new(kind, text.to_owned()))
}

/// `parse_hgvsc_splice_position(...)["overlapping_canonical_site"]`, False for `None`.
fn overlaps_canonical_site(hgvsc: &str, strand: &str, pos: i64, length: i64) -> Result<bool> {
    match parse_hgvsc_splice_position(Some(hgvsc), strand, pos, length) {
        Ok(found) => Ok(found.is_some_and(|position| position.overlapping_canonical_site)),
        Err(message) => Err(python_exception(&message)),
    }
}

/// What check_splice_pathogenic returns: `False` or one of the PS1 strengths.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum SpliceMatch {
    NoMatch,
    Ps1,
    Ps1Moderate,
    Ps1Supporting,
}

impl SpliceMatch {
    fn python_text(self) -> &'static str {
        match self {
            SpliceMatch::NoMatch => "False",
            SpliceMatch::Ps1 => "PS1",
            SpliceMatch::Ps1Moderate => "PS1_Moderate",
            SpliceMatch::Ps1Supporting => "PS1_Supporting",
        }
    }
}

/// The equality `patho['exon'] == var_exon` of a ClinVar text with a row value.
fn equals_text(record_text: &str, cell: Cell<'_>) -> bool {
    matches!(cell, Cell::Text(text) if text == record_text)
}

/// `check_splice_pathogenic(row, records, pvs1_strength, spliceai_cutoff)` for row `row` of
/// the table and the splice records of its transcript.
fn check_splice_pathogenic(
    table: &Table,
    row: usize,
    records: &[SpliceRecord],
    pvs1_strength: i64,
    spliceai_cutoff: f64,
) -> Result<SpliceMatch> {
    if records.is_empty() {
        return Ok(SpliceMatch::NoMatch);
    }
    let (Some(var_intron), Some(var_exon)) = (
        row_value(table, "INTRON", row),
        row_value(table, "EXON", row),
    ) else {
        return Ok(SpliceMatch::NoMatch);
    };
    if python_none(table, "INTRON", row) || python_none(table, "EXON", row) {
        return Ok(SpliceMatch::NoMatch);
    }
    let matching: Vec<&SpliceRecord> = records
        .iter()
        .filter(|record| {
            record
                .exon
                .as_deref()
                .is_some_and(|text| equals_text(text, var_exon))
                || record
                    .intron
                    .as_deref()
                    .is_some_and(|text| equals_text(text, var_intron))
        })
        .collect();
    if matching.is_empty() {
        return Ok(SpliceMatch::NoMatch);
    }
    let deltas = DELTA_SCORE_NAMES
        .iter()
        .map(|name| {
            if python_none(table, name, row) {
                return Err(Box::new(AcmgError::new(
                    "TypeError",
                    format!("bad operand type for abs(): 'NoneType' ({name})"),
                )) as Box<dyn std::error::Error>);
            }
            delta_score(row_value(table, name, row), name)
        })
        .collect::<Result<Vec<f64>>>()?;
    if deltas.iter().all(|delta| *delta < spliceai_cutoff) {
        return Ok(SpliceMatch::NoMatch);
    }
    // `np.argmax`: the first NaN if there is one, else the first largest value.
    let largest = match deltas.iter().position(|delta| delta.is_nan()) {
        Some(index) => index,
        None => {
            let mut best = 0;
            for (index, delta) in deltas.iter().enumerate() {
                if *delta > deltas[best] {
                    best = index;
                }
            }
            best
        }
    };
    let max_delta_score = deltas[largest];
    for record in matching {
        let record_delta = match &record.delta_scores[largest] {
            None => f64::NAN,
            Some(text) => parse_float(text).ok_or_else(|| {
                Box::new(AcmgError::new(
                    "ValueError",
                    format!("could not convert string to float: {text:?}"),
                )) as Box<dyn std::error::Error>
            })?,
        };
        if !(record_delta.abs() <= max_delta_score) {
            continue;
        }
        let cell = |name: &str| row_value(table, name, row).ok_or_else(|| key_error(name));
        let text_of = |name: &str| -> Result<String> {
            let value = cell(name)?;
            Ok(if python_none(table, name, row) {
                "None".to_owned()
            } else {
                str_of(value)
            })
        };
        let vua_hgvsc = text_of("HGVSc")?;
        let ref_length = text_length(cell("ref")?, "ref")?;
        let alt_length = text_length(cell("alt")?, "alt")?;
        let vua_length = match (ref_length - alt_length).abs() {
            0 => 1,
            change => change,
        };
        let strand = text_of("STRAND")?;
        if python_none(table, "pos", row) {
            return Err(Box::new(AcmgError::new(
                "TypeError",
                "int() argument must be a string, a bytes-like object or a real number, not 'NoneType'",
            )));
        }
        let row_pos = int_of(cell("pos")?, "pos")?;
        let vua_overlapping = overlaps_canonical_site(&vua_hgvsc, &strand, row_pos, vua_length)?;
        let patho_length = record.length_change.ok_or_else(|| {
            Box::new(AcmgError::new(
                "TypeError",
                "object of type 'NoneType' has no len()",
            )) as Box<dyn std::error::Error>
        })?;
        let patho_overlapping = match record.hgvsc.as_deref() {
            Some(hgvsc) => overlaps_canonical_site(hgvsc, &strand, record.pos, patho_length)?,
            None => false,
        };
        let patho_likely = record.clinvar_sig.contains("ikely");
        return Ok(if vua_overlapping {
            if pvs1_strength >= 4 {
                if patho_overlapping {
                    SpliceMatch::NoMatch
                } else {
                    SpliceMatch::Ps1Supporting
                }
            } else if pvs1_strength >= 1 {
                match (patho_overlapping, patho_likely) {
                    (true, true) => SpliceMatch::NoMatch,
                    (true, false) => SpliceMatch::Ps1,
                    (false, true) => SpliceMatch::Ps1Supporting,
                    (false, false) => SpliceMatch::Ps1Moderate,
                }
            } else {
                SpliceMatch::NoMatch
            }
        } else {
            let same_site = record.pos == row_pos && text_of("chrom")? == *record.chrom;
            match (same_site, patho_likely) {
                (true, true) => SpliceMatch::Ps1Moderate,
                (true, false) => SpliceMatch::Ps1,
                (false, true) => SpliceMatch::Ps1Supporting,
                (false, false) => SpliceMatch::Ps1Moderate,
            }
        });
    }
    Ok(SpliceMatch::NoMatch)
}

// ------------------------------------------------------------------ PS1_PM5_criteria

/// `df[name].astype(str)` for the four columns PS1_PM5_criteria keys on.
fn str_column(table: &Table, name: &str) -> Result<Vec<String>> {
    let column = table.column(name)?;
    if matches!(column, Column::NullableInt(_) | Column::NullableBool(_)) {
        return Err(invalid(format!(
            "{name} is a nullable pandas column; astype(str) is not reproduced there"
        )));
    }
    if let Column::Object(values) = column
        && values
            .iter()
            .any(|value| matches!(value, ObjectValue::None))
    {
        return Err(invalid(format!(
            "{name} holds None; astype(str) gives 'None' there, which is not reproduced"
        )));
    }
    Ok((0..table.rows)
        .map(|row| str_of(column.cell(row)))
        .collect())
}

/// The transcripts a table can look up: `df['Feature'].astype(str)`.
pub(crate) fn table_transcripts(table: &Table) -> Result<HashSet<String>> {
    Ok(str_column(table, "Feature")?.into_iter().collect())
}

/// `PS1_PM5_criteria(df, clinvar_aa_dict, clinvar_splice_dict, ps3_clinvar_patho,
/// pvs1_criteria, threads, spliceai_cutoff)`: `(PS1, PM5)`, int64 strengths. PS1 is Python's;
/// PM5 is the owner's rules (`acmg_pm5_residue_rules`) over `pm5_index`, given only where PS1
/// is 0 and the row has no identical confident ClinVar change, and to a truncating variant only
/// where PVS1 is 0. `pm5_rule` (handed on, not a table column) names the rule of each PM5.
/// A row whose PS3 comes from its own ClinVar record (`ps3_clinvar_patho`: "Pathogenic" at two
/// stars or more) gets neither PS1 nor PM5, which would count that same record again (user,
/// 2 December 2026).
#[allow(clippy::too_many_arguments)]
pub(crate) fn ps1_pm5_criteria(
    table: &Table,
    known: &ClinvarKnownVariants,
    pm5_index: &Pm5Index,
    gain_of_function: &mut dyn GainOfFunction,
    ps3_clinvar_patho: &[bool],
    pvs1_criteria: &[i64],
    threads: i64,
    spliceai_cutoff: f64,
) -> Result<StepOutput> {
    let rows = table.rows;
    if ps3_clinvar_patho.len() != rows {
        return Err(invalid(format!(
            "ps3_clinvar_patho has {} values for {rows} rows",
            ps3_clinvar_patho.len()
        )));
    }
    if pvs1_criteria.len() != rows {
        return Err(invalid(format!(
            "pvs1_criteria has {} values for {rows} rows",
            pvs1_criteria.len()
        )));
    }
    let feature = str_column(table, "Feature")?;
    let raw_pp = str_column(table, "Protein_position")?;
    let hgvsp = str_column(table, "HGVSp")?;
    let consequence = str_column(table, "Consequence")?;
    let no_hgvsp: Vec<bool> = hgvsp
        .iter()
        .map(|text| matches!(text.as_str(), "nan" | "inf" | ""))
        .collect();

    let mut ps1_eligible = vec![false; rows];
    let mut splice_fallback = vec![false; rows];
    for row in 0..rows {
        let found = known.amino_acid.get(&feature[row]);
        let position: Rc<str> = Rc::from(raw_pp[row].as_str());
        let change: Rc<str> = Rc::from(hgvsp[row].as_str());
        ps1_eligible[row] =
            found.is_some_and(|found| found.same_change.contains(&(position.clone(), change)));
        let in_clinvar = found.is_some() || known.splice.contains_key(&feature[row]);
        let position_known = found.is_some_and(|found| found.positions.contains(&position));
        splice_fallback[row] = in_clinvar && (no_hgvsp[row] || !position_known);
    }

    let fallback_rows: Vec<usize> = (0..rows).filter(|row| splice_fallback[*row]).collect();
    let mut splice_results = vec![SpliceMatch::NoMatch; rows];
    if !fallback_rows.is_empty() {
        // `chunk_size = max(len(args) // (threads * 4), 1)`, then `mp.Pool(threads)`.
        if threads == 0 {
            return Err(Box::new(AcmgError::new(
                "ZeroDivisionError",
                "integer division or modulo by zero",
            )));
        }
        if threads < 1 {
            return Err(Box::new(AcmgError::new(
                "ValueError",
                "Number of processes must be at least 1",
            )));
        }
        let feature_column = table.column("Feature")?;
        for row in fallback_rows {
            // `clinvar_splice_dict.get(row.get('Feature', ''), [])` with the raw value.
            let records = match feature_column.cell(row) {
                Cell::Text(text) => known
                    .splice
                    .get(text)
                    .map(|found| found.records.as_slice())
                    .unwrap_or(&[]),
                _ => &[],
            };
            splice_results[row] =
                check_splice_pathogenic(table, row, records, pvs1_criteria[row], spliceai_cutoff)?;
        }
    }

    // `df['CLNSIG'].fillna("").str.contains('pathogenic') & (df['CLNREVSTAT'].map(...) >= 2)`.
    let clnsig = table.column("CLNSIG")?;
    let clnsig_pathogenic = (0..rows)
        .map(|row| match clnsig.cell(row) {
            Cell::Text(text) => Ok(text.contains("pathogenic")),
            Cell::Missing => Ok(false),
            _ => Err(invalid(
                "CLNSIG holds values other than text; fillna(\"\").str.contains is not reproduced",
            )),
        })
        .collect::<Result<Vec<bool>>>()?;
    if matches!(clnsig, Column::NullableBool(_) | Column::NullableInt(_)) {
        return Err(invalid(
            "CLNSIG is a nullable pandas column; not reproduced",
        ));
    }
    let high_review = high_confidence_review(table, "CLNREVSTAT")?;

    let mut ps1 = vec![0_i64; rows];
    let mut pm5 = vec![0_i64; rows];
    let mut pm5_rules: Vec<Option<String>> = vec![Some(String::new()); rows];
    for row in 0..rows {
        let splice = splice_results[row];
        if ps1_eligible[row] || splice == SpliceMatch::Ps1 {
            ps1[row] = 3;
        } else if splice == SpliceMatch::Ps1Moderate {
            ps1[row] = 2;
        } else if splice == SpliceMatch::Ps1Supporting {
            ps1[row] = 1;
        }
        // Self-matching: the variant's own confident pathogenic ClinVar record. The
        // lowercase test alone misses plain "Pathogenic", which gives PS3.
        if (clnsig_pathogenic[row] && high_review[row]) || ps3_clinvar_patho[row] {
            ps1[row] = 0;
        }
        if ps1[row] != 0 || ps1_eligible[row] || ps3_clinvar_patho[row] {
            continue;
        }
        let Some(query) = protein_change(&consequence[row], &raw_pp[row], &hgvsp[row]) else {
            continue;
        };
        if query.kind.truncating() && pvs1_criteria[row] > 0 {
            continue;
        }
        let query_hgvsp = (!no_hgvsp[row]).then_some(hgvsp[row].as_str());
        for entry in pm5_index.entries(&feature[row]) {
            if let Some(rule) = pm5_rule(entry, &query, query_hgvsp, gain_of_function) {
                pm5[row] = 2;
                pm5_rules[row] = Some(rule.label().to_owned());
                break;
            }
        }
    }
    Ok(StepOutput {
        criteria: vec![("PS1", Column::Int(ps1)), ("PM5", Column::Int(pm5))],
        columns: Vec::new(),
        passed_on: vec![("pm5_rule".to_owned(), Column::Text(pm5_rules.into()))],
    })
}

/// `priva acmg-step acmg_ps1_pm5_known_variant <function>`:
///
/// - `PS1_PM5_criteria`, options `clinvar_aa_dict_pkl`, `clinvar_splice_dict_pkl`,
///   `clinvar_pm5_index`, `pvs1_criteria` (list of ints), `ps3_clinvar_patho` (list of
///   booleans, default all false), `threads` (default 10),
///   `spliceai_cutoff` (default 0.5), and gain of function either as `gof_hgvsp` (a list of
///   HGVSp) or from `mechanism_json` with `symbols` (the hub's resolutions, as
///   `gene_mechanism_variants` takes them) and `assembly` (default hg38): a frame of `PS1`,
///   `PM5` (int64) and `pm5_rule` (text);
/// - `build_pm5_index`, options `vcf` and `index`: writes the PM5 index of the VEP-annotated
///   ClinVar VCF; a frame of its row count;
/// - `pm5_gain_of_function` on a frame of `symbol`, `hgvsp`, `hgvsc`, `chrom`, `pos`, `ref`,
///   `alt` (text), options `mechanism_json`, `symbols`, `assembly`: a frame of `gof` (bool);
/// - `check_splice_pathogenic`, options `clinvar_splice_dict_pkl` (and an amino-acid pickle,
///   read but unused), `pvs1_criteria`, `spliceai_cutoff`: a frame of `result` (text: `False`,
///   `PS1`, `PS1_Moderate` or `PS1_Supporting`), one per row, each row given the records of its
///   `Feature`.
pub(crate) fn run_harness(function: &str, call: &HarnessCall) -> Result<Table> {
    let table = &call.table;
    let options = &call.options;
    let pvs1 =
        harness_options::int_list(options, "pvs1_criteria")?.unwrap_or_else(|| vec![0; table.rows]);
    let cutoff = harness_options::float(options, "spliceai_cutoff")?.unwrap_or(0.5);
    let ps3_clinvar_patho = harness_options::bool_list(options, "ps3_clinvar_patho")?
        .unwrap_or_else(|| vec![false; table.rows]);
    let load = || -> Result<ClinvarKnownVariants> {
        ClinvarKnownVariants::load(
            harness_options::required_text(options, "clinvar_aa_dict_pkl")?,
            harness_options::required_text(options, "clinvar_splice_dict_pkl")?,
            Some(&table_transcripts(table)?),
        )
    };
    match function {
        "PS1_PM5_criteria" => {
            let known = load()?;
            let pm5_index = Pm5Index::read(
                harness_options::required_text(options, "clinvar_pm5_index")?,
                &table_transcripts(table)?,
            )?;
            let threads = harness_options::float(options, "threads")?.unwrap_or(10.0) as i64;
            let output = match options.get("gof_hgvsp") {
                Some(crate::json_text::Json::Array(items)) => {
                    let listed = items
                        .iter()
                        .map(|item| item.as_str().map(str::to_owned))
                        .collect::<Option<HashSet<String>>>()
                        .ok_or_else(|| invalid("gof_hgvsp must be a list of texts"))?;
                    let mut gain_of_function = ListedGainOfFunction(listed);
                    ps1_pm5_criteria(
                        table,
                        &known,
                        &pm5_index,
                        &mut gain_of_function,
                        &ps3_clinvar_patho,
                        &pvs1,
                        threads,
                        cutoff,
                    )?
                }
                _ => {
                    let resolver = harness_resolver(options)?;
                    let mut gain_of_function = CuratedGainOfFunction::new(
                        harness_options::required_text(options, "mechanism_json")?,
                        &resolver,
                        harness_options::text(options, "assembly")?.unwrap_or("hg38"),
                    );
                    ps1_pm5_criteria(
                        table,
                        &known,
                        &pm5_index,
                        &mut gain_of_function,
                        &ps3_clinvar_patho,
                        &pvs1,
                        threads,
                        cutoff,
                    )?
                }
            };
            let mut frame = harness_options::criteria_frame(&output, table.rows);
            frame.names.push("pm5_rule".to_owned());
            frame
                .columns
                .push(output.passed_on("pm5_rule").cloned().expect("pm5_rule"));
            Ok(frame)
        }
        "build_pm5_index" => {
            let rows = build_pm5_index(
                harness_options::required_text(options, "vcf")?,
                harness_options::required_text(options, "index")?,
            )?;
            Ok(harness_options::frame(
                vec![("rows".to_owned(), Column::Int(vec![rows as i64]))],
                1,
            ))
        }
        "pm5_gain_of_function" => {
            let resolver = harness_resolver(options)?;
            let mut gain_of_function = CuratedGainOfFunction::new(
                harness_options::required_text(options, "mechanism_json")?,
                &resolver,
                harness_options::text(options, "assembly")?.unwrap_or("hg38"),
            );
            let text = |name: &str, row: usize| -> Result<String> {
                Ok(match table.column(name)?.cell(row) {
                    Cell::Text(text) => text.to_owned(),
                    _ => String::new(),
                })
            };
            let mut flags = Vec::with_capacity(table.rows);
            for row in 0..table.rows {
                let entry = Pm5Entry {
                    change: ProteinChange {
                        kind: ChangeKind::Missense,
                        first: 1,
                        last: 1,
                    },
                    hgvsp: text("hgvsp", row)?,
                    escapes_nmd: false,
                    symbol: text("symbol", row)?,
                    hgvsc: text("hgvsc", row)?,
                    genomic: [
                        text("chrom", row)?,
                        text("pos", row)?,
                        text("ref", row)?,
                        text("alt", row)?,
                    ],
                };
                flags.push(gain_of_function.is_gain_of_function(&entry));
            }
            Ok(harness_options::frame(
                vec![("gof".to_owned(), Column::Bool(flags))],
                table.rows,
            ))
        }
        "check_splice_pathogenic" => {
            let known = load()?;
            if pvs1.len() != table.rows {
                return Err(invalid("pvs1_criteria must give one value per row"));
            }
            let feature = table.column("Feature")?;
            let results = (0..table.rows)
                .map(|row| {
                    let records = match feature.cell(row) {
                        Cell::Text(text) => known
                            .splice
                            .get(text)
                            .map(|found| found.records.as_slice())
                            .unwrap_or(&[]),
                        _ => &[],
                    };
                    check_splice_pathogenic(table, row, records, pvs1[row], cutoff)
                        .map(|found| Some(found.python_text().to_owned()))
                })
                .collect::<Result<Vec<_>>>()?;
            Ok(harness_options::frame(
                vec![("result".to_owned(), Column::Text(results.into()))],
                table.rows,
            ))
        }
        "load_known_variants" => {
            // How much reading the two dictionaries takes: every transcript kept with option
            // `keep_all`, else the table's.
            let keep_all = matches!(
                options.get("keep_all"),
                Some(crate::json_text::Json::Bool(true))
            );
            let transcripts = table_transcripts(table)?;
            let known = ClinvarKnownVariants::load(
                harness_options::required_text(options, "clinvar_aa_dict_pkl")?,
                harness_options::required_text(options, "clinvar_splice_dict_pkl")?,
                (!keep_all).then_some(&transcripts),
            )?;
            let counts = [
                known.amino_acid_transcripts,
                known.splice_transcripts,
                known.amino_acid.len(),
                known.splice.len(),
                known.splice.values().map(|found| found.records.len()).sum(),
            ];
            Ok(harness_options::frame(
                vec![(
                    "count".to_owned(),
                    Column::Int(counts.iter().map(|count| *count as i64).collect()),
                )],
                counts.len(),
            ))
        }
        _ => Err(not_converted("acmg_ps1_pm5_known_variant", function)),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cache_convert::{
        AaChange, AaPosition, AaTranscript, CLINVAR_AA_STAT, ClinvarAaStat,
    };
    use std::{cell::RefCell, path::Path};

    fn path(name: &str) -> String {
        std::env::temp_dir()
            .join(format!("priva_known_native_{}_{name}", std::process::id()))
            .to_str()
            .unwrap()
            .to_owned()
    }
    fn aa_value(non_ascii: bool) -> ClinvarAaStat {
        ClinvarAaStat {
            provenance: vec![],
            texts: vec![
                "Pathogenic".into(),
                "criteria_provided,_multiple_submitters,_no_conflicts".into(),
                "Likely_pathogenic".into(),
                "reviewed_by_expert_panel".into(),
                "Benign".into(),
                "x".into(),
                if non_ascii {
                    "Páthogenic".into()
                } else {
                    "Benign".into()
                },
            ],
            transcripts: vec!["ENST1".into(), "ENST_UNUSED".into()],
            entries: vec![
                AaTranscript {
                    positions: vec![
                        AaPosition {
                            protein_pos: "10".into(),
                            changes: vec![
                                AaChange {
                                    hgvsp: "p.A10V".into(),
                                    clnsig: vec![0],
                                    clnrevstat: vec![1],
                                },
                                AaChange {
                                    hgvsp: "p.A10T".into(),
                                    clnsig: vec![2],
                                    clnrevstat: vec![1],
                                },
                            ],
                        },
                        AaPosition {
                            protein_pos: "11".into(),
                            changes: vec![AaChange {
                                hgvsp: "p.A11V".into(),
                                clnsig: vec![0, 4],
                                clnrevstat: vec![5],
                            }],
                        },
                    ],
                },
                AaTranscript {
                    positions: vec![AaPosition {
                        protein_pos: "12".into(),
                        changes: vec![AaChange {
                            hgvsp: "p.A12V".into(),
                            clnsig: vec![6],
                            clnrevstat: vec![1],
                        }],
                    }],
                },
            ],
        }
    }
    fn aa_fixture(name: &str, non_ascii: bool) -> String {
        let path = path(name);
        crate::rust_cache::write_cache(
            Path::new(&path),
            CLINVAR_AA_STAT,
            &rkyv::to_bytes::<rkyv::rancor::Error>(&aa_value(non_ascii)).unwrap(),
        )
        .unwrap();
        path
    }
    fn splice_fixture(name: &str) -> String {
        let path = path(name);
        let value = crate::cache_convert::clinvar_splice_stat::ClinvarSpliceStat {
            provenance: vec![],
            texts: vec![],
            splice_ai_names: vec![],
            transcripts: vec![],
            entries: vec![],
        };
        crate::rust_cache::write_cache(
            Path::new(&path),
            crate::cache_convert::clinvar_splice_stat::SCHEMA,
            &rkyv::to_bytes::<rkyv::rancor::Error>(&value).unwrap(),
        )
        .unwrap();
        path
    }
    fn dict(entries: Vec<(String, Item)>) -> Item {
        let mut dict = TextDict::default();
        dict.entries = entries
            .into_iter()
            .map(|(key, value)| (Rc::from(key), value))
            .collect();
        Item::Dict(Rc::new(RefCell::new(dict)))
    }
    /// A test-only reference shape for the preceding pickle decoder.
    fn aa_reference(value: &ClinvarAaStat) -> Item {
        dict(
            value.entries[0]
                .positions
                .iter()
                .map(|p| {
                    (
                        p.protein_pos.clone(),
                        dict(
                            p.changes
                                .iter()
                                .map(|c| {
                                    let list = |ids: &[u32]| {
                                        Item::List(Rc::new(RefCell::new(
                                            ids.iter()
                                                .map(|id| {
                                                    Item::Str(Rc::from(
                                                        value.texts[*id as usize].as_str(),
                                                    ))
                                                })
                                                .collect(),
                                        )))
                                    };
                                    (
                                        c.hgvsp.clone(),
                                        dict(vec![
                                            ("CLNSIG".into(), list(&c.clnsig)),
                                            ("CLNREVSTAT".into(), list(&c.clnrevstat)),
                                        ]),
                                    )
                                })
                                .collect(),
                        ),
                    )
                })
                .collect(),
        )
    }

    #[test]
    fn native_amino_acid_lookup_keeps_ps1_pairing_counts_and_pm5_precedence() {
        let aa = aa_fixture("aa.rkyv", false);
        let splice = splice_fixture("empty_splice.pkl");
        let wanted = HashSet::from(["ENST1".to_owned()]);
        let known = ClinvarKnownVariants::load(&aa, &splice, Some(&wanted)).unwrap();
        assert_eq!(known.amino_acid_transcripts, 2);
        assert_eq!(known.splice_transcripts, 0);
        assert!(!known.amino_acid.contains_key("ENST_UNUSED"));
        let reference =
            decode_amino_acid_transcript("fixture", "ENST1", &aa_reference(&aa_value(false)), true)
                .unwrap();
        let actual = known.amino_acid.get("ENST1").unwrap();
        assert_eq!(actual.positions, reference.positions);
        assert_eq!(actual.same_change, reference.same_change);
        assert_eq!(
            actual.gene_level_pathogenic,
            reference.gene_level_pathogenic
        );
        assert_eq!(known.gene_level_pathogenic("ENST1"), (Some(true), None));
        let text =
            |items: &[&str]| Column::Text(items.iter().map(|s| Some((*s).to_owned())).collect());
        let table = Table {
            names: [
                "Feature",
                "Protein_position",
                "HGVSp",
                "Consequence",
                "CLNSIG",
                "CLNREVSTAT",
            ]
            .map(str::to_owned)
            .to_vec(),
            columns: vec![
                text(&["ENST1", "ENST1", "ENST1"]),
                text(&["10", "10", "11"]),
                text(&["p.A10V", "p.A10T", "p.A11V"]),
                text(&["missense_variant"; 3]),
                text(&[""; 3]),
                text(&["x"; 3]),
            ],
            rows: 3,
        };
        let index = Pm5Index::from_entries(vec![(
            "ENST1",
            Pm5Entry {
                change: ProteinChange {
                    kind: ChangeKind::Missense,
                    first: 10,
                    last: 10,
                },
                hgvsp: "p.A10V".into(),
                escapes_nmd: false,
                symbol: "GENE".into(),
                hgvsc: "c.1A>T".into(),
                genomic: ["1".into(), "1".into(), "A".into(), "T".into()],
            },
        )]);
        let mut gain = ListedGainOfFunction(HashSet::new());
        let output = ps1_pm5_criteria(
            &table,
            &known,
            &index,
            &mut gain,
            &[false; 3],
            &[0; 3],
            1,
            0.2,
        )
        .unwrap();
        assert_eq!(output.criteria[0].1, Column::Int(vec![3, 0, 0]));
        assert_eq!(output.criteria[1].1, Column::Int(vec![0, 2, 0]));
        // When PS3 comes from the row's own ClinVar record, neither PS1 nor PM5 is given.
        let output = ps1_pm5_criteria(
            &table,
            &known,
            &index,
            &mut gain,
            &[true, true, false],
            &[0; 3],
            1,
            0.2,
        )
        .unwrap();
        assert_eq!(output.criteria[0].1, Column::Int(vec![0, 0, 0]));
        assert_eq!(output.criteria[1].1, Column::Int(vec![0, 0, 0]));
        std::fs::remove_file(aa).unwrap();
        std::fs::remove_file(splice).unwrap();
    }

    #[test]
    fn native_amino_acid_refuses_pickle_and_checks_unrequested_ascii() {
        let pickle = path("not_aa.pkl");
        std::fs::write(&pickle, b"\x80\x04}.").unwrap();
        let error = ClinvarKnownVariants::load(&pickle, &pickle, None).unwrap_err();
        assert!(error.to_string().contains("cache-convert"));
        let aa = aa_fixture("non_ascii.rkyv", true);
        let wanted = HashSet::from(["ENST1".to_owned()]);
        let error = ClinvarKnownVariants::load(&aa, &pickle, Some(&wanted)).unwrap_err();
        assert!(error.to_string().contains("non-ASCII"));
        std::fs::remove_file(aa).unwrap();
        std::fs::remove_file(pickle).unwrap();
    }

    fn splice_value() -> crate::cache_convert::clinvar_splice_stat::ClinvarSpliceStat {
        use crate::cache_convert::clinvar_splice_stat::{ClinvarSpliceStat, SpliceRecord};
        let names = [
            "SpliceAI_pred_DP_DL",
            "SpliceAI_pred_SYMBOL",
            "SpliceAI_pred_DS_DG",
            "SpliceAI_pred_DS_AG",
            "SpliceAI_pred_DS_DL",
            "SpliceAI_pred_DS_AL",
            "SpliceAI_pred_DP_AG",
            "SpliceAI_pred_DP_DG",
            "SpliceAI_pred_DP_AL",
        ]
        .map(str::to_owned)
        .to_vec();
        let record = |sig, empty| SpliceRecord {
            chrom: 0,
            pos: 100,
            reference: "A".into(),
            alternative: "T".into(),
            exon: 1,
            intron: 1,
            hgvsc: "c.100+5A>T".into(),
            consequence: 2,
            clinvar_sig: sig,
            clinvar_review: 5,
            splice_ai: if empty {
                vec![]
            } else {
                names
                    .iter()
                    .map(|n| if n == "SpliceAI_pred_DS_AG" { 6 } else { 7 })
                    .collect()
            },
        };
        let entries = vec![
            vec![record(4, true), record(3, false), record(4, false)],
            vec![],
        ];
        ClinvarSpliceStat {
            provenance: vec![],
            texts: [
                "1",
                "1/2",
                "intron_variant",
                "Likely_pathogenic",
                "Pathogenic",
                "reviewed_by_expert_panel",
                "0.8",
                "0",
            ]
            .map(str::to_owned)
            .to_vec(),
            splice_ai_names: names,
            transcripts: vec!["ENST_SPLICE".into(), "ENST_UNUSED".into()],
            entries,
        }
    }
    fn splice_reference(
        value: &crate::cache_convert::clinvar_splice_stat::ClinvarSpliceStat,
    ) -> Item {
        Item::List(Rc::new(RefCell::new(
            value.entries[0]
                .iter()
                .map(|r| {
                    let text = |s: &str| Item::Str(Rc::from(s));
                    let pooled = |id: u32| text(&value.texts[id as usize]);
                    dict(vec![
                        ("chrom".into(), pooled(r.chrom)),
                        ("pos".into(), Item::Int(r.pos)),
                        ("ref".into(), text(&r.reference)),
                        ("alt".into(), text(&r.alternative)),
                        ("exon".into(), pooled(r.exon)),
                        ("intron".into(), pooled(r.intron)),
                        ("hgvsc".into(), text(&r.hgvsc)),
                        ("consequence".into(), pooled(r.consequence)),
                        ("clinvar_sig".into(), pooled(r.clinvar_sig)),
                        ("clinvar_review".into(), pooled(r.clinvar_review)),
                        (
                            "splice_ai".into(),
                            dict(
                                value
                                    .splice_ai_names
                                    .iter()
                                    .zip(&r.splice_ai)
                                    .map(|(name, id)| (name.clone(), pooled(*id)))
                                    .collect(),
                            ),
                        ),
                    ])
                })
                .collect(),
        )))
    }
    #[test]
    fn native_splice_keeps_missing_scores_record_order_and_ps1_strength() {
        let aa = aa_fixture("splice_aa.rkyv", false);
        let splice = path("splice.rkyv");
        let value = splice_value();
        crate::rust_cache::write_cache(
            Path::new(&splice),
            crate::cache_convert::clinvar_splice_stat::SCHEMA,
            &rkyv::to_bytes::<rkyv::rancor::Error>(&value).unwrap(),
        )
        .unwrap();
        let wanted = HashSet::from(["ENST_SPLICE".to_owned()]);
        let known = ClinvarKnownVariants::load(&aa, &splice, Some(&wanted)).unwrap();
        assert_eq!(known.splice_transcripts, 2);
        assert_eq!(known.amino_acid_transcripts, 2);
        assert_eq!(known.splice.len(), 1);
        let reference =
            decode_splice_transcript("fixture", "ENST_SPLICE", &splice_reference(&value)).unwrap();
        assert_eq!(known.splice["ENST_SPLICE"], reference);
        assert!(
            known.splice["ENST_SPLICE"].records[0]
                .delta_scores
                .iter()
                .all(Option::is_none)
        );
        let text = |value: &str| Column::Text(vec![Some(value.to_owned())].into());
        let mut columns = vec![
            ("Feature", text("ENST_SPLICE")),
            ("Protein_position", text("")),
            ("HGVSp", text("")),
            ("Consequence", text("splice_region_variant")),
            ("CLNSIG", text("")),
            ("CLNREVSTAT", text("x")),
            ("INTRON", text("1/2")),
            ("EXON", text("1/2")),
            ("HGVSc", text("c.100+5A>T")),
            ("ref", text("A")),
            ("alt", text("T")),
            ("STRAND", Column::Int(vec![1])),
            ("pos", Column::Int(vec![100])),
            ("chrom", text("1")),
        ];
        columns.extend(
            DELTA_SCORE_NAMES
                .into_iter()
                .enumerate()
                .map(|(i, name)| (name, Column::Float(vec![if i == 0 { 0.9 } else { 0.0 }]))),
        );
        let (names, columns) = columns.into_iter().map(|(n, c)| (n.to_owned(), c)).unzip();
        let table = Table {
            names,
            columns,
            rows: 1,
        };
        let mut gain = ListedGainOfFunction(HashSet::new());
        let output = ps1_pm5_criteria(
            &table,
            &known,
            &Pm5Index::default(),
            &mut gain,
            &[false],
            &[0],
            1,
            0.2,
        )
        .unwrap();
        assert_eq!(output.criteria[0].1, Column::Int(vec![2]));
        assert_eq!(output.criteria[1].1, Column::Int(vec![0]));
        std::fs::remove_file(aa).unwrap();
        std::fs::remove_file(splice).unwrap();
    }

    #[test]
    #[ignore = "requires installed source pickles and their independently verified native archives"]
    fn installed_native_clinvar_lookup_facts_match_source() {
        let variable = |name| std::env::var(name).unwrap_or_else(|_| panic!("set {name}"));
        let aa_source = variable("PRIVA_NATIVE_AA_SOURCE");
        let aa_path = variable("PRIVA_NATIVE_AA_ARCHIVE");
        let splice_source = variable("PRIVA_NATIVE_SPLICE_SOURCE");
        let splice_path = variable("PRIVA_NATIVE_SPLICE_ARCHIVE");
        let aa = ClinvarAaCache::open(&aa_path).unwrap();
        let splice = ClinvarSpliceCache::open(&splice_path).unwrap();
        let mut wanted = HashSet::new();
        for keys in [aa.keys(), splice.keys()] {
            for key in keys.iter().step_by((keys.len() / 24).max(1)).take(24) {
                wanted.insert(key.as_str().to_owned());
            }
        }
        wanted.insert("__ABSENT_TRANSCRIPT__".to_owned());
        drop(aa);
        drop(splice);
        let known = ClinvarKnownVariants::load(&aa_path, &splice_path, Some(&wanted)).unwrap();
        let mut expected_aa = HashMap::new();
        let mut expected_splice = HashMap::new();
        let aa_count = visit_top_level_dict(
            &aa_source,
            |key| wanted.contains(key),
            |key, value| {
                expected_aa.insert(
                    key.to_string(),
                    decode_amino_acid_transcript(&aa_source, &key, &value, true)?,
                );
                Ok(())
            },
        )
        .unwrap();
        let splice_count = visit_top_level_dict(
            &splice_source,
            |key| wanted.contains(key),
            |key, value| {
                expected_splice.insert(
                    key.to_string(),
                    decode_splice_transcript(&splice_source, &key, &value)?,
                );
                Ok(())
            },
        )
        .unwrap();
        assert_eq!(known.amino_acid_transcripts, aa_count);
        assert_eq!(known.splice_transcripts, splice_count);
        assert_eq!(known.amino_acid, expected_aa);
        assert_eq!(known.splice, expected_splice);
    }

    #[test]
    fn gene_level_test_tokenizes_clnsig() {
        let two = "criteria_provided,_multiple_submitters,_no_conflicts";
        assert!(gene_level_pathogenic("Pathogenic/Likely_pathogenic", two));
        assert!(gene_level_pathogenic(" likely_PATHOGENIC |x", two));
        assert!(!gene_level_pathogenic(
            "Conflicting_classifications_of_pathogenicity",
            two
        ));
        assert!(!gene_level_pathogenic(
            "Pathogenic",
            "criteria_provided,_single_submitter"
        ));
        // The comma splits off "Pathogenic", as Python's re.split does.
        assert!(gene_level_pathogenic("Pathogenic,_low_penetrance", two));
        assert!(!gene_level_pathogenic("Benign/Likely_benign", two));
    }
}
