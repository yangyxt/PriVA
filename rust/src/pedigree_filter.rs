//! Rust version of `scripts/pedigree_filtration_per_fam.py`.
//!
//! Keeps the records of a family VCF that at least one patient (pedigree
//! phenotype 2) carries, with allele 1 or 2 in GT, and that no control
//! (phenotype 1) has as a homozygous or hemizygous non-reference genotype.
//! A record that a patient carries with a call DRAGEN tagged as possibly
//! mosaic goes to a separate callset, the mosaic callset (`--mosaic_output`),
//! instead of the main output; PriVA ranks that callset on its own (user
//! decision, 30 November 2026; Rust only). A call is tagged when its FORMAT FT
//! (the person's own DRAGEN FILTER) names a filter that starts with `Mosaic`
//! (MosaicLowAF, MosaicHardQUAL) or its FORMAT MOSAIC is 1 (the person's own
//! DRAGEN record had INFO MOSAIC, "Potential mosaic variant"; written by
//! fill_reference_from_gvcf --mark-mosaic-calls). Genotypes are not changed.
//! Callers without these tags send nothing there. Without `--mosaic_output`
//! these records are left out.
//! Before that, a record stays only when every patient's genotype has FORMAT
//! DP of at least 6 and GQ of at least 10 (`--min_patient_dp`,
//! `--min_patient_gq`; a missing value fails, 0 turns a limit off; user
//! decision, 29 November 2026; Rust only). Controls are not checked.
//! Each kept record gets INFO VARIANT_SOURCE: PATERNAL, MATERNAL, DENOVO,
//! INHERITED or UNKNOWN.
//!
//! Behaviour reproduced from the Python script:
//! - the pedigree is read as pandas does with `dtype=str, keep_default_na=False`:
//!   every line is a row (a `#FamilyID` header line too), only the first six
//!   tab-separated fields count and missing trailing fields are missing values;
//! - the proband is the family's first patient row; the father and the mother
//!   are the first PaternalID and MaternalID of any family row that is not a
//!   missing value (`0`, `.`, empty, `NA`, `nan`, `NaN`, `-`; `-9` stays an ID),
//!   not necessarily the proband's own parents;
//! - the proband carries a record only with allele 1, so allele 2 alone gives
//!   UNKNOWN, while patients and controls are judged on alleles 1 and 2;
//! - a family missing from the pedigree logs an error and exits 0 without
//!   writing the output; a family without a patient, or a patient sample in a
//!   record without GT, stops the run with exit code 1;
//! - pysam answers a lookup of a sample name the VCF lacks with a KeyError, so
//!   a family member who is not a VCF sample stops the run when the script
//!   first looks them up: a patient at the first record, a control at the
//!   first record a patient carries, the proband's father or mother at the
//!   first kept record the proband carries with allele 1. The script checks
//!   patients and controls in set order, which changes from run to run; they
//!   are checked here in pedigree order;
//! - a VCF whose header already defines INFO VARIANT_SOURCE (the script's own
//!   output) is refused before the output is opened: pysam will not add the
//!   definition twice.
//!
//! Records are written the way pysam writes them (see `vcf_text`): the PASS
//! filter line second in the header, the VARIANT_SOURCE definition appended
//! last, INFO END synchronised. Other columns are copied unchanged, which
//! equals htslib's own formatting for bcftools-written input such as PriVA's
//! family VCFs. When a record stops the run, the output keeps the header and
//! the records before it, as pysam closes the file.
use crate::cli::{Result, invalid};
use crate::vcf_text::{
    TextSink, create_writer, info_value, open_reader, pysam_header, pysam_sync_end,
};
use std::collections::HashMap;
use std::error::Error;
use std::fs;
use std::io::BufRead;
use std::path::Path;

const USAGE: &str = "usage: priva pedigree-filter -v VCF -p PED_TABLE -f TARGET_FAM -o OUTPUT_VCF [--mosaic_output MOSAIC_VCF] [--min_patient_dp N] [--min_patient_gq N]";

/// The genotype quality rule (user decision, 29 November 2026): a record stays for
/// the family only when every patient's genotype has FORMAT DP and GQ at or above
/// these values; a missing value fails. 0 turns a limit off.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct PatientQuality {
    pub min_dp: i64,
    pub min_gq: i64,
}

impl Default for PatientQuality {
    fn default() -> Self {
        PatientQuality { min_dp: 6, min_gq: 10 }
    }
}
const SOURCE_LINE: &str =
    "##INFO=<ID=VARIANT_SOURCE,Number=1,Type=String,Description=\"Source of the variant\">";
/// Parent IDs the Python script replaces with a missing value.
const MISSING_PARENT: [&str; 7] = ["0", ".", "", "NA", "nan", "NaN", "-"];

/// Allele indexes of one sample's GT; `None` is a missing allele (`.`).
type Genotype = Vec<Option<u32>>;

pub(crate) fn dispatch(args: &[String]) -> Result<()> {
    if args == ["--help"] || args == ["-h"] {
        println!("{USAGE}");
        return Ok(());
    }
    let mut options: HashMap<&str, String> = HashMap::new();
    let mut index = 0;
    while index < args.len() {
        let (option, inline) = match args[index].split_once('=') {
            Some((name, value)) if name.starts_with("--") => (name, Some(value.to_owned())),
            _ => (args[index].as_str(), None),
        };
        let name = match option {
            "-v" | "--vcf" => "vcf",
            "-p" | "--ped_table" => "ped_table",
            "-f" | "--target_fam" => "target_fam",
            "-o" | "--output" => "output",
            "--mosaic_output" => "mosaic_output",
            "--min_patient_dp" => "min_patient_dp",
            "--min_patient_gq" => "min_patient_gq",
            _ => return Err(invalid(format!("unknown option {option:?}\n{USAGE}"))),
        };
        let value = match inline {
            Some(value) => value,
            None => {
                index += 1;
                args.get(index)
                    .cloned()
                    .ok_or_else(|| invalid(format!("{option} needs a value\n{USAGE}")))?
            }
        };
        options.insert(name, value);
        index += 1;
    }
    let mut take = |name: &str| {
        options
            .remove(name)
            .ok_or_else(|| invalid(format!("--{name} is required\n{USAGE}")))
    };
    let (vcf, ped, family, output) = (
        take("vcf")?,
        take("ped_table")?,
        take("target_fam")?,
        take("output")?,
    );
    let mosaic_output = options.remove("mosaic_output");
    let mut quality = PatientQuality::default();
    for (name, slot) in [
        ("min_patient_dp", &mut quality.min_dp),
        ("min_patient_gq", &mut quality.min_gq),
    ] {
        if let Some(text) = options.remove(name) {
            *slot = text
                .parse()
                .map_err(|_| invalid(format!("--{name} needs a whole number, not {text:?}")))?;
        }
    }
    // Like the Python script, a failure after the arguments exits with code 1.
    if let Err(error) = pedigree_filter(
        Path::new(&vcf),
        Path::new(&ped),
        &family,
        Path::new(&output),
        mosaic_output.as_deref().map(Path::new),
        quality,
    ) {
        eprintln!("priva pedigree-filter: {error}");
        std::process::exit(1);
    }
    Ok(())
}

/// The family members the filter needs, chosen as the Python script does.
#[derive(Debug, PartialEq)]
struct Family {
    proband: String,
    proband_sex: String,
    patients: Vec<String>,
    controls: Vec<String>,
    father: Option<String>,
    mother: Option<String>,
}

/// Pedigree rows as pandas reads them: six fields, missing trailing ones `None`.
fn read_pedigree(text: &str) -> Result<Vec<[Option<String>; 6]>> {
    let text = text.strip_prefix('\u{feff}').unwrap_or(text);
    let mut rows = Vec::new();
    for (number, line) in text.split('\n').enumerate() {
        let line = line.strip_suffix('\r').unwrap_or(line);
        if line.is_empty() {
            continue;
        }
        if line.contains('"') {
            return Err(invalid(format!(
                "pedigree line {}: quoted fields are outside the validated contract",
                number + 1
            )));
        }
        let mut row: [Option<String>; 6] = Default::default();
        for (cell, value) in row.iter_mut().zip(line.split('\t')) {
            *cell = Some(value.to_owned());
        }
        rows.push(row);
    }
    Ok(rows)
}

/// `None` when the pedigree has no row of the family.
fn family_members(rows: &[[Option<String>; 6]], target: &str) -> Result<Option<Family>> {
    let rows: Vec<_> = rows
        .iter()
        .filter(|row| row[0].as_deref() == Some(target))
        .collect();
    if rows.is_empty() {
        return Ok(None);
    }
    let with_phenotype = |phenotype: &str| -> Vec<String> {
        rows.iter()
            .filter(|row| row[5].as_deref() == Some(phenotype))
            .filter_map(|row| row[1].clone())
            .collect()
    };
    let patients = with_phenotype("2");
    let proband = patients
        .first()
        .cloned()
        .ok_or_else(|| invalid(format!("family {target} has no patient (phenotype 2)")))?;
    let proband_sex = rows
        .iter()
        .find(|row| row[1].as_deref() == Some(proband.as_str()))
        .map(|row| row[4].clone().unwrap_or_else(|| "nan".to_owned()))
        .unwrap_or_default();
    let parent = |column: usize| {
        rows.iter()
            .filter_map(|row| row[column].clone())
            .find(|id| !MISSING_PARENT.contains(&id.as_str()))
    };
    Ok(Some(Family {
        proband,
        proband_sex,
        patients,
        controls: with_phenotype("1"),
        father: parent(2),
        mother: parent(3),
    }))
}

/// A family member's sample column, or the name pysam does not find.
enum Sample {
    Column(usize),
    Absent(String),
}

/// The family as found in the VCF header, and whether the header defines END.
struct Roles {
    patients: Vec<Sample>,
    controls: Vec<Sample>,
    /// `None` is a member the script never looks up: no parent, or an empty ID.
    proband: Option<Sample>,
    father: Option<Sample>,
    mother: Option<Sample>,
    proband_sex: String,
    end_defined: bool,
}

fn pedigree_filter(
    vcf: &Path,
    ped: &Path,
    target: &str,
    output: &Path,
    mosaic_output: Option<&Path>,
    quality: PatientQuality,
) -> Result<()> {
    let rows = read_pedigree(&fs::read_to_string(ped)?)?;
    let Some(family) = family_members(&rows, target)? else {
        eprintln!("ERROR: Family {target} not found in pedigree file.");
        return Ok(());
    };
    eprintln!(
        "INFO: The proband is {} and the proband sex is {}; patients {:?}, controls {:?}, father {:?}, mother {:?}",
        family.proband,
        family.proband_sex,
        family.patients,
        family.controls,
        family.father,
        family.mother
    );
    let mut reader = open_reader(vcf)?;
    let (mut buffer, mut number, mut header) = (Vec::new(), 0, Vec::new());
    let samples_line = loop {
        match next_line(reader.as_mut(), &mut buffer, &mut number)? {
            Some(text) if text.starts_with("#CHROM") => break text.to_owned(),
            Some(text) if text.starts_with('#') => header.push(text.to_owned()),
            Some(_) => return Err(invalid(format!("line {number}: a record before #CHROM"))),
            None => return Err(invalid("the VCF has no #CHROM line")),
        }
    };
    if header
        .iter()
        .any(|line: &String| line.starts_with("##INFO=<ID=VARIANT_SOURCE,"))
    {
        return Err(invalid(
            "the VCF header already defines INFO VARIANT_SOURCE, which pysam will not add twice",
        ));
    }
    header.push(SOURCE_LINE.to_owned());
    let columns: HashMap<&str, usize> = samples_line
        .split('\t')
        .skip(9)
        .enumerate()
        .map(|(index, sample)| (sample, index + 9))
        .collect();
    let sample = |id: &str| match columns.get(id) {
        Some(&column) => Sample::Column(column),
        None => Sample::Absent(id.to_owned()),
    };
    let unique = |ids: &[String]| {
        let mut seen: Vec<&String> = Vec::new();
        for id in ids {
            if !seen.contains(&id) {
                seen.push(id);
            }
        }
        seen.into_iter().map(|id| sample(id)).collect::<Vec<_>>()
    };
    // The script's _get_genotype skips an empty ID instead of looking it up.
    let person = |id: Option<&str>| id.filter(|id| !id.is_empty()).map(sample);
    let roles = Roles {
        patients: unique(&family.patients),
        controls: unique(&family.controls),
        proband: person(Some(family.proband.as_str())),
        father: person(family.father.as_deref()),
        mother: person(family.mother.as_deref()),
        proband_sex: family.proband_sex.clone(),
        end_defined: header
            .iter()
            .any(|line| line.starts_with("##INFO=<ID=END,")),
    };
    header.push(samples_line.clone());
    let mut writer = create_writer(output)?;
    let mut mosaic_writer = mosaic_output.map(create_writer).transpose()?;
    for line in pysam_header(&header) {
        writer.write_line(line.as_bytes())?;
        writer.write_line(b"\n")?;
        if let Some(mosaic) = mosaic_writer.as_deref_mut() {
            mosaic.write_line(line.as_bytes())?;
            mosaic.write_line(b"\n")?;
        }
    }
    // Like pysam's `with` block, close the output even when a record stops the run.
    let outcome = filter_records(
        reader.as_mut(),
        writer.as_mut(),
        mosaic_writer.as_deref_mut(),
        &roles,
        number,
        quality,
    );
    let closed = writer.finish();
    let mosaic_closed = mosaic_writer.map(|mosaic| mosaic.finish()).transpose();
    let left_out = outcome?;
    closed?;
    mosaic_closed?;
    eprintln!(
        "INFO: {} records left out because a patient's genotype has DP below {} or GQ below {} (or none)",
        left_out.low_quality, quality.min_dp, quality.min_gq
    );
    match mosaic_output {
        Some(path) => eprintln!(
            "INFO: {} records that a patient carries with a call tagged mosaic written to {}",
            left_out.mosaic, path.display()
        ),
        None => eprintln!(
            "INFO: {} records left out because a patient carries them with a call tagged mosaic",
            left_out.mosaic
        ),
    }
    eprintln!("INFO: Filtered VCF written to {}", output.display());
    Ok(())
}

/// The next line without its line ending, or `None` at the end of the input.
pub(crate) fn next_line<'a>(
    reader: &mut dyn BufRead,
    buffer: &'a mut Vec<u8>,
    number: &mut usize,
) -> Result<Option<&'a str>> {
    buffer.clear();
    if reader.read_until(b'\n', buffer)? == 0 {
        return Ok(None);
    }
    *number += 1;
    if buffer.last() == Some(&b'\n') {
        buffer.pop();
    }
    let buffer: &'a Vec<u8> = buffer;
    let line = std::str::from_utf8(buffer)
        .map_err(|_| invalid(format!("line {number}: not UTF-8 text")))?;
    Ok(Some(line.strip_suffix('\r').unwrap_or(line)))
}

fn absent(line: usize, id: &str) -> Box<dyn Error> {
    invalid(format!(
        "line {line}: pedigree member {id:?} is not a sample in the VCF (pysam: invalid sample name)"
    ))
}

/// The start of DRAGEN's filter names for potential mosaic calls: MosaicLowAF
/// (allele fraction below its threshold) and MosaicHardQUAL (QUAL below 3.01).
const MOSAIC_FILTER_PREFIX: &str = "Mosaic";
/// The per-person FORMAT tag fill_reference_from_gvcf --mark-mosaic-calls
/// writes (1) where the person's own DRAGEN record had INFO MOSAIC.
const MOSAIC_FORMAT: &str = "MOSAIC";

/// Records not in the main output, by reason.
#[derive(Debug, Default, PartialEq, Eq)]
struct LeftOut {
    /// A patient's genotype fails the quality rule.
    low_quality: usize,
    /// A patient carries the record with a call tagged mosaic: written to the
    /// mosaic callset, or left out when there is none.
    mosaic: usize,
}

/// Writes the kept records, those a patient carries with a call tagged mosaic
/// to `mosaic_writer`; returns how many were left out for the quality rule
/// and how many went to the mosaic callset.
fn filter_records(
    reader: &mut dyn BufRead,
    writer: &mut dyn TextSink,
    // `+ 'static`, the boxed writer's own bound: with the default bound the
    // borrow of the box would have to last as long as the box itself.
    mut mosaic_writer: Option<&mut (dyn TextSink + 'static)>,
    roles: &Roles,
    mut number: usize,
    quality: PatientQuality,
) -> Result<LeftOut> {
    let mut buffer = Vec::new();
    let mut left_out = LeftOut::default();
    while let Some(text) = next_line(reader, &mut buffer, &mut number)? {
        if text.is_empty() {
            continue;
        }
        if text.starts_with('#') {
            return Err(invalid(format!(
                "line {number}: a header line after #CHROM"
            )));
        }
        let mut fields: Vec<&str> = text.split('\t').collect();
        if fields.len() < 8 {
            return Err(invalid(format!("line {number}: fewer than 8 VCF columns")));
        }
        let line = number;
        let alleles_in_record = match fields[4] {
            "." => 1,
            alts => 1 + alts.split(',').count() as u32,
        };
        let gt_index = fields
            .get(8)
            .and_then(|format| format.split(':').position(|key| key == "GT"));
        let genotype = |column: usize| -> Result<Genotype> {
            let index = gt_index.ok_or_else(|| {
                invalid(format!(
                    "line {line}: a family sample has no GT in this record"
                ))
            })?;
            let value = fields
                .get(column)
                .and_then(|sample| sample.split(':').nth(index))
                .unwrap_or(".");
            parse_gt(value, alleles_in_record)
                .map_err(|error| invalid(format!("line {line}: {error}")))
        };
        // record.samples[sample]['GT']: an absent sample fails, then a missing GT.
        let required = |sample: &Sample| -> Result<Genotype> {
            match sample {
                Sample::Column(column) => genotype(*column),
                Sample::Absent(id) => Err(absent(line, id)),
            }
        };
        // _get_genotype reads GT with .get: a missing GT gives no genotype.
        let optional = |sample: &Option<Sample>| -> Result<Option<Genotype>> {
            match sample {
                None => Ok(None),
                Some(Sample::Absent(id)) => Err(absent(line, id)),
                Some(Sample::Column(column)) if gt_index.is_some() => genotype(*column).map(Some),
                Some(Sample::Column(_)) => Ok(None),
            }
        };
        // A patient's call tagged mosaic by DRAGEN (FORMAT FT or MOSAIC) sends the
        // record to the mosaic callset (user decision, 30 November 2026).
        let format_index = |tag: &str| {
            fields
                .get(8)
                .and_then(|format| format.split(':').position(|key| key == tag))
        };
        let (ft_index, mosaic_index) = (format_index("FT"), format_index(MOSAIC_FORMAT));
        // The quality rule, before anything else: every patient needs DP and GQ at or
        // above the limits (user decision, 29 November 2026).
        let value_at = |column: usize, index: Option<usize>| -> Option<i64> {
            fields
                .get(column)
                .and_then(|value| value.split(':').nth(index?))
                .and_then(|text| text.parse().ok())
        };
        let (dp_index, gq_index) = (format_index("DP"), format_index("GQ"));
        let passes = |limit: i64, value: Option<i64>| limit <= 0 || value.is_some_and(|v| v >= limit);
        let patients_pass = roles.patients.iter().all(|patient| match patient {
            Sample::Column(column) => {
                passes(quality.min_dp, value_at(*column, dp_index))
                    && passes(quality.min_gq, value_at(*column, gq_index))
            }
            Sample::Absent(_) => true,
        });
        if !patients_pass {
            left_out.low_quality += 1;
            continue;
        }
        let mosaic_call = |sample: &Sample| -> bool {
            let Sample::Column(column) = sample else {
                return false;
            };
            let value = |index: Option<usize>| {
                fields
                    .get(*column)
                    .and_then(|call| call.split(':').nth(index?))
            };
            value(ft_index).is_some_and(|ft| {
                ft.split(';')
                    .any(|name| name.starts_with(MOSAIC_FILTER_PREFIX))
            }) || value(mosaic_index) == Some("1")
        };
        let mut carried = false;
        let mut carried_mosaic = false;
        for patient in &roles.patients {
            if is_variant_carrier(&required(patient)?) {
                carried = true;
                carried_mosaic |= mosaic_call(patient);
            }
        }
        if !carried {
            continue;
        }
        let mut control_homozygous = false;
        for control in &roles.controls {
            if is_homozygous_or_hemizygous(&required(control)?) {
                control_homozygous = true;
                break;
            }
        }
        if control_homozygous {
            continue;
        }
        // The parents are looked up only once the proband carries allele 1.
        let proband = optional(&roles.proband)?;
        let source = if has_variant(proband.as_ref()) {
            let father = optional(&roles.father)?;
            let mother = optional(&roles.mother)?;
            variant_source(
                fields[0],
                &roles.proband_sex,
                proband.as_ref(),
                father.as_ref(),
                mother.as_ref(),
            )
        } else {
            "UNKNOWN"
        };
        let pos: i64 = fields[1]
            .parse()
            .map_err(|_| invalid(format!("line {line}: POS is not an integer")))?;
        let alts: Vec<&str> = fields[4].split(',').collect();
        let info = pysam_sync_end(
            pos,
            fields[3],
            &alts,
            &set_info(fields[7], "VARIANT_SOURCE", source),
        );
        if !roles.end_defined && info_value(&info, "END").is_some() {
            // pysam fails here too (OSError) after writing the header.
            return Err(invalid(format!(
                "line {line}: the record needs INFO END, which the header does not define"
            )));
        }
        fields[7] = &info;
        let kept = fields.join("\t");
        if carried_mosaic {
            left_out.mosaic += 1;
            let Some(mosaic) = mosaic_writer.as_deref_mut() else {
                continue;
            };
            mosaic.write_line(kept.as_bytes())?;
            mosaic.write_line(b"\n")?;
        } else {
            writer.write_line(kept.as_bytes())?;
            writer.write_line(b"\n")?;
        }
    }
    Ok(left_out)
}

/// GT text as pysam's allele tuple: an allele beyond the record's alleles is
/// missing, like `.`.
pub(crate) fn parse_gt(value: &str, alleles_in_record: u32) -> Result<Genotype> {
    if value.is_empty() || value == "." {
        return Ok(vec![None]);
    }
    value
        .split(['/', '|'])
        .map(|allele| match allele {
            "." => Ok(None),
            _ => allele
                .parse::<u32>()
                .map(|allele| (allele < alleles_in_record).then_some(allele))
                .map_err(|_| invalid(format!("GT {value:?} is not a genotype"))),
        })
        .collect()
}

fn is_variant_carrier(genotype: &[Option<u32>]) -> bool {
    genotype.contains(&Some(1)) || genotype.contains(&Some(2))
}

fn is_homozygous_or_hemizygous(genotype: &[Option<u32>]) -> bool {
    match genotype.first() {
        Some(Some(first)) => *first != 0 && genotype.iter().all(|allele| *allele == Some(*first)),
        _ => false,
    }
}

fn genotype_exists(genotype: Option<&Genotype>) -> bool {
    genotype.is_some_and(|genotype| genotype.iter().all(Option::is_some))
}

fn has_variant(genotype: Option<&Genotype>) -> bool {
    genotype_exists(genotype) && genotype.is_some_and(|genotype| genotype.contains(&Some(1)))
}

fn variant_source(
    chrom: &str,
    proband_sex: &str,
    proband: Option<&Genotype>,
    father: Option<&Genotype>,
    mother: Option<&Genotype>,
) -> &'static str {
    if !has_variant(proband) {
        return "UNKNOWN";
    }
    let autosomal = || {
        if !genotype_exists(father) || !genotype_exists(mother) {
            return if has_variant(father) || has_variant(mother) {
                "INHERITED"
            } else {
                "UNKNOWN"
            };
        }
        match (has_variant(father), has_variant(mother)) {
            (false, false) => "DENOVO",
            (true, false) => "PATERNAL",
            (false, true) => "MATERNAL",
            (true, true) => "INHERITED",
        }
    };
    match chrom.replace("chr", "").to_uppercase().as_str() {
        "X" => match proband_sex {
            "1" if !genotype_exists(mother) => "UNKNOWN",
            "1" if has_variant(mother) => "MATERNAL",
            "1" => "DENOVO",
            "2" => autosomal(),
            _ => "UNKNOWN",
        },
        "Y" => match proband_sex {
            "1" if !genotype_exists(father) => "UNKNOWN",
            "1" if has_variant(father) => "PATERNAL",
            "1" => "DENOVO",
            _ => "UNKNOWN",
        },
        _ => autosomal(),
    }
}

/// INFO after pysam's `record.info[key] = value`: an existing key is updated
/// in place, a new one is appended.
fn set_info(info: &str, key: &str, value: &str) -> String {
    let item = format!("{key}={value}");
    if info == "." {
        return item;
    }
    let mut placed = false;
    let mut items: Vec<&str> = info
        .split(';')
        .map(|existing| {
            let name = existing.split_once('=').map_or(existing, |(name, _)| name);
            if name == key && !placed {
                placed = true;
                item.as_str()
            } else {
                existing
            }
        })
        .collect();
    if !placed {
        items.push(&item);
    }
    items.join(";")
}

#[cfg(test)]
mod tests {
    use super::*;

    fn gt(text: &str) -> Genotype {
        parse_gt(text, 4).unwrap()
    }

    /// Collects written lines in memory.
    struct Lines(std::rc::Rc<std::cell::RefCell<Vec<u8>>>);

    impl TextSink for Lines {
        fn write_line(&mut self, line: &[u8]) -> std::io::Result<()> {
            self.0.borrow_mut().extend_from_slice(line);
            Ok(())
        }
        fn finish(self: Box<Self>) -> std::io::Result<()> {
            Ok(())
        }
    }

    fn two_patients() -> Roles {
        // Columns 9 and 10: the patients; 11 and 12: the parents.
        Roles {
            patients: vec![Sample::Column(9), Sample::Column(10)],
            controls: vec![Sample::Column(11), Sample::Column(12)],
            proband: Some(Sample::Column(9)),
            father: Some(Sample::Column(11)),
            mother: Some(Sample::Column(12)),
            proband_sex: "1".into(),
            end_defined: false,
        }
    }

    /// Runs the filter on `text`; returns the counts and the written records of
    /// the main output and of the mosaic callset.
    fn run(text: String, quality: PatientQuality, mosaic: bool) -> (LeftOut, String, String) {
        let kept = std::rc::Rc::new(std::cell::RefCell::new(Vec::new()));
        let moved = std::rc::Rc::new(std::cell::RefCell::new(Vec::new()));
        let (mut writer, mut mosaic_writer) = (Lines(kept.clone()), Lines(moved.clone()));
        let left_out = filter_records(
            &mut std::io::Cursor::new(text),
            &mut writer,
            mosaic.then_some(&mut mosaic_writer as &mut (dyn TextSink + 'static)),
            &two_patients(),
            0,
            quality,
        )
        .unwrap();
        let text = |lines: &std::rc::Rc<std::cell::RefCell<Vec<u8>>>| {
            String::from_utf8(lines.borrow().clone()).unwrap()
        };
        (left_out, text(&kept), text(&moved))
    }

    /// The proband's call of each written record.
    fn proband_calls(written: &str) -> Vec<&str> {
        written
            .lines()
            .map(|line| line.split('\t').nth(9).unwrap())
            .collect()
    }

    #[test]
    fn records_need_depth_and_quality_in_every_patient() {
        // The parents (columns 11 and 12) are never checked.
        let record = |kid: &str, sib: &str| {
            format!("chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t{kid}\t{sib}\t0/0:2:3\t./.:.:.\n")
        };
        let text = [
            record("0/1:6:10", "0/0:30:50"),
            record("0/1:5:40", "0/0:30:50"),
            record("0/1:30:9", "0/0:30:50"),
            record("0/1:30:40", "./.:.:."),
            record("0/1:30:40", "0/1:6:10"),
        ]
        .concat();
        let (left_out, kept, moved) = run(text, PatientQuality::default(), true);
        // Record 2: depth 5; record 3: GQ 9; record 4: the sibling has no values.
        assert_eq!(left_out, LeftOut { low_quality: 3, mosaic: 0 });
        assert_eq!(kept.lines().count(), 2);
        assert!(moved.is_empty());
    }

    #[test]
    fn records_with_a_mosaic_call_of_a_patient_go_to_the_mosaic_callset() {
        // FORMAT FT is the person's own DRAGEN FILTER; MOSAIC=1 marks the
        // person's own DRAGEN record with INFO MOSAIC.
        let record = |kid: &str, sib: &str| {
            format!("chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT:FT:MOSAIC\t{kid}\t{sib}\t0/0:PASS:.\t0/0:PASS:.\n")
        };
        let text = [
            record("0/1:MosaicLowAF:1", "0/0:PASS:."),
            record("0/1:PASS:.", "0/0:PASS:."),
            record("0/1:PASS:.", "0/1:MosaicHardQUAL:."),
            record("0/1:PASS:1", "0/1:PASS:."),
            record("0/1:LowDepth;MosaicLowAF:.", "0/1:PASS:."),
            // A mosaic tag of a patient who does not carry the record does not count.
            record("0/1:PASS:.", "0/0:MosaicLowAF:1"),
            // No patient carries it: left out as before.
            record("0/0:MosaicLowAF:1", "./.:.:."),
        ]
        .concat();
        let off = PatientQuality { min_dp: 0, min_gq: 0 };
        let (left_out, kept, moved) = run(text.clone(), off, true);
        assert_eq!(left_out, LeftOut { low_quality: 0, mosaic: 4 });
        assert_eq!(proband_calls(&kept), ["0/1:PASS:.", "0/1:PASS:."]);
        assert_eq!(
            proband_calls(&moved),
            ["0/1:MosaicLowAF:1", "0/1:PASS:.", "0/1:PASS:1", "0/1:LowDepth;MosaicLowAF:."]
        );
        // Genotypes and tags are written unchanged; VARIANT_SOURCE is added.
        assert!(moved.lines().all(|line| line.contains("VARIANT_SOURCE=")));
        // Without a mosaic callset those records are left out of the main output.
        let (left_out, kept_alone, moved) = run(text, off, false);
        assert_eq!(left_out, LeftOut { low_quality: 0, mosaic: 4 });
        assert_eq!(kept_alone, kept);
        assert!(moved.is_empty());
    }

    #[test]
    fn genotypes_parse_like_pysam_allele_tuples() {
        assert_eq!(gt("0/1"), vec![Some(0), Some(1)]);
        assert_eq!(gt("1|2"), vec![Some(1), Some(2)]);
        assert_eq!(gt("./."), vec![None, None]);
        assert_eq!(gt("."), vec![None]);
        assert_eq!(gt("1"), vec![Some(1)]);
        assert_eq!(gt("0/."), vec![Some(0), None]);
        assert!(parse_gt("A/1", 4).is_err());
        assert_eq!(parse_gt("0/1", 1).unwrap(), vec![Some(0), None]);
    }

    #[test]
    fn carriers_count_alleles_one_and_two_only() {
        assert!(is_variant_carrier(&gt("0/1")));
        assert!(is_variant_carrier(&gt("0/2")));
        assert!(!is_variant_carrier(&gt("0/3")));
        assert!(!is_variant_carrier(&gt("./.")));
        assert!(is_homozygous_or_hemizygous(&gt("1/1")));
        assert!(is_homozygous_or_hemizygous(&gt("2|2")));
        assert!(is_homozygous_or_hemizygous(&gt("1")));
        assert!(is_homozygous_or_hemizygous(&gt("3/3")));
        assert!(!is_homozygous_or_hemizygous(&gt("0/0")));
        assert!(!is_homozygous_or_hemizygous(&gt("./.")));
        assert!(!is_homozygous_or_hemizygous(&gt("1/2")));
    }

    #[test]
    fn variant_sources_follow_the_python_rules() {
        let (het, ref_, miss, alt2) = (gt("0/1"), gt("0/0"), gt("./."), gt("0/2"));
        let source = variant_source;
        assert_eq!(
            source("chr1", "1", Some(&het), Some(&ref_), Some(&ref_)),
            "DENOVO"
        );
        assert_eq!(
            source("chr1", "1", Some(&het), Some(&het), Some(&ref_)),
            "PATERNAL"
        );
        assert_eq!(
            source("chr1", "1", Some(&het), Some(&ref_), Some(&het)),
            "MATERNAL"
        );
        assert_eq!(
            source("chr1", "1", Some(&het), Some(&het), Some(&het)),
            "INHERITED"
        );
        assert_eq!(
            source("chr1", "1", Some(&het), Some(&het), Some(&miss)),
            "INHERITED"
        );
        assert_eq!(
            source("chr1", "1", Some(&het), None, Some(&ref_)),
            "UNKNOWN"
        );
        assert_eq!(
            source("chr1", "1", Some(&alt2), Some(&ref_), Some(&ref_)),
            "UNKNOWN"
        );
        assert_eq!(source("chrX", "1", Some(&het), None, Some(&ref_)), "DENOVO");
        assert_eq!(source("X", "1", Some(&het), None, Some(&het)), "MATERNAL");
        assert_eq!(source("chrX", "1", Some(&het), None, None), "UNKNOWN");
        assert_eq!(
            source("chrX", "2", Some(&het), Some(&ref_), Some(&ref_)),
            "DENOVO"
        );
        assert_eq!(
            source("chrX", "nan", Some(&het), Some(&ref_), Some(&ref_)),
            "UNKNOWN"
        );
        assert_eq!(
            source("chrY", "1", Some(&gt("1")), Some(&gt("1")), None),
            "PATERNAL"
        );
        assert_eq!(
            source("chrY", "1", Some(&gt("1")), Some(&gt("0")), None),
            "DENOVO"
        );
        assert_eq!(
            source("chrY", "2", Some(&gt("1")), Some(&gt("1")), None),
            "UNKNOWN"
        );
    }

    #[test]
    fn family_members_are_chosen_like_the_python_script() {
        let rows = read_pedigree(
            "#FamilyID\tIndividualID\tPaternalID\tMaternalID\tSex\tPhenotype\r\n\
             F1\tsib\t-9\t0\t2\t1\n\
             F1\tkid\tdad\tmom\t1\t2\textra\n\
             \n\
             F1\tdad\t0\t0\t1\t1\n\
             F1\tmom\tNA\t.\t2\t2\n\
             F2\tother\n",
        )
        .unwrap();
        assert_eq!(
            family_members(&rows, "F1").unwrap().unwrap(),
            Family {
                proband: "kid".into(),
                proband_sex: "1".into(),
                patients: vec!["kid".into(), "mom".into()],
                controls: vec!["sib".into(), "dad".into()],
                father: Some("-9".into()),
                mother: Some("mom".into()),
            }
        );
        assert_eq!(family_members(&rows, "F3").unwrap(), None);
        assert!(family_members(&rows, "F2").is_err());
    }

    #[test]
    fn info_updates_in_place_or_appends() {
        assert_eq!(
            set_info(".", "VARIANT_SOURCE", "DENOVO"),
            "VARIANT_SOURCE=DENOVO"
        );
        assert_eq!(
            set_info("DP=3", "VARIANT_SOURCE", "DENOVO"),
            "DP=3;VARIANT_SOURCE=DENOVO"
        );
        assert_eq!(
            set_info("VARIANT_SOURCE=UNKNOWN;DP=3", "VARIANT_SOURCE", "DENOVO"),
            "VARIANT_SOURCE=DENOVO;DP=3"
        );
    }
}
