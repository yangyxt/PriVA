//! Joins the concept columns into one row per record and transcript.
//!
//! The nmd_projector table is the base: every one of its rows gives one
//! output row, in the same order. Joined to it:
//!   - the domain lookup and the expression lookup, which hold one row per
//!     nmd_projector row in the same order (checked line by line on record,
//!     variant_id and transcript_id);
//!   - the Nirvana reader's rows, by variant_id, chrom, pos and
//!     transcript_id; nmd_projector rows Nirvana does not list keep
//!     nirvana_row = no;
//!   - with --annotsv, the population frequency columns of the record from
//!     the annotsv-collect table (by variant_id). Records the table lacks get
//!     '.' and are counted;
//!   - with --protein-change, the protein change Ensembl VEP writes (the
//!     table of bin/vep_protein_change.sh, task VEP_PROTEIN_CHANGE), by
//!     variant_id and transcript, for PS1 and PM5: used only when VEP's
//!     transcript version (from its HGVSc) is the row's; else '.' and counted.
use crate::io::{create, open, put_str, Res};
use crate::text::{fields, item, write_items, Tally, EMPTY};
use clap::Args as ClapArgs;
use std::collections::{HashMap, HashSet};
use std::io::{BufRead, Write};

#[derive(ClapArgs)]
pub struct Args {
    #[arg(long)]
    pub nmd_table: String,
    /// The Nirvana reader's rows table
    #[arg(long, required_unless_present = "nirvana_transcripts", conflicts_with = "nirvana_transcripts")]
    pub nirvana_rows: Option<String>,
    /// The same values read from the Nirvana JSON itself: the table of
    /// nirvana-query --per variants.transcripts --fields TRANSCRIPT_FIELDS
    #[arg(long)]
    pub nirvana_transcripts: Option<String>,
    /// With --nirvana-transcripts: Nirvana bioType values that count, or 'all'
    #[arg(long, default_value = "mRNA")]
    pub biotypes: String,
    /// With --nirvana-transcripts: a transcript whose consequence terms are
    /// all in this list lies beside the record and gives no row; 'none'
    /// keeps every one
    #[arg(long, default_value = "upstream_gene_variant,downstream_gene_variant")]
    pub outside_consequences: String,
    #[arg(long)]
    pub domain_lookup: String,
    #[arg(long)]
    pub expression_lookup: String,
    /// annotsv-collect table
    #[arg(long)]
    pub annotsv: Option<String>,
    /// The protein change Ensembl VEP writes for each record and transcript
    /// (bin/vep_protein_change.sh): its hgvsp, consequence and
    /// protein_position become hgvsp, hgvsp_consequence and hgvsp_position
    #[arg(long)]
    pub protein_change: Option<String>,
    #[arg(long)]
    pub out: String,
    #[arg(long)]
    pub counts: String,
}

/// The --fields of the nirvana-query call (--per variants.transcripts,
/// --where .source=<source>) that writes --nirvana-transcripts:
/// column=path in the Nirvana JSON.
pub const TRANSCRIPT_FIELDS: &str = "variant_id=id,chrom=chromosome,pos=position,transcript_id=.transcript,\
    biotype=.bioType,consequence=.consequence,impact=.impact,exons=.exons,introns=.introns,\
    protein_position=.proteinPos,is_canonical=.isCanonical,complete_overlap=.completeOverlap,\
    gene_fusions=.geneFusions,hgvsp=.hgvsp";

/// Nirvana's HGVSp in the form VEP's VCF output writes it, for PS1 and PM5
/// against VEP-written ClinVar changes: the protein change out of its
/// brackets (`p.(Ala2Val)` -> `p.Ala2Val`) and `=` as `%3D`; the protein ID
/// is kept.
pub fn vep_form(hgvsp: &str) -> String {
    let (id, change) = match hgvsp.rsplit_once(':') {
        Some((id, change)) => (Some(id), change),
        None => (None, hgvsp),
    };
    let change = match change.strip_prefix("p.(").and_then(|c| c.strip_suffix(')')) {
        Some(inner) => format!("p.{inner}"),
        None => change.to_string(),
    }
    .replace('=', "%3D");
    match id {
        Some(id) => format!("{id}:{change}"),
        None => change,
    }
}

/// One row of the nirvana-query table as the rows table's NIRVANA values,
/// or None when the transcript does not count.
fn from_query(f: &[String], c: &[usize], biotypes: &Option<HashSet<&str>>, outside: &HashSet<&str>)
    -> Res<Option<Vec<String>>> {
    let at = |i: usize| f.get(c[i]).map(String::as_str).unwrap_or(".");
    if biotypes.as_ref().is_some_and(|b| !b.contains(at(0))) {
        return Ok(None);
    }
    let terms: Vec<String> = match at(1) {
        "." => Vec::new(),
        t if t.starts_with('[') => serde_json::from_str(t).map_err(|e| format!("consequence '{}': {}", t, e))?,
        t => vec![t.to_string()],
    };
    if !outside.is_empty() && !terms.is_empty() && terms.iter().all(|t| outside.contains(t.as_str())) {
        return Ok(None);
    }
    let fusions: Vec<serde_json::Value> = match at(8) {
        "." => Vec::new(),
        t => match serde_json::from_str(t).map_err(|e| format!("gene_fusions '{}': {}", t, e))? {
            serde_json::Value::Array(a) => a,
            one => vec![one],
        },
    };
    let yes = |text: &str| if text == "true" { "yes" } else { "no" }.to_string();
    let in_frame = if fusions.is_empty() { ".".to_string() } else {
        yes(if fusions.iter().any(|x| x["inFrame"].as_bool().unwrap_or(false)) { "true" } else { "false" })
    };
    Ok(Some(vec![if terms.is_empty() { ".".into() } else { terms.join("&") }, at(2).into(), at(3).into(), at(4).into(),
        at(5).into(), yes(at(6)), yes(at(7)), fusions.len().to_string(), in_frame]))
}

const KEY: [&str; 3] = ["record", "variant_id", "transcript_id"];
const IDENTITY: [&str; 12] = ["record", "variant_id", "chrom", "pos", "end", "notation", "variant_class",
    "precision", "breakpoint_window_reaches_exon", "transcript_id", "gene_name", "strand"];
/// start_search to rescue_kozak and stop_codon are nmd_projector's from version 0.5.0.
const NMD_CONCEPTS: [&str; 21] = ["structure_method", "decay", "decay_rule", "frame", "stop_status", "stop_codon",
    "start_codon", "start_search", "rescue_start_aa", "scan_first_atg", "atgs_before_rescue", "rescue_kozak",
    "ref_protein_length", "alt_protein_length", "protein_position", "protein_truncated_fraction", "exons_affected",
    "exons_affected_count", "exons_skipped_splice_site", "ref_exon_count", "stop_exon"];
/// The protein change for PS1 and PM5: Nirvana's own (its HGVSp in VEP's
/// form, its consequence and protein position) when Nirvana writes one for the
/// row, else Ensembl VEP's from --protein-change (privasv 0.14.0; the user,
/// 29 November 2026: "IF NirVanna already has the HGVSp for the query records,
/// then we reuse it instead of launching VEP ourselves"); '.' in all four
/// columns when neither writes an HGVSp. `hgvsp_source` says which (nirvana,
/// vep or '.'). From privasv 0.11.0 to
/// 0.12.0 these came from nmd_projector 0.10.0's own text, in 0.13.0 from VEP.
pub const PROTEIN_CHANGE: [&str; 3] = ["hgvsp", "hgvsp_consequence", "hgvsp_position"];
pub const PROTEIN_CHANGE_SOURCE: &str = "hgvsp_source";
/// The columns of the --protein-change table read here, in that order.
const VEP_COLUMNS: [&str; 6] = ["variant_id", "transcript_id", "hgvsc", "hgvsp", "consequence", "protein_position"];
pub const POPULATION_COLUMNS: [&str; 22] = ["annotsv_status", "annotsv_benign_containing_sources",
    "annotsv_benign_containing_af_max", "gnomad_sv_status", "gnomad_sv_site", "gnomad_sv_site_type",
    "gnomad_sv_filter", "gnomad_sv_overlap", "gnomad_sv_distance", "gnomad_sv_size_similarity", "gnomad_sv_af",
    "gnomad_sv_ac", "gnomad_sv_an", "gnomad_sv_homozygotes", "gnomad_sv_grpmax_af", "gnomad_sv_grpmax_group",
    "gnomad_sv_grpmax_an", "gnomad_sv_same_allele_sites", "gnomad_sv_candidate_sites", "gnomad_sv_candidates_cut",
    "cohort_people_called", "cohort_people_with_record"];
const GNOMAD_STATUS: usize = 3;
const NIRVANA: [&str; 9] = ["consequence", "impact", "exons", "introns", "protein_position", "is_canonical",
    "complete_overlap", "gene_fusion_count", "gene_fusion_in_frame"];

/// A table read line by line, with its columns by name.
pub struct Table {
    pub names: Vec<String>,
    index: HashMap<String, usize>,
    reader: Box<dyn BufRead>,
    path: String,
    line: String,
}

impl Table {
    /// Opens a table and stops when a needed column is missing.
    pub fn open(path: &str, needed: &[&str]) -> Res<Table> {
        let mut reader = open(path)?;
        let mut first = String::new();
        reader.read_line(&mut first).map_err(|e| format!("{}: {}", path, e))?;
        let names: Vec<String> = fields(&first).into_iter().map(String::from).collect();
        let index: HashMap<String, usize> = names.iter().enumerate().map(|(i, n)| (n.clone(), i)).collect();
        let missing: Vec<&str> = needed.iter().copied().filter(|n| !index.contains_key(*n)).collect();
        if !missing.is_empty() {
            return Err(format!("{} lacks column(s): {}", path, missing.join(", ")));
        }
        Ok(Table { names, index, reader, path: path.to_string(), line: String::new() })
    }
    pub fn at(&self, name: &str) -> Option<usize> {
        self.index.get(name).copied()
    }
    pub fn col(&self, name: &str) -> usize {
        self.index[name]
    }
    pub fn cols(&self, names: &[&str]) -> Vec<usize> {
        names.iter().map(|n| self.col(n)).collect()
    }
    /// The next row, or None at the end.
    pub fn next(&mut self) -> Res<Option<Vec<String>>> {
        self.line.clear();
        if self.reader.read_line(&mut self.line).map_err(|e| format!("{}: {}", self.path, e))? == 0 {
            return Ok(None);
        }
        Ok(Some(fields(&self.line).into_iter().map(String::from).collect()))
    }
}

fn pick(f: &[String], at: &[usize]) -> Res<Vec<String>> {
    at.iter().map(|&i| f.get(i).cloned().ok_or_else(|| "a row is shorter than its header".to_string())).collect()
}

pub fn run(a: Args) -> Res<()> {
    let nmd_needed: Vec<&str> = IDENTITY.iter().chain(&NMD_CONCEPTS).copied().chain(["note"]).collect();
    let row_key = ["variant_id", "chrom", "pos", "transcript_id"];
    // keys of the base table, so only matching Nirvana rows are held
    let mut wanted: HashSet<Vec<String>> = HashSet::new();
    // and (variant_id, transcript without version), for VEP's protein change
    let mut wanted_change: HashSet<(String, String)> = HashSet::new();
    let mut nmd = Table::open(&a.nmd_table, &nmd_needed)?;
    let nmd_key = nmd.cols(&row_key);
    while let Some(f) = nmd.next()? {
        let key = pick(&f, &nmd_key)?;
        wanted_change.insert((key[0].clone(), crate::gtf::bare(&key[3]).to_string()));
        wanted.insert(key);
    }
    let mut nirvana: HashMap<Vec<String>, Vec<String>> = HashMap::new();
    let (mut total, mut unmatched, mut repeated) = (0u64, 0u64, 0u64);
    let query_columns = ["biotype", "consequence", "impact", "exons", "introns", "protein_position", "is_canonical",
        "complete_overlap", "gene_fusions"];
    let from_json = a.nirvana_transcripts.is_some();
    let value_columns: &[&str] = if from_json { &query_columns } else { &NIRVANA };
    let rows_path = a.nirvana_transcripts.as_deref().or(a.nirvana_rows.as_deref()).unwrap_or_default();
    let mut rows = Table::open(rows_path, &row_key.iter().chain(value_columns).copied().collect::<Vec<_>>())?;
    let (rkey, rvalues) = (rows.cols(&row_key), rows.cols(value_columns));
    // Nirvana's own HGVSp of the row, when its table has the column
    let hgvsp_at = rows.at("hgvsp");
    let mut nirvana_hgvsp: HashMap<Vec<String>, String> = HashMap::new();
    let biotypes: Option<HashSet<&str>> = if a.biotypes == "all" { None } else { Some(a.biotypes.split(',').collect()) };
    let outside: HashSet<&str> =
        if a.outside_consequences == "none" { HashSet::new() } else { a.outside_consequences.split(',').collect() };
    while let Some(f) = rows.next()? {
        total += 1;
        let key = pick(&f, &rkey)?;
        if !wanted.contains(&key) {
            unmatched += 1;
            continue;
        }
        let values = if from_json {
            match from_query(&f, &rvalues, &biotypes, &outside).map_err(|e| format!("{}: {}", rows_path, e))? {
                Some(v) => v,
                None => continue,
            }
        } else {
            pick(&f, &rvalues)?
        };
        if let Some(h) = hgvsp_at.and_then(|i| f.get(i)).filter(|h| !h.is_empty() && h.as_str() != EMPTY) {
            nirvana_hgvsp.insert(key.clone(), vep_form(h));
        }
        if nirvana.insert(key, values).is_some() {
            repeated += 1;
        }
    }
    if repeated > 0 {
        return Err(format!("{} Nirvana rows repeat a key; the join needs the key to be unique", repeated));
    }
    let mut population: HashMap<String, Vec<String>> = HashMap::new();
    if let Some(path) = &a.annotsv {
        let needed: Vec<&str> = ["variant_id"].into_iter().chain(POPULATION_COLUMNS).collect();
        let mut t = Table::open(path, &needed)?;
        let (id, values) = (t.col("variant_id"), t.cols(&POPULATION_COLUMNS));
        while let Some(f) = t.next()? {
            population.insert(f[id].clone(), pick(&f, &values)?);
        }
    }
    let pop_names: &[&str] = if a.annotsv.is_some() { &POPULATION_COLUMNS } else { &[] };
    // VEP's protein change by (variant_id, transcript without version): the
    // transcript version its HGVSc names, then hgvsp, consequence, position
    let mut vep: HashMap<(String, String), (String, [String; 3])> = HashMap::new();
    let mut vep_rows = 0u64;
    if let Some(path) = &a.protein_change {
        let mut t = Table::open(path, &VEP_COLUMNS)?;
        let c = t.cols(&VEP_COLUMNS);
        while let Some(f) = t.next()? {
            vep_rows += 1;
            let v = pick(&f, &c)?;
            let key = (v[0].clone(), crate::gtf::bare(&v[1]).to_string());
            if !wanted_change.contains(&key) {
                continue;
            }
            let named = if v[2].contains(':') { v[2].split(':').next().unwrap_or("") } else { v[1].as_str() };
            let version = crate::known::version(named).to_string();
            if vep.insert(key, (version, [v[3].clone(), v[4].clone(), v[5].clone()])).is_some() {
                return Err(format!("{}: a record and transcript appear twice", path));
            }
        }
    }

    let mut counts = Tally::default();
    let mut nmd = Table::open(&a.nmd_table, &IDENTITY)?;
    let mut dom = Table::open(&a.domain_lookup, &[&KEY[..], &["domain_lookup_status"]].concat())?;
    let mut exp = Table::open(&a.expression_lookup, &[&KEY[..], &["expression_lookup_status"]].concat())?;
    let extra = |t: &Table| -> Vec<String> { t.names.iter().filter(|n| !KEY.contains(&n.as_str())).cloned().collect() };
    let (dom_extra, exp_extra) = (extra(&dom), extra(&exp));
    let at = |t: &Table, names: &[String]| -> Vec<usize> { names.iter().map(|n| t.col(n)).collect() };
    let (dom_at, exp_at) = (at(&dom, &dom_extra), at(&exp, &exp_extra));
    let (dom_key, exp_key, nmd_key3) = (dom.cols(&KEY), exp.cols(&KEY), nmd.cols(&KEY));
    let (dom_status, exp_status) = (dom.col("domain_lookup_status"), exp.col("expression_lookup_status"));
    let functional = dom.at("functional_domain_hit");
    let (identity, concepts) = (nmd.cols(&IDENTITY), nmd.cols(&NMD_CONCEPTS));
    let (id, decay, note) = (nmd.col("variant_id"), nmd.col("decay"), nmd.col("note"));
    let tx = nmd.col("transcript_id");
    let mut out = create(&a.out)?;
    let nirvana_names: Vec<String> = NIRVANA.iter().map(|n| format!("nirvana_{}", n)).collect();
    let mut header: Vec<&str> = IDENTITY.to_vec();
    header.push("nirvana_row");
    header.extend(nirvana_names.iter().map(String::as_str));
    header.extend(NMD_CONCEPTS);
    header.extend(PROTEIN_CHANGE);
    header.push(PROTEIN_CHANGE_SOURCE);
    header.extend(dom_extra.iter().chain(&exp_extra).map(String::as_str));
    header.extend(pop_names);
    header.push("note");
    put_str(&mut out, &header)?;
    let mut number = 1;
    let none: Vec<String> = vec![EMPTY.to_string(); NIRVANA.len()];
    let no_population: Vec<String> = vec![EMPTY.to_string(); POPULATION_COLUMNS.len()];
    while let Some(f) = nmd.next()? {
        number += 1;
        let key3 = pick(&f, &nmd_key3)?;
        let d = dom.next()?.unwrap_or_default();
        let e = exp.next()?.unwrap_or_default();
        for (name, other, columns) in [("domain lookup", &d, &dom_key), ("expression lookup", &e, &exp_key)] {
            if pick(other, columns).ok().as_ref() != Some(&key3) {
                return Err(format!("line {} of the {} does not belong to the same row as the nmd_projector table",
                    number, name));
            }
        }
        let nk = pick(&f, &nmd_key)?;
        let listed = nirvana.get(&nk);
        let mut row: Vec<&str> = identity.iter().map(|&i| f[i].as_str()).collect();
        row.push(if listed.is_some() { "yes" } else { "no" });
        row.extend(listed.unwrap_or(&none).iter().map(String::as_str));
        row.extend(concepts.iter().map(|&i| f[i].as_str()));
        // the protein change: Nirvana's own first (its row has the row's own
        // transcript version by the join key), else VEP's, only for the row's
        // own transcript version
        let change: [&str; 4] = match (nirvana_hgvsp.get(&nk), listed) {
            (Some(h), Some(v)) => {
                counts.add("protein_change:from_nirvana", 1);
                [h.as_str(), v[0].as_str(), v[4].as_str(), "nirvana"]
            }
            _ => match (&a.protein_change, vep.get(&(f[id].clone(), crate::gtf::bare(&f[tx]).to_string()))) {
                (None, _) => {
                    counts.add("protein_change:no_table", 1);
                    [EMPTY; 4]
                }
                (Some(_), None) => {
                    counts.add("protein_change:no_vep_row", 1);
                    [EMPTY; 4]
                }
                // VEP writes no HGVSp for the transcript (no change to the
                // protein, or an exon-level change with both ends in introns):
                // no protein change, so neither PS1 nor PM5 (the user, 29
                // November 2026: "Then no PS1 and PM5.")
                (Some(_), Some((_, values))) if values[0].is_empty() || values[0] == EMPTY => {
                    counts.add("protein_change:vep_writes_none", 1);
                    [EMPTY; 4]
                }
                (Some(_), Some((v, values))) if !v.is_empty() && v == crate::known::version(&f[tx]) => {
                    counts.add("protein_change:from_vep", 1);
                    [values[0].as_str(), values[1].as_str(), values[2].as_str(), "vep"]
                }
                (Some(_), Some(_)) => {
                    counts.add("protein_change:other_transcript_version", 1);
                    [EMPTY; 4]
                }
            },
        };
        row.extend(change);
        row.extend(dom_at.iter().map(|&i| d[i].as_str()));
        row.extend(exp_at.iter().map(|&i| e[i].as_str()));
        if a.annotsv.is_some() {
            let p = population.get(&f[id]);
            counts.add(format!("population:{}", p.map_or("no_annotsv_row", |p| p[GNOMAD_STATUS].as_str())), 1);
            row.extend(p.unwrap_or(&no_population).iter().map(String::as_str));
        }
        row.push(&f[note]);
        put_str(&mut out, &row)?;
        counts.add("rows", 1);
        counts.add(format!("nirvana_row:{}", if listed.is_some() { "yes" } else { "no" }), 1);
        counts.add(format!("decay:{}", f[decay]), 1);
        counts.add(format!("domain_lookup_status:{}", d[dom_status]), 1);
        counts.add(format!("expression_lookup_status:{}", e[exp_status]), 1);
        if let Some(i) = functional {
            counts.add(format!("decay_and_functional_domain_hit:{},{}", f[decay], d[i]), 1);
        }
    }
    if dom.next()?.is_some() || exp.next()?.is_some() {
        return Err("a lookup table has more rows than the nmd_projector table".into());
    }
    out.flush().map_err(|e| e.to_string())?;
    let mut items = counts.rows();
    items.push(item("nirvana_rows_read", total));
    items.push(item("nirvana_rows_without_an_nmd_projector_row", unmatched));
    if a.protein_change.is_some() {
        items.push(item("protein_change_rows_read", vep_rows));
    }
    write_items(&a.counts, &items)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nirvana_hgvsp_in_vep_form() {
        assert_eq!(vep_form("ENSP00000375892.2:p.(Ala2Val)"), "ENSP00000375892.2:p.Ala2Val");
        assert_eq!(vep_form("ENSP1.1:p.(Lys50AsnfsTer11)"), "ENSP1.1:p.Lys50AsnfsTer11");
        assert_eq!(vep_form("ENSP1.1:p.(Leu12=)"), "ENSP1.1:p.Leu12%3D");
        assert_eq!(vep_form("ENSP1.1:p.Met1?"), "ENSP1.1:p.Met1?");
        assert_eq!(vep_form("p.(Gly5_Ala7del)"), "p.Gly5_Ala7del");
    }
}
