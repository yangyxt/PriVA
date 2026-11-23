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
//!     '.' and are counted.
use crate::io::{create, open, put_str, Res};
use crate::text::{fields, item, write_items, Tally, EMPTY};
use clap::Args as ClapArgs;
use std::collections::{HashMap, HashSet};
use std::io::{BufRead, Write};

#[derive(ClapArgs)]
pub struct Args {
    #[arg(long)]
    pub nmd_table: String,
    #[arg(long)]
    pub nirvana_rows: String,
    #[arg(long)]
    pub domain_lookup: String,
    #[arg(long)]
    pub expression_lookup: String,
    /// annotsv-collect table
    #[arg(long)]
    pub annotsv: Option<String>,
    #[arg(long)]
    pub out: String,
    #[arg(long)]
    pub counts: String,
}

const KEY: [&str; 3] = ["record", "variant_id", "transcript_id"];
const IDENTITY: [&str; 12] = ["record", "variant_id", "chrom", "pos", "end", "notation", "variant_class",
    "precision", "breakpoint_window_reaches_exon", "transcript_id", "gene_name", "strand"];
const NMD_CONCEPTS: [&str; 15] = ["structure_method", "decay", "decay_rule", "frame", "stop_status", "start_codon",
    "ref_protein_length", "alt_protein_length", "protein_position", "protein_truncated_fraction", "exons_affected",
    "exons_affected_count", "exons_skipped_splice_site", "ref_exon_count", "stop_exon"];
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
    let mut nmd = Table::open(&a.nmd_table, &nmd_needed)?;
    let nmd_key = nmd.cols(&row_key);
    while let Some(f) = nmd.next()? {
        wanted.insert(pick(&f, &nmd_key)?);
    }
    let mut nirvana: HashMap<Vec<String>, Vec<String>> = HashMap::new();
    let (mut total, mut unmatched, mut repeated) = (0u64, 0u64, 0u64);
    let mut rows = Table::open(&a.nirvana_rows, &row_key.iter().chain(&NIRVANA).copied().collect::<Vec<_>>())?;
    let (rkey, rvalues) = (rows.cols(&row_key), rows.cols(&NIRVANA));
    while let Some(f) = rows.next()? {
        total += 1;
        let key = pick(&f, &rkey)?;
        if !wanted.contains(&key) {
            unmatched += 1;
        } else if nirvana.contains_key(&key) {
            repeated += 1;
        } else {
            nirvana.insert(key, pick(&f, &rvalues)?);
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
    let mut out = create(&a.out)?;
    let nirvana_names: Vec<String> = NIRVANA.iter().map(|n| format!("nirvana_{}", n)).collect();
    let mut header: Vec<&str> = IDENTITY.to_vec();
    header.push("nirvana_row");
    header.extend(nirvana_names.iter().map(String::as_str));
    header.extend(NMD_CONCEPTS);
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
        let listed = nirvana.get(&pick(&f, &nmd_key)?);
        let mut row: Vec<&str> = identity.iter().map(|&i| f[i].as_str()).collect();
        row.push(if listed.is_some() { "yes" } else { "no" });
        row.extend(listed.unwrap_or(&none).iter().map(String::as_str));
        row.extend(concepts.iter().map(|&i| f[i].as_str()));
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
    write_items(&a.counts, &items)
}
