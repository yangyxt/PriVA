//! AnnotSV's input and output for the Nirvana reader's record table.
//!
//! annotsv-input writes the record table as a sites-only VCF: one symbolic
//! allele per record, ID = the record's variant_id, so AnnotSV's output joins
//! back by ID. Positions and types only; no bases, no genotypes. AnnotSV
//! refuses a VCF without FORMAT, so one placeholder sample column is added.
//!
//!   deletion, copy_number_loss                        <DEL>
//!   tandem_duplication, duplication, copy_number_gain <DUP>
//!   insertion, mobile_element_insertion               <INS> with SVLEN
//!   inversion                                         <INV>
//!
//! Records under --min-size bases (and SNV, MNV, deletion-insertions and
//! breakends) are left out and counted: AnnotSV ranks only deletions and
//! duplications and treats a breakend as a single point.
//!
//! annotsv-collect reads AnnotSV's output table (full-mode lines, one per
//! record) and writes one row per record:
//!
//!   scoring            AnnotSV's ACMG class, ranking score and criteria
//!                      (ClinGen/ACMG copy-number points, deletions and
//!                      duplications only), and what triggered criterion 2A
//!   history by allele  pathogenic entries wholly inside the record (P_*),
//!                      pathogenic entries partly overlapped (po_P_*, with
//!                      the share covered), benign entries wholly containing
//!                      the record (B_*, with their highest allele frequency)
//!   history by impact  pathogenic ClinVar small variants inside the record
//!   population         the benign layer (the B_* columns: entries of 1% or
//!                      more, the -benignAF default, wholly containing the
//!                      record), and the gnomAD-SV v4.1 sites AnnotSV reports
//!                      through the user files of gnomad-sv-files, judged here
//!                      with the same-allele rule of history_matcher (the
//!                      revised TruVari rule): same type; deletions,
//!                      duplications and inversions share at least
//!                      --min-overlap of the longer length and their lengths
//!                      are within --min-size-similarity (shorter / longer);
//!                      insertions lie within --insertion-distance bases and
//!                      their inserted lengths are within
//!                      --min-size-similarity. A site gnomAD itself filtered
//!                      counts only when no PASS site matches
//!                      (matched_filtered_only).
//!
//! gnomad_sv_status: matched, matched_filtered_only, no_match, or not_assessed
//! (the record was not sent to AnnotSV, the gnomAD user files were not given,
//! or AnnotSV cut the candidate list at 50 sites and none of the kept ones
//! matched; gnomad_sv_candidates_cut says which).
//!
//! With --records every record of the reader's table gets a row, in that
//! table's order; records not sent to AnnotSV say so in annotsv_status, and
//! the table's cohort columns are carried over.
//!
//! AnnotSV awards 2A whenever any pathogenic loss (or gain) entry lies wholly
//! inside the record. Its sources are ClinGen's curated regions and genes
//! (HI3, TS3), ClinVar variants (CLN, and dbVar copies of ClinVar), and OMIM
//! disease-gene spans (morbid). annotsv_2a_basis names the kinds present,
//! because the ClinGen/ACMG guideline means curated regions only.
use crate::io::{create, put_str, Res};
use crate::join::{Table, POPULATION_COLUMNS};
use crate::text::{float, int, or_empty, write_items, Tally, EMPTY};
use clap::Args as ClapArgs;
use std::cmp::Ordering;
use std::collections::{BTreeSet, HashMap};
use std::io::Write;

#[derive(ClapArgs)]
pub struct InputArgs {
    /// Nirvana reader record table
    #[arg(long)]
    pub records: String,
    #[arg(long, default_value_t = 50)]
    pub min_size: i64,
    #[arg(long)]
    pub out: String,
    #[arg(long)]
    pub counts: String,
}

#[derive(ClapArgs)]
pub struct CollectArgs {
    #[arg(long)]
    pub annotsv: String,
    /// Nirvana reader record table: a row for every record, and the cohort columns
    #[arg(long)]
    pub records: Option<String>,
    /// As given to annotsv-input
    #[arg(long, default_value_t = 50)]
    pub min_size: i64,
    #[arg(long, default_value = "gnomAD_SV_v4_1")]
    pub gnomad_prefix: String,
    #[arg(long, default_value_t = 0.8)]
    pub min_overlap: f64,
    #[arg(long, default_value_t = 0.95)]
    pub min_size_similarity: f64,
    #[arg(long, default_value_t = 500)]
    pub insertion_distance: i64,
    #[arg(long)]
    pub out: String,
    /// Also write the simple map from record ID to AnnotSV's population
    /// frequency annotations (FREQUENCY_COLUMNS), which the population
    /// filter reads
    #[arg(long)]
    pub frequencies_out: Option<String>,
    #[arg(long)]
    pub counts: String,
}

/// One row of a table, its columns by name; '.' for an absent column.
struct Row<'a> {
    table: &'a Table,
    f: &'a [String],
}

impl Row<'_> {
    fn get(&self, name: &str) -> &str {
        self.table.at(name).and_then(|i| self.f.get(i)).map(String::as_str).unwrap_or(EMPTY)
    }
}

fn symbol(variant_type: &str) -> Option<&'static str> {
    match variant_type {
        "deletion" | "copy_number_loss" => Some("DEL"),
        "tandem_duplication" | "duplication" | "copy_number_gain" => Some("DUP"),
        "insertion" | "mobile_element_insertion" => Some("INS"),
        "inversion" => Some("INV"),
        _ => None,
    }
}

/// Whether one record goes to AnnotSV.
struct Decision {
    /// written, left_out (a type AnnotSV is not given) or
    /// left_out_under_min_size
    key: &'static str,
    alt: Option<&'static str>,
    pos: i64,
    end: i64,
    size: i64,
}

fn decide(r: &Row, min_size: i64) -> Decision {
    let vt = r.get("variant_type");
    let pos = int(r.get("pos"));
    let end = int(r.get("end")).filter(|e| *e != 0).or(pos);
    let size = match int(r.get("sv_length")) {
        Some(n) if n != 0 => n,
        _ if matches!(vt, "insertion" | "mobile_element_insertion") =>
            int(r.get("alt_length")).unwrap_or(0) - int(r.get("ref_length")).unwrap_or(0),
        _ => end.unwrap_or(0) - pos.unwrap_or(0),
    }.abs();
    let (key, alt) = match (symbol(vt), pos) {
        (None, _) | (_, None) => ("left_out", None),
        _ if size < min_size && !vt.starts_with("copy_number") => ("left_out_under_min_size", None),
        (Some(a), _) => ("written", Some(a)),
    };
    Decision { key, alt, pos: pos.unwrap_or(0), end: end.unwrap_or(0), size }
}

/// Nirvana's interval text such as '-10,10' or '[-10, 10]'.
fn ci_pair(text: &str) -> Option<String> {
    let parts: Vec<i64> = text.split(',').filter_map(|x| int(x.trim_matches([' ', '[', ']']))).collect();
    if parts.len() == 2 { Some(format!("{},{}", parts[0], parts[1])) } else { None }
}

pub fn input(a: InputArgs) -> Res<()> {
    let mut t = Table::open(&a.records, &["variant_id", "chrom", "pos", "end", "variant_type"])?;
    let mut counts = Tally::default();
    let mut w = create(&a.out)?;
    let mut put = |s: String| writeln!(w, "{}", s).map_err(|e| e.to_string());
    put("##fileformat=VCFv4.2".into())?;
    for (id, d) in [("DEL", "Deletion"), ("DUP", "Duplication"), ("INS", "Insertion"), ("INV", "Inversion")] {
        put(format!("##ALT=<ID={},Description=\"{}\">", id, d))?;
    }
    for (id, n, kind, d) in [("SVTYPE", "1", "String", "Type of structural variant"),
        ("END", "1", "Integer", "End position"), ("SVLEN", "A", "Integer", "Length of the event"),
        ("CIPOS", "2", "Integer", "Uncertainty around POS"), ("CIEND", "2", "Integer", "Uncertainty around END")] {
        put(format!("##INFO=<ID={},Number={},Type={},Description=\"{}\">", id, n, kind, d))?;
    }
    put("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Placeholder genotype; AnnotSV needs a FORMAT column\">".into())?;
    put("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSITES_ONLY".into())?;
    while let Some(f) = t.next()? {
        let r = Row { table: &t, f: &f };
        let d = decide(&r, a.min_size);
        counts.add(format!("{}:{}", d.key, r.get("variant_type")), 1);
        let Some(alt) = d.alt else { continue };
        let mut info = if alt == "INS" {
            format!("SVTYPE=INS;END={};SVLEN={}", d.pos, d.size)
        } else {
            format!("SVTYPE={};END={};SVLEN={}", alt, d.end.max(d.pos + 1), if alt == "DEL" { -d.size } else { d.size })
        };
        for (column, tag) in [("ci_pos", "CIPOS"), ("ci_end", "CIEND")] {
            if let Some(pair) = ci_pair(r.get(column)) {
                info.push_str(&format!(";{}={}", tag, pair));
            }
        }
        put(format!("{}\t{}\t{}\tN\t<{}>\t.\tPASS\t{}\tGT\t0/1", r.get("chrom"), d.pos, r.get("variant_id"), alt, info))?;
    }
    w.flush().map_err(|e| e.to_string())?;
    write_items(&a.counts, &counts.rows())
}

const PASS: [&str; 8] = ["SV_type", "Gene_name", "Gene_count", "ACMG_class", "AnnotSV_ranking_score",
    "AnnotSV_ranking_criteria", "P_snvindel_nb", "P_snvindel_phen"];
const SCORING_AND_HISTORY: [&str; 15] = ["annotsv_sv_type", "annotsv_genes", "annotsv_gene_count",
    "annotsv_acmg_class", "annotsv_ranking_score", "annotsv_ranking_criteria", "annotsv_2a_basis",
    "annotsv_pathogenic_inside_sources", "annotsv_pathogenic_inside_count", "annotsv_pathogenic_partial_sources",
    "annotsv_pathogenic_partial_percent", "annotsv_benign_containing_sources", "annotsv_benign_containing_af_max",
    "annotsv_pathogenic_small_variants_inside", "annotsv_pathogenic_small_variant_phenotypes"];
/// The gnomad_sv_* columns, then the two cohort columns, as the join and the
/// criteria read them.
const GNOMAD: std::ops::Range<usize> = 3..20;
const COHORT: [&str; 2] = ["cohort_people_called", "cohort_people_with_record"];

/// The simple map from record ID to AnnotSV's population frequency
/// annotations (user, 23 November 2026: "At the end output a table of
/// simple map between var ID and AnnotSV PAF annotations"). From AnnotSV's
/// benign layer, for the record's own type (loss, gain, insertion or
/// inversion): the sources of the benign entries that wholly contain the
/// record (B_<type>_source) and their highest allele frequency
/// (B_<type>_AFmax; AnnotSV gives no counts for these). From the gnomAD-SV
/// v4.1 user files (gnomAD_SV_v4_1_<TYPE>_sites): the same-allele site with
/// its filter, how it matches, its allele frequency, allele count, allele
/// number, homozygotes and the highest group's frequency, name and allele
/// number.
pub const FREQUENCY_COLUMNS: [&str; 22] = ["variant_id", "annotsv_sv_type", "annotsv_status",
    "annotsv_benign_containing_sources", "annotsv_benign_containing_af_max", "gnomad_sv_status", "gnomad_sv_site",
    "gnomad_sv_site_type", "gnomad_sv_filter", "gnomad_sv_overlap", "gnomad_sv_distance",
    "gnomad_sv_size_similarity", "gnomad_sv_af", "gnomad_sv_ac", "gnomad_sv_an", "gnomad_sv_homozygotes",
    "gnomad_sv_grpmax_af", "gnomad_sv_grpmax_group", "gnomad_sv_grpmax_an", "gnomad_sv_same_allele_sites",
    "gnomad_sv_candidate_sites", "gnomad_sv_candidates_cut"];

fn kind(source: &str) -> &'static str {
    match source {
        "HI3" | "TS3" => "clingen_curated",
        "CLN" | "dbVar" => "clinvar_variant",
        "morbid" => "omim_disease_gene",
        _ => "other",
    }
}

fn kinds(sources: &str) -> String {
    let found: BTreeSet<&str> = sources.split(';').map(str::trim).filter(|s| !s.is_empty())
        .map(|s| kind(s.split(':').next().unwrap_or(""))).collect();
    or_empty(&found.into_iter().collect::<Vec<_>>().join(";")).to_string()
}

/// Python's int(float(text)).
fn whole(text: &str) -> Option<i64> {
    float(text).filter(|x| x.is_finite()).map(|x| x.trunc() as i64)
}

fn number(text: &str) -> f64 {
    float(text).unwrap_or(0.0)
}

fn four_digits(x: f64) -> String {
    format!("{:.4}", x).trim_end_matches('0').trim_end_matches('.').to_string()
}

/// A gnomAD-SV site as gnomad-sv-files packs it.
struct Site<'a>(Vec<&'a str>);

const SITE_FIELDS: usize = 13;

impl<'a> Site<'a> {
    /// site, type, start, end, svlen, an, ac, af, homozygotes, grpmax_af,
    /// grpmax_group, grpmax_an, filter
    fn at(&self, i: usize) -> &'a str {
        self.0[i]
    }
    fn pass(&self) -> bool {
        self.0[12] == "PASS"
    }
}

/// The packed sites of one AnnotSV user column, and whether AnnotSV cut the
/// list (it keeps 51 values and adds '...').
fn parse_sites(text: &str) -> Res<(Vec<Site<'_>>, bool)> {
    let (mut sites, mut cut) = (Vec::new(), false);
    for part in text.split(';').map(str::trim) {
        match part {
            "" | EMPTY => {}
            "..." => cut = true,
            p => {
                let values: Vec<&str> = p.split('|').collect();
                if values.len() != SITE_FIELDS {
                    return Err(format!("a gnomAD site has {} fields, expected {}: {}", values.len(), SITE_FIELDS,
                        p.chars().take(80).collect::<String>()));
                }
                sites.push(Site(values));
            }
        }
    }
    Ok((sites, cut))
}

/// A site judged against a record.
struct Match<'a, 'b> {
    site: &'b Site<'a>,
    overlap: Option<f64>,
    distance: Option<i64>,
    similarity: f64,
}

impl Match<'_, '_> {
    /// PASS sites first, then overlap (or closeness), size, frequency.
    fn better(&self, other: &Match) -> Ordering {
        let place = |m: &Match| m.overlap.unwrap_or(-(m.distance.unwrap_or(0) as f64));
        let cmp = |a: f64, b: f64| a.partial_cmp(&b).unwrap_or(Ordering::Equal);
        self.site.pass().cmp(&other.site.pass())
            .then(cmp(place(self), place(other)))
            .then(cmp(self.similarity, other.similarity))
            .then(cmp(number(self.site.at(7)), number(other.site.at(7))))
    }
}

/// The same-allele rule. Record and site in one convention: the site's BED
/// start + 1 is its VCF position, compared with AnnotSV's SV_start (the
/// record's VCF POS).
fn same_allele<'a, 'b>(sv: &str, start: i64, end: i64, length: i64, site: &'b Site<'a>, rule: &CollectArgs)
    -> Option<Match<'a, 'b>> {
    let s = whole(site.at(2)).unwrap_or(0) + 1;
    let e = whole(site.at(3)).filter(|e| *e != 0).unwrap_or(s);
    if sv == "INS" {
        let distance = (start - s).abs();
        let site_length = whole(site.at(4)).unwrap_or(0).abs();
        if site_length == 0 || length == 0 {
            // an unknown length never resembles a known one (TruVari)
            return None;
        }
        let similarity = length.min(site_length) as f64 / length.max(site_length) as f64;
        return (distance <= rule.insertion_distance && similarity >= rule.min_size_similarity)
            .then_some(Match { site, overlap: None, distance: Some(distance), similarity });
    }
    let shared = (end.min(e) - start.max(s)).max(0);
    let (own, other) = ((end - start).max(1), (e - s).max(1));
    let longer = own.max(other) as f64;
    let (overlap, similarity) = (shared as f64 / longer, own.min(other) as f64 / longer);
    (overlap >= rule.min_overlap && similarity >= rule.min_size_similarity)
        .then_some(Match { site, overlap: Some(overlap), distance: None, similarity })
}

fn blank(n: usize) -> Vec<String> {
    vec![EMPTY.to_string(); n]
}

fn not_assessed() -> Vec<String> {
    let mut v = blank(GNOMAD.len());
    v[0] = "not_assessed".into();
    v
}

fn gnomad_columns(sv: &str, r: &Row, rule: &CollectArgs, counts: &mut Tally) -> Res<Vec<String>> {
    let column = format!("{}_{}_sites", rule.gnomad_prefix, sv);
    if r.table.at(&column).is_none() {
        counts.add("gnomad_sv_columns_absent", 1);
        return Ok(not_assessed());
    }
    let (sites, cut) = parse_sites(or_empty(r.get(&column)))?;
    let start = whole(r.get("SV_start")).unwrap_or(0);
    let end = whole(r.get("SV_end")).filter(|e| *e != 0).unwrap_or(start);
    let length = whole(r.get("SV_length")).unwrap_or(0).abs();
    let judged: Vec<Match> = sites.iter().filter_map(|s| same_allele(sv, start, end, length, s, rule)).collect();
    let best = judged.iter().reduce(|best, m| if m.better(best) == Ordering::Greater { m } else { best });
    let mut v = blank(14);
    if let Some(m) = best {
        v[0] = if m.site.pass() { "matched" } else { "matched_filtered_only" }.into();
        v[1] = m.site.at(0).into();
        v[2] = m.site.at(1).into();
        v[3] = m.site.at(12).into();
        v[4] = m.overlap.map_or(EMPTY.into(), four_digits);
        v[5] = m.distance.map_or(EMPTY.into(), |d| d.to_string());
        v[6] = four_digits(m.similarity);
        // af, ac, an, homozygotes, grpmax_af, grpmax_group, grpmax_an
        for (k, i) in [7, 6, 5, 8, 9, 10, 11].into_iter().enumerate() {
            v[7 + k] = m.site.at(i).into();
        }
    } else {
        v[0] = if cut { "not_assessed" } else { "no_match" }.into();
    }
    counts.add(format!("gnomad_sv_status:{}:{}", sv, v[0]), 1);
    if cut {
        counts.add(format!("gnomad_sv_candidates_cut:{}", sv), 1);
    }
    v.extend([judged.len().to_string(), sites.len().to_string(), if cut { "yes" } else { "no" }.to_string()]);
    Ok(v)
}

pub fn collect(a: CollectArgs) -> Res<()> {
    let mut counts = Tally::default();
    let mut t = Table::open(&a.annotsv, &[])?;
    for need in ["ID", "Annotation_mode"].iter().chain(&PASS) {
        if t.at(need).is_none() {
            return Err(format!("{} lacks column {}", a.annotsv, need));
        }
    }
    let mut order: Vec<String> = Vec::new();
    let mut annotated: HashMap<String, Vec<String>> = HashMap::new();
    while let Some(f) = t.next()? {
        let r = Row { table: &t, f: &f };
        let g = |n: &str| or_empty(r.get(n)).to_string();
        if g("Annotation_mode") != "full" {
            continue;
        }
        let id = g("ID");
        if annotated.contains_key(&id) {
            return Err(format!("record {} has two full-mode lines", id));
        }
        let sv = g("SV_type");
        let own = match sv.as_str() { "DEL" => "loss", "DUP" => "gain", "INS" => "ins", "INV" => "inv", _ => "" };
        let of = |on: bool, name: String| if on { g(&name) } else { EMPTY.to_string() };
        let p_src = of(own != "inv", format!("P_{}_source", own));
        let partial = matches!(own, "loss" | "gain");
        let po_src = of(partial, format!("po_P_{}_source", own));
        let po_pct = of(partial, format!("po_P_{}_percent", own));
        let b_src = of(!own.is_empty(), format!("B_{}_source", own));
        let b_af = of(!own.is_empty(), format!("B_{}_AFmax", own));
        let criteria = g("AnnotSV_ranking_criteria");
        let basis = if criteria.contains("2A") && p_src != EMPTY { kinds(&p_src) } else { EMPTY.to_string() };
        let inside = if p_src == EMPTY { 0 } else { p_src.split(';').filter(|s| !s.trim().is_empty()).count() };
        let gnomad = if own.is_empty() { not_assessed() } else { gnomad_columns(&sv, &r, &a, &mut counts)? };
        for k in ["rows".to_string(), format!("class:{}", g("ACMG_class")), format!("2a_basis:{}", basis),
            format!("benign_entry:{}:{}", sv, if b_src != EMPTY { "yes" } else { "no" })] {
            counts.add(k, 1);
        }
        if inside > 0 {
            counts.add("with_pathogenic_inside", 1);
        }
        let mut values = vec![sv, g("Gene_name"), g("Gene_count"), g("ACMG_class"), g("AnnotSV_ranking_score"),
            criteria, basis, p_src, inside.to_string(), po_src, po_pct, b_src, b_af, g("P_snvindel_nb"),
            g("P_snvindel_phen"), "annotated".to_string()];
        values.extend(gnomad);
        order.push(id.clone());
        annotated.insert(id, values);
    }
    let mut w = create(&a.out)?;
    let mut header: Vec<&str> = vec!["variant_id"];
    header.extend(SCORING_AND_HISTORY);
    header.push("annotsv_status");
    header.extend(&POPULATION_COLUMNS[GNOMAD]);
    header.extend(COHORT);
    put_str(&mut w, &header)?;
    let mut frequencies = match &a.frequencies_out {
        Some(p) => {
            let mut f = create(p)?;
            put_str(&mut f, &FREQUENCY_COLUMNS)?;
            Some(f)
        }
        None => None,
    };
    let scoring = SCORING_AND_HISTORY.len();
    let mut write = |id: &str, values: &[String], cohort: [&str; 2]| {
        if let Some(f) = frequencies.as_mut() {
            // type, status, benign sources, benign highest frequency, then gnomAD-SV
            let mut row = vec![id, values[0].as_str(), values[scoring].as_str(), values[11].as_str(),
                values[12].as_str()];
            row.extend(values[scoring + 1..].iter().map(String::as_str));
            put_str(f, &row)?;
        }
        let mut row = vec![id];
        row.extend(values.iter().map(String::as_str));
        row.extend(cohort);
        put_str(&mut w, &row)
    };
    if let Some(path) = &a.records {
        let mut t = Table::open(path, &[])?;
        while let Some(f) = t.next()? {
            let r = Row { table: &t, f: &f };
            let id = r.get("variant_id");
            let values = annotated.remove(id).unwrap_or_else(|| {
                let mut v = blank(SCORING_AND_HISTORY.len());
                v.push(match decide(&r, a.min_size).key {
                    "left_out" => "not_sent_type",
                    "left_out_under_min_size" => "not_sent_under_min_size",
                    _ => "missing_from_annotsv_output",
                }.into());
                v.extend(not_assessed());
                v
            });
            counts.add(format!("annotsv_status:{}", values[SCORING_AND_HISTORY.len()]), 1);
            write(id, &values, COHORT.map(|n| r.get(n)))?;
        }
        if !annotated.is_empty() {
            counts.add("annotsv_lines_not_in_records", annotated.len() as u64);
        }
    }
    for id in &order {
        if let Some(values) = annotated.get(id) {
            if a.records.is_none() {
                counts.add("annotsv_status:annotated", 1);
            }
            write(id, values, [EMPTY, EMPTY])?;
        }
    }
    w.flush().map_err(|e| e.to_string())?;
    if let Some(f) = frequencies.as_mut() {
        f.flush().map_err(|e| e.to_string())?;
    }
    write_items(&a.counts, &counts.rows())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn interval_texts_and_kinds() {
        assert_eq!(ci_pair("-10,10").as_deref(), Some("-10,10"));
        assert_eq!(ci_pair("[-10, 10]").as_deref(), Some("-10,10"));
        assert_eq!(ci_pair("."), None);
        assert_eq!(kinds("HI3:GENE;CLN:1;dbVar:2"), "clingen_curated;clinvar_variant");
        assert_eq!(kinds("morbid:GENE; unknown"), "omim_disease_gene;other");
        assert_eq!(four_digits(0.95), "0.95");
        assert_eq!(four_digits(1.0), "1");
    }

    #[test]
    fn same_allele_rule() {
        let rule = CollectArgs { annotsv: String::new(), records: None, min_size: 50, gnomad_prefix: String::new(),
            min_overlap: 0.8, min_size_similarity: 0.95, insertion_distance: 500, out: String::new(),
            frequencies_out: None, counts: String::new() };
        let text = "S|DEL|99|1100|1000|1|1|0.1|0|0.1|nfe|1|PASS";
        let (sites, cut) = parse_sites(text).unwrap();
        assert!(!cut);
        assert!(same_allele("DEL", 100, 1100, 1000, &sites[0], &rule).is_some());
        assert!(same_allele("DEL", 400, 1400, 1000, &sites[0], &rule).is_none());
        let (sites, cut) = parse_sites("S|INS|999|1000|200|1|1|0.1|0|0.1|nfe|1|PASS;...").unwrap();
        assert!(cut);
        assert_eq!(same_allele("INS", 1400, 1400, 195, &sites[0], &rule).unwrap().distance, Some(400));
        assert!(same_allele("INS", 1400, 1400, 180, &sites[0], &rule).is_none());
        assert!(same_allele("INS", 1400, 1400, 0, &sites[0], &rule).is_none());
        assert!(parse_sites("S|DEL").is_err());
    }
}
