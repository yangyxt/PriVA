//! The Nirvana reader as a query tool (user, 23 November 2026: "a fully
//! compiled rust tool, that user can super efficiently extract anything
//! from the JSON from any perspective"). Two commands:
//!
//!   nirvana-index   one pass over the block-compressed JSON; writes, for
//!                   every record, its ID, chromosome, position and the
//!                   place of its line in the file, so that a later query
//!                   jumps to a record instead of reading the file
//!   nirvana-query   writes a tab-separated table of any values of the
//!                   JSON, named by their paths
//!
//! A path names keys from the top of one position object, joined by '.':
//!   id      variants.transcripts.bioType      variants.gnomad.allAf
//! Lists are passed through on the way ('[]' after a key is allowed and
//! means the same: variants[].transcripts[].bioType). '[]' at the END of
//! a path gives the list's items one by one instead of the list.
//!
//! --per says what one output row is: 'record' (one row per position
//! object) or a path to a list (one row per item, for example
//! 'variants.transcripts' or 'gnomad'). With a list, a path that starts
//! with '.' is read inside the row's item ('.bioType'); other paths are
//! read from the top of the record as before.
//!
//! A cell holds: '.' when the path finds nothing; the value itself when it
//! finds one text, number or true/false; compact JSON when it finds an
//! object or a list, or more than one value (then a JSON list of them).
//! Numbers and words are written as Nirvana wrote them.
//!
//! --where keeps the rows for which a path finds (=) or does not find
//! (!=) the given value. --ids, --id and --region choose the records;
//! with --index they are read by jumping, otherwise the file is read once
//! and a record's line is parsed only when its ID is wanted. Only the
//! keys the paths name are built in memory; everything else on a line is
//! skipped without being stored. --section genes or header reads those
//! parts of the file with the same paths.
use crate::io::{create, create_gz, finish_gz, open, read_ids, write_counts, Res};
use clap::Args as ClapArgs;
use flate2::write::GzEncoder;
use noodles_bgzf as bgzf;
use serde::de::{DeserializeSeed, Deserializer, IgnoredAny, MapAccess, SeqAccess, Visitor};
use serde_json::{Map, Value};
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufWriter, Write};

#[derive(ClapArgs)]
pub struct IndexArgs {
    /// Nirvana JSON, block-compressed (as Nirvana writes it)
    #[arg(long)]
    pub json: String,
    /// The index to write (.gz)
    #[arg(long)]
    pub out: String,
    /// Required start of header.annotator; 'any' accepts every version
    #[arg(long, default_value = "Illumina Connected Annotations 3.25")]
    pub annotator_prefix: String,
    #[arg(long, default_value = "GRCh38")]
    pub assembly: String,
    #[arg(long)]
    pub counts: Option<String>,
}

#[derive(ClapArgs)]
pub struct QueryArgs {
    /// Nirvana JSON, plain or compressed
    #[arg(long)]
    pub json: String,
    /// Index of nirvana-index: records are read by jumping to them
    #[arg(long)]
    pub index: Option<String>,
    /// The part of the file to read
    #[arg(long, default_value = "positions", value_parser = ["positions", "genes", "header"])]
    pub section: String,
    /// What one row is: 'record', or a path to a list
    #[arg(long, default_value = "record")]
    pub per: String,
    /// Columns: paths, or name=path, joined by ','; may be given more than once
    #[arg(long, required = true, value_delimiter = ',')]
    pub fields: Vec<String>,
    /// Keep a row when path=value holds, or path!=value; may be repeated
    #[arg(long = "where")]
    pub tests: Vec<String>,
    /// Record IDs to read, one per line
    #[arg(long)]
    pub ids: Option<String>,
    /// A record ID to read; may be repeated
    #[arg(long)]
    pub id: Vec<String>,
    /// Records that start in chrom:from-to (or a whole chromosome)
    #[arg(long)]
    pub region: Option<String>,
    /// With a list in --per: a record with no row left still gives one
    /// row, its item columns '.'
    #[arg(long)]
    pub keep_empty: bool,
    /// Table to write: a file, a .gz file, or '-' for standard output
    #[arg(long, default_value = "-")]
    pub out: String,
    #[arg(long)]
    pub counts: Option<String>,
}

#[derive(ClapArgs)]
pub struct FieldsArgs {
    /// The step whose --fields to print
    #[arg(long = "for", value_parser = ["coding_filter", "population_filter", "concepts", "clinvar", "genes"])]
    pub step: String,
}

/// The --fields each workflow step gives to nirvana-query, kept beside the
/// code that reads the resulting table.
pub fn fields(a: FieldsArgs) -> Res<()> {
    println!("{}", match a.step.as_str() {
        "coding_filter" => crate::coding::TRANSCRIPT_FIELDS,
        "population_filter" => crate::population::NIRVANA_FIELDS,
        "clinvar" => crate::clinvar::NIRVANA_FIELDS,
        "genes" => crate::rank::GENE_FIELDS,
        _ => crate::join::TRANSCRIPT_FIELDS,
    });
    Ok(())
}

// ---------------------------------------------------------------- paths
#[derive(Clone, Debug, PartialEq)]
pub struct Path {
    relative: bool,
    keys: Vec<String>,
    each: bool,
}

pub fn parse_path(text: &str) -> Res<Path> {
    let text = text.trim();
    let relative = text.starts_with('.');
    let body = text.trim_start_matches('.');
    if body.is_empty() && !relative {
        return Err("an empty path".into());
    }
    let keys: Vec<String> = if body.is_empty() { Vec::new() } else {
        body.split('.').map(|k| k.strip_suffix("[]").unwrap_or(k).to_string()).collect()
    };
    if keys.iter().any(|k| k.is_empty() || k.contains('[')) {
        return Err(format!("'{}' is not a path (keys joined by '.', '[]' after a key at most)", text));
    }
    Ok(Path { relative, keys, each: body.ends_with("[]") })
}

/// Every value the keys lead to, lists passed through on the way.
fn walk<'v>(v: &'v Value, keys: &[String], each: bool, out: &mut Vec<&'v Value>) {
    match keys.split_first() {
        None => match v {
            Value::Array(a) if each => out.extend(a.iter()),
            Value::Null => {}
            _ => out.push(v),
        },
        Some((key, rest)) => match v {
            Value::Array(a) => a.iter().for_each(|x| walk(x, keys, each, out)),
            Value::Object(m) => {
                if let Some(x) = m.get(key) {
                    walk(x, rest, each, out);
                }
            }
            _ => {}
        },
    }
}

fn plain(v: &Value) -> Option<String> {
    match v {
        Value::String(s) => Some(if s.contains(['\t', '\n', '\r']) { s.replace(['\t', '\n', '\r'], " ") } else { s.clone() }),
        Value::Bool(_) | Value::Number(_) => Some(v.to_string()),
        _ => None,
    }
}

fn cell(found: &[&Value]) -> String {
    let text = match found {
        [] => String::new(),
        [one] => plain(one).unwrap_or_else(|| one.to_string()),
        many => serde_json::to_string(many).unwrap_or_default(),
    };
    if text.is_empty() { ".".into() } else { text }
}

// ------------------------------------------- reading only the wanted keys
/// The keys to build in memory; everything else is skipped while parsing.
#[derive(Default, Debug)]
pub struct Want {
    all: bool,
    kids: HashMap<String, Want>,
}

impl Want {
    /// Everything under these keys is wanted.
    pub fn add(&mut self, keys: &[String]) {
        if self.all {
            return;
        }
        match keys.split_first() {
            None => {
                self.all = true;
                self.kids.clear();
            }
            Some((k, rest)) => self.kids.entry(k.clone()).or_default().add(rest),
        }
    }

    /// The keys must be reachable, without wanting what is under them.
    fn touch(&mut self, keys: &[String]) {
        if let (false, Some((k, rest))) = (self.all, keys.split_first()) {
            self.kids.entry(k.clone()).or_default().touch(rest);
        }
    }
}

struct Seed<'a>(&'a Want);

impl<'de> DeserializeSeed<'de> for Seed<'_> {
    type Value = Value;
    fn deserialize<D: Deserializer<'de>>(self, d: D) -> Result<Value, D::Error> {
        if self.0.all {
            return serde::Deserialize::deserialize(d);
        }
        d.deserialize_any(self)
    }
}

impl<'de> Visitor<'de> for Seed<'_> {
    type Value = Value;
    fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        f.write_str("a JSON value")
    }
    fn visit_map<A: MapAccess<'de>>(self, mut m: A) -> Result<Value, A::Error> {
        let mut out = Map::new();
        while let Some(found) = m.next_key_seed(Key(self.0))? {
            match found {
                Some((name, want)) => {
                    let v = m.next_value_seed(Seed(want))?;
                    out.insert(name.clone(), v);
                }
                None => {
                    m.next_value::<IgnoredAny>()?;
                }
            }
        }
        Ok(Value::Object(out))
    }
    fn visit_seq<A: SeqAccess<'de>>(self, mut s: A) -> Result<Value, A::Error> {
        let mut out = Vec::new();
        while let Some(v) = s.next_element_seed(Seed(self.0))? {
            out.push(v);
        }
        Ok(Value::Array(out))
    }
    fn visit_bool<E>(self, v: bool) -> Result<Value, E> { Ok(Value::Bool(v)) }
    fn visit_i64<E>(self, v: i64) -> Result<Value, E> { Ok(Value::from(v)) }
    fn visit_u64<E>(self, v: u64) -> Result<Value, E> { Ok(Value::from(v)) }
    fn visit_f64<E>(self, v: f64) -> Result<Value, E> { Ok(Value::from(v)) }
    fn visit_str<E>(self, v: &str) -> Result<Value, E> { Ok(Value::String(v.to_string())) }
    fn visit_unit<E>(self) -> Result<Value, E> { Ok(Value::Null) }
}

struct Key<'a>(&'a Want);

impl<'de, 'a> DeserializeSeed<'de> for Key<'a> {
    type Value = Option<(&'a String, &'a Want)>;
    fn deserialize<D: Deserializer<'de>>(self, d: D) -> Result<Self::Value, D::Error> {
        d.deserialize_str(self)
    }
}

impl<'de, 'a> Visitor<'de> for Key<'a> {
    type Value = Option<(&'a String, &'a Want)>;
    fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        f.write_str("a key")
    }
    fn visit_str<E>(self, k: &str) -> Result<Self::Value, E> {
        Ok(self.0.kids.get_key_value(k))
    }
}

/// One JSON object, only its wanted keys built.
pub fn pruned(object: &str, want: &Want) -> Res<Value> {
    let mut de = serde_json::Deserializer::from_str(object);
    let v = Seed(want).deserialize(&mut de).map_err(|e| e.to_string())?;
    de.end().map_err(|e| e.to_string())?;
    Ok(v)
}

// ------------------------------------------------------------ the file
const HEAD_TAIL: &str = ",\"positions\":[";

/// The header object of the file's first line.
pub fn header_of(line: &str) -> Res<Value> {
    let line = line.trim();
    if !(line.starts_with("{\"header\":") && line.ends_with(HEAD_TAIL)) {
        return Err("first line is not a Nirvana header".into());
    }
    let mut top: Value = serde_json::from_str(&format!("{}}}", &line[..line.len() - HEAD_TAIL.len()]))
        .map_err(|e| format!("header line: {}", e))?;
    Ok(top["header"].take())
}

/// The record ID of a position line, read without parsing the line; None
/// when it is not found near the line's start.
fn quick_id(line: &str) -> Option<&str> {
    let head = &line.as_bytes()[..line.len().min(400)];
    let mark = b"\"id\":\"";
    let at = head.windows(mark.len()).position(|w| w == mark)? + mark.len();
    let rest = &line[at..];
    let end = rest.find('"')?;
    let id = &rest[..end];
    if id.contains('\\') { None } else { Some(id) }
}

fn id_want() -> Want {
    let mut w = Want::default();
    for k in ["id", "chromosome", "position"] {
        w.add(&[k.to_string()]);
    }
    w
}

fn bare_chrom(c: &str) -> &str {
    c.strip_prefix("chr").unwrap_or(c)
}

/// The index: per record its ID, chromosome, position and line start.
pub fn index(a: IndexArgs) -> Res<()> {
    let file = File::open(&a.json).map_err(|e| format!("cannot open {}: {}", a.json, e))?;
    let mut reader = bgzf::io::Reader::new(file);
    let mut out = create_gz(&a.out)?;
    writeln!(out, "section\tvariant_id\tchrom\tpos\toffset").map_err(|e| e.to_string())?;
    let want = id_want();
    let mut buf = String::new();
    let (mut records, mut genes, mut section) = (0u64, 0u64, "header");
    let mut seen: HashSet<String> = HashSet::new();
    let mut repeated = 0u64;
    let mut annotator = String::new();
    loop {
        let at = u64::from(reader.virtual_position());
        buf.clear();
        let n = reader.read_line(&mut buf).map_err(|e| format!("{}: {} (is the file block-compressed?)", a.json, e))?;
        if n == 0 {
            break;
        }
        let line = buf.trim();
        if line.is_empty() {
            continue;
        }
        if section == "header" {
            let h = header_of(line)?;
            annotator = h["annotator"].as_str().unwrap_or("").to_string();
            if a.annotator_prefix != "any" && !annotator.starts_with(&a.annotator_prefix) {
                return Err(format!("annotator is '{}', expected it to start with '{}'", annotator, a.annotator_prefix));
            }
            let assembly = h["genomeAssembly"].as_str().unwrap_or("None");
            if assembly != a.assembly {
                return Err(format!("genome assembly is '{}', expected '{}'", assembly, a.assembly));
            }
            writeln!(out, "header\t.\t.\t.\t{}", at).map_err(|e| e.to_string())?;
            section = "positions";
            continue;
        }
        if line.starts_with(']') {
            section = if line.starts_with("],\"genes\"") { "genes" } else { "other" };
            continue;
        }
        match section {
            "positions" => {
                let v = pruned(line.trim_matches(','), &want).map_err(|e| format!("record number {}: {}", records + 1, e))?;
                let id = v["id"].as_str().unwrap_or(".");
                if !seen.insert(id.to_string()) {
                    repeated += 1;
                }
                writeln!(out, "position\t{}\t{}\t{}\t{}", id, v["chromosome"].as_str().unwrap_or("."), v["position"], at)
                    .map_err(|e| e.to_string())?;
                records += 1;
            }
            "genes" => {
                if genes == 0 {
                    writeln!(out, "genes\t.\t.\t.\t{}", at).map_err(|e| e.to_string())?;
                }
                genes += 1;
            }
            _ => {}
        }
    }
    finish_gz(out)?;
    if repeated > 0 {
        return Err(format!("{}: {} record IDs occur more than once; an index by ID needs each once", a.json, repeated));
    }
    if let Some(p) = &a.counts {
        write_counts(p, &[("annotator".into(), annotator), ("records".into(), records.to_string()),
            ("genes".into(), genes.to_string())])?;
    }
    Ok(())
}

struct IndexRow {
    id: String,
    chrom: String,
    pos: u64,
    offset: u64,
}

struct Index {
    positions: Vec<IndexRow>,
    genes: Option<u64>,
}

fn read_index(path: &str) -> Res<Index> {
    let mut t = crate::io::Tsv::open(path)?;
    let c: Vec<usize> = ["section", "variant_id", "chrom", "pos", "offset"].iter().map(|n| t.col(n))
        .collect::<Res<Vec<_>>>()?;
    let mut ix = Index { positions: Vec::new(), genes: None };
    while let Some(row) = t.row()? {
        let offset: u64 = row[c[4]].parse().map_err(|_| format!("{}: '{}' is not an offset", path, row[c[4]]))?;
        match row[c[0]].as_str() {
            "position" => ix.positions.push(IndexRow { id: row[c[1]].clone(), chrom: row[c[2]].clone(),
                pos: row[c[3]].parse().unwrap_or(0), offset }),
            "genes" => ix.genes = Some(offset),
            _ => {}
        }
    }
    Ok(ix)
}

struct Region {
    chrom: String,
    from: u64,
    to: u64,
}

fn parse_region(text: &str) -> Res<Region> {
    let bad = || format!("'{}' is not a region (chrom, or chrom:from-to)", text);
    match text.split_once(':') {
        None => Ok(Region { chrom: bare_chrom(text).to_string(), from: 0, to: u64::MAX }),
        Some((c, span)) => {
            let (a, b) = span.split_once('-').ok_or_else(bad)?;
            let n = |s: &str| s.replace(',', "").parse::<u64>().map_err(|_| bad());
            Ok(Region { chrom: bare_chrom(c).to_string(), from: n(a)?, to: n(b)? })
        }
    }
}

impl Region {
    fn holds(&self, chrom: &str, pos: u64) -> bool {
        bare_chrom(chrom) == self.chrom && pos >= self.from && pos <= self.to
    }
}

enum Out {
    Plain(Box<dyn Write>),
    Gz(GzEncoder<BufWriter<File>>),
}

impl Out {
    fn open(path: &str) -> Res<Out> {
        Ok(if path == "-" {
            Out::Plain(Box::new(BufWriter::with_capacity(1 << 20, std::io::stdout().lock())))
        } else if path.ends_with(".gz") {
            Out::Gz(create_gz(path)?)
        } else {
            Out::Plain(Box::new(create(path)?))
        })
    }
    fn line(&mut self, cells: &[String]) -> Res<()> {
        let text = cells.join("\t");
        match self {
            Out::Plain(w) => writeln!(w, "{}", text),
            Out::Gz(w) => writeln!(w, "{}", text),
        }.map_err(|e| e.to_string())
    }
    fn finish(self) -> Res<()> {
        match self {
            Out::Plain(mut w) => w.flush().map_err(|e| e.to_string()),
            Out::Gz(w) => finish_gz(w),
        }
    }
}

struct Test {
    path: Path,
    equal: bool,
    value: String,
}

fn parse_test(text: &str) -> Res<Test> {
    let (path, value, equal) = match text.split_once("!=") {
        Some((p, v)) => (p, v, false),
        None => {
            let (p, v) = text.split_once('=').ok_or(format!("'{}' is not path=value or path!=value", text))?;
            (p, v, true)
        }
    };
    Ok(Test { path: parse_path(path)?, equal, value: value.to_string() })
}

/// The whole query, ready to be applied to one object after another.
struct Query {
    per: Option<Path>,
    names: Vec<String>,
    fields: Vec<Path>,
    tests: Vec<Test>,
    keep_empty: bool,
    want: Want,
}

impl Query {
    fn new(a: &QueryArgs) -> Res<Query> {
        let per = if a.per == "record" { None } else {
            let p = parse_path(&a.per)?;
            if p.relative {
                return Err("--per is a path from the top of the record".into());
            }
            Some(p)
        };
        let (mut names, mut fields) = (Vec::new(), Vec::new());
        for f in a.fields.iter().filter(|f| !f.trim().is_empty()) {
            let (name, path) = match f.split_once('=') {
                Some((n, p)) => (n.trim().to_string(), p),
                None => (f.trim().to_string(), f.as_str()),
            };
            names.push(name);
            fields.push(parse_path(path)?);
        }
        let tests = a.tests.iter().map(|t| parse_test(t)).collect::<Res<Vec<_>>>()?;
        let mut want = id_want();
        let inside = per.as_ref().map(|p| p.keys.clone()).unwrap_or_default();
        if let Some(p) = &per {
            want.touch(&p.keys);
        }
        for p in fields.iter().chain(tests.iter().map(|t| &t.path)) {
            if p.relative {
                let mut keys = inside.clone();
                keys.extend(p.keys.iter().cloned());
                want.add(&keys);
            } else {
                want.add(&p.keys);
            }
        }
        Ok(Query { per, names, fields, tests, keep_empty: a.keep_empty, want })
    }

    fn find<'v>(&self, p: &Path, top: &'v Value, item: &'v Value) -> Vec<&'v Value> {
        let mut out = Vec::new();
        walk(if p.relative { item } else { top }, &p.keys, p.each, &mut out);
        out
    }

    fn passes(&self, top: &Value, item: &Value, relative_only: Option<bool>) -> bool {
        self.tests.iter().filter(|t| relative_only.map_or(true, |r| t.path.relative == r)).all(|t| {
            let hit = self.find(&t.path, top, item).iter().any(|v| plain(v).as_deref() == Some(t.value.as_str()));
            hit == t.equal
        })
    }

    /// The rows of one object.
    fn rows(&self, top: &Value, out: &mut Out) -> Res<u64> {
        let null = Value::Null;
        let Some(per) = &self.per else {
            if !self.passes(top, top, None) {
                return Ok(0);
            }
            out.line(&self.fields.iter().map(|p| cell(&self.find(p, top, top))).collect::<Vec<_>>())?;
            return Ok(1);
        };
        // tests on the record decide the record; tests inside decide the item
        if !self.passes(top, &null, Some(false)) {
            return Ok(0);
        }
        let mut items = Vec::new();
        walk(top, &per.keys, true, &mut items);
        let mut written = 0;
        for item in items {
            if self.passes(top, item, Some(true)) {
                out.line(&self.fields.iter().map(|p| cell(&self.find(p, top, item))).collect::<Vec<_>>())?;
                written += 1;
            }
        }
        if written == 0 && self.keep_empty {
            out.line(&self.fields.iter().map(|p| cell(&self.find(p, top, &null))).collect::<Vec<_>>())?;
            written = 1;
        }
        Ok(written)
    }
}

pub fn query(a: QueryArgs) -> Res<()> {
    let q = Query::new(&a)?;
    let mut ids: Option<HashSet<String>> = match &a.ids {
        Some(p) => Some(read_ids(p)?),
        None => None,
    };
    if !a.id.is_empty() {
        ids.get_or_insert_with(HashSet::new).extend(a.id.iter().cloned());
    }
    let region = a.region.as_deref().map(parse_region).transpose()?;
    let mut out = Out::open(&a.out)?;
    out.line(&q.names)?;
    let (mut read, mut matched, mut rows) = (0u64, 0u64, 0u64);
    let mut buf = String::new();
    let apply = |object: &str, out: &mut Out, matched: &mut u64, rows: &mut u64| -> Res<()> {
        let v = pruned(object, &q.want)?;
        let n = q.rows(&v, out)?;
        *matched += (n > 0) as u64;
        *rows += n;
        Ok(())
    };
    let jump = a.index.is_some() && (a.section == "genes" || ids.is_some() || region.is_some());
    if a.section == "header" {
        let mut input = open(&a.json)?;
        input.read_line(&mut buf).map_err(|e| format!("{}: {}", a.json, e))?;
        let h = header_of(&buf)?;
        rows += q.rows(&h, &mut out)?;
        read = 1;
        matched = 1;
    } else if jump {
        let ix = read_index(a.index.as_deref().unwrap_or_default())?;
        let file = File::open(&a.json).map_err(|e| format!("cannot open {}: {}", a.json, e))?;
        let mut reader = bgzf::io::Reader::new(file);
        if a.section == "genes" {
            if let Some(at) = ix.genes {
                reader.seek(bgzf::VirtualPosition::from(at)).map_err(|e| format!("{}: {}", a.json, e))?;
                loop {
                    buf.clear();
                    if reader.read_line(&mut buf).map_err(|e| format!("{}: {}", a.json, e))? == 0 {
                        break;
                    }
                    let line = buf.trim();
                    if line.starts_with(']') {
                        break;
                    }
                    if !line.is_empty() {
                        read += 1;
                        apply(line.trim_matches(','), &mut out, &mut matched, &mut rows)?;
                    }
                }
            }
        } else {
            for r in ix.positions.iter().filter(|r| ids.as_ref().map_or(true, |s| s.contains(&r.id))
                && region.as_ref().map_or(true, |g| g.holds(&r.chrom, r.pos)))
            {
                reader.seek(bgzf::VirtualPosition::from(r.offset)).map_err(|e| format!("{}: {}", a.json, e))?;
                buf.clear();
                reader.read_line(&mut buf).map_err(|e| format!("{}: {}", a.json, e))?;
                let object = buf.trim().trim_matches(',');
                if quick_id(object).is_some_and(|id| id != r.id) {
                    return Err(format!("the index does not fit {}: at the place of {} lies another record", a.json, r.id));
                }
                read += 1;
                apply(object, &mut out, &mut matched, &mut rows)?;
            }
        }
    } else {
        let mut input = open(&a.json)?;
        let id_only = id_want();
        let mut section = "header";
        loop {
            buf.clear();
            if input.read_line(&mut buf).map_err(|e| format!("{}: {}", a.json, e))? == 0 {
                break;
            }
            let line = buf.trim();
            if line.is_empty() {
                continue;
            }
            if section == "header" {
                header_of(line)?;
                section = "positions";
                continue;
            }
            if line.starts_with(']') {
                section = if line.starts_with("],\"genes\"") { "genes" } else { "other" };
                continue;
            }
            if section != a.section {
                if section == "genes" && a.section == "positions" {
                    break;
                }
                continue;
            }
            let object = line.trim_matches(',');
            read += 1;
            if section == "positions" {
                if let Some(wanted) = &ids {
                    match quick_id(object) {
                        Some(id) if !wanted.contains(id) => continue,
                        Some(_) => {}
                        None => {
                            let v = pruned(object, &id_only)?;
                            if !v["id"].as_str().is_some_and(|id| wanted.contains(id)) {
                                continue;
                            }
                        }
                    }
                }
                if let Some(g) = &region {
                    let v = pruned(object, &id_only)?;
                    if !g.holds(v["chromosome"].as_str().unwrap_or(""), v["position"].as_u64().unwrap_or(0)) {
                        continue;
                    }
                }
            }
            apply(object, &mut out, &mut matched, &mut rows)
                .map_err(|e| format!("{} object number {}: {}", a.section, read, e))?;
        }
    }
    out.finish()?;
    if let Some(p) = &a.counts {
        write_counts(p, &[("objects_read".into(), read.to_string()), ("objects_with_a_row".into(), matched.to_string()),
            ("rows_written".into(), rows.to_string()),
            ("read_by".into(), if jump { "index" } else { "one pass" }.to_string())])?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    const POSITION: &str = r#"{"chromosome":"chr1","position":100,"id":"R1","svEnd":900,
        "samples":[{"genotype":"0/1"},{"genotype":"0/0"}],
        "gnomad":[{"variantId":"g1","allAf":0.25,"allAc":5,"allAn":20},{"variantId":"g2","allAf":0.5}],
        "variants":[{"variantType":"deletion","gnomad":{"allAf":0.001,"allAn":1000},
          "transcripts":[{"transcript":"ENST1.2","source":"Ensembl","consequence":["a","b"]},
                         {"transcript":"NM_1.1","source":"RefSeq","consequence":["c"]}]}]}"#;

    fn args(per: &str, fields: &str, tests: &[&str]) -> QueryArgs {
        QueryArgs { json: String::new(), index: None, section: "positions".into(), per: per.into(),
            fields: fields.split(',').map(String::from).collect(), tests: tests.iter().map(|s| s.to_string()).collect(),
            ids: None, id: Vec::new(), region: None, keep_empty: false, out: "-".into(), counts: None }
    }

    fn table(a: &QueryArgs, object: &str) -> Vec<String> {
        let q = Query::new(a).unwrap();
        let v = pruned(&object.replace('\n', " "), &q.want).unwrap();
        let path = std::env::temp_dir().join(format!("variant_judge_query_{}_{}.tsv", std::process::id(),
            a.fields.join("_").replace(['.', '[', ']', '=', '-'], "x")));
        let mut out = Out::open(path.to_str().unwrap()).unwrap();
        q.rows(&v, &mut out).unwrap();
        out.finish().unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        std::fs::remove_file(&path).ok();
        text.lines().map(String::from).collect()
    }

    #[test]
    fn one_row_per_record() {
        let a = args("record", "id,variants.variantType,variants[].gnomad.allAf,gnomad.variantId,none,variants.gnomad", &[]);
        assert_eq!(table(&a, POSITION), ["R1\tdeletion\t0.001\t[\"g1\",\"g2\"]\t.\t{\"allAf\":0.001,\"allAn\":1000}"]);
    }

    #[test]
    fn one_row_per_item_and_tests() {
        let a = args("variants.transcripts", "id,.transcript,.consequence", &[".source=Ensembl"]);
        assert_eq!(table(&a, POSITION), ["R1\tENST1.2\t[\"a\",\"b\"]"]);
        let mut a = args("variants.transcripts", "id,.transcript", &[".source=Other"]);
        assert!(table(&a, POSITION).is_empty());
        a.keep_empty = true;
        assert_eq!(table(&a, POSITION), ["R1\t."]);
        let a = args("gnomad", "id,.variantId,.allAc", &["chromosome!=chr1"]);
        assert!(table(&a, POSITION).is_empty());
        let a = args("gnomad", "id,.variantId,.allAc", &[]);
        assert_eq!(table(&a, POSITION), ["R1\tg1\t5", "R1\tg2\t."]);
    }

    #[test]
    fn only_wanted_keys_are_built() {
        let q = Query::new(&args("record", "variants.transcripts.source", &[])).unwrap();
        let v = pruned(&POSITION.replace('\n', " "), &q.want).unwrap();
        assert!(v.get("samples").is_none() && v.get("gnomad").is_none());
        assert!(v["variants"][0].get("gnomad").is_none());
        assert_eq!(v["variants"][0]["transcripts"][1], serde_json::json!({"source": "RefSeq"}));
        assert_eq!(v["id"], "R1");
    }

    #[test]
    fn paths_and_quick_id() {
        assert!(parse_path("a..b").is_err() && parse_path("").is_err() && parse_path("a[0]").is_err());
        assert_eq!(parse_path("variants[].transcripts[]").unwrap(), parse_path("variants.transcripts[]").unwrap());
        assert_eq!(quick_id(&POSITION.replace('\n', " ")), Some("R1"));
        assert_eq!(quick_id(r#"{"chromosome":"chr1"}"#), None);
        let g = parse_region("chr2:1,000-2000").unwrap();
        assert!(g.holds("2", 1500) && !g.holds("chr2", 2001) && !g.holds("chr3", 1500));
    }

    #[test]
    fn index_then_jump() {
        let dir = std::env::temp_dir().join(format!("variant_judge_index_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let f = |n: &str| dir.join(n).to_str().unwrap().to_string();
        let mut w = bgzf::io::Writer::new(File::create(f("x.json.gz")).unwrap());
        let header = r#"{"header":{"annotator":"Illumina Connected Annotations 3.25.1","genomeAssembly":"GRCh38"},"positions":["#;
        writeln!(w, "{}", header).unwrap();
        for i in 0..3000 {
            let end = if i == 2999 { "" } else { "," };
            writeln!(w, r#"{{"chromosome":"chr{}","position":{},"id":"R{}","pad":"{}"}}{}"#, 1 + i / 1500, i, i,
                "x".repeat(200), end).unwrap();
        }
        writeln!(w, "],\"genes\":[").unwrap();
        writeln!(w, r#"{{"name":"G1"}},"#).unwrap();
        writeln!(w, r#"{{"name":"G2"}}"#).unwrap();
        writeln!(w, "]}}").unwrap();
        w.finish().unwrap();
        index(IndexArgs { json: f("x.json.gz"), out: f("x.idx.gz"), annotator_prefix: "Illumina".into(),
            assembly: "GRCh38".into(), counts: Some(f("counts.tsv")) }).unwrap();
        assert!(std::fs::read_to_string(f("counts.tsv")).unwrap().contains("records\t3000"));
        let run = |index: bool, ids: &[&str], region: Option<&str>, section: &str, fields: &str| {
            let mut a = args("record", fields, &[]);
            a.json = f("x.json.gz");
            a.index = index.then(|| f("x.idx.gz"));
            a.id = ids.iter().map(|s| s.to_string()).collect();
            a.region = region.map(String::from);
            a.section = section.into();
            a.out = f("out.tsv");
            query(a).unwrap();
            std::fs::read_to_string(f("out.tsv")).unwrap()
        };
        for by_index in [true, false] {
            assert_eq!(run(by_index, &["R2998", "R7"], None, "positions", "id,position"), "id\tposition\nR7\t7\nR2998\t2998\n");
            assert_eq!(run(by_index, &[], Some("chr2:2998-2999"), "positions", "id"), "id\nR2998\nR2999\n");
            assert_eq!(run(by_index, &[], None, "genes", "name"), "name\nG1\nG2\n");
        }
        assert_eq!(run(false, &[], None, "header", "genomeAssembly"), "genomeAssembly\nGRCh38\n");
        std::fs::remove_dir_all(&dir).ok();
    }
}
