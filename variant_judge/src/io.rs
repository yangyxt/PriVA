//! Text files (plain or gzip/BGZF), tab-separated tables, count files.
use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use flate2::{Compression, GzBuilder};
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};

pub type Res<T> = Result<T, String>;

pub fn open(path: &str) -> Res<Box<dyn BufRead>> {
    if path == "-" {
        // standard input: the table another command writes
        return Ok(Box::new(BufReader::with_capacity(1 << 20, std::io::stdin())));
    }
    let f = File::open(path).map_err(|e| format!("cannot open {}: {}", path, e))?;
    if path.ends_with(".gz") || path.ends_with(".bgz") {
        Ok(Box::new(BufReader::with_capacity(1 << 20, MultiGzDecoder::new(f))))
    } else {
        Ok(Box::new(BufReader::with_capacity(1 << 20, f)))
    }
}

pub fn create(path: &str) -> Res<BufWriter<File>> {
    let f = File::create(path).map_err(|e| format!("cannot write {}: {}", path, e))?;
    Ok(BufWriter::with_capacity(1 << 20, f))
}

/// A gzip file with no name and no time in its header, so that the same
/// content gives the same bytes.
pub fn create_gz(path: &str) -> Res<GzEncoder<BufWriter<File>>> {
    Ok(GzBuilder::new().mtime(0).write(create(path)?, Compression::new(6)))
}

pub fn finish_gz(w: GzEncoder<BufWriter<File>>) -> Res<()> {
    w.finish().and_then(|mut f| f.flush()).map_err(|e| e.to_string())
}

pub fn put<W: Write>(w: &mut W, fields: &[String]) -> Res<()> {
    writeln!(w, "{}", fields.join("\t")).map_err(|e| e.to_string())
}

pub fn put_str<W: Write>(w: &mut W, fields: &[&str]) -> Res<()> {
    writeln!(w, "{}", fields.join("\t")).map_err(|e| e.to_string())
}

/// Every line of a file, newline removed.
pub fn read_lines(path: &str) -> Res<Vec<String>> {
    let r = open(path)?;
    let mut out = Vec::new();
    for l in r.lines() {
        out.push(l.map_err(|e| format!("{}: {}", path, e))?);
    }
    Ok(out)
}

/// One ID per line (blank lines and lines starting with '#' skipped).
pub fn read_ids(path: &str) -> Res<HashSet<String>> {
    Ok(read_lines(path)?
        .into_iter()
        .map(|l| l.trim().to_string())
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .collect())
}

/// A header-led tab-separated table, read row by row.
pub struct Tsv {
    reader: Box<dyn BufRead>,
    pub columns: HashMap<String, usize>,
    #[allow(dead_code)]
    pub header: Vec<String>,
    path: String,
    buf: String,
}

impl Tsv {
    pub fn open(path: &str) -> Res<Tsv> {
        let mut reader = open(path)?;
        let mut first = String::new();
        reader.read_line(&mut first).map_err(|e| format!("{}: {}", path, e))?;
        let first = first.trim_end_matches(&['\n', '\r'][..]);
        if first.is_empty() {
            return Err(format!("{} has no header line", path));
        }
        let header: Vec<String> = first.trim_start_matches('#').split('\t').map(String::from).collect();
        let columns = header.iter().enumerate().map(|(i, h)| (h.clone(), i)).collect();
        Ok(Tsv { reader, columns, header, path: path.to_string(), buf: String::new() })
    }

    pub fn col(&self, name: &str) -> Res<usize> {
        self.columns.get(name).copied().ok_or(format!("{} lacks column '{}'", self.path, name))
    }

    pub fn opt_col(&self, name: &str) -> Option<usize> {
        self.columns.get(name).copied()
    }

    /// The next non-empty row split on tabs, or None at the end.
    pub fn row(&mut self) -> Res<Option<Vec<String>>> {
        loop {
            self.buf.clear();
            let n = self.reader.read_line(&mut self.buf).map_err(|e| format!("{}: {}", self.path, e))?;
            if n == 0 {
                return Ok(None);
            }
            let l = self.buf.trim_end_matches(&['\n', '\r'][..]);
            if l.is_empty() {
                continue;
            }
            return Ok(Some(l.split('\t').map(String::from).collect()));
        }
    }
}

/// A two-column count file: name, value.
pub fn write_counts(path: &str, rows: &[(String, String)]) -> Res<()> {
    let mut w = create(path)?;
    put_str(&mut w, &["count", "value"])?;
    for (k, v) in rows {
        put_str(&mut w, &[k, v])?;
    }
    w.flush().map_err(|e| e.to_string())
}

/// Field i of a row, or '.' when the row is short.
pub fn field(row: &[String], i: usize) -> &str {
    row.get(i).map(|s| s.as_str()).unwrap_or(".")
}
