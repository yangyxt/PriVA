//! Reading and writing tab-separated tables, gzip or plain.

use flate2::read::MultiGzDecoder;
use flate2::Compression;
use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};

pub const EMPTY: &str = ".";

pub fn open_in(path: &str) -> io::Result<Box<dyn BufRead>> {
    let file = File::open(path)
        .map_err(|e| io::Error::new(e.kind(), format!("{path}: {e}")))?;
    if path.ends_with(".gz") {
        Ok(Box::new(BufReader::with_capacity(
            1 << 20,
            MultiGzDecoder::new(file),
        )))
    } else {
        Ok(Box::new(BufReader::with_capacity(1 << 20, file)))
    }
}

pub fn open_out(path: &str) -> io::Result<Box<dyn Write>> {
    let file = File::create(path)
        .map_err(|e| io::Error::new(e.kind(), format!("{path}: {e}")))?;
    if path.ends_with(".gz") {
        // mtime 0 keeps the output byte-identical between runs
        let enc = flate2::GzBuilder::new()
            .mtime(0)
            .write(file, Compression::default());
        Ok(Box::new(BufWriter::new(enc)))
    } else {
        Ok(Box::new(BufWriter::new(file)))
    }
}

/// Column positions of a header line; fails when a needed one is absent.
pub struct Header {
    index: HashMap<String, usize>,
}

impl Header {
    pub fn parse(line: &str, path: &str, needed: &[&str]) -> Result<Self, String> {
        let names: Vec<String> = line
            .trim_end_matches(['\n', '\r'])
            .trim_start_matches('#')
            .split('\t')
            .map(str::to_string)
            .collect();
        let index: HashMap<String, usize> = names
            .iter()
            .enumerate()
            .map(|(i, n)| (n.clone(), i))
            .collect();
        let missing: Vec<&str> = needed
            .iter()
            .copied()
            .filter(|n| !index.contains_key(*n))
            .collect();
        if !missing.is_empty() {
            return Err(format!("{path} lacks column(s): {}", missing.join(", ")));
        }
        Ok(Header { index })
    }

    pub fn get<'a>(&self, fields: &[&'a str], name: &str) -> &'a str {
        match self.index.get(name) {
            Some(&i) if i < fields.len() => fields[i],
            _ => EMPTY,
        }
    }
}

/// Parses an integer; None for '.', '?' or any other text.
pub fn int(text: &str) -> Option<i64> {
    text.trim().parse::<i64>().ok()
}

/// Writes a counts table (item, value) in insertion order.
pub fn write_counts(path: &str, items: &[(String, String)]) -> io::Result<()> {
    let mut out = open_out(path)?;
    writeln!(out, "item\tvalue")?;
    for (k, v) in items {
        writeln!(out, "{k}\t{v}")?;
    }
    out.flush()
}
