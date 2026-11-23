//! Numbers and text written as the earlier Python steps wrote them, so
//! that their tables stay the same: Python's repr, the "g" format,
//! integer and float reading; count files headed "item, value".
use crate::io::{create, put_str, Res};
use std::collections::BTreeMap;
use std::io::Write;

pub const EMPTY: &str = ".";

/// Digits (no point) and decimal exponent of a finite, non-zero number in
/// Rust's "d.ddde±x" text.
fn digits(e: &str) -> (String, i32) {
    let (m, x) = e.split_once('e').unwrap_or((e, "0"));
    (m.chars().filter(|c| c.is_ascii_digit()).collect(), x.parse().unwrap_or(0))
}

fn with_exponent(d: &str, exp: i32) -> String {
    let mut s = d[..1].to_string();
    if d.len() > 1 {
        s.push('.');
        s.push_str(&d[1..]);
    }
    format!("{}e{}{:02}", s, if exp < 0 { '-' } else { '+' }, exp.abs())
}

fn plain(d: &str, exp: i32) -> String {
    if exp < 0 {
        format!("0.{}{}", "0".repeat((-exp - 1) as usize), d)
    } else if (exp as usize) + 1 >= d.len() {
        format!("{}{}", d, "0".repeat(exp as usize + 1 - d.len()))
    } else {
        format!("{}.{}", &d[..exp as usize + 1], &d[exp as usize + 1..])
    }
}

fn special(x: f64) -> Option<String> {
    if x.is_nan() {
        Some("nan".into())
    } else if x.is_infinite() {
        Some(if x > 0.0 { "inf" } else { "-inf" }.into())
    } else {
        None
    }
}

/// Python's repr(float): the shortest digits that read back the same,
/// with an exponent below 1e-4 and from 1e16 on.
pub fn repr(x: f64) -> String {
    if let Some(s) = special(x) {
        return s;
    }
    let sign = if x.is_sign_negative() { "-" } else { "" };
    if x == 0.0 {
        return format!("{}0.0", sign);
    }
    let (d, exp) = digits(&format!("{:e}", x.abs()));
    if (-4..16).contains(&exp) {
        let mut s = plain(&d, exp);
        if !s.contains('.') {
            s.push_str(".0");
        }
        format!("{}{}", sign, s)
    } else {
        format!("{}{}", sign, with_exponent(&d, exp))
    }
}

/// Python's format(x, ".<p>g").
pub fn general(x: f64, p: usize) -> String {
    if let Some(s) = special(x) {
        return s;
    }
    let sign = if x.is_sign_negative() { "-" } else { "" };
    if x == 0.0 {
        return format!("{}0", sign);
    }
    let (d, exp) = digits(&format!("{:.*e}", p - 1, x.abs()));
    let d = d.trim_end_matches('0');
    let d = if d.is_empty() { "0" } else { d };
    if exp < -4 || exp >= p as i32 {
        format!("{}{}", sign, with_exponent(d, exp))
    } else {
        format!("{}{}", sign, plain(d, exp))
    }
}

/// Python's int(text); None where Python raises ValueError.
pub fn int(text: &str) -> Option<i64> {
    text.trim().parse().ok()
}

/// Python's float(text); None where Python raises ValueError.
pub fn float(text: &str) -> Option<f64> {
    text.trim().parse().ok()
}

/// A field, with '.' read as empty.
pub fn filled(v: &str) -> &str {
    if v == EMPTY { "" } else { v }
}

/// Text or '.' when empty.
pub fn or_empty(v: &str) -> &str {
    if v.is_empty() { EMPTY } else { v }
}

pub fn yes_no(b: bool) -> &'static str {
    if b { "yes" } else { "no" }
}

/// Counts by name, written in name order. Adding 0 makes the name appear.
#[derive(Default)]
pub struct Tally(pub BTreeMap<String, u64>);

impl Tally {
    pub fn add(&mut self, name: impl Into<String>, n: u64) {
        *self.0.entry(name.into()).or_default() += n;
    }
    pub fn rows(&self) -> Vec<(String, String)> {
        self.0.iter().map(|(k, v)| (k.clone(), v.to_string())).collect()
    }
}

/// A two-column count file headed "item, value".
pub fn write_items(path: &str, rows: &[(String, String)]) -> Res<()> {
    let mut w = create(path)?;
    put_str(&mut w, &["item", "value"])?;
    for (k, v) in rows {
        put_str(&mut w, &[k, v])?;
    }
    w.flush().map_err(|e| e.to_string())
}

pub fn item(name: &str, value: impl ToString) -> (String, String) {
    (name.to_string(), value.to_string())
}

/// A line without its line feed, split on tabs.
pub fn fields(line: &str) -> Vec<&str> {
    line.trim_end_matches('\n').split('\t').collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_as_python_writes_them() {
        // values of Python 3's repr()
        for (x, want) in [(0.0, "0.0"), (-0.0, "-0.0"), (1.0, "1.0"), (0.1, "0.1"), (1e-5, "1e-05"),
            (0.0001, "0.0001"), (0.00012345, "0.00012345"), (1.5e-7, "1.5e-07"), (1e15, "1000000000000000.0"),
            (1e16, "1e+16"), (1.2345678901234567e17, "1.2345678901234566e+17"), (123456.789, "123456.789"),
            (2.5e-310, "2.5e-310"), (5e-324, "5e-324"), (100.0, "100.0"), (f64::INFINITY, "inf")] {
            assert_eq!(repr(x), want);
        }
        // values of Python 3's format(x, ".6g")
        for (x, want) in [(0.0, "0"), (1.0, "1"), (0.1, "0.1"), (123456.0, "123456"), (1234567.0, "1.23457e+06"),
            (0.0001234567, "0.000123457"), (0.00001234567, "1.23457e-05"), (999999.5, "1e+06"), (0.9999995, "1"),
            (0.35, "0.35"), (100000.0, "100000"), (-2.5, "-2.5"), (0.15000000596046448, "0.15")] {
            assert_eq!(general(x, 6), want);
        }
        // exact halves go to the even digit, as in Python
        assert_eq!(format!("{:.4}", 0.03125), "0.0312");
        assert_eq!(format!("{:.4}", 0.09375), "0.0938");
        assert_eq!(general(0.5, 1), "0.5");
        assert_eq!(general(2.5, 1), "2");
    }
}
