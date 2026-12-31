//! One series table: the CSV that `mzlab-cli features` writes (`id, mz, rt, rt_range:min, rt_range:max, ...`; the sample columns are not read) or any
//! CSV with those names. A wrong row refuses the table with its line (the header is line 1) and the reason.

use super::params::Params;
use crate::error::{Error, Result};

pub struct Row {
    pub id: String,
    pub mz: f64,
    pub rt: f64,
    /// The RT window the series itself gave, min.
    pub window: Option<(f64, f64)>,
    pub polarity: Option<i8>,
    pub line: usize,
}

pub struct Series {
    pub name: String,
    pub rows: Vec<Row>,
    /// Rows whose window was missing or empty and became `rt ± rt_tol`.
    pub windowless: usize,
    /// Rows that took the polarity of the parameter.
    pub polarity_set: usize,
    /// An aligned table's file (`datafile:<F>:feature_state`): the rows left out by their state, per state word (never empty words).
    pub aligned: Option<Vec<(String, usize)>>,
}

fn bad(table: &str, line: usize, detail: &str) -> Error {
    Error::new("err.union.table")
        .with("table", table)
        .with("row", line.to_string())
        .with("detail", detail)
}

/// The fields of a line; a field in double quotes may hold the delimiter, `""` is a quote.
fn split(line: &str, d: char) -> Vec<String> {
    let (mut out, mut cur, mut quoted) = (Vec::new(), String::new(), false);
    let mut it = line.chars().peekable();
    while let Some(c) = it.next() {
        match c {
            '"' if quoted && it.peek() == Some(&'"') => {
                cur.push('"');
                it.next();
            }
            '"' if quoted || cur.is_empty() => quoted = !quoted,
            c if c == d && !quoted => out.push(std::mem::take(&mut cur).trim().to_string()),
            c => cur.push(c),
        }
    }
    out.push(cur.trim().to_string());
    out
}

/// CSV targets can supply a sign per row. Preserve known table signs only if a row actually does so.
pub fn signed_targets(text: &str) -> bool {
    let mut lines = crate::csv_safe::records(text).map(|(_, l)| l);
    let Some(header) = lines.next() else {
        return false;
    };
    let Some(i) = split(header, ',')
        .iter()
        .position(|v| v.eq_ignore_ascii_case("polarity"))
    else {
        return false;
    };
    lines.filter(|l| !l.trim_start().starts_with('#')).any(|l| {
        split(l, ',')
            .get(i)
            .is_some_and(|v| matches!(polarity(v), Some(Some(_))))
    })
}

fn polarity(t: &str) -> Option<Option<i8>> {
    match t.trim().to_lowercase().as_str() {
        "" => Some(None),
        "+" | "pos" | "positive" | "1" | "+1" => Some(Some(1)),
        "-" | "neg" | "negative" | "-1" => Some(Some(-1)),
        _ => None,
    }
}

fn number(t: &str) -> Option<f64> {
    t.trim().parse::<f64>().ok().filter(|v| v.is_finite())
}

/// Adds the row to the series; in an aligned table only when its state (`None` outside one) is accepted, else the state is counted as left out.
fn put(s: &mut Series, state: Option<&str>, accepted: &[String], row: Row, pol_set: bool) {
    if let (Some(ex), Some(state)) = (s.aligned.as_mut(), state) {
        let state = if state.is_empty() {
            "UNKNOWN".to_string()
        } else {
            state.to_uppercase()
        };
        if !accepted.contains(&state) {
            match ex.iter_mut().find(|(w, _)| *w == state) {
                Some(e) => e.1 += 1,
                None => ex.push((state, 1)),
            }
            return;
        }
    }
    s.polarity_set += usize::from(pol_set);
    s.windowless += usize::from(row.window.is_none());
    s.rows.push(row);
}

/// `(file, column)` of every `datafile:<F>:feature_state` header: a table with some is aligned and each file is a series.
fn aligned_files(raw: &[String]) -> Vec<(String, usize)> {
    let mut out = Vec::new();
    for (i, h) in raw.iter().enumerate() {
        let f = h
            .strip_prefix("datafile:")
            .and_then(|h| h.strip_suffix(":feature_state"));
        if let Some(f) = f.filter(|f| !f.is_empty()) {
            out.push((f.to_string(), i));
        }
    }
    out
}

fn empty_series(name: &str, files: &[(String, usize)]) -> Vec<Series> {
    let new = |n: String, aligned| Series {
        name: n,
        rows: Vec::new(),
        windowless: 0,
        polarity_set: 0,
        aligned,
    };
    if files.is_empty() {
        return vec![new(name.to_string(), None)];
    }
    files
        .iter()
        .map(|(f, _)| new(format!("{name}:{f}"), Some(Vec::new())))
        .collect()
}

pub fn read(name: &str, text: &str, p: &Params) -> Result<Vec<Series>> {
    let text = crate::csv_safe::sheet(text);
    let mut lines = crate::csv_safe::records(&text)
        .filter(|(_, l)| !l.trim().is_empty() && !l.trim_start().starts_with('#'));
    let Some((hl, header)) = lines.next() else {
        return Err(bad(name, 1, "empty"));
    };
    let raw = split(header, ',');
    let names: Vec<String> = raw.iter().map(|h| h.to_lowercase()).collect();
    // an aligned table: one series per file whose state column is there, a row belongs to it when its state is accepted
    let files = aligned_files(&raw);
    let accepted = p.accepted();
    let col = |k: &[&str]| names.iter().position(|n| k.contains(&n.as_str()));
    let need = |k: &[&str]| col(k).ok_or_else(|| bad(name, hl, &format!("no_column_{}", k[0])));
    let (mz_at, rt_at) = (
        need(&["mz", "m/z", "row m/z"])?,
        need(&["rt", "row retention time", "retention time"])?,
    );
    let (id_at, lo_at, hi_at, pol_at) = (
        col(&["id", "name", "row id"]),
        col(&["rt_range:min", "rt_min"]),
        col(&["rt_range:max", "rt_max"]),
        col(&["polarity"]),
    );
    let mut out = empty_series(name, &files);
    for (line, l) in lines {
        let cells = split(l, ',');
        let get = |i: Option<usize>| i.and_then(|i| cells.get(i)).map_or("", |c| c.as_str());
        let mz = number(get(Some(mz_at)))
            .filter(|v| *v > 0.0)
            .ok_or_else(|| bad(name, line, "bad_mz"))?;
        let rt = number(get(Some(rt_at)))
            .filter(|v| *v >= 0.0)
            .ok_or_else(|| bad(name, line, "bad_rt"))?;
        let window = match (number(get(lo_at)), number(get(hi_at))) {
            (Some(a), Some(b)) if a >= 0.0 && b > a => Some((a, b)),
            _ => None,
        };
        let own = polarity(get(pol_at)).ok_or_else(|| bad(name, line, "bad_polarity"))?;
        let pol = own.or(p.polarity);
        let id = get(id_at);
        let id = if id.is_empty() {
            line.to_string()
        } else {
            id.to_string()
        };
        for (k, s) in out.iter_mut().enumerate() {
            let state = files.get(k).map(|f| get(Some(f.1)));
            let row = Row {
                id: id.clone(),
                mz,
                rt,
                window,
                polarity: pol,
                line,
            };
            put(s, state, &accepted, row, own.is_none() && pol.is_some());
        }
    }
    Ok(out)
}
