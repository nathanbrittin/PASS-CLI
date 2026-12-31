//! Carry-over along the injection order (`carryover/1`, `docs/agenti/carryover.md`): for each ion of an area table and each blank of a `samples/1`,
//! the area left in the blank against the last injection before it that is not a blank, in percent, with the position of the blank after that
//! injection (1, 2, ...). A measure only: no row is removed or changed. The area table is the CSV of `quant targets` (`file,id,area,state`) or of the
//! manual integrations (`sample`/`file`, `channel` and `label`, `area`); the CLI (`quant carryover`), the app and the site run this one function.

use super::csv_fields::records;
use super::injections::{ambiguous_shortcut, injection, match_injections};
use super::{from_value, Sample};
use crate::error::{Error, Result};
use crate::json::{parse, round, Out, Value};
use std::collections::HashMap;

mod input;

pub const SCHEMA: &str = "carryover/1";
/// The CSV header written by `Report::csv`.
pub const CSV_HEAD: &str = "id,blank,blank_kind,position,previous,previous_area,previous_state,blank_area,blank_state,carryover_pct,reason,flag\n";

/// One cell of the area table: the area (none when the row has no peak) and its state.
#[derive(Clone, Debug, PartialEq)]
pub struct Area {
    pub area: Option<f64>,
    pub state: String,
}

/// One ion in one blank.
#[derive(Clone, Debug, PartialEq)]
pub struct Row {
    pub id: String,
    pub blank: String,
    pub blank_kind: Option<String>,
    /// 1 for the first blank after an injection, 2 for the next one, ...
    pub position: u32,
    /// The last injection before the blank that is not a blank (none before the first one).
    pub previous: Option<String>,
    pub prev: Option<Area>,
    pub blk: Option<Area>,
    /// Blank area / previous area x 100, rounded only on export; none when one of them has no number.
    pub percent: Option<f64>,
    /// `measured`, `no_previous`, `not_in_table`, `previous_absent`, `previous_zero` or `blank_absent`.
    pub reason: &'static str,
}

/// The whole answer.
#[derive(Clone, Debug, PartialEq)]
pub struct Report {
    /// `injection_order` when every sample has a place of its own, else `unknown`: no blank is paired.
    pub order_source: &'static str,
    pub threshold: Option<f64>,
    pub ids: Vec<String>,
    pub rows: Vec<Row>,
    /// Blank, position and previous injection, even when no ions were measured.
    pub blanks: Vec<(String, u32, Option<String>)>,
    /// Files of the table that no sample names (their rows are not read).
    pub unmatched: Vec<String>,
    /// Rows of the table whose file and ion came before (the first one is kept).
    pub duplicates: usize,
    /// Rows of the table with no file or no ion identity: they are not read.
    pub skipped: usize,
}

/// The area table: ions in the order they first appear, and the cells by (file of the table, ion).
#[derive(Default)]
struct Table {
    ids: Vec<String>,
    fileof: Vec<Option<usize>>,
    unmatched: Vec<String>,
    cells: HashMap<(usize, usize), Area>,
    duplicates: usize,
    skipped: usize,
}

fn bad_table(what: &str) -> Error {
    Error::new("err.carryover.table").with("detail", what)
}

/// Manual CSV totals lack a filename and bounds. A measured sample may itself be called sum.
fn manual_total(sample: &str, file: &str, bounds: [&str; 2], manual: bool) -> bool {
    manual && sample == "sum" && file.is_empty() && bounds.iter().all(|v| v.trim().is_empty())
}

/// Reads the area table (`,`, `;` or tab).
fn read_table(text: &str, order: &[&Sample], dry_run: bool) -> Result<Table> {
    let text = crate::csv_safe::sheet(text);
    let recs = records(&text, ',')?;
    let mut it = recs
        .iter()
        .filter(|r| r.iter().any(|(c, _)| !c.trim().is_empty()));
    let head: Vec<String> = it
        .next()
        .ok_or_else(|| bad_table("empty"))?
        .iter()
        .map(|(c, _)| c.trim().to_ascii_lowercase())
        .collect();
    let col = |n: &str| head.iter().position(|h| h == n);
    let area = col("area").ok_or_else(|| bad_table("no area column"))?;
    let (file, sample, state) = (col("file"), col("sample"), col("state"));
    if file.is_none() && sample.is_none() {
        return Err(bad_table("no file or sample column"));
    }
    let (id, channel, label) = (col("id"), col("channel"), col("label"));
    if id.is_none() && channel.is_none() && label.is_none() {
        return Err(bad_table("no id, channel or label column"));
    }
    let (mut files, mut file_ids, mut rows) = (Vec::new(), HashMap::new(), Vec::new());
    let mut skipped = 0;
    let (start, end) = (col("start_min"), col("end_min"));
    let (sub, origin, panel) = (col("sub_sample"), col("origin"), col("panel"));
    let manual =
        (start.is_some() && end.is_some()) || (file.is_some() && channel.is_some() && id.is_none());
    for r in it {
        let cell = |i: Option<usize>| {
            i.and_then(|i| r.get(i))
                .map_or("", |(c, _)| crate::csv_safe::strip_guard(c.as_ref()))
        };
        if manual_total(cell(sample), cell(file), [cell(start), cell(end)], manual) {
            continue;
        }
        let f = match cell(file) {
            "" => cell(sample),
            name => name,
        };
        let ion = if id.is_some() {
            [cell(id), "", ""]
        } else {
            [cell(panel), cell(channel), cell(label)]
        };
        if f.is_empty() || ion.iter().all(|v| v.is_empty()) {
            skipped += 1;
            continue;
        }
        let name = (f, sub.map(|i| cell(Some(i))));
        let fi = *file_ids.entry(name).or_insert_with(|| {
            files.push(name);
            files.len() - 1
        });
        rows.push((
            fi,
            ion,
            if dry_run {
                [""; 3]
            } else {
                [cell(Some(area)), cell(state), cell(origin)]
            },
            cell(start),
            cell(end),
        ));
    }
    if sub.is_none() && files.iter().any(|(f, _)| ambiguous_shortcut(order, f)) {
        return Err(bad_table(
            "ambiguous file@sub_sample requires sub_sample column",
        ));
    }
    let mut t = Table::default();
    (t.fileof, t.unmatched) = match_injections(order, &files);
    let manual = id
        .is_none()
        .then(|| [panel, channel, label].map(|c| c.is_some()));
    input::index_cells(&mut t, rows, manual, dry_run)?;
    t.skipped = skipped;
    Ok(t)
}

// Escape the separators of the display ID. Keep empty intermediate fields distinct.
fn manual_id(ion: [&str; 3], columns: [bool; 3]) -> String {
    let mut parts: Vec<_> = ion
        .into_iter()
        .zip(columns)
        .filter(|(_, c)| *c)
        .map(|(s, _)| {
            s.replace('\\', "\\\\")
                .replace('/', "\\/")
                .replace('[', "\\[")
        })
        .collect();
    while parts.last().is_some_and(String::is_empty) {
        parts.pop();
    }
    parts.join(" / ")
}

/// The report of `samples` (any order; sorted by `injection_order`, no pair when it is not known) and the area table `text`.
pub fn carryover(samples: &[Sample], text: &str, threshold: Option<f64>) -> Result<Report> {
    build(samples, text, threshold, false)
}

/// The ion identities and blank pairs alone. Areas are neither parsed nor measured.
pub fn plan(samples: &[Sample], text: &str) -> Result<Report> {
    build(samples, text, None, true)
}

/// Every blank of a sequence in injection order (`true` = blank) as (index, position after the last loaded injection, that injection).
pub fn pairs(blank: &[bool]) -> Vec<(usize, u32, Option<usize>)> {
    let (mut last, mut pos) = (None, 0);
    let mut out = Vec::new();
    for (i, &b) in blank.iter().enumerate() {
        if b {
            pos += 1;
            out.push((i, pos, last));
        } else {
            (last, pos) = (Some(i), 0);
        }
    }
    out
}

fn build(samples: &[Sample], text: &str, threshold: Option<f64>, dry_run: bool) -> Result<Report> {
    let mut order: Vec<&Sample> = samples.iter().collect();
    let known = Sample::in_run_order(samples);
    if known {
        crate::sortc::slice_by_key(&mut order, |s| s.order);
    }
    let t = read_table(text, &order, dry_run)?;
    for file in &t.unmatched {
        if let Some(first) = order.iter().find(|s| !s.sub.is_empty() && s.file == *file)
            && order.iter().any(|s| s.file == *file && s.sub != first.sub)
        {
            return Err(bad_table(
                "shared file requires sub_sample or file@sub_sample",
            ));
        }
    }
    let cell = |si: usize, ii: usize| t.fileof[si].and_then(|fi| t.cells.get(&(fi, ii))).cloned();
    let kinds: Vec<bool> = order.iter().map(|s| s.kind == "blank").collect();
    // without a known order no blank has an injection before it (position 0)
    let blanks: Vec<_> = pairs(&kinds)
        .into_iter()
        .map(|(i, pos, last)| if known { (i, pos, last) } else { (i, 0, None) })
        .collect();
    let mut rows = Vec::new();
    let name = |i: usize| injection(&order[i].file, &order[i].sub);
    let measured = if dry_run { &[][..] } else { t.ids.as_slice() };
    for (ii, id) in measured.iter().enumerate() {
        for &(si, pos, last) in &blanks {
            let (prev, blk) = (last.and_then(|p| cell(p, ii)), cell(si, ii));
            let (percent, reason) = match known {
                true => measure(last.is_some(), &prev, &blk),
                false => (None, "order_unknown"),
            };
            rows.push(Row {
                id: id.clone(),
                blank: name(si),
                blank_kind: order[si].blank_kind.clone(),
                position: pos,
                previous: last.map(name),
                prev,
                blk,
                percent,
                reason,
            });
        }
    }
    Ok(Report {
        order_source: if known { "injection_order" } else { "unknown" },
        threshold,
        ids: t.ids,
        rows,
        blanks: blanks
            .into_iter()
            .map(|(i, pos, prev)| (name(i), pos, prev.map(name)))
            .collect(),
        unmatched: t.unmatched,
        duplicates: t.duplicates,
        skipped: t.skipped,
    })
}

/// The percent of one blank and why it has none.
fn measure(has_prev: bool, prev: &Option<Area>, blk: &Option<Area>) -> (Option<f64>, &'static str) {
    let (Some(p), Some(b)) = (prev, blk) else {
        return (
            None,
            if has_prev {
                "not_in_table"
            } else {
                "no_previous"
            },
        );
    };
    match (p.area, b.area) {
        (None, _) => (None, "previous_absent"),
        (Some(pa), _) if pa <= 0.0 => (None, "previous_zero"),
        (_, None) => (None, "blank_absent"),
        (Some(pa), Some(ba)) => (Some(ba / pa * 100.0), "measured"),
    }
}

impl Report {
    /// Whether a row is at or over the threshold (none while the threshold is off or the row has no percent).
    pub fn flag(&self, r: &Row) -> Option<bool> {
        // Decimal inputs, division and scaling can put equality a few ULPs below t.
        // Bound the allowance relative to p so zero never reaches a positive limit.
        self.threshold.map(|t| {
            r.percent
                .is_some_and(|p| p >= t || (p > 0.0 && t - p <= p * (2.0 * f64::EPSILON)))
        })
    }

    pub fn json(&self) -> String {
        let mut o = Out::default();
        o.raw("{\"schema\":")
            .str(SCHEMA)
            .raw(",\"order_source\":")
            .str(self.order_source);
        o.raw(",\"params\":{\"threshold_pct\":")
            .opt(self.threshold)
            .raw("},\"ids\":[");
        for (i, id) in self.ids.iter().enumerate() {
            o.raw(if i > 0 { "," } else { "" }).str(id);
        }
        o.raw("],\"rows\":[");
        for (i, r) in self.rows.iter().enumerate() {
            o.raw(if i > 0 { "," } else { "" })
                .raw("{\"id\":")
                .str(&r.id)
                .raw(",\"blank\":")
                .str(&r.blank)
                .raw(",\"blank_kind\":");
            opt_str(&mut o, r.blank_kind.as_deref());
            o.raw(",\"position\":")
                .int(r.position as i64)
                .raw(",\"previous\":");
            opt_str(&mut o, r.previous.as_deref());
            area(&mut o, "previous", &r.prev);
            area(&mut o, "blank", &r.blk);
            o.raw(",\"carryover_pct\":")
                .opt(r.percent.map(|p| round(p, 2)))
                .raw(",\"reason\":")
                .str(r.reason);
            if let Some(f) = self.flag(r) {
                o.raw(",\"flag\":").raw(if f { "true" } else { "false" });
            }
            o.raw("}");
        }
        o.raw("],\"unmatched_files\":[");
        for (i, f) in self.unmatched.iter().enumerate() {
            o.raw(if i > 0 { "," } else { "" }).str(f);
        }
        o.raw("],\"duplicates\":")
            .int(self.duplicates as i64)
            .raw(",\"skipped\":")
            .int(self.skipped as i64)
            .raw("}\n");
        o.0
    }

    /// The rows as CSV (`CSV_HEAD`); a missing value is an empty cell.
    pub fn csv(&self) -> String {
        let mut s = String::from(CSV_HEAD);
        let num = |v: Option<f64>| v.map(|x| format!("{x}")).unwrap_or_default();
        for r in &self.rows {
            let st = |a: &Option<Area>| a.as_ref().map(|a| q(&a.state)).unwrap_or_default();
            let cells = [
                q(&r.id),
                q(&r.blank),
                q(r.blank_kind.as_deref().unwrap_or("")),
                r.position.to_string(),
                q(r.previous.as_deref().unwrap_or("")),
                num(r.prev.as_ref().and_then(|a| a.area)),
                st(&r.prev),
                num(r.blk.as_ref().and_then(|a| a.area)),
                st(&r.blk),
                num(r.percent.map(|p| round(p, 2))),
                r.reason.to_string(),
                self.flag(r).map(|f| f.to_string()).unwrap_or_default(),
            ];
            s += &cells.join(",");
            s.push('\n');
        }
        s
    }
}

fn opt_str(o: &mut Out, v: Option<&str>) {
    match v {
        Some(s) => o.str(s),
        None => o.raw("null"),
    };
}

fn area(o: &mut Out, key: &str, a: &Option<Area>) {
    o.raw(",\"")
        .raw(key)
        .raw("_area\":")
        .opt(a.as_ref().and_then(|a| a.area))
        .raw(",\"")
        .raw(key)
        .raw("_state\":");
    opt_str(o, a.as_ref().map(|a| a.state.as_str()));
}

/// A CSV cell, quoted when it holds a comma, a quote or a line break.
fn q(s: &str) -> String {
    let s = &*crate::csv_safe::safe_cell(s);
    if s.contains([',', '"', '\n', '\r']) {
        format!("\"{}\"", s.replace('"', "\"\""))
    } else {
        s.to_string()
    }
}

/// The threshold of a request: absent or `null` = off; else a number from 0 to 1000.
pub fn threshold_of(v: Option<&Value>) -> Result<Option<f64>> {
    match v {
        None | Some(Value::Null) => Ok(None),
        Some(Value::Num(x)) if (0.0..=1000.0).contains(x) => Ok(Some(*x)),
        Some(_) => Err(Error::new("err.carryover.param").with("name", "threshold_pct")),
    }
}

/// `api/samples/carryover`: `{"samples": samples/1, "table": "CSV", "threshold_pct"?: N, "format"?: "csv"}` gives `carryover/1`, or with
/// `"format":"csv"` the CSV of `Report::csv` (the download of the page, the default output of `quant carryover`).
pub fn route(input: &str) -> Result<String> {
    let v = parse(input.as_bytes())?;
    let samples = from_value(
        v.get("samples")
            .ok_or_else(|| Error::new("error.badSamples"))?,
    )?;
    let table = v
        .get("table")
        .and_then(|t| t.str())
        .ok_or_else(|| bad_table("no table"))?;
    let r = carryover(&samples, table, threshold_of(v.get("threshold_pct"))?)?;
    Ok(if v.get("format").and_then(|f| f.str()) == Some("csv") {
        r.csv()
    } else {
        r.json()
    })
}
