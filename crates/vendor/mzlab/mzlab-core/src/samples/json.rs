//! The files of a `samples/1` document: the reader of its entries and the canonical JSON of a plain list (the writer is `json3.rs`).

use super::{Sample, Table, BLANK_TYPES, SCHEMA, TIME_UNITS, TYPES};
use crate::budget::sha256_hex;
use crate::error::{Error, Result};
use crate::json::{parse, Value};

/// `samples/1` of `cs` with no declared column: `{"schema":"samples/1","columns":[],"samples":[...]}`, the one canonical form (see `json3.rs`).
pub fn to_json(cs: &[Sample]) -> String {
    super::table_to_json(&Table {
        samples: cs.to_vec(),
        columns: Vec::new(),
    })
}

/// SHA-256 of the canonical JSON (what the `samples` operation of the `.mzflow` records).
pub fn digest(cs: &[Sample]) -> String {
    sha256_hex(to_json(cs).as_bytes())
}

pub(super) fn bad() -> Error {
    Error::new("error.badSamples")
}

pub(super) fn text(v: &Value, k: &str) -> Result<String> {
    Ok(v.get(k).and_then(|x| x.str()).ok_or_else(bad)?.to_string())
}

pub(super) fn number(v: &Value, k: &str) -> Result<Option<f64>> {
    match v.get(k) {
        None => Ok(None),
        Some(x) if x.is_null() => Ok(None),
        Some(x) => x.f64().filter(|f| f.is_finite()).map(Some).ok_or_else(bad),
    }
}

pub(super) fn whole(v: &Value, k: &str) -> Result<u32> {
    let x = number(v, k)?.ok_or_else(bad)?;
    (x >= 1.0 && x.fract() == 0.0 && x < 4e9)
        .then_some(x as u32)
        .ok_or_else(bad)
}

pub(super) fn opt_text(v: &Value, k: &str, allowed: &[&str]) -> Result<Option<String>> {
    match v.get(k) {
        None => Ok(None),
        Some(x) if x.is_null() => Ok(None),
        Some(x) => x
            .str()
            .filter(|s| allowed.is_empty() || allowed.contains(s))
            .map(|s| Some(s.to_string()))
            .ok_or_else(bad),
    }
}

/// The place of an injection: 0 = not known.
fn place(v: &Value) -> Result<u32> {
    match number(v, "injection_order")? {
        Some(0.0) => Ok(0),
        _ => whole(v, "injection_order"),
    }
}

fn read_one(v: &Value) -> Result<Sample> {
    let mut c = Sample::new(&text(v, "file")?, &text(v, "sha256")?, place(v)?);
    c.kind = text(v, "kind")?;
    c.time_unit = text(v, "time_unit")?;
    if !TYPES.contains(&c.kind.as_str()) || !TIME_UNITS.contains(&c.time_unit.as_str()) {
        return Err(bad());
    }
    c.blank_kind = opt_text(v, "blank_kind", &BLANK_TYPES)?;
    let unit = c.time_unit.clone();
    c.set_time(number(v, "time")?, &unit);
    if c.kind == "t0" && c.time.is_none() {
        c.time_min = Some(0.0);
    }
    c.time_confirmed = v
        .get("time_confirmed")
        .and_then(|x| x.bool())
        .ok_or_else(bad)?;
    c.series = text(v, "series")?;
    c.replicate = whole(v, "replicate")?;
    c.conc = number(v, "concentration")?;
    c.unit = opt_text(v, "concentration_unit", &[])?;
    c.istd = v.get("istd").and_then(|x| x.bool()).ok_or_else(bad)?;
    c.note = text(v, "note")?;
    c.compound = text(v, "compound")?;
    super::json3::read_new(v, &mut c)?;
    Ok(c)
}

/// Reads a `samples/1` document: the roles, kinds of blank and units must be the ones of the schema; `time_min` is derived again from
/// `time` and `time_unit` (a time zero without a time has 0 minutes). When no file has a place in the run, the start times give it (`Sample::follow_start`).
pub fn from_json(bytes: &[u8]) -> Result<Vec<Sample>> {
    from_value(&parse(bytes)?)
}

/// The same as `from_json` on a document already parsed (a part of a larger document).
pub fn from_value(doc: &Value) -> Result<Vec<Sample>> {
    if doc.get("schema").and_then(|v| v.str()) != Some(SCHEMA) {
        return Err(bad());
    }
    let rows = doc.get("samples").map(|a| a.arr()).unwrap_or(&[]);
    let mut all: Vec<Sample> = rows.iter().map(read_one).collect::<Result<_>>()?;
    if all.iter().all(|s| s.order == 0) {
        Sample::follow_start(&mut all);
    }
    Ok(all)
}

/// A role written as a synonym (`standard`, `control`, ...) in the roles the program knows; None when unknown.
pub(super) fn role_alias(t: &str) -> Option<&'static str> {
    Some(match t {
        "sample" => "sample",
        "blank" => "blank",
        "standard" | "std" => "std",
        "calibration" => "calibration",
        "dark" | "control" => "dark",
        "qc" => "qc",
        "pool" => "pool",
        "t0" => "t0",
        "infusion" => "infusion",
        _ => return None,
    })
}
