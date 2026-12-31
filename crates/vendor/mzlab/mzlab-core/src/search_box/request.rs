//! The request of the search box (`search/1`), read once: the text, what the open files say (resolution, polarity, scans, RT range), the lists the page sends
//! (`table`, `contam`, `names`, `catalogue`), the peaks of the open spectrum (`spectrum`) and the windows.

use super::s;
use crate::error::{Error, Result};
use crate::json::Value;

/// The windows, with their defaults: losses and adduct shifts (mDa, high resolution), contaminants and table m/z (ppm, high resolution),
/// table m/z at unit resolution (Da) and table RT (min).
pub struct Tol {
    pub mda: f64,
    pub ppm: f64,
    pub da: f64,
    pub rt: f64,
}

/// The request, read once.
pub struct Req<'a> {
    pub text: String,
    /// The resolution of the open files; `None` = no file (a number then reads its decimals, the rest is high resolution).
    pub hr_files: Option<bool>,
    /// -1 when the open files are all negative, else 1.
    pub pol: i32,
    pub scans: bool,
    pub rt_range: Option<(f64, f64)>,
    pub table: Option<&'a [Value]>,
    pub contam: Option<&'a [Value]>,
    pub names: Option<&'a [Value]>,
    /// The open files, `{k, name}` each: a piece of a name or `scan N in NAME` finds one.
    pub files: Option<&'a [Value]>,
    /// The compound catalogue as CSV text (name, synonyms, formula): asked for when a text may name a compound.
    pub catalogue: Option<&'a str>,
    /// The peaks of the spectrum on screen, `(m/z, intensity)` in the order of the panel: only asked for with an m/z in the answer.
    pub spectrum: Option<(Vec<f64>, Vec<f64>)>,
    pub tol: Tol,
}

fn tol(r: &Value, k: &str, d: f64) -> Result<f64> {
    match r.get(k) {
        None | Some(Value::Null) => Ok(d),
        Some(v) => v
            .f64()
            .filter(|x| x.is_finite() && *x > 0.0)
            .ok_or_else(|| Error::new("err.search.request").with("field", k)),
    }
}

fn arr<'a>(r: &'a Value, k: &str) -> Result<Option<&'a [Value]>> {
    match r.get(k) {
        None | Some(Value::Null) => Ok(None),
        Some(Value::Arr(a)) => Ok(Some(a)),
        Some(_) => Err(Error::new("err.search.request").with("field", k)),
    }
}

/// `{text, hr?, pol?, scans?, rt_range?, table?, contam?, names?, tol_mda?, tol_ppm?, tol_da?, tol_rt?}`.
pub fn request(r: &Value) -> Result<Req<'_>> {
    let text = r
        .get("text")
        .and_then(Value::str)
        .ok_or_else(|| Error::new("err.search.request").with("field", "text"))?;
    let rt_range = r
        .get("rt_range")
        .and_then(|v| Some((f64_at(v, 0)?, f64_at(v, 1)?)));
    Ok(Req {
        text: crate::formula_any::typed_formula(text).into_owned(),
        hr_files: r.get("hr").and_then(Value::bool),
        pol: if s(r, "pol") == "-" { -1 } else { 1 },
        scans: r.get("scans").and_then(Value::bool).unwrap_or(false),
        rt_range,
        table: arr(r, "table")?,
        contam: arr(r, "contam")?,
        names: arr(r, "names")?,
        files: arr(r, "files")?,
        catalogue: r.get("catalogue").and_then(Value::str),
        spectrum: spectrum(r)?,
        tol: Tol {
            mda: tol(r, "tol_mda", 3.0)?,
            ppm: tol(r, "tol_ppm", 5.0)?,
            da: tol(r, "tol_da", 0.5)?,
            rt: tol(r, "tol_rt", 0.1)?,
        },
    })
}

fn f64_at(v: &Value, i: usize) -> Option<f64> {
    v.at(i).and_then(Value::f64).filter(|x| x.is_finite())
}

/// `spectrum: {mz: [...], y: [...]}` with the same number of finite values in both lists.
fn spectrum(r: &Value) -> Result<Option<(Vec<f64>, Vec<f64>)>> {
    let Some(sp) = r.get("spectrum").filter(|v| !matches!(v, Value::Null)) else {
        return Ok(None);
    };
    let list = |k: &str| -> Option<Vec<f64>> {
        sp.get(k)?
            .arr()
            .iter()
            .map(|v| v.f64().filter(|x| x.is_finite()))
            .collect()
    };
    match (list("mz"), list("y")) {
        (Some(m), Some(y)) if m.len() == y.len() => Ok(Some((m, y))),
        _ => Err(Error::new("err.search.request").with("field", "spectrum")),
    }
}
