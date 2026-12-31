//! `api/composition` from its query string: the formulas that fit an exact m/z (`_r_composition` of `mzlab/api.py`). The query is read
//! like Python reads it; anything Python would reject (a missing or bad number, an element range that does not parse, a request that
//! `compose` refuses) is `None`, so that Python words the error.

use crate::composition::{compose, parse_elements, Opts};
use crate::error::{Error, Result};
use crate::routes::Query;

/// A finite number that is present (even empty is an error) or a default.
fn float(q: &Query, k: &str, d: f64) -> Option<f64> {
    q.get(k).map_or(Some(d), |s| {
        s.trim().parse::<f64>().ok().filter(|v| v.is_finite())
    })
}

/// A finite number that counts only when the value is not empty.
fn maybe(q: &Query, k: &str) -> Option<Option<f64>> {
    match q.some(k) {
        None => Some(None),
        Some(s) => s
            .trim()
            .parse::<f64>()
            .ok()
            .filter(|v| v.is_finite())
            .map(Some),
    }
}

/// `mz:intensity;mz:intensity` (`_peaks`): at most 2000 pairs; None when a part is not a pair of finite numbers.
fn peaks(text: Option<&str>) -> Option<Vec<(f64, f64)>> {
    let mut out = Vec::new();
    for part in text.unwrap_or("").split(';').filter(|p| !p.is_empty()) {
        let (a, b) = part.split_once(':')?;
        let (m, y): (f64, f64) = (a.trim().parse().ok()?, b.trim().parse().ok()?);
        if !m.is_finite() || !y.is_finite() {
            return None;
        }
        out.push((m, y));
    }
    out.truncate(2000);
    Some(out)
}

/// `_weights`: `1,1,0.5` = (mass, isotopes, fragments); missing or unparseable = 1, 2, 1 (matching Python `_weights`); negative/non-finite = None.
fn weights(text: Option<&str>) -> Option<(f64, f64, f64)> {
    let Some(text) = text else {
        return Some((1.0, 2.0, 1.0));
    };
    let mut w = Vec::new();
    for x in text.split(',') {
        let Ok(v) = x.trim().parse::<f64>() else {
            return Some((1.0, 2.0, 1.0));
        };
        if !v.is_finite() || v < 0.0 {
            return None;
        }
        w.push(v);
    }
    let at = |i: usize, d: f64| w.get(i).copied().unwrap_or(d);
    Some((at(0, 1.0), at(1, 2.0), at(2, 1.0)))
}

/// The JSON of `/api/composition`, or None when Python must answer. Spectrum preparation (`spec`, `cent`, `sn`, `minfit`: `comprep`) runs first.
pub fn composition_route(q: &Query) -> Option<String> {
    composition_try(q).ok()
}

/// Same, with the reason of a refusal (`err.comp.query` for a request that does not parse, the engine's own error otherwise).
pub fn composition_try(q: &Query) -> Result<String> {
    crate::comprep::route(q, query_route)
}

fn parse_rdb(q: &Query, bad: impl Fn() -> Error) -> Result<(f64, f64)> {
    let rdb: Vec<f64> = q
        .some("rdb")
        .unwrap_or("-1,100")
        .split(',')
        .map(|x| x.trim().parse::<f64>().ok().filter(|v| v.is_finite()))
        .collect::<Option<_>>()
        .ok_or_else(&bad)?;
    if rdb.len() < 2 || rdb[0] > rdb[1] {
        return Err(bad());
    }
    Ok((rdb[0], rdb[1]))
}

fn parse_rules(q: &Query, bad: impl Fn() -> Error) -> Result<Vec<String>> {
    q.some("rules")
        .unwrap_or("")
        .split(',')
        .filter(|x| !x.is_empty())
        .map(|r| {
            crate::composition::RULES
                .contains(&r)
                .then(|| r.to_string())
                .ok_or_else(&bad)
        })
        .collect()
}

/// The engine on a query whose spectrum is already prepared (`obs`, `frags`, `m1`, `m2` as numbers or peak lists).
pub(crate) fn query_route(q: &Query) -> Result<String> {
    let bad = || Error::new("err.comp.query");
    let mz = float(q, "mz", f64::NAN)
        .filter(|v| v.is_finite())
        .ok_or_else(bad)?;
    let rdb = parse_rdb(q, bad)?;
    let elements = match q.some("elements") {
        Some(t) => Some(parse_elements(t)?),
        None => None,
    };
    let z = match q.some("z") {
        Some(s) => Some(s.trim().parse::<i32>().map_err(|_| bad())?),
        None => None,
    };
    let nitrogen = q.get("n").unwrap_or("none");
    if !matches!(nitrogen, "none" | "even" | "odd") {
        return Err(bad());
    }
    let norm = q
        .some("norm")
        .filter(|n| matches!(*n, "mono" | "max" | "sum"))
        .unwrap_or("fit");
    let rules = parse_rules(q, bad)?;
    let max_results = q
        .get("max")
        .map_or(Some(10), |s| s.trim().parse::<i64>().ok())
        .ok_or_else(bad)?
        .min(200);
    let nonneg = |k: &str, d: f64| float(q, k, d).filter(|v| *v >= 0.0).ok_or_else(bad);
    let pos = |k: &str, d: f64| float(q, k, d).filter(|v| *v > 0.0).ok_or_else(bad);
    let opt_nonneg = |k: &str| {
        maybe(q, k)
            .filter(|o| o.is_none_or(|v| v >= 0.0))
            .ok_or_else(bad)
    };
    let o = Opts {
        elements,
        ion: q.some("ion").unwrap_or("[M+H]+"),
        z,
        tol: float(q, "tol", 5.0).ok_or_else(bad)?,
        unit: q.get("unit").unwrap_or("ppm"),
        rdb,
        nitrogen,
        rules,
        max_results: usize::try_from(max_results).map_err(|_| bad())?,
        parent: q.some("parent"),
        m1: opt_nonneg("m1")?,
        m2: opt_nonneg("m2")?,
        iso_tol: nonneg("isotol", 0.2)?,
        obs: peaks(q.some("obs")).ok_or_else(bad)?,
        frags: peaks(q.some("frags")).ok_or_else(bad)?,
        r200: pos("r200", 70000.0)?,
        sigma_ppm: pos("sppm", 3.0)?,
        sigma_int: nonneg("sint", 0.10)?,
        weights: weights(q.some("w")).ok_or_else(bad)?,
        iso_min_rel: nonneg("imin", 1.0)?,
        iso_noise_rel: nonneg("inoise", 1.0)?,
        min_fit: nonneg("minfit", 0.0)?,
        frag_ppm: opt_nonneg("fppm")?,
        norm,
        ..Opts::default()
    };
    compose(mz, &o)
}

#[cfg(test)]
#[path = "comproute_tests.rs"]
mod tests;
