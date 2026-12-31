//! `feature-uv/1`, the UV-Vis slot of the feature view and `table uv`: the DAD spectrum at the apex of one feature, its difference against a blank (or T0) run,
//! the lambda-max and the other features inside the UV peak window. The delay between the detectors is an input: the answer says whether it was estimated
//! (`auto`) or given (`user`). Co-elution is listed, never decided. The site, the app and the CLI run this one function.

use crate::error::{Error, Result};
use crate::json::{parse, round, Out, Value};
use crate::smallint::rounded_or;
use crate::wiff::dad::DadData;
use crate::wiff::dad_ops::{dad_subtract, SubOpts};
use crate::wiff::dad_peaks::{uv_peaks, PeakOpts, UvPeak};
use crate::wiff::dad_uv::dad_spectrum_json;

pub const SCHEMA: &str = "feature-uv/1";

/// The row the slot is asked for, as the table gives it (`feature-uv-query`): id, MS retention time (min) and `(id, m/z, rt)` of every row.
struct Query {
    id: u32,
    rt: f64,
    others: Vec<(u32, f64, f64)>,
}

fn query(text: &str) -> Result<Query> {
    let bad = || Error::new("err.uv.query");
    let v = parse(text.as_bytes()).map_err(|_| bad())?;
    let num = |k: &str| v.get(k).and_then(Value::f64).filter(|x| x.is_finite());
    let others = v
        .get("others")
        .ok_or_else(bad)?
        .arr()
        .iter()
        .filter_map(|o| {
            let n = |i: usize| o.at(i).and_then(Value::f64);
            Some((n(0)? as u32, n(1)?, n(2)?))
        });
    Ok(Query {
        id: num("id").ok_or_else(bad)? as u32,
        rt: num("rt").ok_or_else(bad)?,
        others: others.collect(),
    })
}

/// A spectrum read back from `dad_spectrum_json`: `(nm, mAU, rt0, rt1)`.
type Spec = (Vec<f64>, Vec<f64>, f64, f64);

fn spectrum(d: &DadData, t: f64) -> Result<Spec> {
    let none = || Error::new("err.pda.none");
    let v = parse(dad_spectrum_json(d, t, t).ok_or_else(none)?.as_bytes()).map_err(|_| none())?;
    let col = |k: &str| {
        v.get(k)
            .map(|a| a.arr().iter().filter_map(Value::f64).collect::<Vec<_>>())
            .unwrap_or_default()
    };
    let t0 = v.get("rt0").and_then(Value::f64).unwrap_or(t);
    Ok((
        col("nm"),
        col("mau"),
        t0,
        v.get("rt1").and_then(Value::f64).unwrap_or(t0),
    ))
}

fn write_spec(o: &mut Out, s: &Spec) {
    o.raw("{\"nm\":")
        .rounded(&s.0, 2)
        .raw(",\"mau\":")
        .rounded(&s.1, 4);
    o.raw(",\"rt0\":")
        .num(s.2)
        .raw(",\"rt1\":")
        .num(s.3)
        .raw(",\"unit\":\"mAU\"}");
}

/// The wavelength and height of the highest point of a spectrum, the whole range read.
fn maximum(s: &Spec) -> Option<(f64, f64)> {
    s.0.iter()
        .zip(&s.1)
        .filter(|(_, y)| y.is_finite())
        .max_by(|a, b| a.1.total_cmp(b.1))
        .map(|(x, y)| (*x, *y))
}

/// The UV peak that holds `t`, else the nearest one whose apex is within its own width of `t`.
fn peak_at(d: &DadData, t: f64) -> Option<UvPeak> {
    let peaks = uv_peaks(d, &PeakOpts::default())?;
    let inside = peaks.iter().find(|p| p.left <= t && t <= p.right);
    inside
        .or_else(|| {
            peaks
                .iter()
                .filter(|p| (p.rt_min - t).abs() <= (p.right - p.left))
                .min_by(|a, b| (a.rt_min - t).abs().total_cmp(&(b.rt_min - t).abs()))
        })
        .cloned()
}

/// The delay to use from the answer of `/api/delay` (`delay_item`): `(minutes, source, peaks, corr)`: `auto` with the estimate when at least one UV peak matches the TIC,
/// else `none` and 0 (the estimate is not trusted). The site, the app and the CLI take the estimate here.
pub fn delay_from_answer(answer: &str) -> (f64, &'static str, f64, f64) {
    let v = parse(answer.as_bytes()).ok();
    let d = v.as_ref().and_then(|v| v.get("delay"));
    let num = |k: &str| d.and_then(|d| d.get(k)).and_then(Value::f64).unwrap_or(0.0);
    if num("peaks") >= 1.0 {
        (num("delay"), "auto", num("peaks"), num("corr"))
    } else {
        (0.0, "none", 0.0, 0.0)
    }
}

/// The `diff` member: the difference spectrum and the report of the subtraction, or null.
fn write_diff(o: &mut Out, diff: Option<&(Spec, String)>) {
    let Some((s, sub)) = diff else {
        o.raw("null");
        return;
    };
    o.raw("{\"spectrum\":");
    write_spec(o, s);
    o.raw(",\"sub\":").raw(sub).raw("}");
}

/// The `lambda_max` member: wavelength, height and the basis it was read on, or null.
fn write_lambda(o: &mut Out, lam: Option<(f64, f64, &str)>) {
    match lam {
        Some((x, y, basis)) => o
            .raw("{\"nm\":")
            .num(x)
            .raw(",\"mau\":")
            .num(round(y, 3))
            .raw(",\"basis\":")
            .str(basis)
            .raw("}"),
        None => o.raw("null"),
    };
}

/// The `coeluting` member: `(id, m/z, rt)` of each row as `{id, mz, rt_ms}`.
fn write_rows(o: &mut Out, rows: &[&(u32, f64, f64)]) {
    o.raw("[");
    for (i, (id, mz, rt)) in rows.iter().map(|r| **r).enumerate() {
        o.raw(if i > 0 { ",{\"id\":" } else { "{\"id\":" })
            .int(i64::from(id))
            .raw(",\"mz\":")
            .num(mz)
            .raw(",\"rt_ms\":")
            .num(rt)
            .raw("}");
    }
    o.raw("]");
}

/// The `peak` member: the UV peak with its edges, or null.
fn write_peak(o: &mut Out, peak: Option<&UvPeak>) {
    let Some(p) = peak else {
        o.raw("null");
        return;
    };
    o.raw("{\"rt_uv\":")
        .num(round(p.rt_min, 4))
        .raw(",\"left\":")
        .num(round(p.left, 4))
        .raw(",\"right\":")
        .num(round(p.right, 4));
    o.raw(",\"height\":")
        .num(rounded_or(p.height, 3))
        .raw(",\"snr\":")
        .num(round(p.snr, 1))
        .raw("}");
}

/// `feature-uv/1` of the row in `query_json` (the table's answer to its id). `delay_min` is the DAD-to-MS delay and `source` says where it comes from (`auto`: estimated,
/// `user`: given, `none`: no UV peak matched the TIC so 0 was used, and `delay_unmatched` is a warning): the UV time of the apex is the MS time less the delay. `blank` is the DAD matrix of the chosen blank or T0 run; its difference spectrum is A minus B at
/// the same time, equal scale, no shift (the report of the subtraction is in `diff.sub`). Without a UV peak at the apex `peak` is null, the list is empty and a warning says so.
pub fn uv_feature_json(
    dad: &DadData,
    blank: Option<&DadData>,
    query_json: &str,
    delay_min: f64,
    source: &str,
) -> Result<String> {
    if !matches!(source, "auto" | "user" | "none") || !delay_min.is_finite() {
        return Err(Error::new("err.uv.delay").with("source", source));
    }
    let q = query(query_json)?;
    let t = q.rt - delay_min;
    let spec = spectrum(dad, t)?;
    let diff = match blank {
        Some(b) => {
            let (d, rep) = dad_subtract(dad, b, &SubOpts::default())?;
            Some((spectrum(&d, t)?, rep.to_json()))
        }
        None => None,
    };
    let peak = peak_at(dad, t);
    let mut warn: Vec<&str> = Vec::new();
    if source == "none" {
        warn.push("delay_unmatched");
    }
    if peak.is_none() {
        warn.push("no_uv_peak");
    }
    let lam = match (&diff, &peak) {
        (Some((s, _)), _) => maximum(s).map(|(x, y)| (x, y, "difference")),
        (None, Some(p)) => Some((p.lambda_max_nm, p.abs_max, "peak_edges")),
        (None, None) => maximum(&spec).map(|(x, y)| (x, y, "apex")),
    };
    let mut o = Out::default();
    o.raw("{\"schema\":")
        .str(SCHEMA)
        .raw(",\"id\":")
        .int(i64::from(q.id));
    o.raw(",\"rt_ms\":")
        .num(q.rt)
        .raw(",\"rt_uv\":")
        .num(round(t, 4));
    o.raw(",\"delay\":{\"min\":")
        .num(delay_min)
        .raw(",\"source\":")
        .str(source)
        .raw("},\"spectrum\":");
    write_spec(&mut o, &spec);
    o.raw(",\"diff\":");
    write_diff(&mut o, diff.as_ref());
    o.raw(",\"lambda_max\":");
    write_lambda(&mut o, lam);
    o.raw(",\"peak\":");
    write_peak(&mut o, peak.as_ref());
    o.raw(",\"coeluting\":");
    let inside = |rt: f64| {
        peak.as_ref()
            .is_some_and(|p| (p.left..=p.right).contains(&(rt - delay_min)))
    };
    let rows: Vec<_> = q
        .others
        .iter()
        .filter(|r| r.0 != q.id && inside(r.2))
        .collect();
    write_rows(&mut o, &rows);
    o.raw(",\"warnings\":[");
    for (i, w) in warn.iter().enumerate() {
        o.raw(if i > 0 { ",\"" } else { "\"" }).raw(w).raw("\"");
    }
    o.raw("]}");
    Ok(o.0)
}

#[cfg(test)]
#[path = "uvfeat_tests.rs"]
mod tests;
