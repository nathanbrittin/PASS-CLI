//! Related ions of a selected MS1 ion (`related` of `mz-match/1`): from the peaks of the spectrum and the tables of the page (adducts, dimers, losses),
//! the peaks that would sit where an adduct, a dimer or an in-source fragment of the selected ion should. Every row is a hypothesis with its mass error;
//! with the traces of the ions (`traces`) it also carries the apex difference and the Pearson of the shapes. A mass relation or a time overlap alone is
//! never a verdict, and nothing is inferred from retention time without the traces.

use crate::elements::{mass, ELECTRON};
use crate::error::{Error, Result};
use crate::formula_any::parse_formula_any;
use crate::json::Value;
use crate::jsonb::{opt, text, Obj};
use crate::sortc;

/// Rows kept, the closest first.
const MAX_ROWS: usize = 20;
/// Unit resolution: a peak is a candidate within half a dalton, with no decimals shown.
const LR_TOL: f64 = 0.5;

fn bad(field: &str) -> Error {
    Error::new("err.search.request").with("field", field)
}

fn series(v: Option<&Value>, field: &str) -> Result<Vec<f64>> {
    let a = v.ok_or_else(|| bad(field))?;
    a.arr()
        .iter()
        .map(|n| n.f64().filter(|x| x.is_finite()).ok_or_else(|| bad(field)))
        .collect()
}

fn fmass(f: &str) -> Result<f64> {
    Ok(if f.is_empty() {
        0.0
    } else {
        mass(&parse_formula_any(f)?)
    })
}

struct Cand {
    kind: &'static str,
    id: String,
    mz: f64,
}

/// The strongest peak of `(mz, int)` within `tol` of `at`.
fn strongest(p: &(Vec<f64>, Vec<f64>), at: f64, tol: f64) -> Option<(f64, f64)> {
    let mut best: Option<(f64, f64)> = None;
    for (&m, &i) in p.0.iter().zip(&p.1) {
        if (m - at).abs() <= tol && best.is_none_or(|b| i > b.1) {
            best = Some((m, i));
        }
    }
    best
}

fn round(v: f64, d: i32) -> f64 {
    let k = 10f64.powi(d);
    (v * k).round() / k
}

fn pearson(a: &[f64], b: &[f64]) -> Option<f64> {
    let n = a.len().min(b.len());
    if n < 3 {
        return None;
    }
    let (ma, mb) = (
        a[..n].iter().sum::<f64>() / n as f64,
        b[..n].iter().sum::<f64>() / n as f64,
    );
    let (mut sab, mut saa, mut sbb) = (0.0, 0.0, 0.0);
    for k in 0..n {
        let (x, y) = (a[k] - ma, b[k] - mb);
        sab += x * y;
        saa += x * x;
        sbb += y * y;
    }
    (saa > 0.0 && sbb > 0.0).then(|| sab / (saa * sbb).sqrt())
}

fn apex(rt: &[f64], y: &[f64]) -> Option<f64> {
    let mut at: Option<usize> = None;
    for (k, v) in y.iter().enumerate().take(rt.len()) {
        if at.is_none_or(|a| *v > y[a]) {
            at = Some(k);
        }
    }
    at.filter(|&k| y[k] > 0.0).map(|k| rt[k])
}

/// The candidates of the tables around the ion `x` of the polarity `pol` (-1 or +1): adducts and dimers of the same polarity, the losses of the ion and the
/// ions it could itself be a loss of. The selected ion is read as [M+H]+ or [M-H]-.
fn candidates(r: &Value, x: f64, pol: i32) -> Result<Vec<Cand>> {
    // the proton: the hydrogen atom without its electron
    let ref_shift = f64::from(pol) * (fmass("H")? - ELECTRON);
    let m = x - ref_shift;
    let mut out = Vec::new();
    for a in r.get("adducts").map_or(&[][..], Value::arr) {
        let (k, z) = (
            a.get("k").and_then(Value::f64).unwrap_or(1.0),
            a.get("z").and_then(Value::f64).unwrap_or(1.0),
        );
        let get = |n: &str| a.get(n).and_then(Value::str).unwrap_or("");
        if z.abs() != 1.0
            || (z > 0.0) != (pol > 0)
            || !(k == 1.0 || k == 2.0)
            || (get("add").is_empty() && get("sub").is_empty())
        {
            continue;
        }
        let mz = k * m + fmass(get("add"))? - fmass(get("sub"))? - z * ELECTRON;
        if (mz - x).abs() < 1e-6 {
            continue;
        }
        let id = a.get("id").and_then(Value::str).unwrap_or("").to_string();
        out.push(Cand {
            kind: if k == 1.0 { "adduct" } else { "dimer" },
            id,
            mz,
        });
    }
    for l in r.get("losses").map_or(&[][..], Value::arr) {
        let (id, f) = (
            l.get("id").and_then(Value::str).unwrap_or(""),
            l.get("f").and_then(Value::str).unwrap_or(""),
        );
        let d = fmass(f)?;
        if d <= 0.0 {
            continue;
        }
        if x - d > 0.0 {
            out.push(Cand {
                kind: "in_source_fragment",
                id: id.to_string(),
                mz: x - d,
            });
        }
        out.push(Cand {
            kind: "precursor_of_selected",
            id: id.to_string(),
            mz: x + d,
        });
    }
    Ok(out)
}

/// The `related` object of the request, `None` without `peaks`.
pub(crate) fn related(
    r: &Value,
    x: f64,
    hr: bool,
    tol_mda: f64,
    pol: i32,
) -> Result<Option<Value>> {
    let Some(p) = r.get("peaks") else {
        return Ok(None);
    };
    let peaks = (
        series(p.get("mz"), "peaks.mz")?,
        series(p.get("i"), "peaks.i")?,
    );
    if peaks.0.len() != peaks.1.len() {
        return Err(bad("peaks"));
    }
    let tol = if hr { tol_mda / 1000.0 } else { LR_TOL };
    let pol = if pol < 0 { -1 } else { 1 };
    let sel = strongest(&peaks, x, tol);
    let tr = r.get("traces");
    let rt = tr.map(|t| series(t.get("rt"), "traces.rt")).transpose()?;
    let sel_y = tr.map(|t| series(t.get("sel"), "traces.sel")).transpose()?;
    let mut rows: Vec<(f64, Value)> = Vec::new();
    for c in candidates(r, x, pol)? {
        let Some((om, oi)) = strongest(&peaks, c.mz, tol) else {
            continue;
        };
        let d = om - c.mz;
        let mut o = Obj::new()
            .put("kind", text(c.kind))
            .put("id", text(&c.id))
            .n("expected_mz", c.mz)
            .n("observed_mz", om)
            .put("error_mda", opt(hr.then_some(d * 1e3)))
            .put("error_ppm", opt(hr.then_some(d / c.mz * 1e6)))
            .put(
                "rel_intensity",
                opt(sel.filter(|s| s.1 > 0.0).map(|s| oi / s.1)),
            )
            .b("hypothesis", true);
        // the traces of the ion, when the page sent them: apex difference (same unit as `rt`) and the Pearson of the shapes
        let ion = tr
            .and_then(|t| t.get("ions"))
            .map_or(&[][..], Value::arr)
            .iter()
            .find(|i| {
                i.get("id").and_then(Value::str) == Some(c.id.as_str())
                    && i.get("kind")
                        .and_then(Value::str)
                        .is_none_or(|k| k == c.kind)
            });
        if let (Some(rt), Some(sy), Some(ion)) = (&rt, &sel_y, ion) {
            let y = series(ion.get("y"), "traces.ions.y")?;
            let (a, b) = (apex(rt, sy), apex(rt, &y));
            o = o
                .put("apex_diff", opt(a.zip(b).map(|(a, b)| round(b - a, 6))))
                .put("r", opt(pearson(sy, &y).map(|r| round(r, 4))));
        }
        rows.push((d.abs(), o.done()));
    }
    let mut order: Vec<usize> = (0..rows.len()).collect();
    sortc::by(&mut order, |&i, &j| {
        rows[i].0.total_cmp(&rows[j].0).then(i.cmp(&j))
    });
    order.truncate(MAX_ROWS);
    let rows: Vec<(f64, Value)> = order.into_iter().map(|i| rows[i].clone()).collect();
    Ok(Some(
        Obj::new()
            .n("selected_mz", x)
            .b("selected_found", sel.is_some())
            .put("reference", text(if pol > 0 { "[M+H]+" } else { "[M-H]-" }))
            .put("rows", Value::Arr(rows.into_iter().map(|r| r.1).collect()))
            .done(),
    ))
}
