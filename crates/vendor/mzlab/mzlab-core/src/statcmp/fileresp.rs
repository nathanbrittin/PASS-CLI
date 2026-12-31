//! The response of each file against its series, as evidence only (`compare/1`, `kinetic-class/1`). One file with a lower response drags the background
//! ions down with it and many rows then look like `decreasing`. The factor of a file is the median, over the ions present in every file, of the area of
//! the file over the median area of that ion across the files. Nothing is normalised here: areas, classes and rows stay as they are.

use crate::json::Value;
use crate::jsonb::{floats, msg, num, text, Obj};

/// The default band: a file under `BAND` or over `1 / BAND` of the series is named in `warnings`.
pub const BAND: f64 = 0.5;
/// The fewest files and the fewest persistent ions for a factor to mean anything.
pub const MIN_FILES: usize = 3;
pub const MIN_IONS: usize = 5;

const RULE: &str = "persistent ions = rows with a positive value in every file used; per ion the median over the files; the response of a file is the median over the ions of its value over that median; spread = 1.4826 x MAD of the same ratios; a file under the band or over 1/band is named in warnings; nothing is normalised";

/// What was measured: the columns used, their factors and spreads, and how many ions gave them.
pub struct Response {
    pub cols: Vec<usize>,
    pub factor: Vec<f64>,
    pub spread: Vec<f64>,
    pub ions: usize,
}

fn median(v: &mut [f64]) -> f64 {
    crate::signal::median_or_in(v, f64::NAN)
}

/// The response of the files `cols` of `matrix` (one row per feature), or `None` with fewer than `MIN_FILES` files or `MIN_IONS` persistent ions.
pub fn measure(matrix: &[Vec<f64>], cols: &[usize]) -> Option<Response> {
    if cols.len() < MIN_FILES {
        return None;
    }
    let ions: Vec<&Vec<f64>> = matrix
        .iter()
        .filter(|r| cols.iter().all(|&c| r[c] > 0.0 && r[c].is_finite()))
        .collect();
    if ions.len() < MIN_IONS {
        return None;
    }
    let mut ratios = vec![Vec::with_capacity(ions.len()); cols.len()];
    for r in &ions {
        let mut v: Vec<f64> = cols.iter().map(|&c| r[c]).collect();
        let m = median(&mut v);
        for (k, &c) in cols.iter().enumerate() {
            ratios[k].push(r[c] / m);
        }
    }
    let mut factor = Vec::new();
    let mut spread = Vec::new();
    for rs in &mut ratios {
        let f = median(rs);
        let mut dev: Vec<f64> = rs.iter().map(|x| (x - f).abs()).collect();
        factor.push(f);
        spread.push(1.4826 * median(&mut dev));
    }
    Some(Response {
        cols: cols.to_vec(),
        factor,
        spread,
        ions: ions.len(),
    })
}

/// The value of the `file_response` choice and the `warnings` of the report.
pub struct Evidence {
    pub value: Value,
    pub reason: String,
    pub warnings: Vec<Value>,
}

/// The evidence of the files `cols` (names from `names`) under the band `band`; `None` measured gives a text value and the reason why.
pub fn evidence(matrix: &[Vec<f64>], names: &[String], cols: &[usize], band: f64) -> Evidence {
    let Some(r) = measure(matrix, cols) else {
        return Evidence {
            value: text("not_measured"),
            reason: format!(
                "needs at least {MIN_FILES} files and {MIN_IONS} ions present in every file; {RULE}"
            ),
            warnings: Vec::new(),
        };
    };
    let (lo, hi) = (band, 1.0 / band);
    let mut files = Vec::new();
    let mut warnings = Vec::new();
    for (k, &c) in r.cols.iter().enumerate() {
        let f = r.factor[k];
        let state = if f < lo {
            "low"
        } else if f > hi {
            "high"
        } else {
            "ok"
        };
        if state != "ok" {
            warnings.push(msg(
                "warn.fileResponse",
                &[
                    ("file", text(&names[c])),
                    ("response", num(f)),
                    ("state", text(state)),
                    ("band", floats(&[lo, hi])),
                ],
            ));
        }
        files.push(
            Obj::new()
                .put("file", text(&names[c]))
                .n("response", f)
                .n("spread", r.spread[k])
                .put("state", text(state))
                .done(),
        );
    }
    Evidence {
        value: Obj::new()
            .i("ions", r.ions as i64)
            .put("band", floats(&[lo, hi]))
            .put("files", Value::Arr(files))
            .done(),
        reason: format!(
            "{} files, {} ions; {RULE}; the factor is evidence only, no area or class uses it",
            r.cols.len(),
            r.ions
        ),
        warnings,
    }
}

/// `true` when `band` is a usable threshold: above 0 and at most 1.
pub fn band_ok(band: f64) -> bool {
    band > 0.0 && band <= 1.0
}

#[cfg(test)]
#[path = "fileresp_tests.rs"]
mod tests;
