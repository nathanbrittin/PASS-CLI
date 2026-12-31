//! `mzlab/qaqc.py` and `App.qaqc_ion`: QA/QC measures of ONE ion over a series of files (apex RT, area, observed m/z and error in ppm per
//! file, drift, CV, mass accuracy, sample / blank). Numbers only, never verdicts. The request is `api/qaqc`; the answer the JSON of
//! Python (`None` = Python's: a parameter that does not read, a file without index).

use crate::baseline::integrate;
use crate::error::Result;
use crate::idxread::ReadAt;
use crate::json::{round, Value};
use crate::jsonb::{int, num, opt, text, write, Obj};
use crate::manint::edges_measure;
use crate::peakq_auto::{auto_integrate, AutoParams};
use crate::peakq_lrauto::{lr_auto_integrate, LrAutoParams};
use crate::polturn::sign;
use crate::routes::{Query, Routes};
use crate::stats::psum;

/// The peak of an ion near its expected time, with the evidence of its area.
pub struct Peak {
    pub apex: f64,
    /// Counts x s above `line`.
    pub area: f64,
    pub height: f64,
    pub i0: usize,
    pub i1: usize,
    /// The baseline under the area: `[t0, y0, t1, y1]` (min, counts); `t0` and `t1` are the limits.
    pub line: [f64; 4],
    /// The limits are those of the peak; `false` = the engine found none and the whole window was measured.
    pub own_limits: bool,
}

/// (lo, hi, baseline at lo, baseline at hi, area in counts x min) of the peaks the chromatogram finds in the whole trace: `auto_integrate` at high
/// resolution, `lr_auto_integrate` at unit resolution. `rel` scales the smallest prominence, which is relative to the tallest peak of the trace.
fn peaks_of(rt: &[f64], y: &[f64], hr: bool, rel: f64) -> Vec<(usize, usize, f64, f64, f64)> {
    let (x0, x1) = (rt[0], rt[rt.len() - 1]);
    if hr {
        let mut p = AutoParams::default();
        p.pick.rel_prominence *= rel;
        auto_integrate(rt, y, x0, x1, p).iter().map(|k| (k.lo, k.hi, k.base_lo, k.base_hi, k.area)).collect()
    } else {
        lr_auto_integrate(rt, y, x0, x1, LrAutoParams::default()).peaks.iter().map(|k| (k.lo, k.hi, k.base_lo, k.base_hi, k.area)).collect()
    }
}

/// The highest peak within `expected ± half` minutes, with the limits, the baseline and the area of the chromatogram. At high resolution a peak that a
/// taller one elsewhere in the run hides is looked for again with a prominence relative to its own height. Where no peak has its limits (few scans, a
/// signal near the noise) the whole window is measured above the line between its ends. `None` for fewer than 3 scans in the window or no signal.
pub fn peak_near(rt: &[f64], y: &[f64], expected: f64, half: f64, hr: bool) -> Option<Peak> {
    let n = rt.len().min(y.len());
    let (rt, y) = (&rt[..n], &y[..n]);
    let inside = |t: f64| t >= expected - half && t <= expected + half;
    let first = rt.iter().position(|&t| inside(t))?;
    let last = rt.iter().rposition(|&t| inside(t))?;
    if last - first < 2 || !y[first..=last].iter().any(|&v| v > 0.0) {
        return None;
    }
    // the highest point that is a summit: on the flank of a peak outside the window the trace goes on rising past the end
    let summit = |i: &usize| y[*i] > 0.0 && y[i.saturating_sub(2)..=(i + 2).min(n - 1)].iter().all(|v| *v <= y[*i]);
    let top = (first..=last).filter(summit).reduce(|m, i| if y[i] > y[m] { i } else { m });
    let highest = y.iter().copied().fold(0.0, f64::max);
    let above = |lo: usize, hi: usize, ya: f64, yb: f64| integrate(rt, y, lo, hi, |t| ya + (yb - ya) * (t - rt[lo]) / (rt[hi] - rt[lo]));
    let own = |top: usize, rel: f64| {
        let (lo, hi, ya, yb, area) = peaks_of(rt, y, hr, rel).into_iter().find(|k| k.0 < top && top < k.1 && k.4 > 0.0)?;
        let m = above(lo, hi, ya, yb);
        (inside(rt[m.apex]) && m.height > 0.0)
            .then(|| Peak { apex: rt[m.apex], area: area * 60.0, height: m.height, i0: lo, i1: hi, line: [rt[lo], ya, rt[hi], yb], own_limits: true })
    };
    top.and_then(|t| own(t, 1.0).or_else(|| if hr { own(t, y[t] / highest) } else { None })).or_else(|| {
        let line = edges_measure(rt, y, rt[first], rt[last])?.line;
        let m = above(first, last, line[1], line[3]);
        // only the part above the line: noise that swings around it would cancel out, and a blank with a weak signal would read as empty
        (m.height > 0.0).then(|| Peak { apex: rt[m.apex], area: (m.area + m.below) * 60.0, height: m.height, i0: first, i1: last, line, own_limits: false })
    })
}

/// `cv_percent`: relative standard deviation (n − 1) in percent; `None` for fewer than two values or a zero mean.
pub fn cv_percent(values: &[f64]) -> Option<f64> {
    if values.len() < 2 {
        return None;
    }
    let mean = psum(values) / values.len() as f64;
    if mean == 0.0 {
        return None;
    }
    let sq: Vec<f64> = values.iter().map(|x| (x - mean) * (x - mean)).collect();
    Some((psum(&sq) / (values.len() - 1) as f64).sqrt() / mean.abs() * 100.0)
}

/// `slope`: least-squares slope per position of the series (`None` below three defined values).
pub fn slope(values: &[Option<f64>]) -> Option<f64> {
    let pts: Vec<(f64, f64)> = values.iter().enumerate().filter_map(|(i, v)| v.map(|v| (i as f64, v))).collect();
    if pts.len() < 3 {
        return None;
    }
    let n = pts.len() as f64;
    let (mx, my) = (pts.iter().map(|p| p.0).sum::<f64>() / n, pts.iter().map(|p| p.1).sum::<f64>() / n);
    let sxy: f64 = pts.iter().map(|p| (p.0 - mx) * (p.1 - my)).sum();
    let sxx: f64 = pts.iter().map(|p| (p.0 - mx) * (p.0 - mx)).sum();
    Some(sxy / sxx)
}

/// `np.median` of a non-empty list.
fn median(v: &[f64]) -> f64 {
    let mut s = v.to_vec();
    crate::sortc::by(&mut s, |a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let n = s.len();
    if n % 2 == 1 { s[n / 2] } else { (s[n / 2 - 1] + s[n / 2]) / 2.0 }
}

/// What is measured in one file.
pub struct Row {
    pub k: u32,
    pub rt: f64,
    pub area: f64,
    pub height: f64,
    pub mz_obs: Option<f64>,
    pub dppm: Option<f64>,
    /// The baseline under the area and whether its ends are the limits of the peak (`Peak`).
    pub line: [f64; 4],
    pub own_limits: bool,
    /// The polarity of the scans it was read in, when the file switches and the question names none.
    pub pol: Option<i8>,
}

fn live(role: &str) -> bool {
    role != "blank" && role != "dark"
}

fn row_value(r: &Row, expected: f64, med: Option<f64>) -> Value {
    let row = Obj::new().i("k", r.k as i64).n("rt", r.rt).n("area", r.area).n("height", r.height).put("mz_obs", opt(r.mz_obs)).put("dppm", opt(r.dppm))
        .n("drt", r.rt - expected).put("rel", opt(med.map(|m| r.area / m)))
        .put("limits", text(if r.own_limits { "peak" } else { "window" })).put("line", Value::Arr(r.line.iter().map(|&v| num(v)).collect()));
    match r.pol {
        Some(p) => row.put("polarity", text(sign(p))).done(),
        None => row.done(),
    }
}

/// `summarize` (+ the `mass_accuracy` of the rows). Without the limits of a peak the RT and the m/z of a row are those of the highest noise: the RT
/// drift and the mass accuracy leave it out.
fn summary(rows: &[Option<Row>], roles: &[String], expected: f64) -> Obj {
    let refs: Vec<f64> = rows.iter().zip(roles).filter_map(|(r, ro)| r.as_ref().filter(|r| live(ro) && r.area != 0.0).map(|r| r.area)).collect();
    let med = if refs.is_empty() { None } else { Some(median(&refs)).filter(|m| *m != 0.0) };
    let area_of = |want: &dyn Fn(&str) -> bool| -> Vec<f64> { rows.iter().zip(roles).filter_map(|(r, ro)| r.as_ref().filter(|_| want(ro)).map(|r| r.area)).collect() };
    let errs: Vec<f64> = rows.iter().flatten().filter(|r| r.own_limits).filter_map(|r| r.dppm).collect();
    let accuracy = if errs.is_empty() {
        Value::Null
    } else {
        Obj::new().n("mean", psum(&errs) / errs.len() as f64).n("max_abs", errs.iter().fold(0.0, |m: f64, e| m.max(e.abs()))).i("n", errs.len() as i64).done()
    };
    let series = |f: &dyn Fn(&Row) -> Option<f64>| -> Vec<Option<f64>> { rows.iter().map(|r| r.as_ref().and_then(f)).collect() };
    Obj::new().put("rows", Value::Arr(rows.iter().map(|r| r.as_ref().map_or(Value::Null, |r| row_value(r, expected, med))).collect()))
        .put("median_area", opt(if refs.is_empty() { None } else { Some(median(&refs)) }))
        .put("rt_drift_per_file", opt(slope(&series(&|r| r.own_limits.then_some(r.rt))))).put("area_drift_per_file", opt(slope(&series(&|r| Some(r.area)))))
        .put("cv_area", opt(cv_percent(&area_of(&live)))).put("cv_area_qc", opt(cv_percent(&area_of(&|ro| ro == "qc"))))
        .put("mass_accuracy", accuracy)
}

/// `sample_blank_ratios`: for every file that is not a blank, area / mean area of the blanks (the area of a file without the ion is 0). No row for a
/// file without the ion when the blanks have none either: 0 over 0 is no ratio.
fn ratios(rows: &[Option<Row>], roles: &[String], threshold: f64) -> Value {
    let area = |r: &Option<Row>| r.as_ref().map_or(0.0, |r| r.area);
    let bl: Vec<f64> = rows.iter().zip(roles).filter(|(_, ro)| *ro == "blank").map(|(r, _)| area(r)).collect();
    let reference = if bl.is_empty() { None } else { Some(psum(&bl) / bl.len() as f64) };
    let out = rows.iter().zip(roles).map(|(r, ro)| match reference {
        Some(b) if ro != "blank" && (b != 0.0 || area(r) != 0.0) => {
            let ratio = if b == 0.0 { f64::INFINITY } else { area(r) / b };
            Obj::new().put("ratio", num(ratio)).b("absent_in_blank", ratio.is_infinite()).b("at_least", ratio >= threshold).done()
        }
        _ => Value::Null,
    });
    Obj::new().put("blank_area", opt(reference)).n("threshold", threshold).put("rows", Value::Arr(out.collect())).done()
}

/// A request of `api/qaqc`.
pub struct Plan {
    pub ks: Vec<u32>,
    roles: Vec<String>,
    mz: f64,
    rt: f64,
    win: f64,
    tol: f64,
    unit: String,
    level: u8,
    thr: f64,
    ratio: bool,
}

fn number(q: &Query, k: &str, d: Option<f64>) -> Option<f64> {
    match (q.get(k), d) {
        (Some(v), _) => v.parse().ok(),
        (None, d) => d,
    }
}

/// The plan of the request; `None` = Python's; `Some(Err)` = the JSON of the user's error (one role per file is needed).
pub fn plan(q: &Query) -> Option<std::result::Result<Plan, String>> {
    let ks = q.get("k")?.split(',').filter(|x| !x.is_empty()).map(|x| x.parse().ok()).collect::<Option<Vec<u32>>>()?;
    let roles: Vec<String> = q.get("roles").unwrap_or("").split(',').map(String::from).collect();
    let (mz, rt) = (number(q, "mz", None)?, number(q, "rt", None)?);
    let (win, tol, thr) = (number(q, "win", Some(0.5))?, number(q, "tol", Some(0.5))?, number(q, "thr", Some(3.0))?);
    let level: u8 = q.get("level").map_or(Some(1), |v| v.parse().ok())?;
    if ks.len() != roles.len() {
        let e = Obj::new().put("error", text("one role per file is needed")).put("error_key", text("err.qaqc.roles")).put("params", Obj::new().done()).done();
        return Some(Err(write(&e)));
    }
    Some(Ok(Plan { ks, roles, mz, rt, win, tol, unit: q.get("unit").unwrap_or("da").to_string(), level, thr, ratio: q.get("ratio") == Some("1") }))
}

impl Plan {
    /// The measures of one file (`None` outer = no index scans: Python's; `None` inner = the ion is not found).
    pub fn measure<R: ReadAt>(&self, k: u32, r: &mut Routes<R>) -> Result<Option<Option<Row>>> {
        if !r.has_scans() {
            return Ok(None);
        }
        let tol = if self.unit == "da" { self.tol } else { self.mz * self.tol * 1e-6 };
        match r.polarity_of(self.mz, tol, self.level, (self.rt - self.win, self.rt + self.win))? {
            None => self.measure_typed(k, r, tol),
            Some(p) => {
                let row = r.in_polarity(p, |r| self.measure_typed(k, r, tol))?;
                Ok(row.map(|r| r.map(|r| Row { pol: Some(p), ..r })))
            }
        }
    }

    fn measure_typed<R: ReadAt>(&self, k: u32, r: &mut Routes<R>, tol: f64) -> Result<Option<Option<Row>>> {
        let keep = r.type_at(self.mz, tol, self.level)?;
        // the trace and its peaks are read in the same scans, so the places of one are those of the other
        r.in_type(self.level, keep, |r| self.measure_in(k, r, tol))
    }

    fn measure_in<R: ReadAt>(&self, k: u32, r: &mut Routes<R>, tol: f64) -> Result<Option<Option<Row>>> {
        let Some(si) = r.idx.trace_cycles(self.level, r.pol) else { return Ok(Some(None)) };
        let (rt, y) = r.xic_raw(self.mz, tol, self.level)?;
        // the digits of the trace the page draws and `trace xic` writes: the same points give the same limits and the same area
        let (rt, y): (Vec<f64>, Vec<f64>) = (rt.iter().map(|&t| round(t, 4)).collect(), crate::smallint::rounded(&y));
        let Some(pk) = peak_near(&rt, &y, self.rt, self.win, self.unit != "da") else { return Ok(Some(None)) };
        let (a, b) = (r.idx.search(si, self.mz - tol, false)?, r.idx.search(si, self.mz + tol, true)?);
        let (mut weighted, mut weights) = (Vec::new(), Vec::new());
        r.idx.each_peak(si, a, b.max(a), |p, mz, inten| {
            if p >= pk.i0 && p <= pk.i1 {
                weighted.push(mz * inten);
                weights.push(inten);
            }
        })?;
        let total = psum(&weights);
        let mz_obs = if total > 0.0 { Some(psum(&weighted) / total) } else { None };
        let dppm = mz_obs.filter(|_| self.unit != "da").map(|mo| round((mo - self.mz) / self.mz * 1e6, 3));
        Ok(Some(Some(Row { k, rt: round(pk.apex, 4), area: pk.area, height: pk.height, mz_obs: mz_obs.map(|m| round(m, 5)), dppm, line: pk.line, own_limits: pk.own_limits, pol: None })))
    }

    /// The JSON of the answer from the rows of the files in the order of the request.
    pub fn finish(&self, rows: &[Option<Row>]) -> String {
        let mut o = summary(rows, &self.roles, self.rt);
        if self.ratio {
            o.set("ratio", ratios(rows, &self.roles, self.thr));
        }
        o.set("mz", num(self.mz));
        o.set("rt", num(self.rt));
        o.set("win", num(self.win));
        o.set("tol", num(self.tol));
        o.set("unit", text(&self.unit));
        o.set("level", int(self.level as i64));
        write(&o.done())
    }
}
