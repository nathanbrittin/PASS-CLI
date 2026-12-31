//! The chromatographic candidates of a small XIC (the lens of the spectrum, the XIC under the 2D map): the CWT peaks of `peaks` that a
//! real elution supports. A candidate has S/N over the noise of the raw trace of at least `min_sn` above a local baseline, at least three
//! contiguous scans at half height (a lone electronic spike or a two-scan bump of single-ion noise has fewer), at least `min_points` points and no sampling gap inside it. Every
//! refused CWT peak is listed with its reason, so the page can show why a spike stays unfilled. Used by `page_kernels_text::trace_candidates`
//! (site `.wasm`, app `rpc` op `peaks`) and `mzlab-cli peak candidates`: one JSON text, `trace-candidates/1`.

use crate::json::Out;
use crate::peaks;
use crate::sortc;

/// Fewest contiguous scans at half height: one or two scans are noise, not an elution.
const MIN_SCANS: usize = 3;

/// The settings of the support check; every one is logged in the output.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CandParams {
    /// Smallest height over the local baseline, in noise sigmas of the raw trace (the click guard of the page, `PK.minSn`).
    pub min_sn: f64,
    /// Fewest points from one edge of the peak to the other (`PK.minPts`).
    pub min_points: usize,
    /// A step between two scans inside the peak longer than this many median steps of the trace is an acquisition gap.
    pub max_gap: f64,
}

impl Default for CandParams {
    fn default() -> Self {
        CandParams {
            min_sn: 3.0,
            min_points: 5,
            max_gap: 3.0,
        }
    }
}

impl CandParams {
    /// `[min_sn, min_points, max_gap]`; a missing or NaN number keeps its default.
    pub fn from_slice(p: &[f64]) -> CandParams {
        let d = CandParams::default();
        let at = |i: usize| p.get(i).copied().filter(|v| v.is_finite());
        CandParams {
            min_sn: at(0).map_or(d.min_sn, |v| v.max(0.0)),
            min_points: at(1).map_or(d.min_points, |v| v.clamp(1.0, 1_000_000.0) as usize),
            max_gap: at(2).filter(|v| *v > 1.0).unwrap_or(d.max_gap),
        }
    }
}

/// One supported peak: indices into the trace, the baseline line from `lo` to `hi`, height over that line, S/N, the contiguous scans at half
/// height around the apex (`scans`) and the points from edge to edge.
#[derive(Clone, Debug, PartialEq)]
pub struct Candidate {
    pub apex: usize,
    pub lo: usize,
    pub hi: usize,
    pub base: (f64, f64),
    pub height: f64,
    pub sn: Option<f64>,
    pub scans: usize,
    pub points: usize,
}

/// The answer: `state` "ok", or why nothing could be judged ("short": too few points, "signed": values below zero, as a difference trace,
/// "invalid": a value that is not a number).
#[derive(Clone, Debug, PartialEq)]
pub struct Candidates {
    pub state: &'static str,
    pub noise: f64,
    pub found: Vec<Candidate>,
    pub refused: Vec<(usize, &'static str)>,
    pub params: CandParams,
}

/// Mean of the raw points next to `i` (itself and one on each side inside the trace), never below zero: one end of the baseline.
fn end(y: &[f64], i: usize) -> f64 {
    let (a, b) = (i.saturating_sub(1), (i + 1).min(y.len() - 1));
    (y[a..=b].iter().sum::<f64>() / (b - a + 1) as f64).max(0.0)
}

/// Noise sigma of the raw trace: `peaks::noise_level` (1.4826 MAD of the first differences / sqrt 2). When most differences are exactly zero
/// (a counting trace of zeros and single ions, a flat stretch) the MAD is 0 and every two-scan bump would pass; the mean absolute deviation of
/// the differences (x 1.2533 for a normal law) then stands in. 0 only for a trace with no change at all.
fn noise_of(y: &[f64]) -> f64 {
    let n = peaks::noise_level(y);
    if n > 0.0 || y.len() < 4 {
        return n;
    }
    let mut d: Vec<f64> = y.windows(2).map(|w| w[1] - w[0]).collect();
    sortc::by(&mut d, |a, b| a.total_cmp(b));
    let med = d[d.len() / 2];
    let mad = d.iter().map(|v| (v - med).abs()).sum::<f64>() / d.len() as f64;
    1.2533 * mad / std::f64::consts::SQRT_2
}

/// The median step between scans (min).
fn median_step(rt: &[f64]) -> f64 {
    let mut d: Vec<f64> = rt.windows(2).map(|w| w[1] - w[0]).collect();
    sortc::by(&mut d, |a, b| a.total_cmp(b));
    d.get(d.len() / 2).copied().unwrap_or(0.0)
}

/// Judges one CWT peak `[lo, hi]`: the candidate, or the reason it is refused.
fn judge(
    rt: &[f64],
    y: &[f64],
    lo: usize,
    hi: usize,
    noise: f64,
    step: f64,
    p: &CandParams,
) -> Result<Candidate, (usize, &'static str)> {
    let mut apex = lo;
    for j in lo..=hi {
        if y[j] > y[apex] {
            apex = j;
        }
    }
    let (b0, b1) = (end(y, lo), end(y, hi));
    let span = (rt[hi] - rt[lo]).max(1e-12);
    let line = |j: usize| b0 + (b1 - b0) * (rt[j] - rt[lo]) / span;
    let height = y[apex] - line(apex);
    if height.is_nan() || height <= 0.0 {
        return Err((apex, "baseline"));
    }
    let sn = (noise > 0.0).then(|| height / noise);
    if sn.is_some_and(|v| v < p.min_sn) {
        return Err((apex, "sn"));
    }
    let half = |j: usize| y[j] - line(j) >= height / 2.0;
    let (mut l, mut r) = (apex, apex);
    while l > lo && half(l - 1) {
        l -= 1;
    }
    while r < hi && half(r + 1) {
        r += 1;
    }
    let scans = r - l + 1;
    if scans < MIN_SCANS {
        return Err((apex, "spike"));
    }
    let points = hi - lo + 1;
    if points < p.min_points {
        return Err((apex, "points"));
    }
    if step > 0.0
        && rt[lo..=hi]
            .windows(2)
            .any(|w| w[1] - w[0] > p.max_gap * step)
    {
        return Err((apex, "gap"));
    }
    Ok(Candidate {
        apex,
        lo,
        hi,
        base: (b0, b1),
        height,
        sn,
        scans,
        points,
    })
}

/// The candidates of the trace (rt in minutes, ascending), by RT. The detector is the CWT of `peaks` with its default settings, on the
/// whole trace: the answer does not change with the zoom of the plot.
pub fn candidates(rt: &[f64], y: &[f64], p: CandParams) -> Candidates {
    let n = rt.len().min(y.len());
    let (rt, y) = (&rt[..n], &y[..n]);
    let mut out = Candidates {
        state: "ok",
        noise: 0.0,
        found: Vec::new(),
        refused: Vec::new(),
        params: p,
    };
    if rt.iter().chain(y).any(|v| !v.is_finite()) {
        out.state = "invalid";
        return out;
    }
    if y.iter().any(|v| *v < 0.0) {
        out.state = "signed";
        return out;
    }
    if n < p.min_points.max(7) {
        out.state = "short";
        return out;
    }
    out.noise = noise_of(y);
    let step = median_step(rt);
    for pk in peaks::detect_peaks(rt, y, peaks::Params::default()) {
        match judge(rt, y, pk.lo, pk.hi, out.noise, step, &p) {
            Ok(c) if out.found.iter().any(|o| o.apex == c.apex) => {}
            Ok(c) => out.found.push(c),
            Err(e) => out.refused.push(e),
        }
    }
    crate::sortc::slice_by_key(&mut out.found, |c| c.apex);
    crate::sortc::slice_by_key(&mut out.refused, |e| e.0);
    out
}

impl Candidates {
    /// `trace-candidates/1`: times in min, heights in the units of the trace; `sn` null when the noise is zero (an exact flat baseline).
    pub fn to_json(&self, rt: &[f64]) -> String {
        let mut o = Out(String::new());
        o.raw("{\"schema\":\"trace-candidates/1\",\"method\":\"cwt\",\"state\":")
            .str(self.state)
            .raw(",\"noise\":")
            .num(self.noise);
        let p = &self.params;
        o.raw(",\"params\":{\"min_sn\":").num(p.min_sn);
        o.raw(",\"min_points\":").int(p.min_points as i64);
        o.raw(",\"max_gap\":")
            .num(p.max_gap)
            .raw("},\"candidates\":[");
        for (k, c) in self.found.iter().enumerate() {
            o.raw(if k > 0 { ",{" } else { "{" });
            o.raw("\"apex\":")
                .num(rt[c.apex])
                .raw(",\"from\":")
                .num(rt[c.lo]);
            o.raw(",\"to\":").num(rt[c.hi]).raw(",\"i\":[");
            o.int(c.apex as i64)
                .raw(",")
                .int(c.lo as i64)
                .raw(",")
                .int(c.hi as i64);
            o.raw("],\"base\":[").num(c.base.0).raw(",").num(c.base.1);
            o.raw("],\"height\":")
                .num(c.height)
                .raw(",\"sn\":")
                .opt(c.sn);
            o.raw(",\"scans\":").int(c.scans as i64);
            o.raw(",\"points\":").int(c.points as i64).raw("}");
        }
        o.raw("],\"refused\":[");
        for (k, (i, why)) in self.refused.iter().enumerate() {
            o.raw(if k > 0 { ",{" } else { "{" });
            o.raw("\"apex\":")
                .num(rt[*i])
                .raw(",\"reason\":")
                .str(why)
                .raw("}");
        }
        o.raw("]}");
        o.0
    }
}

#[cfg(test)]
#[path = "candidates_tests.rs"]
mod tests;
