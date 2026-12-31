//! One click on a high-resolution trace: every peak of the stretch from `auto_integrate`, each with its evidence (points, area, height, noise, S/N)
//! and the verdict of the same guard as the low-resolution click (`peakq_click::ClickGuard`: reasons `points`, `area`, `sn`; `force` keeps them).
//! Used by `hr_click` of mzlab-wasm (`autoAll` of the page) and `mzlab-cli peak auto --set click=1`; one JSON text for both.

use crate::json::Out;
use crate::peakq_auto::{auto_integrate, AutoParams, AutoPeak};
use crate::peakq_click::ClickGuard;
use crate::peaks::noise_level;

/// What the guard S/N is, and why it is not the `sn` column of the manual-integration table (written in every answer, stable text).
pub const SN_DEFINITION: &str = "height over the peak's baseline line / noise sigma of the whole raw trace (MAD of the first differences); null with no measurable noise (a trace that is zero between peaks), then not checked; the sn column of peak table divides the same height by the noise of a zone the user picks and is empty without one";

/// One peak of the click: the engine's window and baseline ends, its evidence and why the guard refused it.
#[derive(Clone, Debug)]
pub struct HrPeak {
    pub peak: AutoPeak,
    pub t0: f64,
    pub t1: f64,
    pub apex: f64,
    pub points: usize,
    /// counts x s above the baseline line (the engine's area, the unit of the page and of `peak area`).
    pub area: f64,
    pub height: f64,
    pub noise: f64,
    /// `None` when the trace has no measurable noise (an HR XIC is often exactly zero between its peaks): nothing to divide by, so no `sn` check.
    pub sn: Option<f64>,
    pub refused: Vec<&'static str>,
    pub forced: bool,
}

impl HrPeak {
    /// The window is kept: nothing was refused, or the user forced it.
    pub fn ok(&self) -> bool {
        self.refused.is_empty() || self.forced
    }
}

/// Every peak of one click with the guard and the two page settings that found them.
#[derive(Clone, Debug)]
pub struct HrClick {
    pub peaks: Vec<HrPeak>,
    pub guard: ClickGuard,
    pub params: AutoParams,
}

impl HrClick {
    /// At least one window is kept.
    pub fn ok(&self) -> bool {
        self.peaks.iter().any(HrPeak::ok)
    }

    /// The one JSON text of site, app and CLI (keys never move).
    pub fn to_json(&self) -> String {
        let b = |v: bool| if v { "true" } else { "false" };
        let mut o = Out(String::new());
        o.raw("{\"ok\":").raw(b(self.ok())).raw(",\"peaks\":[");
        for (i, k) in self.peaks.iter().enumerate() {
            o.raw(if i > 0 { ",{" } else { "{" });
            o.raw("\"ok\":").raw(b(k.ok()));
            for (key, v) in [
                ("t0", k.t0),
                ("t1", k.t1),
                ("b0", k.peak.base_lo),
                ("b1", k.peak.base_hi),
                ("apex", k.apex),
            ] {
                o.raw(",\"").raw(key).raw("\":").num(v);
            }
            o.raw(",\"points\":").raw(&k.points.to_string());
            for (key, v) in [("area", k.area), ("height", k.height), ("noise", k.noise)] {
                o.raw(",\"").raw(key).raw("\":").num(v);
            }
            o.raw(",\"sn\":").opt(k.sn);
            o.raw(",\"refused\":[");
            for (j, r) in k.refused.iter().enumerate() {
                if j > 0 {
                    o.raw(",");
                }
                o.str(r);
            }
            o.raw("],\"forced\":").raw(b(k.forced)).raw("}");
        }
        let g = &self.guard;
        o.raw("],\"params\":{\"min_points\":")
            .raw(&g.min_points.to_string())
            .raw(",\"min_sn\":")
            .num(g.min_sn)
            .raw(",\"force\":")
            .raw(b(g.force))
            .raw(",\"hr_smooth\":")
            .raw(&self.params.pick.smooth.to_string())
            .raw(",\"hr_sn\":")
            .num(self.params.pick.snr)
            .raw("},\"definitions\":{\"sn\":")
            .str(SN_DEFINITION)
            .raw("}}");
        o.0
    }
}

/// Height over the baseline line and the time of that point, for the window `k`.
fn top(rt: &[f64], y: &[f64], k: &AutoPeak) -> (f64, f64) {
    let span = (rt[k.hi] - rt[k.lo]).max(1e-12);
    let (mut h, mut at) = (f64::NEG_INFINITY, rt[k.lo]);
    for j in k.lo..=k.hi {
        let line = k.base_lo + (k.base_hi - k.base_lo) * (rt[j] - rt[k.lo]) / span;
        if y[j] - line > h {
            (h, at) = (y[j] - line, rt[j]);
        }
    }
    (h.max(0.0), at)
}

/// The click on the stretch [x0, x1] of a high-resolution trace: every peak `auto_integrate` finds there, its evidence and the guard's verdict.
pub fn hr_click(rt: &[f64], y: &[f64], x0: f64, x1: f64, p: AutoParams, g: &ClickGuard) -> HrClick {
    let n = rt.len().min(y.len());
    let (rt, y) = (&rt[..n], &y[..n]);
    let noise = noise_level(y);
    let peaks = auto_integrate(rt, y, x0, x1, p)
        .into_iter()
        .map(|k| {
            let (height, apex) = top(rt, y, &k);
            let span = rt[k.hi] - rt[k.lo];
            let area = k.area * 60.0;
            let sn = (noise > 0.0).then(|| height / noise);
            let mut refused = Vec::new();
            let points = k.hi + 1 - k.lo;
            if points < g.min_points {
                refused.push("points");
            }
            if area <= noise * span * 60.0 {
                refused.push("area");
            }
            if sn.is_some_and(|v| v < g.min_sn) {
                refused.push("sn");
            }
            HrPeak {
                t0: rt[k.lo],
                t1: rt[k.hi],
                peak: k,
                apex,
                points,
                area,
                height,
                noise,
                sn,
                forced: g.force && !refused.is_empty(),
                refused,
            }
        })
        .collect();
    HrClick {
        peaks,
        guard: *g,
        params: p,
    }
}

#[cfg(test)]
#[path = "peakq_auto_click_tests.rs"]
mod tests;
