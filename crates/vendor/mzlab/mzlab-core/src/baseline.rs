//! The baseline of a peak integration: `edges` (the straight line each engine draws between the boundaries, the default: the background under a peak is no
//! part of it), `zero` (y = 0, the choice of the user) or `line` (a line the user sets: a level or two points, which may cut through the peak). The area against `zero` or `line` is
//! the signed trapezoid integral of the trace minus the line; the part of the trace under the line is reported apart (`below`), never dropped.
//! A `line` never runs under the floor of its trace (`floor`): 0 for counts, the lowest point of a trace that goes below zero (an absorbance that drifts under
//! its own zero). It is held there wherever it would go lower (`at`), and the area it would have counted is reported apart (`clamped`, only when it applies).
//! One function for the Data view (`peak_area` of mzlab-wasm, `mzlab-cli peak area`), `peak auto`, `chrom.transitions@3` and the SIM table.

use crate::peakq_lr::near_idx;

/// What the area of a peak is measured from.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Baseline {
    /// The engine's own straight line between the two boundaries (unchanged numbers).
    Edges,
    /// y = 0: the absolute area under the trace between the boundaries.
    Zero,
    /// The line through (t0, y0) and (t1, y1), times in min; t0 = t1 is the level y0.
    Line { t0: f64, y0: f64, t1: f64, y1: f64 },
}

/// The parameter names, the same in `--set`, the flow steps and the page.
pub const MODES: [&str; 3] = ["edges", "zero", "line"];

/// The mode of an integration that names none: the line between the edges (the background under the peak is left out).
pub const DEFAULT: Baseline = Baseline::Edges;

/// The lowest level a line may have on the trace `y`: 0, or its lowest point when it goes below zero (a UV trace whose baseline drifts under its zero has
/// its peaks there too; ions are never counted under zero, so their floor is 0).
pub fn floor(y: &[f64]) -> f64 {
    y.iter().copied().fold(0.0, f64::min)
}

impl Baseline {
    /// The mode's name (`MODES`).
    pub fn name(&self) -> &'static str {
        match self {
            Baseline::Edges => "edges",
            Baseline::Zero => "zero",
            Baseline::Line { .. } => "line",
        }
    }

    /// The baseline at time `t`; `None` for `Edges`, which each engine draws itself. A `line` is held at `floor` (`floor` of the trace) wherever it would go
    /// below it (between its two points, past them and for a level alike): the area never counts anything under it. `line_at` is the line itself.
    pub fn at(&self, t: f64, floor: f64) -> Option<f64> {
        let v = self.line_at(t)?;
        Some(if matches!(self, Baseline::Line { .. }) {
            v.max(floor)
        } else {
            v
        })
    }

    /// The time where a `line` meets `floor`, the corner of `at` between two points of the trace (`integrate_held`); `None` for a level, `zero` and `edges`.
    pub fn corner(&self, floor: f64) -> Option<f64> {
        match *self {
            Baseline::Line { t0, y0, t1, y1 } if t1 != t0 && y1 != y0 => {
                Some(t0 - (y0 - floor) * (t1 - t0) / (y1 - y0))
            }
            _ => None,
        }
    }

    /// The straight line itself at `t`, extended without limit (what `at` holds at the floor).
    pub fn line_at(&self, t: f64) -> Option<f64> {
        match *self {
            Baseline::Edges => None,
            Baseline::Zero => Some(0.0),
            Baseline::Line { t0, y0, t1, y1 } if t1 != t0 => {
                Some(y0 + (y1 - y0) * (t - t0) / (t1 - t0))
            }
            Baseline::Line { y0, .. } => Some(y0),
        }
    }

    /// From the parameters `baseline` (a name of `MODES`, absent = `DEFAULT`) and `base_t0`, `base_y0`, `base_t1`, `base_y1` of a `line`
    /// (`base_y0` is required; `base_y1` absent = `base_y0`, the times absent = 0, so a level needs only `base_y0`).
    pub fn from_params(
        mode: Option<&str>,
        num: impl Fn(&str) -> Option<f64>,
    ) -> Result<Baseline, String> {
        match mode.unwrap_or(DEFAULT.name()) {
            "edges" => Ok(Baseline::Edges),
            "zero" => Ok(Baseline::Zero),
            "line" => {
                let y0 = num("base_y0").ok_or("baseline=line needs base_y0")?;
                let (t0, t1) = (num("base_t0").unwrap_or(0.0), num("base_t1").unwrap_or(0.0));
                let y1 = num("base_y1").unwrap_or(y0);
                if ![t0, y0, t1, y1].iter().all(|v| v.is_finite()) {
                    return Err("the baseline line needs finite numbers".into());
                }
                Ok(Baseline::Line { t0, y0, t1, y1 })
            }
            o => Err(format!(
                "unknown baseline {o} (one of {})",
                MODES.join(", ")
            )),
        }
    }
}

/// The integral of a trace against a line, in the units of y times those of the times (counts x min for times in min).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Integral {
    /// Signed: the part of the trace above the line minus the part under it.
    pub area: f64,
    /// The part under the line, as a positive number (0 when the trace never goes under it).
    pub below: f64,
    /// The highest point above the line (negative when the whole stretch is under it).
    pub height: f64,
    /// Index of that point (the first one on a tie).
    pub apex: usize,
}

/// The integral of `y - line(rt)` over the points `lo..=hi`: trapezoids, a segment that crosses the line split exactly where it crosses it.
pub fn integrate(
    rt: &[f64],
    y: &[f64],
    lo: usize,
    hi: usize,
    line: impl Fn(f64) -> f64,
) -> Integral {
    integrate_held(rt, y, lo, hi, line, None)
}

/// The signed area and the part under the line of one segment of width `w`, from `d0` to `d1` above the line.
#[inline(never)]
fn segment(d0: f64, d1: f64, w: f64) -> (f64, f64) {
    let below = if d0 <= 0.0 && d1 <= 0.0 {
        -(d0 + d1) / 2.0 * w
    } else if d0 < 0.0 {
        -d0 * (d0 / (d0 - d1)) * w / 2.0
    } else if d1 < 0.0 {
        -d1 * (d1 / (d1 - d0)) * w / 2.0
    } else {
        0.0
    };
    ((d0 + d1) / 2.0 * w, below)
}

/// `integrate` against a line with a corner at the time `corner` (`Baseline::corner`): the segment that holds the corner is split there, since a
/// trapezoid between its two ends would count a line that is already at its floor.
pub fn integrate_held(
    rt: &[f64],
    y: &[f64],
    lo: usize,
    hi: usize,
    line: impl Fn(f64) -> f64,
    corner: Option<f64>,
) -> Integral {
    let n = rt.len().min(y.len());
    let hi = hi.min(n.saturating_sub(1));
    if n == 0 || lo > hi {
        return Integral {
            area: 0.0,
            below: 0.0,
            height: 0.0,
            apex: lo.min(n.saturating_sub(1)),
        };
    }
    let d = |j: usize| y[j] - line(rt[j]);
    let (mut area, mut below, mut height, mut apex) = (0.0, 0.0, d(lo), lo);
    for j in lo + 1..=hi {
        let (d0, d1, w) = (d(j - 1), d(j), rt[j] - rt[j - 1]);
        let mut add = |(a, b): (f64, f64)| {
            area += a;
            below += b;
        };
        match corner.filter(|&c| rt[j - 1] < c && c < rt[j]) {
            Some(c) => {
                let (w0, w1) = (c - rt[j - 1], rt[j] - c);
                let dc = y[j - 1] + (y[j] - y[j - 1]) * (w0 / w) - line(c);
                add(segment(d0, dc, w0));
                add(segment(dc, d1, w1));
            }
            None => add(segment(d0, d1, w)),
        }
        if d1 > height {
            height = d1;
            apex = j;
        }
    }
    Integral {
        area,
        below,
        height,
        apex,
    }
}

/// The measure of the Data view between the times `a` and `b` (each taken to the nearest point, as the page draws the boundaries) against
/// `zero` or a `line`: `[area, below (counts x s), height, apex RT (min)]`; `None` for `Edges` (the page's own line) or an empty trace.
pub fn peak_area(rt: &[f64], y: &[f64], a: f64, b: f64, base: Baseline) -> Option<[f64; 4]> {
    let n = rt.len().min(y.len());
    base.line_at(0.0)?;
    if n == 0 {
        return None;
    }
    let (rt, y) = (&rt[..n], &y[..n]);
    // A nonfinite time can move the nearest index and hide the bad sample,
    // leaving a plausible zero even when the requested interval is invalid.
    if !a.is_finite() || !b.is_finite() || !rt.iter().chain(y).all(|v| v.is_finite()) {
        return None;
    }
    let (lo, hi) = (near_idx(rt, a.min(b)), near_idx(rt, a.max(b)));
    let z = floor(y);
    let line = |t| base.at(t, z).unwrap_or(0.0);
    let r = integrate_held(rt, y, lo, hi, line, base.corner(z));
    Some([r.area * 60.0, r.below * 60.0, r.height, rt[r.apex]])
}

/// What holding a `line` at `floor` took out of the area between the times `a` and `b` (counts x s, same samples and corner as `peak_area`):
/// 0 for `zero`, `edges` and a line that stays at or above it there, so the page and the CLI add it to the JSON only when it is above 0.
pub fn clamped_removed(rt: &[f64], a: f64, b: f64, base: Baseline, floor: f64) -> f64 {
    let n = rt.len();
    if n == 0 || !matches!(base, Baseline::Line { .. }) {
        return 0.0;
    }
    let (lo, hi) = (near_idx(rt, a.min(b)), near_idx(rt, a.max(b)));
    let d = |j: usize| base.at(rt[j], floor).unwrap_or(0.0) - base.line_at(rt[j]).unwrap_or(0.0);
    let cut: f64 = (lo + 1..=hi.min(n - 1))
        .map(|j| {
            // the part cut off is 0 at the corner: the segment that holds it counts only the triangle on the side below the floor
            let w = match base.corner(floor).filter(|&c| rt[j - 1] < c && c < rt[j]) {
                Some(c) if d(j) > 0.0 => rt[j] - c,
                Some(c) => c - rt[j - 1],
                None => rt[j] - rt[j - 1],
            };
            (d(j - 1) + d(j)) / 2.0 * w
        })
        .sum();
    cut * 60.0
}

/// `peak_area` as the JSON the page and `mzlab-cli peak area` both print: `{"baseline","area","below","height","rt"[,"clamped"]}` (counts x s, counts, min;
/// `clamped` = what `clamped_removed` took out, present only when above 0).
pub fn peak_area_json(rt: &[f64], y: &[f64], a: f64, b: f64, base: Baseline) -> Option<String> {
    let [area, below, height, at] = peak_area(rt, y, a, b, base)?;
    // NaN or infinity is no JSON number: the measure is unavailable, never a made-up value
    if ![area, below, height, at].iter().all(|v| v.is_finite()) {
        return None;
    }
    let n = rt.len().min(y.len());
    let cut = clamped_removed(&rt[..n], a, b, base, floor(&y[..n]));
    // The removed baseline can overflow even when the measured area is finite.
    if !cut.is_finite() {
        return None;
    }
    let clamped = if cut > 0.0 {
        format!(",\"clamped\":{cut}")
    } else {
        String::new()
    };
    Some(format!(
        "{{\"baseline\":\"{}\",\"area\":{area},\"below\":{below},\"height\":{height},\"rt\":{at}{clamped}}}",
        base.name()
    ))
}

#[cfg(test)]
#[path = "baseline_test.rs"]
mod tests;
