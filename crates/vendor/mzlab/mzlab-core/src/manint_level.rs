//! The `line` of a window applied to another sample (`follow`). Its levels are counts of the trace it was drawn on: taken as they are, a sample with less
//! background is measured under its own signal (a negative area) and one with more has its background counted as peak. Each end is placed again on the
//! trace it is applied to: as far below the signal there as on the source, in share of the height of the peak.

use super::edges::edge3;
use super::{baseline_of, channel_of, Baseline, Item, Result, Sample, Trace, Value};
use crate::peakq_lr::near_idx;

/// The highest point of the window `a..b`.
fn top(tr: &Trace, a: f64, b: f64) -> f64 {
    tr.y[near_idx(&tr.t, a)..=near_idx(&tr.t, b)]
        .iter()
        .copied()
        .fold(f64::NEG_INFINITY, f64::max)
}

/// The level at one end of the applied window. On the source the signal at that end (`end`) stands above the line (`level`) by a share of the peak: about
/// 0 at a foot, more in a valley. The same share of the peak of the target is left under its own signal (`dst_end`), so a trace that is the source times
/// a factor plus a background gets exactly its background. Never above the signal, never under zero.
fn placed((level, end, apex): (f64, f64, f64), (dst_end, dst_apex): (f64, f64)) -> f64 {
    let share = (end - level) / (apex - level);
    let share = if share > 0.0 && share < 1.0 {
        share
    } else {
        0.0
    };
    ((dst_end - share * dst_apex) / (1.0 - share))
        .min(dst_end)
        .max(0.0)
}

/// The baseline of the item `it` of the window `w`: the one drawn on the sample of the window, a `line` placed again on any other sample. Where the peak
/// of the source was not found inside the window (`no_peak`, `too_far`) both ends sit on the signal.
pub(super) fn baseline_on(w: &Value, it: &Item, samples: &[Sample]) -> Result<Baseline> {
    let base = baseline_of(w, it.shift)?;
    let (file, src, a, b) = channel_of(w, samples)?;
    let drawn = baseline_of(w, 0.0)?;
    let dst = &samples[it.file].1[it.tr];
    let (Baseline::Line { .. }, false) = (base, file == it.file || dst.t.is_empty()) else {
        return Ok(base);
    };
    let found = matches!(it.origin, "applied" | "shifted");
    let (apex, dst_apex) = (top(src, a, b), top(dst, it.a, it.b));
    // the level of one end with the time of the point it stands on, as the line of `edges` has it
    let at = |t: f64, dt: f64| {
        let end = edge3(&src.y, near_idx(&src.t, t));
        let level = match drawn.line_at(t) {
            Some(l) if found => l,
            _ => end,
        };
        let i = near_idx(&dst.t, dt);
        let y = placed((level, end, apex), (edge3(&dst.y, i), dst_apex));
        (dst.t[i], y)
    };
    let ((t0, y0), (t1, y1)) = (at(a, it.a), at(b, it.b));
    Ok(Baseline::Line { t0, y0, t1, y1 })
}

#[cfg(test)]
#[path = "manint_level_tests.rs"]
mod tests;
