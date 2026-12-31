//! Automatic background of a chromatogram: the steadiest flat window of the run. The page only draws what it returns and lets the user move the window.
use crate::signal::median;

/// Knobs of the automatic background. `Default` is what the page uses until the user changes something.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BackgroundParams {
    /// Window width as a fraction of the run (points), default 5 %.
    pub win_frac: f64,
    /// Smallest window in points, default 10.
    pub min_pts: usize,
    /// Weight of the MAD in the window score `median + k * MAD`, default 3.
    pub mad_k: f64,
}

impl Default for BackgroundParams {
    fn default() -> Self {
        Self {
            win_frac: 0.05,
            min_pts: 10,
            mad_k: 3.0,
        }
    }
}

fn mad(v: &[f64], med: f64) -> f64 {
    let dev: Vec<f64> = v.iter().map(|x| (x - med).abs()).collect();
    1.4826 * median(&dev)
}

/// The part of the trace where the signal lives: the leading and trailing runs of one exact value (a divert-to-waste valve, an empty
/// scan range) are cut when each is at least `min_pts` long. Returns `(start, end)` in points; the whole trace when nothing is cut.
fn live_range(y: &[f64], min_pts: usize) -> (usize, usize) {
    let n = y.len();
    let Some(&first) = y.first() else {
        return (0, 0);
    };
    let Some(&last) = y.last() else { return (0, 0) };
    let lead = y.iter().take_while(|&&v| v == first).count();
    let trail = y.iter().rev().take_while(|&&v| v == last).count();
    if lead == n {
        return (0, n);
    }
    let a = if lead >= min_pts { lead } else { 0 };
    let b = if trail >= min_pts { n - trail } else { n };
    (a, b)
}

/// The window of `w` points with the lowest `median + k * MAD`: low and steady, so a ramp or a peak scores badly.
/// The leading and trailing constant runs (valve to waste) are skipped, as their score is always 0; when what is left is shorter than the window, the whole trace is searched.
/// Returns `(start, end, median)`; `None` when the trace is shorter than the window.
pub fn flat_window(y: &[f64], p: &BackgroundParams) -> Option<(usize, usize, f64)> {
    let n = y.len();
    let w = ((n as f64 * p.win_frac).round() as usize).max(p.min_pts);
    if w > n || w == 0 {
        return None;
    }
    let (mut lo, mut hi) = live_range(y, p.min_pts);
    if hi - lo < w {
        (lo, hi) = (0, n);
    }
    let step = (w / 4).max(1);
    let mut best: Option<(f64, usize, f64)> = None;
    let mut s = lo;
    loop {
        let seg = y.get(s..s + w)?;
        let m = median(seg);
        let score = m + p.mad_k * mad(seg, m);
        if best.is_none_or(|b| score < b.0) {
            best = Some((score, s, m));
        }
        if s + w >= hi {
            break;
        }
        s = (s + step).min(hi - w);
    }
    best.map(|(_, s, m)| (s, s + w, m))
}
