//! The line between the edges of a window, the one definition the Data view, `peak table` and `mzlab-cli peak area` share: the 3-point end means, the area and height against that line, the line itself (`EdgesMeasure`) and the line the parts of a split window share.

use super::*;

/// The end point of the line between the edges: the mean of the point and its two neighbours, below zero too where the trace is (an absorbance under its own
/// zero, a trace less its background): held at 0, the line would cut the foot of the peak off.
pub fn edge3(y: &[f64], i: usize) -> f64 {
    let (lo, hi) = (i.saturating_sub(1), (i + 1).min(y.len() - 1));
    y[lo..=hi].iter().sum::<f64>() / (hi - lo + 1) as f64
}

/// What an `edges` window measures: area (counts × s), height (counts), apex RT (min) and the line itself as `[t0, y0, t1, y1]` (min, counts).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EdgesMeasure {
    pub area: f64,
    pub height: f64,
    pub rt: f64,
    pub line: [f64; 4],
}

/// The measure of the window `a`..`b` against the line between its edges: trapezoids minus the line, area and height clipped at 0. `None` for an
/// empty trace.
pub fn edges_measure(t: &[f64], y: &[f64], a: f64, b: f64) -> Option<EdgesMeasure> {
    let n = t.len().min(y.len());
    if n == 0 {
        return None;
    }
    let (t, y) = (&t[..n], &y[..n]);
    let (lo, hi) = (near_idx(t, a.min(b)), near_idx(t, a.max(b)));
    let (ya, yb) = (edge3(y, lo), edge3(y, hi));
    let line = [t[lo], ya, t[hi], yb];
    if hi <= lo {
        return Some(EdgesMeasure {
            area: 0.0,
            height: 0.0,
            rt: t[lo],
            line,
        });
    }
    let mut ar = 0.0;
    for j in lo + 1..=hi {
        ar += (y[j] + y[j - 1]) / 2.0 * (t[j] - t[j - 1]) * 60.0;
    }
    let under = (ya + yb) / 2.0 * (t[hi] - t[lo]) * 60.0;
    let span = if t[hi] == t[lo] { 1.0 } else { t[hi] - t[lo] };
    // the apex is the highest point above the line, as for the other baselines: on a steep background the highest count is at an edge
    let above = |j: usize| y[j] - (ya + (yb - ya) * (t[j] - t[lo]) / span);
    let at = (lo..=hi).fold(lo, |m, j| if above(j) > above(m) { j } else { m });
    Some(EdgesMeasure {
        area: (ar - under).max(0.0),
        height: above(at).max(0.0),
        rt: t[at],
        line,
    })
}

/// `[area (counts × s), height, apex RT]` of `edges_measure`; an empty trace measures nothing (0, 0, 0).
pub(super) fn edges_area(t: &[f64], y: &[f64], a: f64, b: f64) -> [f64; 3] {
    edges_measure(t, y, a, b).map_or([0.0; 3], |m| [m.area, m.height, m.rt])
}

/// The JSON of `edges_measure`, the bytes the page gets from `QUALITA.peakArea` and `mzlab-cli peak area --baseline edges` prints:
/// `{"baseline":"edges","area","height","rt","line":[t0,y0,t1,y1]}`; there is no `below` (the area never counts what the line cuts off).
pub fn edges_json(t: &[f64], y: &[f64], a: f64, b: f64) -> Option<String> {
    let m = edges_measure(t, y, a, b)?;
    let [t0, y0, t1, y1] = m.line;
    Some(format!(
        "{{\"baseline\":\"edges\",\"area\":{},\"height\":{},\"rt\":{},\"line\":[{t0},{y0},{t1},{y1}]}}",
        m.area, m.height, m.rt
    ))
}

/// The line the parts of a split window share: `edges` as the line between the 3-point means of the edges, the others as they are.
pub(super) fn drop_line(base: Baseline, tr: &Trace, lo: usize, hi: usize) -> Baseline {
    match base {
        Baseline::Edges => Baseline::Line {
            t0: tr.t[lo],
            y0: edge3(&tr.y, lo),
            t1: tr.t[hi],
            y1: edge3(&tr.y, hi),
        },
        b => b,
    }
}
