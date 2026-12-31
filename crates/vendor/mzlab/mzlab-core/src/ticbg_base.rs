//! The rolling baseline of `ticbg`: medians of blocks of scans, a running median of blocks, linear between block centres, and once more
//! without the peaks. A run has one baseline per background ion, each made of hundreds of small medians: `Work` keeps their buffers
//! between ions, so the baselines of a run allocate once.
use crate::signal::median_in;
use crate::ticbg::Params;

/// The buffers of the baselines of a run, reused from one ion to the next.
#[derive(Default)]
pub(crate) struct Work {
    /// Scratch of every median (`median_in`), also free for the caller between baselines.
    pub(crate) med: Vec<f64>,
    /// The baseline of the ion in hand (the caller's output buffer).
    pub(crate) out: Vec<f64>,
    meds: Vec<Option<f64>>,
    all: Vec<f64>,
    base: Vec<f64>,
    first: Vec<f64>,
    r: Vec<f64>,
    peak: Vec<bool>,
}

/// Baseline of one ion trace: medians of blocks of `block` scans, a running median of `window` blocks, linear between block centres;
/// then once more without the points above it by more than 3 robust sigma (the peaks), as sigma clipping does.
#[inline(never)]
pub fn rolling_baseline(x: &[f64], p: &Params) -> Vec<f64> {
    let mut out = Vec::new();
    rolling_into(x, p, &mut Work::default(), &mut out);
    out
}

/// `rolling_baseline` into `out`, with the buffers of `w`.
#[inline(never)]
pub(crate) fn rolling_into(x: &[f64], p: &Params, w: &mut Work, out: &mut Vec<f64>) {
    out.clear();
    let n = x.len();
    if n == 0 {
        return;
    }
    let m = ((n as f64 * p.block).round() as usize).max(3).min(n);
    let h = p.window.max(1) / 2;
    let mut first = std::mem::take(&mut w.first);
    block_into(x, None, m, h, w, &mut first);
    w.r.clear();
    w.r.extend(x.iter().zip(&first).map(|(a, b)| a - b));
    w.first = first;
    let rm = median_in(w.r.iter().copied(), &mut w.med);
    for v in &mut w.med {
        *v = (*v - rm).abs();
    }
    let sigma = 1.4826 * median_slice(&mut w.med);
    let mut peak = std::mem::take(&mut w.peak);
    peak.clear();
    peak.extend(w.r.iter().map(|v| *v - rm > 3.0 * sigma && *v > 0.0));
    block_into(x, Some(&peak), m, h, w, out);
    w.peak = peak;
}

/// Exact same median semantics as `median_in` on an already-filled scratch slice.
pub(crate) fn median_slice(scratch: &mut [f64]) -> f64 {
    if scratch.is_empty() {
        return 0.0;
    }
    crate::sortc::select_median(scratch).unwrap_or_else(|| crate::signal::median(scratch))
}

fn block_into(
    x: &[f64],
    masked: Option<&[bool]>,
    m: usize,
    h: usize,
    w: &mut Work,
    out: &mut Vec<f64>,
) {
    let n = x.len();
    let blocks = n.div_ceil(m);
    w.meds.clear();
    for k in 0..blocks {
        let vals = (k * m..((k + 1) * m).min(n))
            .filter(|&j| !masked.is_some_and(|ms| ms[j]))
            .map(|j| x[j]);
        let med = median_in(vals, &mut w.med);
        // a block with every point masked has no median
        w.meds.push((!w.med.is_empty()).then_some(med));
    }
    w.all.clear();
    w.all.extend(w.meds.iter().flatten().copied());
    w.base.clear();
    for k in 0..blocks {
        let near = &w.meds[k.saturating_sub(h)..(k + h + 1).min(blocks)];
        let mut b = median_in(near.iter().flatten().copied(), &mut w.med);
        if w.med.is_empty() {
            b = median_in(w.all.iter().copied(), &mut w.med);
        }
        w.base.push(b);
    }
    let base = &w.base;
    let centre = |k: usize| (k * m) as f64 + ((m.min(n - k * m)) as f64 - 1.0) / 2.0;
    out.clear();
    out.reserve(n);
    let mut k = 0;
    for j in 0..n {
        let t = j as f64;
        while k + 1 < base.len() && centre(k + 1) <= t {
            k += 1;
        }
        let v = if k + 1 >= base.len() || t <= centre(k) {
            base[k]
        } else {
            let (c0, c1) = (centre(k), centre(k + 1));
            base[k] + (base[k + 1] - base[k]) * (t - c0) / (c1 - c0)
        };
        out.push(v);
    }
}

#[cfg(test)]
mod tests;
