//! Labels of the main peaks of a chromatogram (RT + the quantity that defines the peak, as in Xcalibur): which peaks deserve a label.
//! Used by the chromatogram drawing through `mzlab-wasm`; the peaks come from `peaks::detect_peaks`, no second detector.

use crate::peaks::{detect_full, Params};

/// A peak chosen for a label: index of the apex in the trace, its RT, the height of the peak and its S/N.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Label {
    pub apex_i: usize,
    pub rt: f64,
    pub height: f64,
    pub snr: f64,
}

/// Minutes at the start of a run (solvent front) where no peak is labelled, at most `SKIP_INI_FRAC` of the run.
pub const SKIP_INI_MIN: f64 = 3.0;
/// Minutes at the end of a run (wash, re-equilibration) where no peak is labelled, at most `SKIP_FIN_FRAC` of the run.
pub const SKIP_FIN_MIN: f64 = 5.0;
/// The fractions keep a useful zone in short runs (MRM, demos of a few minutes).
pub const SKIP_INI_FRAC: f64 = 0.15;
pub const SKIP_FIN_FRAC: f64 = 0.25;

/// Two apexes of one label are two peaks only if the smoothed, baseline-corrected trace between them falls under this fraction of the lower apex.
/// The detector's own merge works in samples, so a broad peak sampled finely keeps two apexes (jitter, shoulder) that must not get two labels.
/// A valley is also not real when the lower apex rises above it by less than `snr_min` times the noise (the S/N a label itself must have): on a noisy top the ripple is deeper than 15 % of the apex.
/// Two peaks closer than `MIN_SEP_FWHM` times the FWHM of the taller one cannot make a valley (two equal Gaussians are bimodal only beyond 0.85 FWHM), so they are one peak.
pub const VALLEY_FRAC: f64 = 0.85;
pub const MIN_SEP_FWHM: f64 = 0.5;
/// A peak needs a prominence over its surroundings of at least this many noise sigmas on the width-following smoothing.
pub const PROM_SIGMA: f64 = 3.0;

/// The trace shared by the smoothings of one `select` call: the raw `y`, the light smoothing minus the 10th percentile level (the baseline under the
/// peaks), and a memo of the wide smoothings by half window. Prominence and valleys use the raw trace (the detector may bend the baseline under a broad peak).
/// The half window of a peak is 30 % of ITS OWN half-height width (measured on the light smoothing, which a high baseline does not widen and which does not
/// merge two close peaks), never that of the tallest peak: a narrow tall peak next to a broad small one would leave the ripple of the small one unsmoothed.
struct Wide<'a> {
    rt: &'a [f64],
    y: &'a [f64],
    base: f64,
    above: Vec<f64>,
    step: f64,
    memo: Vec<(usize, Vec<f64>)>,
}

impl<'a> Wide<'a> {
    fn new(rt: &'a [f64], y: &'a [f64]) -> Self {
        let coarse = crate::peakq_lr::sg_filter(y, 3, false);
        let mut sorted = coarse.clone();
        crate::sortc::slice_by(&mut sorted, |a, b| crate::sortc::asc_nan_last(*a, *b));
        let base = sorted[sorted.len() / 10];
        let above = coarse.iter().map(|v| v - base).collect();
        let step = (rt[rt.len() - 1] - rt[0]) / (rt.len() - 1) as f64;
        Wide {
            rt,
            y,
            base,
            above,
            step,
            memo: Vec::new(),
        }
    }

    /// Half window in points of the peak whose detector apex is `apex`.
    fn half_of(&self, apex: usize) -> usize {
        let w = crate::signal::fwhm_walk(self.rt, &self.above, apex.min(self.above.len() - 1));
        if self.step > 0.0 {
            ((0.3 * w / self.step) as usize).clamp(2, 100)
        } else {
            2
        }
    }

    /// The trace smoothed with half window `half`, baseline level subtracted (computed once per distinct window).
    fn smooth(&mut self, half: usize) -> usize {
        if let Some(k) = self.memo.iter().position(|(h, _)| *h == half) {
            return k;
        }
        let sm = crate::peakq_lr::sg_filter(self.y, half, false)
            .into_iter()
            .map(|v| v - self.base)
            .collect();
        self.memo.push((half, sm));
        self.memo.len() - 1
    }
}

/// The highest smoothed point within `half` points of the detector's apex: the true apex of a ripple of the unsmoothed trace.
fn refine_apex(sm: &[f64], apex: usize, half: usize) -> usize {
    let (a, b) = (apex.saturating_sub(half), (apex + half).min(sm.len() - 1));
    (a..=b).fold(apex, |best, i| if sm[i] > sm[best] { i } else { best })
}

/// The highest point of the drawn trace `y` around the apex `a` of the smoothed trace `sm`: at most `half` points away, and never past a real valley
/// (`VALLEY_FRAC`) towards a neighbour. A wide smoothing moves the top of a tailing peak along its tail, away from the point the eye and the cursor find.
fn drawn_apex(y: &[f64], sm: &[f64], a: usize, half: usize) -> usize {
    let (mut top, rise) = (a, (1.0 - VALLEY_FRAC) * sm[a]);
    let mut walk = |it: &mut dyn Iterator<Item = usize>| {
        let mut low = sm[a];
        for i in it.take(half) {
            low = low.min(sm[i]);
            if sm[i] - low > rise {
                break;
            }
            if y[i] > y[top] {
                top = i;
            }
        }
    };
    walk(&mut (0..a).rev());
    walk(&mut (a + 1..sm.len()));
    top
}

/// Height of the apex over the higher of the two lowest points met walking down each side until a point above the apex (or the trace end).
fn prominence(sm: &[f64], a: usize) -> f64 {
    let side = |it: &mut dyn Iterator<Item = usize>| {
        let mut m = sm[a];
        for i in it {
            if sm[i] > sm[a] {
                break;
            }
            m = m.min(sm[i]);
        }
        m
    };
    let l = side(&mut (0..a).rev());
    let r = side(&mut (a + 1..sm.len()));
    sm[a] - l.max(r)
}

/// Width at half height (in `rt` units) of the peak whose apex is `apex` on the trace `ys`, walking down each side to the first point under half the apex.
fn fwhm(rt: &[f64], ys: &[f64], apex: usize) -> f64 {
    crate::signal::fwhm_walk(rt, ys, apex)
}

/// Two apexes of the smoothed trace `sm` with no real valley between them (`VALLEY_FRAC`, and deeper than `depth`), or closer than `MIN_SEP_FWHM` widths.
fn same_peak(rt: &[f64], sm: &[f64], (a, b): (usize, usize), depth: f64) -> bool {
    let (i, j) = (a.min(b), a.max(b));
    let lower = sm[a].min(sm[b]);
    // one point deep enough is a real valley: the walk stops there
    let valley = |v: &f64| *v < VALLEY_FRAC * lower && lower - v > depth;
    let taller = if sm[a] >= sm[b] { a } else { b };
    i == j || !sm[i..=j].iter().any(valley) || (rt[j] - rt[i]) < MIN_SEP_FWHM * fwhm(rt, sm, taller)
}

/// At most `max_n` peaks with S/N ≥ `snr_min` and height ≥ `rel_min` times the tallest candidate, by increasing RT.
/// With `skip_ends` (`rt` in minutes) the peaks in the first and last minutes of the run are not candidates; labels only: the detector and everything else still see them.
/// A spectrum (nm axis) is labelled with `skip_ends` false.
pub fn select(
    rt: &[f64],
    y: &[f64],
    max_n: usize,
    rel_min: f64,
    snr_min: f64,
    skip_ends: bool,
) -> Vec<Label> {
    let n = rt.len().min(y.len());
    if n < 3 || max_n == 0 {
        return Vec::new();
    }
    // the peaks come by decreasing height; the valleys are measured on the wide-smoothed trace (`wide`) below
    let det = detect_full(&rt[..n], &y[..n], Params::default());
    let (found, noise) = (det.peaks, det.noise);
    let (t0, t1) = (rt[0], rt[n - 1]);
    let span = t1 - t0;
    let (lo, hi) = if skip_ends {
        (
            t0 + SKIP_INI_MIN.min(SKIP_INI_FRAC * span),
            t1 - SKIP_FIN_MIN.min(SKIP_FIN_FRAC * span),
        )
    } else {
        (t0, t1)
    };
    // Apexes and valleys are judged on a trace smoothed with a window that follows the width of each peak (the detector's own 5-point smoothing leaves the
    // ripple of a finely sampled or noisy peak); the integration never sees it, it only decides which peaks are real and where their apex is.
    // Rule of the merge: detector maxima of one peak (no valley deeper than `VALLEY_FRAC` or `snr_min` noises, closer than `MIN_SEP_FWHM` widths) are one label, written at the highest drawn point of that top (`drawn_apex`).
    let mut wide = Wide::new(&rt[..n], &y[..n]);
    // (peak, apex index, smoothing memo slot) of the kept candidates
    let mut cands: Vec<(&crate::peaks::Peak, usize, usize)> = Vec::new();
    // The threshold is relative to the tallest candidate: a huge solvent peak must not hide the real ones. The peaks come by decreasing height, so the tallest
    // is the first one kept, and a later peak changes nothing once `max_n` labels are found or its height is under the threshold: a run of hundreds of
    // thousands of scans has thousands of peaks, and comparing them all with each other never ends.
    let top =
        |c: &[(&crate::peaks::Peak, usize, usize)]| c.first().map_or(0.0, |c| c.0.height.max(0.0));
    let labelled = |p: &crate::peaks::Peak, top: f64| p.snr >= snr_min && p.height >= rel_min * top;
    let mut count = 0;
    for p in found.iter().filter(|p| (lo..=hi).contains(&rt[p.apex_i])) {
        if count == max_n || p.height < rel_min * top(&cands) {
            break;
        }
        let half = wide.half_of(p.apex_i);
        let k = wide.smooth(half);
        let a = refine_apex(&wide.memo[k].1, p.apex_i, half);
        if prominence(&wide.memo[k].1, a) < PROM_SIGMA * noise {
            continue;
        }
        // a taller peak already kept without a real valley between: same peak (judged on the smoother of the two traces)
        let same = cands.iter().any(|&(_, qa, qk)| {
            let kk = if wide.memo[qk].0 > half { qk } else { k };
            same_peak(&rt[..n], &wide.memo[kk].1, (a, qa), snr_min * noise)
        });
        if !same {
            cands.push((p, a, k));
            count += labelled(p, top(&cands)) as usize;
        }
    }
    let top = top(&cands);
    let mut out: Vec<Label> = cands
        .iter()
        .filter(|(p, _, _)| labelled(p, top))
        .take(max_n)
        .map(|&(p, a, k)| {
            let (half, sm) = &wide.memo[k];
            let apex_i = drawn_apex(&y[..n], sm, a, *half);
            Label {
                apex_i,
                rt: rt[apex_i],
                height: p.height,
                snr: p.snr,
            }
        })
        .collect();
    crate::sortc::slice_by_key(&mut out, |l| l.apex_i);
    out
}
