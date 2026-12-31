//! What `lr_auto_integrate` reads off a trace before it looks for peaks: its noise, the counts of one ion and the automatic smoothing.

use crate::ionstat::accepted_quantum;
use crate::peak1d::{outside_peaks, PEAK_RUN};
use crate::peakq_auto::background;
use crate::peaks::{noise_level, savgol};
use crate::sortc::nth;

/// The upper median.
fn median(d: &mut [f64]) -> f64 {
    nth(d, d.len() / 2)
}

/// The noise of an ion trace with a detection threshold and many zeros, exactly 0 below the threshold (GC-MS quadrupoles); `None` for any other
/// trace. The steps between two zeros say nothing: counted, they pull the MAD to 0 as the zeros come near half of the points. Where the baseline lies
/// on the threshold most steps go from 0 to it and back: the scatter of such a trace is at most half the threshold, whatever the MAD of two heights
/// gives. The threshold is the smallest value, and it shows: far from 0 on the scale of the smallest step (on a counting trace it is one ion, as that
/// step is) and either well above the noise or, down to half of it, with values piled up on it (`PILED`). A baseline cut at 0, as in MRM traces with
/// the background taken off, has values down to 0; on an Orbitrap the threshold moves from scan to scan and no values pile up.
pub(super) fn threshold_noise(y: &[f64]) -> Option<f64> {
    let steps = |live: fn(f64, f64) -> bool| -> Vec<f64> {
        (y.windows(2).filter(|w| live(w[0], w[1])))
            .map(|w| (w[1] - w[0]).abs())
            .collect()
    };
    let least = |v: &[f64]| (v.iter().filter(|v| **v > 0.0)).fold(f64::INFINITY, |a, b| a.min(*b));
    let mad = |mut d: Vec<f64>| 1.4826 * median(&mut d) / std::f64::consts::SQRT_2;
    // one pass over the trace: the steps that are not between two zeros, a negative point, the smallest value
    let (mut live_n, mut negative, mut floor) = (0usize, false, f64::INFINITY);
    for (i, &v) in y.iter().enumerate() {
        negative |= v < 0.0;
        if v > 0.0 {
            floor = floor.min(v);
        }
        if i > 0 {
            live_n += usize::from(y[i - 1] != 0.0 || v != 0.0);
        }
    }
    if negative || live_n as f64 > MOST_LIVE * (y.len() as f64 - 1.0) {
        return None;
    }
    let live = steps(|a, b| a != 0.0 || b != 0.0);
    let above = steps(|a, b| a != 0.0 && b != 0.0);
    if floor <= THRESHOLD * least(&above) {
        return None;
    }
    let above = mad(above);
    let count = |top: f64| y.iter().filter(|v| **v > 0.0 && **v < top).count() as f64;
    let piled = count(1.1 * floor) >= PILED * count(f64::INFINITY);
    let shows = floor >= 1.5 * above || (floor >= above / 2.0 && piled);
    shows.then(|| mad(live).min(above.max(floor / 2.0)))
}

/// The smallest value of a trace with a detection threshold, in smallest steps.
const THRESHOLD: f64 = 20.0;

/// The least share of the values above 0 that lie within 10 % of a threshold that is not well above the noise.
const PILED: f64 = 0.02;

/// The largest share of steps that are not between two zeros: with fewer zeros the MAD of every step is the noise already.
const MOST_LIVE: f64 = 0.9;

/// The noise of a trace the instrument has already smoothed; `None` for any other. Its close points move together, so the first differences see a part of
/// the scatter only and slow waves of the background pass for peaks: the scatter is read between points further apart, up to `FAR`, where it
/// stops growing. The steps tell: two in a row go the same way in a third of the cases on white noise, in most on a smoothed trace. A short trace says
/// nothing, since its peaks are most of it.
pub(super) fn smoothed_noise(y: &[f64]) -> Option<f64> {
    let (mut steps, mut along, mut last) = (0, 0, 0.0);
    for d in y.windows(2).map(|w| w[1] - w[0]).filter(|d| *d != 0.0) {
        steps += 1;
        along += usize::from(d * last > 0.0);
        last = d;
    }
    if steps < LONG || 100 * along < ALONG * (steps - 1) {
        return None;
    }
    // each point against the middle of its two neighbours: a sloped background has no part in it
    let far = |lag: usize| {
        let mut apart: Vec<f64> = (y.windows(2 * lag + 1))
            .map(|w| (w[0] - 2.0 * w[lag] + w[2 * lag]).abs())
            .collect();
        1.4826 * median(&mut apart) / 6.0f64.sqrt()
    };
    Some((1..=FAR).map(far).fold(0.0, f64::max))
}

/// The least number of steps, the least share (%) of them that go on the same way, and the largest distance (points) of `smoothed_noise`.
const LONG: usize = 150;
const ALONG: usize = 60;
const FAR: usize = 6;

/// The noise of a trace, twice. First the MAD noise of the first differences; when more than half the steps are equal (a flat or regular trace) their
/// RMS instead, so the noise is never zero. Then the same noise without the peaks: where most steps are 0 (a trace that is zero between its peaks)
/// only the steps outside the peaks count (`outside_peaks`), and at least the smallest step (one ion of a counting trace): a tall peak is not the
/// noise of a small one.
fn noises(y: &[f64]) -> (f64, f64) {
    let (mad, cut) = (noise_level(y), threshold_noise(y));
    if mad > 0.0 {
        let noise = cut.or_else(|| smoothed_noise(y)).unwrap_or(mad);
        return (noise, noise);
    }
    let d: Vec<f64> = y.windows(2).map(|w| w[1] - w[0]).collect();
    let rms =
        |v: &[f64]| (v.iter().map(|x| x * x).sum::<f64>() / v.len().max(1) as f64 / 2.0).sqrt();
    let all = rms(&d).max(1e-9);
    let moves: Vec<bool> = d.iter().map(|v| *v != 0.0).collect();
    let least = (d.iter().map(|v| v.abs()).filter(|v| *v > 0.0)).fold(f64::INFINITY, f64::min);
    if 2 * moves.iter().filter(|m| **m).count() >= d.len() || least.is_infinite() {
        return (all, all);
    }
    let quiet: Vec<f64> = (d.iter().zip(outside_peaks(y, &moves, PEAK_RUN + 1, 0)))
        .filter_map(|(v, keep)| keep.then_some(*v))
        .collect();
    let noise = rms(&quiet).max(least).min(all);
    // the peaks are in the RMS of every step, not in the noise above the threshold
    (cut.map_or(all, |c| all.min(c)), noise)
}

/// The share of the FWHM (points) of the tallest peak taken as the automatic half window (tools/synthetic_data_jagged.py, PR body).
pub const AUTO_FRAC: f64 = 0.4;

/// The central weight of the quadratic Savitzky-Golay filter of half window `m`: the variance it leaves of a white noise.
pub(super) fn sg_variance(m: usize) -> f64 {
    let mf = m as f64;
    3.0 * (3.0 * mf * mf + 3.0 * mf - 1.0)
        / ((2.0 * mf - 1.0) * (2.0 * mf + 1.0) * (2.0 * mf + 3.0))
}

/// The automatic half window: `AUTO_FRAC` of the FWHM of the tallest maximum of a coarse smoothing (window 5), between 2 and 30 points. On a
/// counting trace (`ion`: the counts of one) with many points per peak, chance dips under half height cut that FWHM short. There the coarse window
/// first widens until half the height is 4 times the Poisson noise of the maximum, then the FWHM is read again with the window it gave until it
/// stops growing.
pub(super) fn auto_half(d: &[f64], ion: Option<f64>) -> usize {
    let smooth = |m: usize| savgol(d, 2 * m + 1, 2);
    let mut c = smooth(2);
    let Some(q) = ion else {
        return share_of_fwhm(&c);
    };
    for m in 3..=30.min((d.len() - 1) / 2) {
        let top = c.iter().copied().fold(0.0, f64::max);
        if 4.0 * (q * top * sg_variance(m - 1)).sqrt() <= top / 2.0 {
            break;
        }
        c = smooth(m);
    }
    let mut m = share_of_fwhm(&c);
    loop {
        let next = share_of_fwhm(&smooth(m));
        if next <= m {
            return m;
        }
        m = next;
    }
}

fn share_of_fwhm(c: &[f64]) -> usize {
    let top = (0..c.len()).fold(0, |m, i| if c[i] > c[m] { i } else { m });
    let h = c[top] / 2.0;
    let (mut l, mut r) = (top, top);
    while l > 0 && c[l] > h {
        l -= 1;
    }
    while r + 1 < c.len() && c[r] > h {
        r += 1;
    }
    (((r - l) as f64 * AUTO_FRAC).round() as usize).clamp(2, 30)
}

/// Height above the background, in noise, past which a peak pulls the AsLS fit no harder. The pull of the plain fit grows with the height: on a
/// trace of many points a tall peak lifted the line under itself by 6 % of its height, and bent the background around it into false peaks.
const TALL: f64 = 10.0;

/// `long` of `background`: the fit of `ground` holds under peaks of many points up to here, a stiffer one leaves the solvent hump behind.
const LONG_LR: usize = 20_000;

/// What the peaks of a trace stand on.
pub(super) struct Ground {
    pub noise: f64,
    /// The counts of one ion (`ionstat::accepted_quantum`), for the Poisson noise around a level background; `None` with the plain fit.
    pub ion: Option<f64>,
    /// The background and the trace above it.
    pub level: Vec<f64>,
    pub above: Vec<f64>,
    /// The trace above the first fit, before the level was read again between the peaks.
    pub first: Vec<f64>,
}

/// The noise and the background under the peaks. The noise without the peaks (`noises`) and the fit that a tall peak cannot lift (`TALL`) need a
/// trace that lies on its background between the peaks: at least three quarters of the points within 3 noise of it. A background that moves (UV,
/// analog and pressure traces, a hump of chemical noise) is no such trace and keeps the noise of the whole trace and the plain fit.
pub(super) fn ground(y: &[f64]) -> Ground {
    let (all, noise) = noises(y);
    let plain = || {
        let (level, above) = background(y, all, f64::INFINITY, LONG_LR);
        Ground {
            noise: all,
            ion: None,
            level,
            first: above.clone(),
            above,
        }
    };
    // a noise floored at 1e-9 is no scale to judge a height by
    if noise <= 1e-9 {
        return plain();
    }
    let (mut level, _) = background(y, noise, TALL * noise, LONG_LR);
    // beside a tall peak the stiff fit swings below the lowest point of the trace, and the empty trace above it reads as a peak
    let least = y.iter().copied().fold(f64::INFINITY, f64::min);
    level.iter_mut().for_each(|b| *b = b.max(least));
    let over = |b: &[f64]| y.iter().zip(b).map(|(v, b)| v - b).collect::<Vec<f64>>();
    let first = over(&level);
    let mut near: Vec<f64> = (first.iter().copied())
        .filter(|r| r.abs() < 3.0 * noise)
        .collect();
    let k = near.len();
    if 4 * k < 3 * y.len() {
        return plain();
    }
    // the fit runs along the low points; the level is read again around it: the mean on a counting trace, whose median is up to half an ion off
    let ion = accepted_quantum(y);
    let up = if ion.is_some() {
        near.iter().sum::<f64>() / k as f64
    } else {
        median(&mut near)
    };
    level.iter_mut().for_each(|b| *b = (*b + up).max(least));
    Ground {
        noise,
        ion,
        above: over(&level),
        level,
        first,
    }
}
