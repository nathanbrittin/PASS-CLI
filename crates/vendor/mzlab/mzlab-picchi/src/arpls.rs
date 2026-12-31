//! arPLS baseline (Baek et al., Analyst 140:250, 2015) beside AsLS and SNIP: the weights come from the residuals under the baseline, so no asymmetry `p`.
//! Own code from the paper. It reuses the banded solver and the downsampling rule of `asls_baseline`; opt-in: the `arpls` background of a trace
//! (`mzlab-core` `trace_fondo_arpls`) calls it, the peak picker does not.

use crate::signal::{at, interp_at, penalty_band, solve_band, BAND};

/// Printed defaults: smoothness `lam` (same scale as the AsLS default) and the stop `ratio` on the relative change of the weights.
pub const DEFAULT_LAM: f64 = 1e5;
pub const DEFAULT_RATIO: f64 = 1e-6;
const MAX_ROUNDS: usize = 50;

/// Mean and population standard deviation of the residuals under the baseline; `None` when there are none or all are equal.
fn negative_stats(y: &[f64], z: &[f64], neg: &mut Vec<f64>) -> Option<(f64, f64)> {
    neg.clear();
    neg.extend(y.iter().zip(z).map(|(a, b)| a - b).filter(|d| *d < 0.0));
    if neg.is_empty() {
        return None;
    }
    let m = neg.iter().sum::<f64>() / neg.len() as f64;
    let s = (neg.iter().map(|d| (d - m) * (d - m)).sum::<f64>() / neg.len() as f64).sqrt();
    (s > 0.0 && s.is_finite()).then_some((m, s))
}

/// The arPLS baseline of `y`, never above `y` (`arpls_curve` cut at the signal).
pub fn arpls_baseline(y: &[f64], lam: f64, ratio: f64, max_n: usize) -> Vec<f64> {
    let z = arpls_curve(y, lam, ratio, max_n);
    z.iter().zip(y).map(|(b, v)| b.min(*v)).collect()
}

/// The smooth arPLS curve of `y`: it runs through the middle of the noise, so it can pass above single points.
/// More than `max_n` points are averaged down first, as in `asls_baseline` (`lam` keeps its meaning at the full sampling).
pub fn arpls_curve(y: &[f64], lam: f64, ratio: f64, max_n: usize) -> Vec<f64> {
    let n = y.len();
    if n < 5 {
        let m = y.iter().copied().fold(f64::INFINITY, f64::min);
        return vec![if n == 0 { 0.0 } else { m }; n];
    }
    let k = n.div_ceil(max_n).max(1);
    if k > 1 {
        let m = n / k;
        let yd: Vec<f64> = (0..m)
            .map(|b| y[b * k..(b + 1) * k].iter().sum::<f64>() / k as f64)
            .collect();
        let xd: Vec<f64> = (0..m).map(|b| (b as f64 + 0.5) * k as f64 - 0.5).collect();
        let zd = arpls_curve(&yd, lam / (k as f64).powi(4), ratio, usize::MAX / 4);
        let mut j = 0;
        return (0..n)
            .map(|i| {
                let x = i as f64;
                while j + 1 < m && xd[j + 1] <= x {
                    j += 1;
                }
                interp_at(x, &xd, &zd, || j)
            })
            .collect();
    }
    let pb = penalty_band(n, lam);
    let mut ab = vec![0.0; n * BAND];
    let mut w = vec![1.0; n];
    let mut w_new = vec![0.0; n];
    let mut b = vec![0.0; n];
    let mut neg = Vec::with_capacity(n);
    let mut z = y.to_vec();
    for _ in 0..MAX_ROUNDS {
        ab.copy_from_slice(&pb);
        for i in 0..n {
            ab[at(i, i)] += w[i];
            b[i] = w[i] * y[i];
        }
        match solve_band(&mut ab, &mut b, n).filter(|x| x.iter().all(|v| v.is_finite())) {
            Some(s) => z = s,
            None => break,
        }
        let Some((m, s)) = negative_stats(y, &z, &mut neg) else {
            break;
        };
        let cut = 2.0 * s - m;
        for i in 0..n {
            w_new[i] = 1.0 / (1.0 + libm::exp(2.0 * (y[i] - z[i] - cut) / s));
        }
        let num: f64 = w_new.iter().zip(&w).map(|(a, b)| (a - b) * (a - b)).sum();
        let den: f64 = w.iter().map(|a| a * a).sum();
        std::mem::swap(&mut w, &mut w_new);
        if den > 0.0 && (num / den).sqrt() < ratio {
            break;
        }
    }
    z
}

#[cfg(test)]
#[path = "arpls_tests.rs"]
mod tests;
