//! The baseline with reused buffers against the same baseline written with a vector per block and per median.
use super::*;

/// A trace with a slope, noise from a fixed sequence, zeros and one peak.
fn trace(n: usize, seed: u64) -> Vec<f64> {
    let mut s = seed;
    (0..n)
        .map(|j| {
            s = s
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            let noise = (s >> 40) as f64 / 1e4;
            let peak = if j % 97 > 90 { 4000.0 } else { 0.0 };
            if s.is_multiple_of(7) {
                0.0
            } else {
                50.0 + j as f64 * 0.3 + noise + peak
            }
        })
        .collect()
}

/// The baseline written with a vector per block and per median: the reference of the buffers.
fn plain(x: &[f64], p: &Params) -> Vec<f64> {
    use crate::signal::median;
    let block = |masked: Option<&[bool]>, m: usize, h: usize| -> Vec<f64> {
        let n = x.len();
        let meds: Vec<Option<f64>> = (0..n.div_ceil(m))
            .map(|k| {
                let v: Vec<f64> = (k * m..((k + 1) * m).min(n))
                    .filter(|&j| !masked.is_some_and(|ms| ms[j]))
                    .map(|j| x[j])
                    .collect();
                (!v.is_empty()).then(|| median(&v))
            })
            .collect();
        let all: Vec<f64> = meds.iter().flatten().copied().collect();
        let base: Vec<f64> = (0..meds.len())
            .map(|k| {
                let w: Vec<f64> = meds[k.saturating_sub(h)..(k + h + 1).min(meds.len())]
                    .iter()
                    .flatten()
                    .copied()
                    .collect();
                median(if w.is_empty() { &all } else { &w })
            })
            .collect();
        let centre = |k: usize| (k * m) as f64 + ((m.min(n - k * m)) as f64 - 1.0) / 2.0;
        let mut k = 0;
        (0..n)
            .map(|j| {
                let t = j as f64;
                while k + 1 < base.len() && centre(k + 1) <= t {
                    k += 1;
                }
                if k + 1 >= base.len() || t <= centre(k) {
                    base[k]
                } else {
                    let (c0, c1) = (centre(k), centre(k + 1));
                    base[k] + (base[k + 1] - base[k]) * (t - c0) / (c1 - c0)
                }
            })
            .collect()
    };
    let n = x.len();
    if n == 0 {
        return Vec::new();
    }
    let m = ((n as f64 * p.block).round() as usize).max(3).min(n);
    let first = block(None, m, p.window.max(1) / 2);
    let r: Vec<f64> = x.iter().zip(&first).map(|(a, b)| a - b).collect();
    let rm = median(&r);
    let sigma = 1.4826 * median(&r.iter().map(|v| (v - rm).abs()).collect::<Vec<_>>());
    let peak: Vec<bool> = r
        .iter()
        .map(|v| *v - rm > 3.0 * sigma && *v > 0.0)
        .collect();
    block(Some(&peak), m, p.window.max(1) / 2)
}

#[test]
fn reused_buffers_give_the_bits_of_a_vector_per_block() {
    let mut w = Work::default();
    let mut out = Vec::new();
    for (n, block, window) in [
        (1000, 0.01, 15),
        (7, 0.01, 15),
        (310, 0.05, 3),
        (1, 0.01, 1),
        (2500, 0.002, 31),
        (0, 0.01, 15),
        (64, 0.5, 15),
        (300, 0.01, 1),
    ] {
        let p = Params {
            block,
            window,
            ..Params::default()
        };
        let mut x = trace(n, n as u64 + 3);
        if n == 300 {
            // whole blocks of peak: with a window of one block they have no median of their own
            x.iter_mut().skip(100).take(9).for_each(|v| *v = 1e7);
            x.iter_mut().skip(200).take(1).for_each(|v| *v = f64::NAN);
        }
        rolling_into(&x, &p, &mut w, &mut out);
        let want = plain(&x, &p);
        assert_eq!(out.len(), n);
        assert!(out
            .iter()
            .zip(&want)
            .all(|(a, b)| a.to_bits() == b.to_bits()));
        let fresh = rolling_baseline(&x, &p);
        assert!(fresh
            .iter()
            .zip(&want)
            .all(|(a, b)| a.to_bits() == b.to_bits()));
    }
}
