//! Tests of the peak quality and of the prominence detection on synthetic traces.

use super::*;
use crate::peaks::{detect_peaks, Params};

/// Deterministic noise in [-1, 1).
fn lcg(seed: &mut u64) -> f64 {
    *seed = seed
        .wrapping_mul(6364136223846793005)
        .wrapping_add(1442695040888963407);
    ((*seed >> 33) as f64 / (1u64 << 31) as f64) * 2.0 - 1.0
}

/// 6 minutes at 0.015 min, a sum of Gaussians `(centre, sigma, height)` plus an optional exponential tail and noise.
fn trace(parts: &[(f64, f64, f64)], tail: f64, noise: f64) -> (Vec<f64>, Vec<f64>) {
    let rt: Vec<f64> = (0..400).map(|i| i as f64 * 0.015).collect();
    let mut seed = 7u64;
    let mut y: Vec<f64> = rt
        .iter()
        .map(|t| {
            parts
                .iter()
                .map(|(c, s, h)| h * libm::exp(-((t - c).powi(2)) / (2.0 * s * s)))
                .sum::<f64>()
        })
        .collect();
    if tail > 0.0 {
        let src = y.clone();
        for (i, v) in y.iter_mut().enumerate() {
            let mut acc = 0.0;
            for (j, s) in src[..=i].iter().enumerate() {
                acc += s * libm::exp(-((i - j) as f64) * 0.015 / tail);
            }
            *v = acc * 0.015 / tail;
        }
    }
    for v in y.iter_mut() {
        *v += noise * lcg(&mut seed) + 10.0 * noise;
    }
    (rt, y)
}

#[test]
fn single_peak_is_a_clean_bell() {
    let (rt, y) = trace(&[(3.0, 0.06, 1.0e5)], 0.0, 50.0);
    let pk = detect_prominence(&rt, &y, ProminenceParams::default());
    assert_eq!(pk.len(), 1);
    let p = &pk[0];
    assert!((p.apex_i as f64 * 0.015 - 3.0).abs() < 0.03);
    let q = quality(&rt, &y, p.lo, p.hi, noise_level(&y));
    assert!(q.gaussian > 0.99, "{q:?}");
    assert!((q.asymmetry.unwrap() - 1.0).abs() < 0.1, "{q:?}");
    assert!(q.noise_score < 0.15, "{q:?}");
    // true area 1e5 * 0.06 * sqrt(2 pi) = 15040; the limits at 5 % of the apex and the straight baseline between them leave out the tails
    assert!((p.area / 15040.0 - 1.0).abs() < 0.2, "area {}", p.area);
}

#[test]
fn tail_gives_asymmetry_above_one() {
    let (rt, y) = trace(&[(2.0, 0.05, 1.0e5)], 0.12, 50.0);
    let pk = detect_prominence(&rt, &y, ProminenceParams::default());
    assert_eq!(pk.len(), 1);
    let q = quality(&rt, &y, pk[0].lo, pk[0].hi, noise_level(&y));
    assert!(q.asymmetry.unwrap() > 1.5, "{q:?}");
    assert!(q.gaussian < 0.99);
}

#[test]
fn partly_resolved_double_is_split_at_the_valley() {
    // two peaks 3.4 sigma apart, heights 1 : 0.7: the trace has a valley between them
    let (rt, y) = trace(
        &[(2.5, 0.06, 1.0e5), (2.5 + 3.4 * 0.06, 0.06, 0.7e5)],
        0.0,
        50.0,
    );
    let two = detect_prominence(&rt, &y, ProminenceParams::default());
    assert_eq!(two.len(), 2, "{two:?}");
    let (a, b) = if two[0].apex_i < two[1].apex_i {
        (&two[0], &two[1])
    } else {
        (&two[1], &two[0])
    };
    assert_eq!(a.hi, b.lo, "the limits meet at the valley");
    let mid = 2.5 + 1.7 * 0.06;
    assert!(
        (a.hi as f64 * 0.015 - mid).abs() < 0.06,
        "valley at {}",
        a.hi as f64 * 0.015
    );
    assert!(
        (a.area / (1.0e5 * 0.06 * (2.0 * std::f64::consts::PI).sqrt()) - 1.0).abs() < 0.35,
        "area {}",
        a.area
    );
    // the CWT finds two peaks here as well, but its limits overlap (the same points are integrated twice); the valley limits of the new mode do not
    let mut c = detect_peaks(&rt, &y, Params::default());
    assert_eq!(c.len(), 2, "{c:?}");
    crate::sortc::slice_by_key(&mut c, |p| p.apex_i);
    assert!(c[0].hi > c[1].lo, "CWT limits overlap: {c:?}");
    assert!(a.hi <= b.lo);
}

#[test]
fn shoulder_stays_one_peak() {
    let (rt, y) = trace(
        &[(2.5, 0.06, 1.0e5), (2.5 + 1.4 * 0.06, 0.06, 0.4e5)],
        0.0,
        50.0,
    );
    let pk = detect_prominence(&rt, &y, ProminenceParams::default());
    assert_eq!(pk.len(), 1, "{pk:?}");
}

#[test]
fn noise_alone_has_no_peaks() {
    let (rt, y) = trace(&[], 0.0, 50.0);
    assert!(detect_prominence(&rt, &y, ProminenceParams::default()).is_empty());
}

#[test]
fn zigzag_raises_the_noise_score() {
    let rt: Vec<f64> = (0..21).map(|i| i as f64 * 0.02).collect();
    let clean: Vec<f64> = (0..21)
        .map(|i| 1000.0 * libm::exp(-((i as f64 - 10.0).powi(2)) / 18.0))
        .collect();
    let mut jag = clean.clone();
    for (i, v) in jag.iter_mut().enumerate() {
        *v += if i % 2 == 0 { 120.0 } else { -120.0 };
    }
    let a = quality(&rt, &clean, 0, 20, 10.0);
    let b = quality(&rt, &jag, 0, 20, 10.0);
    assert!(b.noise_score > a.noise_score + 0.3, "{a:?} {b:?}");
}
