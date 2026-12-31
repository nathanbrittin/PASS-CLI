//! Tests of `chrom_background`: synthetic trace with a flat floor, a ramp and a peak on it.
use crate::chrom_background::*;

/// Deterministic pseudo-noise in [-1, 1].
fn noise(i: usize) -> f64 {
    let x = (i as f64 * 12.9898).sin() * 43758.5453;
    (x - x.floor()) * 2.0 - 1.0
}

/// Flat floor (first 40 %), rising ramp with a peak on it (60 %).
fn trace() -> Vec<f64> {
    let n = 400;
    (0..n)
        .map(|i| {
            let ramp = if i < 160 { 0.0 } else { (i - 160) as f64 * 2.0 };
            let peak = 500.0 * (-(((i as f64) - 300.0) / 5.0).powi(2) / 2.0).exp();
            20.0 + 2.0 * noise(i) + ramp + peak
        })
        .collect()
}

#[test]
fn flat_window_falls_in_the_flat_zone() {
    let y = trace();
    let (s, e, level) = flat_window(&y, &BackgroundParams::default()).unwrap();
    assert!(s < 160 && e <= 160, "window {s}..{e} outside the flat zone");
    assert_eq!(e - s, 20);
    assert!((level - 20.0).abs() < 2.0);
}

#[test]
fn a_trace_shorter_than_the_window_has_none() {
    let p = BackgroundParams::default();
    assert!(flat_window(&[1.0], &p).is_none());
    assert!(flat_window(&[1.0, 2.0], &p).is_none());
}

/// Valve to waste: exact zeros at the start and the end, then noise around a floor, a slow drift and a peak.
#[test]
fn flat_window_skips_the_divert_zeros() {
    let n = 400;
    let y: Vec<f64> = (0..n)
        .map(|i| {
            if !(20..380).contains(&i) {
                return 0.0;
            }
            let drift = -(i as f64) * 0.1;
            let peak = 500.0 * (-(((i as f64) - 200.0) / 5.0).powi(2) / 2.0).exp();
            100.0 + 3.0 * noise(i) + drift + peak
        })
        .collect();
    let (s, e, level) = flat_window(&y, &BackgroundParams::default()).unwrap();
    assert!(s >= 20 && e <= 380, "window {s}..{e} inside the zero block");
    assert!(level > 50.0, "level {level} stuck at zero");
}

#[test]
fn all_constant_trace_still_gets_a_window() {
    let y = vec![0.0; 100];
    let (_, _, level) = flat_window(&y, &BackgroundParams::default()).unwrap();
    assert_eq!(level, 0.0);
}
