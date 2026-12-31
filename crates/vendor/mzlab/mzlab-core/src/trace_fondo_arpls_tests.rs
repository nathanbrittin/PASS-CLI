use super::*;

/// Invented run: five Gaussian peaks on a bending, drifting baseline with repeatable noise, `n` points over the same time span. Returns the trace and its true baseline.
fn run(n: usize, noise: f64) -> (Vec<f64>, Vec<f64>) {
    const PEAKS: [(f64, f64, f64); 5] = [
        (0.13, 20000.0, 0.004),
        (0.28, 60000.0, 0.006),
        (0.30, 30000.0, 0.006),
        (0.53, 6000.0, 0.005),
        (0.73, 40000.0, 0.009),
    ];
    let mut s = 7u64;
    let mut rnd = || {
        s = s
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (s >> 33) as f64 / (1u64 << 31) as f64 - 0.5
    };
    let t = |i: usize| i as f64 / n as f64;
    let base: Vec<f64> = (0..n)
        .map(|i| 1000.0 + 3000.0 * t(i) * t(i) + 400.0 * libm::sin(6.0 * t(i)))
        .collect();
    let y = (0..n)
        .map(|i| {
            let peak = |&(c, h, w): &(f64, f64, f64)| {
                let d = (t(i) - c) / w;
                h * libm::exp(-d * d / 2.0)
            };
            base[i] + noise * (rnd() + rnd() + rnd() + rnd()) + PEAKS.iter().map(peak).sum::<f64>()
        })
        .collect();
    (y, base)
}

fn worst(a: &[f64], b: &[f64]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(p, q)| (p - q).abs())
        .fold(0.0, f64::max)
}

#[test]
fn the_defaults_follow_a_drift_under_peaks_at_any_sampling() {
    // baseline 1000 to 3900, peaks up to 60000, noise of 58 (one sigma): the curve stays within 100 of the truth everywhere, peaks included
    for n in [300, 1500, 6000, 30000] {
        let (y, base) = run(n, 100.0);
        let z = arpls_background(&y, DEFAULT_LAM, DEFAULT_RATIO).unwrap();
        assert_eq!(z.len(), n);
        let d = worst(&z, &base);
        assert!(d < 100.0, "{n} points: {d}");
    }
}

#[test]
fn a_constant_or_straight_trace_loses_everything() {
    let line: Vec<f64> = (0..200).map(|i| 50.0 + 2.0 * i as f64).collect();
    let z = arpls_background(&line, DEFAULT_LAM, DEFAULT_RATIO).unwrap();
    assert!(worst(&z, &line) < 1e-3, "{}", worst(&z, &line));
    let flat = vec![42.0; 200];
    let z = arpls_background(&flat, DEFAULT_LAM, DEFAULT_RATIO).unwrap();
    assert!(worst(&z, &flat) < 1e-6);
}

#[test]
fn a_valve_to_waste_block_does_not_bend_the_curve() {
    let (y, base) = run(1500, 100.0);
    let z = arpls_background(&y, DEFAULT_LAM, DEFAULT_RATIO).unwrap();
    let mut cut = vec![0.0; 80];
    cut.extend(&y);
    cut.extend([0.0; 40]);
    let c = arpls_background(&cut, DEFAULT_LAM, DEFAULT_RATIO).unwrap();
    assert_eq!(c[80..1580], z[..]);
    assert!(c[..80].iter().all(|v| *v == z[0]) && c[1580..].iter().all(|v| *v == z[1499]));
    assert!(worst(&c[80..1580], &base) < 100.0);
}

#[test]
fn short_traces_and_bad_parameters_give_none() {
    let (y, _) = run(300, 100.0);
    assert!(arpls_background(&y[..9], 1e5, 1e-6).is_none());
    assert!(arpls_background(&[], 1e5, 1e-6).is_none());
    for (lam, ratio) in [
        (0.0, 1e-6),
        (1e5, 0.0),
        (f64::NAN, 1e-6),
        (f64::INFINITY, 1e-6),
    ] {
        assert!(arpls_background(&y, lam, ratio).is_none());
    }
    let mut bad = y;
    bad[5] = f64::NAN;
    assert!(arpls_background(&bad, 1e5, 1e-6).is_none());
}

#[test]
fn the_correction_is_never_clipped() {
    use crate::trace_fondo::{apply, Fondo};
    let (y, _) = run(1500, 100.0);
    let x: Vec<f64> = (0..1500).map(|i| i as f64 * 0.01).collect();
    let (lam, ratio) = (DEFAULT_LAM, DEFAULT_RATIO);
    let c = apply(&x, &y, &Fondo::Arpls { lam, ratio }).unwrap();
    assert!(c.y.iter().any(|v| *v < 0.0));
    assert!(c.baseline.is_some_and(|(lo, hi)| lo > 900.0 && hi < 4100.0));
}
