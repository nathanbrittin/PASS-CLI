use super::*;

fn trace() -> (Vec<f64>, Vec<f64>) {
    let x: Vec<f64> = (0..200).map(|i| i as f64 * 0.05).collect();
    let y = x
        .iter()
        .map(|t| 100.0 + 8.0 * t + 0.2 * t * t + 900.0 * (-((t - 5.0) / 0.15).powi(2)).exp())
        .collect();
    (x, y)
}

#[test]
fn the_curve_stays_under_a_peak_and_follows_the_drift() {
    let (x, y) = trace();
    let b = poly_baseline(&x, &y, 2, 10.0, 1e-6).unwrap();
    let i = 100; // apex at 5 min
    assert!(b[i] < 400.0, "{}", b[i]);
    assert!(
        (b[0] - 100.0).abs() < 40.0
            && (b[199] - (100.0 + 8.0 * 9.95 + 0.2 * 9.95 * 9.95)).abs() < 40.0
    );
}

#[test]
fn a_higher_percent_below_lifts_the_curve() {
    let (x, y) = trace();
    let lo = poly_baseline(&x, &y, 2, 0.0, 1e-6).unwrap();
    let hi = poly_baseline(&x, &y, 2, 50.0, 1e-6).unwrap();
    assert!(hi[10] > lo[10]);
    let below = y.iter().zip(&hi).filter(|(v, b)| v < b).count();
    assert!((90..=110).contains(&below), "{below}");
}

#[test]
fn bad_input_gives_none() {
    let (x, y) = trace();
    assert!(poly_baseline(&x, &y, 0, 10.0, 1e-3).is_none());
    assert!(poly_baseline(&x, &y, 9, 10.0, 1e-3).is_none());
    assert!(poly_baseline(&x, &y, 3, 101.0, 1e-3).is_none());
    assert!(poly_baseline(&x[..3], &y[..3], 3, 10.0, 1e-3).is_none());
}
