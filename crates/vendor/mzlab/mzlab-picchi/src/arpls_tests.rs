use super::*;

/// Gaussian peaks on a curved baseline, with a small deterministic ripple instead of random noise.
fn curved(n: usize) -> (Vec<f64>, Vec<f64>) {
    let base: Vec<f64> = (0..n)
        .map(|i| 100.0 + 0.5 * i as f64 + 0.002 * (i as f64).powi(2))
        .collect();
    let y = (0..n)
        .map(|i| {
            let x = i as f64;
            let g: f64 = [(60.0, 800.0, 4.0), (140.0, 500.0, 5.0)]
                .iter()
                .map(|&(c, h, w)| h * (-((x - c) / w).powi(2) / 2.0).exp())
                .sum();
            base[i] + g + 0.5 * (x * 1.7).sin()
        })
        .collect();
    (y, base)
}

#[test]
fn follows_a_curved_baseline_under_peaks() {
    let (y, base) = curved(200);
    let z = arpls_baseline(&y, DEFAULT_LAM, DEFAULT_RATIO, 160);
    // away from the peaks and the two ends the estimate stays within 12% of the true baseline (arPLS sits a little low where the curve bends); it never rises above the trace
    for i in (25..40).chain(90..115).chain(170..185) {
        assert!(
            (z[i] - base[i]).abs() < 0.12 * base[i],
            "i {i}: {} vs {}",
            z[i],
            base[i]
        );
    }
    assert!(z.iter().zip(&y).all(|(a, b)| a <= b));
    // the peak tops stand out of the baseline
    assert!(y[60] - z[60] > 600.0 && y[140] - z[140] > 350.0);
}

#[test]
fn a_flat_signal_is_unchanged() {
    let y = vec![42.0; 120];
    let z = arpls_baseline(&y, DEFAULT_LAM, DEFAULT_RATIO, 160);
    assert!(z.iter().all(|v| (v - 42.0).abs() < 1e-6), "{:?}", &z[..3]);
}

#[test]
fn tiny_and_downsampled_inputs() {
    assert!(arpls_baseline(&[], 1e5, 1e-6, 160).is_empty());
    assert_eq!(
        arpls_baseline(&[3.0, 1.0, 2.0], 1e5, 1e-6, 160),
        vec![1.0; 3]
    );
    let (y, _) = curved(600);
    let z = arpls_baseline(&y, DEFAULT_LAM, DEFAULT_RATIO, 160);
    assert_eq!(z.len(), 600);
    assert!(z.iter().zip(&y).all(|(a, b)| a <= b && a.is_finite()));
}

#[test]
fn the_same_input_gives_the_same_bits() {
    let (y, _) = curved(300);
    let a = arpls_baseline(&y, 1e6, 1e-6, 160);
    let b = arpls_baseline(&y, 1e6, 1e-6, 160);
    assert_eq!(
        a.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
        b.iter().map(|v| v.to_bits()).collect::<Vec<_>>()
    );
}
