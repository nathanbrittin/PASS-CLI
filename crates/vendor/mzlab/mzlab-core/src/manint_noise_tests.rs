//! The noise region facts: the cases of #4952 on fixed traces (nothing random), and the table column group.

use super::*;

fn ts(n: usize) -> Vec<f64> {
    (0..n).map(|i| 1.0 + i as f64 * 0.05).collect()
}
fn alt(n: usize, amp: f64, off: f64) -> Vec<f64> {
    (0..n)
        .map(|i| if i % 2 == 1 { amp } else { -amp } + off)
        .collect()
}

#[test]
fn a_flat_blank_has_no_sd_and_says_so() {
    let x = ts(20);
    let r = region(&x, &[7.0; 20], 1.0, 2.0);
    assert_eq!((r.sd, r.flags.as_slice()), (None, &["constant"][..]));
}

#[test]
fn fewer_than_five_scans_and_non_finite_values() {
    let x = ts(20);
    let y = alt(20, 1.0, 0.0);
    let r = region(&x, &y, 1.0, 1.15);
    assert_eq!(
        (r.scans, r.sd, r.flags.as_slice()),
        (4, None, &["few_scans"][..])
    );
    let mut bad = y.clone();
    bad[5] = f64::NAN;
    let r = region(&x, &bad, 1.0, 2.0);
    assert_eq!((r.sd, r.flags.as_slice()), (None, &["nonfinite"][..]));
    let mut bx = x.clone();
    bx[19] = f64::NAN; // outside the region: the estimator still refuses the trace
    assert_eq!(region(&bx, &y, 1.0, 2.0).flags, ["nonfinite"]);
}

#[test]
fn known_noise_and_a_sloping_baseline_give_the_same_sd() {
    let x = ts(40);
    let e = alt(40, 3.0, 0.0);
    let flat = region(
        &x,
        &e.iter().map(|v| 100.0 + v).collect::<Vec<_>>(),
        1.0,
        3.0,
    );
    let slope = region(
        &x,
        &e.iter()
            .zip(&x)
            .map(|(v, t)| 100.0 + 40.0 * t + v)
            .collect::<Vec<_>>(),
        1.0,
        3.0,
    );
    let (a, b) = (flat.sd.unwrap(), slope.sd.unwrap());
    assert!(a > 2.9 && a < 3.2, "{a}");
    assert!((a - b).abs() < 1e-6, "a drift is not noise: {a} {b}");
    assert!(flat.flags.is_empty() && slope.flags.is_empty());
}

#[test]
fn a_spike_a_gap_negative_values_and_reversed_ends() {
    let x = ts(40);
    let mut y = alt(40, 3.0, -5.0); // negative values are fine
    y[20] = 500.0;
    assert_eq!(region(&x, &y, 1.0, 3.0).flags, ["spike"]);
    let (xg, yg): (Vec<f64>, Vec<f64>) = x
        .iter()
        .zip(alt(40, 3.0, 0.0))
        .enumerate()
        .filter(|(i, _)| *i < 15 || *i > 25)
        .map(|(_, p)| (*p.0, p.1))
        .unzip();
    assert_eq!(region(&xg, &yg, 1.0, 3.0).flags, ["gaps"]);
    let clean = region(&x, &alt(40, 3.0, 0.0), 3.0, 1.0);
    assert!(clean.flags.is_empty() && clean.scans == 40);
}

#[test]
fn the_cells_are_empty_without_a_region() {
    assert_eq!(cells(&ts(10), &alt(10, 1.0, 0.0), None), ",,,");
    let c = cells(&ts(10), &[1.0; 10], Some([1.0, 1.4]));
    assert_eq!(c, ",9,,constant");
}

#[test]
fn gaps_and_spikes_are_reported_even_when_the_sd_is_zero_or_the_scale_is_zero() {
    let x = [0.0, 1.0, 2.0, 3.0, 20.0, 21.0];
    assert_eq!(region(&x, &[7.0; 6], 0.0, 21.0).flags, ["constant", "gaps"]);
    let xs: Vec<f64> = (0..21).map(f64::from).collect();
    let mut y = vec![1000.0; 21];
    y[9] = 1100.0;
    y[10] = 800.0;
    y[11] = 1100.0;
    assert_eq!(region(&xs, &y, 0.0, 20.0).flags, ["spike"]);
}

#[test]
fn rounding_error_of_a_straight_baseline_is_not_a_spike() {
    let xs: Vec<f64> = (0..40).map(f64::from).collect();
    let ys: Vec<f64> = xs.iter().map(|x| 100.0 + 0.1 * x).collect();
    assert!(!region(&xs, &ys, 0.0, 39.0).flags.contains(&"spike"));
}

#[test]
fn a_small_spike_on_a_large_baseline_is_still_flagged() {
    let xs: Vec<f64> = (0..21).map(f64::from).collect();
    let mut ys: Vec<f64> = (0..21)
        .map(|i| 1e6 + if i % 2 == 0 { 1e-5 } else { -1e-5 })
        .collect();
    ys[10] += 2e-4;
    assert!(region(&xs, &ys, 0.0, 20.0).flags.contains(&"spike"));
}
