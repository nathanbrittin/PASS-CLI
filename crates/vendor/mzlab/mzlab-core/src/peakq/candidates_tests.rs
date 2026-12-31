// Synthetic traces for the support check of the lens: invented numbers only.

use super::*;

/// 400 scans, one every 0.01 min.
fn grid() -> Vec<f64> {
    (0..400).map(|i| i as f64 * 0.01).collect()
}

/// A small deterministic noise in [-1, 1] (no random crate in the engine).
fn jitter(i: usize) -> f64 {
    let mut x = (i as u64 + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15);
    x ^= x >> 31;
    x = x.wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x ^= x >> 29;
    (x % 10_000) as f64 / 5_000.0 - 1.0
}

fn gauss(rt: &[f64], at: f64, sigma: f64, h: f64) -> Vec<f64> {
    rt.iter()
        .map(|t| h * (-(t - at).powi(2) / (2.0 * sigma * sigma)).exp())
        .collect()
}

fn add(a: &mut [f64], b: &[f64]) {
    a.iter_mut().zip(b).for_each(|(x, y)| *x += y);
}

fn run(rt: &[f64], y: &[f64]) -> Candidates {
    candidates(rt, y, CandParams::default())
}

#[test]
fn a_real_peak_on_noise_is_a_candidate() {
    let rt = grid();
    let mut y: Vec<f64> = (0..400).map(|i| 100.0 + 10.0 * jitter(i)).collect();
    add(&mut y, &gauss(&rt, 2.0, 0.04, 2000.0));
    let c = run(&rt, &y);
    assert_eq!(c.found.len(), 1, "{c:?}");
    let k = &c.found[0];
    assert!((rt[k.apex] - 2.0).abs() < 0.02);
    assert!(k.scans >= 5 && k.sn.unwrap() > 10.0);
}

#[test]
fn a_lone_spike_is_refused() {
    let rt = grid();
    let mut y: Vec<f64> = (0..400).map(|i| 100.0 + 10.0 * jitter(i)).collect();
    y[150] = 5000.0;
    let c = run(&rt, &y);
    assert!(c.found.is_empty(), "{c:?}");
}

#[test]
fn two_separated_spikes_are_refused_and_a_peak_is_kept() {
    let rt = grid();
    let mut y: Vec<f64> = (0..400).map(|i| 100.0 + 10.0 * jitter(i)).collect();
    y[60] = 4000.0;
    y[320] = 6000.0;
    add(&mut y, &gauss(&rt, 2.0, 0.05, 800.0));
    let c = run(&rt, &y);
    assert_eq!(c.found.len(), 1, "{c:?}");
    assert!((rt[c.found[0].apex] - 2.0).abs() < 0.03);
}

#[test]
fn a_spike_on_a_zero_baseline_is_refused() {
    let rt = grid();
    let mut y = vec![0.0; 400];
    y[200] = 300.0;
    let c = run(&rt, &y);
    assert!(c.found.is_empty(), "{c:?}");
}

#[test]
fn a_peak_on_a_zero_baseline_is_kept_with_a_finite_sn() {
    let rt = grid();
    let y: Vec<f64> = gauss(&rt, 1.5, 0.04, 900.0)
        .iter()
        .map(|v| if *v < 1.0 { 0.0 } else { v.round() })
        .collect();
    let c = run(&rt, &y);
    assert_eq!(c.found.len(), 1, "{c:?}");
    assert!(c.noise > 0.0 && c.found[0].sn.unwrap() > 10.0, "{c:?}");
}

#[test]
fn noise_of_one_or_two_scans_on_a_zero_baseline_marks_nothing() {
    // single-ion noise: zeros with bumps of one or two scans (some flat on top); the zero baseline gives a tiny noise, so only the scan count tells them from peaks
    let rt = grid();
    let mut y = vec![0.0; 400];
    for (at, h) in [(60, 90.0), (140, 120.0), (210, 80.0), (300, 150.0)] {
        y[at - 1] = h / 3.0;
        y[at] = h;
        y[at + 1] = if at % 2 == 0 { h } else { h / 4.0 };
        y[at + 2] = h / 5.0;
    }
    let c = run(&rt, &y);
    assert!(c.found.is_empty(), "{c:?}");
}

#[test]
fn a_trace_without_change_has_no_noise_and_no_sn() {
    let rt = grid();
    let c = run(&rt, &vec![7.0; 400]);
    assert_eq!(c.noise, 0.0);
    assert!(c.to_json(&rt).contains("\"noise\":0,"));
}

#[test]
fn a_flat_trace_and_plain_noise_have_no_candidate() {
    let rt = grid();
    assert!(run(&rt, &vec![50.0; 400]).found.is_empty());
    let y: Vec<f64> = (0..400).map(|i| 500.0 + 40.0 * jitter(i)).collect();
    assert!(run(&rt, &y).found.is_empty(), "{:?}", run(&rt, &y));
}

#[test]
fn a_drifting_background_keeps_the_peak_height_over_its_local_line() {
    let rt = grid();
    let mut y: Vec<f64> = (0..400)
        .map(|i| 1000.0 + 500.0 * rt[i] + 10.0 * jitter(i))
        .collect();
    add(&mut y, &gauss(&rt, 3.0, 0.04, 600.0));
    let c = run(&rt, &y);
    let k = c
        .found
        .iter()
        .find(|k| (rt[k.apex] - 3.0).abs() < 0.03)
        .expect("peak");
    assert!((k.height - 600.0).abs() < 120.0, "{k:?}");
}

#[test]
fn nearby_and_dense_peaks_are_all_kept() {
    let rt = grid();
    let mut y: Vec<f64> = (0..400).map(|i| 50.0 + 5.0 * jitter(i)).collect();
    for (at, h) in [
        (0.6, 900.0),
        (0.9, 700.0),
        (1.6, 1200.0),
        (1.85, 1000.0),
        (3.0, 500.0),
    ] {
        add(&mut y, &gauss(&rt, at, 0.03, h));
    }
    let c = run(&rt, &y);
    assert_eq!(c.found.len(), 5, "{c:?}");
}

/// One scan every 0.1 min (6 s).
fn sparse(sigma: f64) -> (Vec<f64>, Vec<f64>) {
    let rt: Vec<f64> = (0..60).map(|i| i as f64 * 0.1).collect();
    let mut y: Vec<f64> = (0..60).map(|i| 100.0 + 5.0 * jitter(i)).collect();
    add(&mut y, &gauss(&rt, 3.0, sigma, 2000.0));
    (rt, y)
}

#[test]
fn a_sparse_peak_with_three_scans_at_half_height_is_kept() {
    let (rt, y) = sparse(0.12);
    let c = run(&rt, &y);
    assert_eq!(c.found.len(), 1, "{c:?}");
    assert!(c.found[0].scans >= 3);
}

#[test]
fn a_peak_narrower_than_the_sampling_reads_as_a_spike() {
    // the documented limit: one or two scans above half height cannot be told from an electronic spike
    let (rt, y) = sparse(0.08);
    let c = run(&rt, &y);
    assert!(c.found.is_empty(), "{c:?}");
    assert_eq!(c.refused, vec![(30, "spike")]);
}

#[test]
fn min_points_refuses_a_short_peak() {
    let (rt, y) = sparse(0.12);
    let c = candidates(&rt, &y, CandParams::from_slice(&[3.0, 40.0]));
    assert!(c.found.is_empty());
    assert!(c.refused.iter().any(|r| r.1 == "points"), "{c:?}");
}

#[test]
fn a_peak_across_an_acquisition_gap_is_refused() {
    let mut rt = grid();
    for t in rt.iter_mut().skip(201) {
        *t += 0.2;
    }
    let mut y: Vec<f64> = (0..400).map(|i| 100.0 + 5.0 * jitter(i)).collect();
    add(&mut y, &gauss(&rt, 2.1, 0.08, 3000.0));
    let c = run(&rt, &y);
    assert!(c.found.is_empty(), "{c:?}");
    assert!(c.refused.iter().any(|r| r.1 == "gap"), "{c:?}");
}

#[test]
fn a_saturated_flat_top_is_a_candidate() {
    let rt = grid();
    let mut y: Vec<f64> = (0..400).map(|i| 100.0 + 5.0 * jitter(i)).collect();
    add(&mut y, &gauss(&rt, 2.0, 0.06, 5000.0));
    y.iter_mut().for_each(|v| *v = v.min(3000.0));
    assert_eq!(run(&rt, &y).found.len(), 1);
}

#[test]
fn signed_short_and_invalid_traces_are_not_judged() {
    let rt = grid();
    let mut y = vec![10.0; 400];
    y[3] = -1.0;
    assert_eq!(run(&rt, &y).state, "signed");
    assert_eq!(run(&rt[..3], &[1.0, 5.0, 1.0]).state, "short");
    y[3] = f64::NAN;
    assert_eq!(run(&rt, &y).state, "invalid");
}

#[test]
fn the_answer_does_not_depend_on_a_zoom() {
    // the page asks once for the whole trace; the same peak cut to a window keeps its verdict
    let rt = grid();
    let mut y: Vec<f64> = (0..400).map(|i| 100.0 + 10.0 * jitter(i)).collect();
    add(&mut y, &gauss(&rt, 2.0, 0.04, 2000.0));
    y[100] = 4000.0;
    let all = run(&rt, &y);
    let part = run(&rt[150..250], &y[150..250]);
    assert_eq!(all.found.len(), 1);
    assert_eq!(part.found.len(), 1);
    assert_eq!(rt[all.found[0].apex], rt[150 + part.found[0].apex]);
}

#[test]
fn params_from_slice_keep_defaults_for_nan() {
    let p = CandParams::from_slice(&[f64::NAN, 7.0]);
    assert_eq!(p.min_sn, 3.0);
    assert_eq!(p.min_points, 7);
    assert_eq!(p.max_gap, 3.0);
}
