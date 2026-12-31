//! The ion scale of a peak found in cps: area, height and Poisson S/N at a known factor.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::*;

/// 0.05 min scans: a flat zero trace with five scans of 400 cps (2 ions of 200 cps) from 1.0 min.
fn trace() -> (Vec<f64>, Vec<f64>) {
    let rt: Vec<f64> = (0..100).map(|i| i as f64 * 0.05).collect();
    let y: Vec<f64> = rt
        .iter()
        .map(|&t| if (1.0..1.2).contains(&t) { 400.0 } else { 0.0 })
        .collect();
    (rt, y)
}

#[test]
fn the_cycle_is_the_median_spacing_inside_the_window_in_seconds() {
    let (rt, _) = trace();
    assert_eq!(round(cycle_s(&rt, 1.0, 1.2).unwrap(), 6), 3.0);
    // a window with no pair of points falls back to the whole trace
    assert_eq!(round(cycle_s(&rt, 1.01, 1.02).unwrap(), 6), 3.0);
}

#[test]
fn a_peak_of_known_ions_gives_its_ions_height_and_a_poisson_s_n() {
    let (rt, y) = trace();
    // one point accumulates ions for 5 ms: 400 cps are 2 ions a point, four points inside [1.0, 1.15]
    let seconds = 0.005;
    let area_cps_s = 4.0 * 400.0 * 3.0;
    let p = peak_ions(&rt, &y, (1.0, 1.15), area_cps_s, 400.0, (seconds, seconds));
    assert_eq!(p.height, 2.0);
    assert_eq!(p.area, Some(8.0));
    assert!(p.sn.unwrap() > 0.0);
}
