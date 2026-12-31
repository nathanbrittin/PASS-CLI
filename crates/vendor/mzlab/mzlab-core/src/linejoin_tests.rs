//! Invented numbers.
use super::Together;

/// Lines from scans given as the lines each one shows.
fn of(scans: &[&[usize]]) -> Together {
    let mut t = Together::default();
    for (pos, lines) in scans.iter().enumerate() {
        lines.iter().for_each(|&k| t.see(pos, k));
    }
    t
}

#[test]
fn an_ion_that_crosses_a_border_is_one_line_with_all_its_intensity() {
    let t = of(&[&[0, 2], &[1, 2], &[0, 2], &[1, 2]]);
    let (mz, y) = t.join(&[300.0, 300.0006, 301.0], &[60.0, 40.0, 5.0], 5.0);
    assert_eq!(y, [100.0, 5.0]);
    assert!((mz[0] - 300.00024).abs() < 1e-9 && mz[1] == 301.0, "{mz:?}");
}

#[test]
fn two_ions_seen_together_stay_two_lines() {
    let t = of(&[&[0, 1], &[0, 1], &[0], &[0, 1]]);
    let (mz, y) = t.join(&[300.0, 300.0009], &[60.0, 40.0], 5.0);
    assert_eq!((mz.len(), y), (2, vec![60.0, 40.0]));
}

#[test]
fn a_line_outside_the_tolerance_or_of_one_scan_is_left() {
    let t = of(&[&[0], &[1]]);
    assert_eq!(t.join(&[300.0, 300.003], &[1.0, 1.0], 5.0).0.len(), 2);
    let one = of(&[&[0, 1, 2]]);
    let y = [3.0, 9.0, 1.0];
    assert_eq!(one.join(&[300.0, 300.0005, 300.001], &y, 10.0).1, y);
}

#[test]
fn the_tail_of_a_wide_scatter_joins_its_ion_and_a_farther_line_does_not() {
    // lines 4 ppm apart, tolerance 5: the tail at 8 ppm comes through its neighbour, the line at 12 ppm is beyond two tolerances
    let t = of(&[&[0], &[1], &[1], &[2], &[3], &[4]]);
    let mz: Vec<f64> = (0..5)
        .map(|i| 300.0 * (1.0 + 4e-6 * f64::from(i)))
        .collect();
    let (_, y) = t.join(&mz, &[2.0, 9.0, 3.0, 1.5, 1.0], 5.0);
    assert_eq!(y, [15.5, 1.0]);
}

#[test]
fn two_maxima_farther_than_the_tolerance_stay_two_lines() {
    let t = of(&[&[0], &[1], &[2]]);
    let mz = [300.0, 300.0012, 300.0024];
    assert_eq!(t.join(&mz, &[9.0, 1.0, 8.0], 5.0).1.len(), 2);
}

#[test]
fn far_lines_of_a_scan_are_not_counted_as_neighbours() {
    let t = of(&[&[0, 9], &[8, 9], &[4, 8]]);
    assert_eq!(t.shared[9], [1, 0, 0, 0, 0, 0, 0]);
    assert_eq!(t.shared[8], [0, 0, 0, 1, 0, 0, 0]);
    assert_eq!(t.scans[9], 2);
}

#[test]
fn a_precursor_with_one_decimal_is_every_one_that_rounds_to_it() {
    use crate::hrroutes::precursor_tol;
    assert_eq!(precursor_tol(250.2, 5.0), 0.0501);
    assert_eq!(precursor_tol(250.1734, 5.0), 250.1734 * 5.0 * 1e-6);
    assert_eq!(precursor_tol(100.1234, 5.0), 1e-3);
}
