//! Tests of `mapgrid.rs`: the axes of the map, its cells and the differences between two maps.

use super::*;

#[test]
fn rounding_goes_to_even() {
    assert_eq!(
        [0.5, 1.5, 2.5, -2.5, 2.4].map(py_round),
        [0.0, 2.0, 2.0, -2.0, 2.0]
    );
}

#[test]
fn nominal_cells_cover_whole_masses() {
    let (lo, hi, n) = map_cells(100.0, 500.0, 100);
    assert_eq!(
        (n, (lo * 10.0).round(), (hi * 10.0).round()),
        (81, 998.0, 5048.0)
    );
    assert_eq!(map_cells(150.0, 151.0, 4), (150.0, 151.0, 4));
}

#[test]
fn a_single_scan_at_a_whole_minute_has_an_axis() {
    let g = session_grid(&[0.0, 0.0], &[100.0, 500.0], true);
    assert_eq!((g.rt0, g.rt1, g.nrt), (0.0, 1.0, 50));
    assert_eq!(session_grid(&[0.2, 3.1], &[100.0, 500.0], true).rt1, 4.0);
}

#[test]
fn tolerant_difference_cancels_a_drift() {
    let (mut a, mut b) = (vec![0.0f32; 6], vec![0.0f32; 6]);
    a[2] = 100.0;
    b[3] = 100.0;
    assert_eq!(diff_tolerant(&a, &b, 6, 1, 1, 0)[2], 0.0);
    assert_eq!(diff_tolerant(&a, &b, 6, 1, 0, 0)[2], 100.0);
}

#[test]
fn tolerant_difference_cancels_a_drift_in_mz() {
    let (mut a, mut b) = (vec![0.0f32; 6], vec![0.0f32; 6]);
    a[2] = 100.0;
    b[3] = 100.0;
    assert_eq!(diff_tolerant(&a, &b, 1, 6, 0, 1)[2], 0.0);
    assert_eq!(diff_tolerant(&a, &b, 1, 6, 0, 0)[2], 100.0);
}

#[test]
fn the_median_of_a_column_is_the_one_of_its_sorted_values() {
    let mut seed = 5u64;
    for rows in [0usize, 1, 2, 3, 8, 33, 400, 1001] {
        let nmz = 7;
        let full: Vec<f32> = (0..rows * nmz)
            .map(|i| {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                let v = (seed >> 40) as f32 / 97.0;
                // columns with many equal values, with both zeros and with one infinite value too
                [
                    v,
                    v,
                    (v % 3.0).floor(),
                    0.0,
                    if v % 2.0 < 1.0 { -0.0 } else { 0.0 },
                    v,
                    -v,
                ][i % nmz]
            })
            .enumerate()
            .map(|(i, v)| if i == 5 { f32::INFINITY } else { v })
            .collect();
        let got = median_cols(&full, rows, nmz);
        for (j, got) in got.iter().enumerate() {
            let mut c: Vec<f32> = (0..rows).map(|r| full[r * nmz + j]).collect();
            crate::sortc::slice_by(&mut c, f32::total_cmp);
            let want = match rows {
                0 => 0.0,
                n if n % 2 == 1 => c[n / 2],
                n => (c[n / 2 - 1] + c[n / 2]) / 2.0,
            };
            assert_eq!(got.to_bits(), want.to_bits(), "{rows} rows, column {j}");
        }
    }
}
