use super::*;

fn grid(cols: &[(usize, f32)], nrt: usize, nmz: usize) -> Vec<f32> {
    let mut m = vec![0.0; nrt * nmz];
    for &(j, v) in cols {
        m[(nrt / 2) * nmz + j] = v;
    }
    m
}

#[test]
fn takes_the_highest_columns_in_mz_order() {
    let m = grid(&[(2, 5.0), (5, 9.0), (8, 7.0), (11, 1.0)], 6, 14);
    let p = pick(&m, 6, 14, 3, 0);
    assert_eq!(p.iter().map(|p| p.col).collect::<Vec<_>>(), vec![2, 5, 8]);
    assert_eq!(p[1].row, 3);
}

#[test]
fn adjacent_nominal_channels_are_independent() {
    let m = [9.0, 5.0];
    let p = pick(&m, 1, 2, 15, 0);
    assert_eq!(p.iter().map(|p| p.col).collect::<Vec<_>>(), vec![0, 1]);
    assert_eq!(pick(&m, 1, 2, 1, 0)[0].col, 0);
}

#[test]
fn a_spread_peak_is_one_channel_and_empty_columns_are_never_picked() {
    let m = grid(&[(4, 3.0), (5, 9.0), (6, 4.0)], 4, 10);
    assert_eq!(pick(&m, 4, 10, 15, 2).len(), 1);
    let m = grid(&[(3, 5.0), (7, 4.0)], 4, 10);
    assert_eq!(
        pick(&m, 4, 10, 15, 3)
            .iter()
            .map(|p| p.col)
            .collect::<Vec<_>>(),
        vec![3, 7]
    );
    assert!(pick(&[0.0; 40], 4, 10, 5, 0).is_empty());
}

#[test]
fn the_separation_drops_the_lower_of_two_close_peaks() {
    let m = grid(&[(3, 5.0), (5, 4.0), (9, 2.0)], 4, 12);
    assert_eq!(
        pick(&m, 4, 12, 15, 2)
            .iter()
            .map(|p| p.col)
            .collect::<Vec<_>>(),
        vec![3, 9]
    );
}

#[test]
fn flat_shoulders_are_not_peaks_on_fine_grids() {
    let m = [0., 5., 5., 5., 9., 0., 0., 0., 4., 0.];
    let cols = |m: &[f32], sep| {
        pick(m, 1, m.len(), 3, sep)
            .into_iter()
            .map(|p| p.col)
            .collect::<Vec<_>>()
    };
    assert_eq!(cols(&m, 2), [4, 8]);
    assert_eq!(cols(&m[..4], 2), [1]);
    assert_eq!(cols(&m[..4], 0), [1, 2, 3]);
}
