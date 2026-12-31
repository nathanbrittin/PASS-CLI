use super::*;

fn points(channel: &[i32], count: &[i32], per_bin: &[usize]) -> Points {
    Points {
        channel: channel.to_vec(),
        count: count.to_vec(),
        per_bin: per_bin.to_vec(),
    }
}

#[test]
fn a_few_counts_more_in_the_dat_do_not_part_the_two() {
    // two channels over three bins, the first of them in two; the DAT has 3 counts more, as on a Cyclic IMS
    let p = points(&[10, 40, 10, 41], &[5, 7, 6, 0], &[2, 0, 2]);
    let mut y = [14.0, 7.0];
    let f = frame(&p, 0.5, &[100.0, 200.0], &mut y).unwrap();
    assert_eq!(f.mz, [100.0, 100.0, 200.0]);
    assert_eq!(f.intensity, vec![5.0, 6.0, 7.0].into());
    assert_eq!(f.mobility, vec![0.0, 1.0, 0.0].into());
    assert_eq!(y, [11.0, 7.0]);
}

#[test]
fn a_frame_of_other_points_is_refused_and_leaves_the_spectrum() {
    let p = points(&[10, 40], &[500, 700], &[2]);
    let mut y = [500.0, 700.0, 1.0];
    assert!(frame(&p, 0.5, &[1.0, 2.0, 3.0], &mut y).is_none());
    let mut y = [500.0, 900.0];
    assert!(frame(&p, 0.5, &[1.0, 2.0], &mut y).is_none());
    assert_eq!(y, [500.0, 900.0]);
    for (c, n) in [
        ([10, i32::MAX], [1, 1]),
        ([10, -4], [1, 1]),
        ([10, 40], [1, -1]),
    ] {
        assert!(frame(&points(&c, &n, &[2]), 0.5, &[1.0, 2.0], &mut [1.0, 1.0]).is_none());
    }
}

#[test]
fn a_frame_without_points_goes_with_an_empty_spectrum() {
    let p = points(&[9], &[0], &[1]);
    assert!(frame(&p, 0.5, &[], &mut []).unwrap().mz.is_empty());
    assert!(frame(&p, 0.5, &[1.0], &mut [1.0]).is_none());
}
