use super::*;

/// An axis of m/z 100-220 in steps of 0.1.
fn axis() -> Axis {
    let mut status = [0u8; 18];
    status[14] = 100;
    status[16] = 220;
    Axis::of(&status, 12 + 1201 + 14).expect("a range and enough samples")
}

/// Samples with a triangle 400 high and 4 samples from its middle to its foot, over `base`.
fn triangle(middle: usize, base: u64) -> Vec<u64> {
    (0..1227usize)
        .map(|j| base + 100 * 4u64.saturating_sub(j.abs_diff(middle) as u64))
        .collect()
}

#[test]
fn a_range_that_is_not_one_or_a_record_of_margins_alone_has_no_axis() {
    let mut status = [0u8; 18];
    assert_eq!(Axis::of(&status, 1227), None);
    status[16] = 220;
    assert!(Axis::of(&status, 28).is_some());
    assert_eq!(Axis::of(&status, 27), None);
    assert_eq!(Axis::of(&status[..17], 1227), None);
}

#[test]
fn the_distance_is_that_of_the_middle_of_the_peak_from_the_ion() {
    let a = axis();
    // sample 12 is m/z 100, sample 412 is m/z 140
    for (mz, want) in [(140.0, 0.0), (139.8, 0.2), (140.5, -0.5)] {
        let d = a.distance(&triangle(412, 5), mz).expect("a clear peak");
        assert!((d - want).abs() < 1e-6, "{mz}: {d}");
    }
    // no peak, a peak lost in the background, a window past either end
    assert_eq!(a.distance(&triangle(412, 5), 180.0), None);
    assert_eq!(a.distance(&triangle(412, 900), 140.0), None);
    assert_eq!(a.distance(&triangle(12, 5), 100.0), None);
    assert_eq!(a.distance(&triangle(1212, 5), 220.0), None);
}

#[test]
fn a_ranked_value_is_the_one_of_the_sorted_list() {
    let v: Vec<u64> = (0..50).map(|k| k * 7919 % 31 * 1000).collect();
    let mut sorted = v.clone();
    sorted.sort_unstable();
    for (k, want) in sorted.iter().enumerate() {
        assert_eq!(ranked(&v, k), *want, "{k}");
    }
    assert_eq!(ranked(&[], 0), 0);
}
