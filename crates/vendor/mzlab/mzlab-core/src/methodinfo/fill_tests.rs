//! The fill time of a scan of the trap, on invented values.
use super::Fill;

const FIXED: Fill = Fill {
    ms: 20.0,
    dynamic: false,
    rate: 1000.0,
};

#[test]
fn a_scan_filled_for_the_reference_time_gives_it_back() {
    // a step of 0.05 Da at 1000 Da/s lasts 0.05 ms: one count is 20000 cps
    let t = FIXED.of_scan(&[[100.0, 400.0, 0.05, 20000.0]]);
    assert_eq!(t, Some(20.0));
}

#[test]
fn a_scan_filled_for_longer_has_a_smaller_scale() {
    let f = Fill {
        dynamic: true,
        ..FIXED
    };
    assert_eq!(f.of_scan(&[[100.0, 400.0, 0.05, 4000.0]]), Some(100.0));
    // a faster scan has a shorter step
    let fast = Fill { rate: 10000.0, ..f };
    assert_eq!(fast.of_scan(&[[100.0, 400.0, 0.05, 200000.0]]), Some(20.0));
}

#[test]
fn ranges_filled_for_different_times_have_no_common_one() {
    let r = [50.0, 200.0, 0.05, 20000.0];
    assert_eq!(
        FIXED.of_scan(&[r, [200.0, 500.0, 0.05, 20000.0]]),
        Some(20.0)
    );
    assert_eq!(FIXED.of_scan(&[r, [200.0, 500.0, 0.05, 10000.0]]), None);
}

#[test]
fn a_head_with_no_scale_or_step_says_nothing() {
    assert_eq!(FIXED.of_scan(&[]), None);
    assert_eq!(FIXED.of_scan(&[[100.0, 400.0, 0.05, 0.0]]), None);
    assert_eq!(FIXED.of_scan(&[[100.0, 400.0, 0.0, 20000.0]]), None);
}
