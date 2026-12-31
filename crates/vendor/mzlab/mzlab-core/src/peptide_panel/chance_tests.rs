//! Invented traces: the size of one ion, and what chance alone explains.

use super::*;

/// The heights of a trace that counts whole ions of one size.
fn counts(ion: f64, ions: &[u32]) -> Vec<f64> {
    ions.iter().map(|n| ion * f64::from(*n)).collect()
}

fn near(found: Option<f64>, wanted: f64) {
    let v = found.expect("the trace shows one ion");
    assert!((v / wanted - 1.0).abs() < 0.01, "{v} for {wanted}");
}

#[test]
fn the_step_of_the_ladder_is_one_ion() {
    near(one_ion(&counts(40.0, &[0, 1, 2, 5, 9, 14, 8, 3, 0])), 40.0);
    // no point holds a single ion, the step still shows it
    near(one_ion(&counts(40.0, &[3, 4, 6, 9, 14, 8, 5])), 40.0);
    // a maker that rounds the values
    near(one_ion(&[33.0, 67.0, 100.0, 133.0, 200.0, 0.0]), 33.0);
}

#[test]
fn a_very_weak_trace_has_few_heights_and_still_shows_one_ion() {
    near(one_ion(&counts(40.0, &[0, 1, 0, 1, 2, 2, 1, 0])), 40.0);
    near(one_ion(&counts(40.0, &[1, 0, 1, 1, 0, 0, 1, 1])), 40.0);
    assert_eq!(one_ion(&counts(40.0, &[0, 1, 0, 1, 0])), None);
}

#[test]
fn pulses_of_any_height_give_the_middle_of_the_lone_ones() {
    let y = [
        0.0, 9.0, 0.0, 11.0, 0.0, 10.0, 0.0, 10.4, 0.0, 30.03, 52.17, 21.0, 0.0, 9.7, 0.0,
    ];
    near(one_ion(&y), 10.0);
    // a smooth trace that never touches zero says nothing
    let smooth: Vec<f64> = (0..50)
        .map(|i| 500.0 + 0.37 * f64::from(i) * f64::from(i))
        .collect();
    assert_eq!(one_ion(&smooth), None);
    assert_eq!(one_ion(&[0.0; 9]), None);
}

#[test]
fn few_ions_allow_a_lower_correlation_than_many() {
    let peak = [0u32, 1, 3, 6, 8, 6, 3, 1, 0];
    let of = |times: u32| {
        let many: Vec<u32> = peak.iter().map(|n| n * times).collect();
        let c = Chance {
            ion: 1.0,
            noise: 0.0,
        };
        let part = c.part(&counts(1.0, &many));
        lowest_r([part, part], peak.len())
    };
    assert!(of(1) < 0.5, "{}", of(1));
    assert!(of(1000) > 0.99, "{}", of(1000));
}

#[test]
fn two_heights_are_apart_only_beyond_chance() {
    let c = Chance {
        ion: 10.0,
        noise: 0.0,
    };
    // 9 ions and 4 ions; 900 and 400
    assert!(!c.apart(90.0, 40.0));
    assert!(c.apart(9000.0, 4000.0));
}
