//! The plugs of a flow injection run on invented traces: how many, where, and which part of the stream is their background.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::plugs;

/// 300 scans of 0.01 min: a stream of 1000 with a ripple of 2 %, and plugs (start, length, height) with a tail.
fn trace(at: &[(usize, usize, f64)]) -> (Vec<f64>, Vec<f64>) {
    let rt: Vec<f64> = (0..300).map(|i| i as f64 * 0.01).collect();
    let y = (0..300)
        .map(|i| {
            let ripple = 1.0 + 0.02 * ((i * 7 % 13) as f64 / 6.0 - 1.0);
            let sample: f64 = at
                .iter()
                .map(|&(from, n, h)| match i {
                    _ if i < from => 0.0,
                    _ if i < from + n => h,
                    _ => h * (-((i - from - n) as f64) / 5.0).exp(),
                })
                .sum();
            (1000.0 + sample) * ripple
        })
        .collect();
    (rt, y)
}

#[test]
fn each_injection_is_a_plug_with_the_stream_before_it() {
    let (rt, y) = trace(&[(50, 20, 20000.0), (130, 20, 9000.0), (210, 20, 21000.0)]);
    let (found, base) = plugs(&rt, &y);
    assert!((base - 1000.0).abs() < 30.0, "{base}");
    assert_eq!(found.len(), 3, "{found:?}");
    for (p, from) in found.iter().zip([0.5, 1.3, 2.1]) {
        assert!((p.window.0 - from).abs() < 0.011, "{p:?}");
        assert!((p.window.1 - from - 0.22).abs() < 0.02, "{p:?}");
        assert!(p.span.1 > p.window.1 + 0.05, "{p:?}");
        let (a, b) = p.background.unwrap();
        assert!(b < p.span.0 && b - a > 0.1 && a >= from - 0.5, "{p:?}");
    }
}

#[test]
fn a_plug_from_the_first_scan_takes_the_stream_after_its_tail() {
    let (rt, y) = trace(&[(0, 60, 20000.0)]);
    let (found, _) = plugs(&rt, &y);
    let [p] = found.as_slice() else {
        panic!("{found:?}")
    };
    let (a, b) = p.background.unwrap();
    assert!(a > p.span.1 + 0.2 && b == rt[299], "{p:?}");
}

#[test]
fn a_steady_signal_a_wobble_and_a_spike_are_no_injection() {
    let (rt, steady) = trace(&[]);
    assert!(plugs(&rt, &steady).0.is_empty());
    let slow: Vec<f64> = (0..300)
        .map(|i| 1000.0 * (1.0 + 0.2 * (i as f64 / 40.0).sin()))
        .collect();
    assert!(plugs(&rt, &slow).0.is_empty());
    let mut spike = steady.clone();
    spike[100] = 90000.0;
    assert!(plugs(&rt, &spike).0.is_empty());
    assert!(plugs(&rt[..5], &steady[..5]).0.is_empty());
}

#[test]
fn a_plug_with_an_uneven_top_is_one() {
    let (rt, mut y) = trace(&[(80, 60, 20000.0)]);
    for (i, v) in y.iter_mut().enumerate().skip(100).take(8) {
        *v *= if i % 2 == 0 { 0.8 } else { 0.7 };
    }
    let (found, _) = plugs(&rt, &y);
    assert_eq!(found.len(), 1, "{found:?}");
    assert!((found[0].window.1 - 1.42).abs() < 0.03, "{found:?}");
}
