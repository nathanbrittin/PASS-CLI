//! Unit tests on invented bytes: the runs of a scan and the calibration curve. Whole files: `tests/shimadzu_ittof.rs`.
use super::calibration::Calibration;
use super::record::{counts, profile, Head, HEAD};

fn scan(samples: u32, words: &[u16]) -> Vec<u8> {
    let mut b = vec![0u8; HEAD];
    b[22] = 1;
    b[144..148].copy_from_slice(&samples.to_le_bytes());
    b[154] = 2;
    b[164..168].copy_from_slice(&(words.len() as u32).to_le_bytes());
    b.extend(words.iter().flat_map(|w| w.to_le_bytes()));
    b
}

fn points(samples: u32, words: &[u16]) -> Option<Vec<(u32, u64)>> {
    let b = scan(samples, words);
    profile(&Head::of(&b)?, &b)
}

#[test]
fn a_run_stands_between_two_empty_samples() {
    // samples 3 and 4, a gap of one, sample 6, a gap of three, sample 10 at the end
    let w = [3, 0x8002, 5, 7, 1, 0x8001, 9, 3, 0x8001, 4, 0x8000];
    let want = vec![
        (2, 0),
        (3, 10),
        (4, 14),
        (5, 0),
        (6, 18),
        (7, 0),
        (9, 0),
        (10, 8),
    ];
    assert_eq!(points(11, &w), Some(want));
    // two runs with nothing between them, from the first sample
    assert_eq!(
        points(3, &[0x8001, 1, 0x8001, 2, 1]),
        Some(vec![(0, 2), (1, 4), (2, 0)])
    );
    assert_eq!(points(9, &[9, 0x8000]), Some(vec![]));
}

#[test]
fn words_that_do_not_end_on_the_axis_are_refused() {
    assert_eq!(points(12, &[3, 0x8002, 5, 7]), None);
    assert_eq!(points(4, &[3, 0x8002, 5, 7]), None);
    // a run longer than the words
    assert_eq!(points(5, &[3, 0x8002, 5]), None);
    let b = scan(5, &[5, 0x8000]);
    let h = Head::of(&b).unwrap();
    assert!(counts(&h, &b[..b.len() - 1], |_, _| ()).is_none());
    assert!(Head::of(&b[..HEAD - 1]).is_none());
}

#[test]
fn the_curve_is_the_parabola_of_the_ions() {
    let root = |t: f64| 0.05 + 4e-4 * t + 3e-10 * t * t;
    let ions: Vec<(f64, f64)> = [30e3, 45e3, 52e3, 60e3, 71e3]
        .iter()
        .map(|&t| (root(t).powi(2), t))
        .collect();
    let c = Calibration::through(&ions).unwrap();
    assert!(c.residual < 1e-6, "{}", c.residual);
    for t in [15e3, 50e3, 90e3] {
        assert!((c.mz(t) / root(t).powi(2) - 1.0).abs() < 1e-10);
    }
    assert!(Calibration::through(&ions[..2]).is_none());
    let mut wrong = ions;
    wrong.swap(1, 2);
    assert!(Calibration::through(&wrong).is_none());
}
