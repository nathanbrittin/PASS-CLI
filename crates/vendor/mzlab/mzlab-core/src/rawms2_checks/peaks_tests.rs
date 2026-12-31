//! The peaks of invented profile scans: one point for each, with and without the zeros between them.
use super::pick;

/// Gaussian peaks (centre, height) of 4 mDa sigma on a 1 mDa grid; `zeros` keeps the empty points between them.
fn profile(peaks: &[(f64, f64)], zeros: bool) -> Vec<(f64, f64)> {
    (0..2000)
        .map(|i| 300.0 + f64::from(i) * 1e-3)
        .map(|x| {
            let y: f64 = peaks
                .iter()
                .map(|(c, h)| h * libm::exp(-0.5 * ((x - c) / 4e-3).powi(2)))
                .sum();
            (x, if y < 1.0 { 0.0 } else { y })
        })
        .filter(|p| zeros || p.1 > 0.0)
        .collect()
}

#[test]
fn each_profile_peak_is_one_point_with_or_without_the_zeros() {
    let want = [(300.5004, 1e5), (300.9, 2e4), (300.94, 5e4)];
    for zeros in [true, false] {
        let got = pick(profile(&want, zeros));
        assert_eq!(got.len(), 3, "{got:?}");
        for (g, w) in got.iter().zip(&want) {
            assert!(
                (g.0 - w.0).abs() < 2e-4 && (g.1 / w.1 - 1.0).abs() < 0.02,
                "{g:?}"
            );
        }
    }
}

#[test]
fn a_dip_on_the_flank_is_not_a_second_peak_and_an_empty_stretch_has_none() {
    let mut v = profile(&[(300.5, 1e5)], true);
    v[503].1 *= 0.8;
    assert_eq!(pick(v).len(), 1);
    assert!(pick(vec![]).is_empty());
    assert!(pick(vec![(300.0, 0.0), (300.1, 0.0)]).is_empty());
    assert_eq!(pick(vec![(300.0, 7.0)]), [(300.0, 7.0)]);
}
