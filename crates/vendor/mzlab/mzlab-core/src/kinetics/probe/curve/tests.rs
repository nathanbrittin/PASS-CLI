use super::*;

fn series(rate: impl Fn(f64) -> f64) -> Vec<Run> {
    [0.5, 1., 2., 4., 4., 8., 16., 32.]
        .map(|c| Run {
            concentration: c,
            rate: rate(c),
            se: 0.1,
        })
        .to_vec()
}

#[test]
fn recovers_saturation_and_scales_with_the_concentration_unit() {
    for scale in [1e-6, 1., 1e6] {
        let mut rows = series(|c| 12. * c / (4. + c));
        for r in &mut rows {
            r.concentration *= scale;
        }
        let Fit::Saturation {
            rmax,
            k,
            k_interval: [lo, hi],
        } = fit(&rows).unwrap()
        else {
            panic!()
        };
        assert!((rmax - 12.).abs() < 1e-8);
        assert!((k / scale - 4.).abs() < 1e-8);
        assert!(lo < k && hi > k);
        for edge in [lo, hi] {
            assert!((profile(&rows, edge).cost - DELTA).abs() < 1e-8);
        }
    }
}

#[test]
fn straight_and_unresolved_series_give_only_the_slope() {
    for curvature in [0., 0.00001] {
        let rows = series(|c| 2. * c / (1. + curvature * c));
        let Fit::Slope { slope, interval } = fit(&rows).unwrap() else {
            panic!()
        };
        assert!((slope - 2.).abs() < 0.001);
        assert!(interval[0] < 2. && interval[1] > 2.);
    }
    assert!(matches!(fit(&series(|_| 5.)), Some(Fit::Plateau)));
}

#[test]
fn rejects_missing_information_instead_of_fabricating_a_constant() {
    let mut rows = series(|c| c);
    assert!(fit(&rows[..2]).is_none());
    rows[2] = rows[0];
    assert!(fit(&rows[..3]).is_none());
    rows[2].se = 0.;
    assert!(fit(&rows).is_none());
    rows[2].se = 1.;
    rows[2].rate = f64::NAN;
    assert!(fit(&rows).is_none());
}

#[test]
fn profile_interval_covers_the_half_rate_concentration_in_noisy_series() {
    let mut rng = crate::rng::SplitMix64(9302);
    let mut uniform = || ((rng.next() >> 12) as f64 + 0.5) / 4503599627370496.;
    let mut covered = 0;
    for _ in 0..500 {
        let mut rows = series(|c| 12. * c / (4. + c));
        for r in &mut rows {
            r.se = 0.05 + r.rate * 0.02;
            let z = libm::sqrt(-2. * libm::log(uniform()))
                * libm::cos(std::f64::consts::TAU * uniform());
            r.rate += z * r.se;
        }
        let Fit::Saturation {
            k_interval: [lo, hi],
            ..
        } = fit(&rows).unwrap()
        else {
            panic!()
        };
        covered += usize::from(lo <= 4. && 4. <= hi);
    }
    // 475 expected, binomial standard deviation just under five.
    assert!((460..=490).contains(&covered), "covered {covered}/500");
}

#[test]
fn a_run_with_poor_precision_does_not_drive_the_fit() {
    let mut rows = series(|c| 12. * c / (4. + c));
    rows[3].rate += 5.;
    rows[3].se = 100.;
    let Fit::Saturation { k, .. } = fit(&rows).unwrap() else {
        panic!()
    };
    assert!((k - 4.).abs() < 0.0001);
}
