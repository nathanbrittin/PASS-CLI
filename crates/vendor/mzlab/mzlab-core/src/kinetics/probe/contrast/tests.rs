use super::*;

fn series(a: f64, k: f64) -> [Run; 8] {
    [0.5, 1., 2., 4., 4., 8., 16., 32.].map(|c| Run {
        concentration: c,
        rate: a * c / (c + k),
        se: 0.1,
    })
}

#[test]
fn contrast_matches_independent_full_jacobian_inverse() {
    let blank = series(12., 4.);
    let sample = series(12., 7.);
    // 1.96 (unrounded) times sqrt(v' (J' W J)^-1 v), v = (0 [0] -2 2).
    for (mode, half) in [
        (Maximum::Shared, 0.5238737166550296),
        (Maximum::Separate, 1.0299112187612849),
    ] {
        let fit = compare(&blank, &sample, mode, 2., "synthetic").unwrap();
        assert_eq!(fit.source, "synthetic");
        assert!((fit.difference - 6.).abs() < 1e-8);
        assert!((fit.interval[1] - 6. - half).abs() < 1e-8);
        let rev = compare(&sample, &blank, mode, 2., "synthetic").unwrap();
        assert!((rev.interval[0] + fit.interval[1]).abs() < 1e-8);
    }
}

#[test]
fn maxima_are_constrained_only_when_requested() {
    let blank = series(12., 4.);
    let sample = series(13., 7.);
    let separate = compare(&blank, &sample, Maximum::Separate, 2., "fixture").unwrap();
    assert!((separate.scavenging[1] - 14.).abs() < 1e-8);
    let common = compare(&blank, &sample, Maximum::Shared, 2., "fixture").unwrap();
    let [a, b] = common.matrices;
    assert_eq!(a.rmax, b.rmax);
    assert!(a.rmax > 12. && a.rmax < 13.);
    assert!(a.k > 4. && b.k < 7.);
}

#[test]
fn no_contrast_from_unresolved_or_unsourced_rates() {
    let good = series(12., 4.);
    for invalid in [0., -1., f64::INFINITY, f64::NAN] {
        assert!(compare(&good, &good, Maximum::Shared, invalid, "fixture").is_none());
    }
    assert!(compare(&good, &good, Maximum::Separate, 1., " ").is_none());
    let line = good.map(|r| Run {
        rate: 2. * r.concentration,
        ..r
    });
    for mode in [Maximum::Shared, Maximum::Separate] {
        assert!(compare(&line, &good, mode, 1., "fixture").is_none());
        assert!(compare(&good, &series(12., 0.), mode, 1., "fixture").is_none());
    }
}

#[test]
fn interval_coverage_on_resolved_synthetic_pairs() {
    let mut rng = crate::rng::SplitMix64(930205);
    let mut uniform = || ((rng.next() >> 12) as f64 + 0.5) / 4503599627370496.;
    let mut noisy = |k| {
        series(12., k).map(|mut r| {
            let z = libm::sqrt(-2. * libm::log(uniform()))
                * libm::cos(std::f64::consts::TAU * uniform());
            r.rate += z * r.se;
            r
        })
    };
    for mode in [Maximum::Shared, Maximum::Separate] {
        let mut covered = 0;
        for _ in 0..500 {
            let fit = compare(&noisy(4.), &noisy(7.), mode, 2., "fixture").unwrap();
            covered += usize::from(fit.interval[0] <= 6. && 6. <= fit.interval[1]);
        }
        // Three binomial standard deviations around nominal 95%.
        assert!((460..=490).contains(&covered), "{mode:?} {covered}");
    }
}
