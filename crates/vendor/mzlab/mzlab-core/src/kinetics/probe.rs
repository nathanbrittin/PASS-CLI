//! Initial disappearance rate of a probe with a known starting concentration.

pub mod contrast;
pub mod curve;

use super::{at_slowest, fit_decay, rate_grid, Value};

/// Rate and conditional 95% residual bootstrap interval in concentration per time unit.
#[derive(Debug)]
pub struct InitialRate {
    pub rate: f64,
    pub interval: [f64; 2],
}

/// For first-order decay, -dC/dt at the start is k times the prepared concentration.
/// Detector areas supply the shape only. The concentration is fixed independently of
/// the fit, so the same positive multiplier maps both quantiles of k to rate quantiles.
/// Return None for an unusable series or a decay at either search boundary.
pub fn initial_rate(
    times: &[f64],
    areas: &[f64],
    concentration: f64,
    seed: u32,
) -> Option<InitialRate> {
    if times.len() != areas.len()
        || times.len() < 5
        || !concentration.is_finite()
        || concentration <= 0.0
        || times.iter().any(|v| !v.is_finite())
        || areas.iter().any(|v| !v.is_finite() || *v < 0.0)
    {
        return None;
    }
    let first = super::earliest(times);
    let last = times.iter().copied().fold(first, f64::max);
    let peak = areas.iter().copied().fold(0.0, f64::max);
    if peak == 0.0
        || !(last - first).is_finite()
        || last - first < 1e-9
        || !times.iter().any(|&v| first < v && v < last)
    {
        return None;
    }
    let scaled: Vec<_> = areas.iter().map(|y| y / peak).collect();
    let fit = fit_decay(times, &scaled, 499, seed);
    let k = fit.get("k")?.f64()?;
    if at_slowest(times, k) || k >= rate_grid(times, 160).last()? * (1.0 - 1e-6) {
        return None;
    }
    let Value::Arr(bounds) = fit.get("k_ci")? else {
        return None;
    };
    let [lo, hi] = bounds.as_slice() else {
        return None;
    };
    let rate = k * concentration;
    let interval = [lo.f64()? * concentration, hi.f64()? * concentration];
    (rate.is_finite() && rate > 0.0 && interval.iter().all(|v| v.is_finite()))
        .then_some(InitialRate { rate, interval })
}

#[cfg(test)]
#[test]
fn prepared_concentration_sets_the_rate_even_for_a_delayed_first_sample() {
    let t = [4., 2., 3., 5., 6., 7.];
    let y = t.map(|x| 800.0 * libm::exp(-0.25 * x));
    let fit = initial_rate(&t, &y, 12., 7).unwrap();
    assert!((fit.rate - 3.).abs() < 1e-5);
    let shifted = initial_rate(&t.map(|x| x + 10.), &y.map(|v| v * 4.), 12., 7).unwrap();
    assert_eq!(shifted.rate, fit.rate);
    assert_eq!(shifted.interval, fit.interval);
}

#[cfg(test)]
#[test]
fn both_uncertainty_bounds_follow_the_prepared_concentration() {
    let t = [0., 1., 2., 3., 4., 5.];
    let y = [100., 82., 68., 54., 46., 36.];
    let a = initial_rate(&t, &y, 1., 12).unwrap();
    let b = initial_rate(&t, &y, 2., 12).unwrap();
    assert!(a.interval[0] < a.rate && a.rate < a.interval[1]);
    assert_eq!(b.rate, 2. * a.rate);
    assert_eq!(b.interval, a.interval.map(|x| 2. * x));
}

#[cfg(test)]
#[test]
fn missing_or_unresolved_decay_does_not_supply_a_rate() {
    let t = [0., 1., 2., 3., 4.];
    let y = [8., 5., 3., 2., 1.];
    for bad in [0., -1., f64::NAN, f64::INFINITY] {
        assert!(initial_rate(&t, &y, bad, 7).is_none());
    }
    for bad in [
        [1.; 5],
        [0.; 5],
        [1., 2., 3., 4., 5.],
        [1., 0., 0., 0., 0.],
        [8., 5., f64::NAN, 2., 1.],
        [8., 5., 3., 2., -1.],
    ] {
        assert!(initial_rate(&t, &bad, 1., 7).is_none(), "{bad:?}");
    }
    assert!(initial_rate(&t[..4], &y, 1., 7).is_none());
    assert!(initial_rate(&[0., 0., 1., 1., 1.], &y, 1., 7).is_none());
}
