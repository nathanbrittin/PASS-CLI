//! Single-series competition kinetics with independent, known rate standard errors.
//! Concentrations use one unit throughout. Rates use that unit per unit time.
//! A bootstrap interval from a decay fit is not a known standard error.

/// One run at a positive prepared concentration.
#[derive(Clone, Copy)]
pub struct Run {
    pub concentration: f64,
    pub rate: f64,
    pub se: f64,
}

/// A finite K requires distinguishing the curve from both limiting models.
#[derive(Debug)]
pub enum Fit {
    /// R = Rmax C / (C + K). K and its approximate 95% profile interval
    /// have concentration units. Rmax has rate units.
    Saturation {
        rmax: f64,
        k: f64,
        k_interval: [f64; 2],
    },
    /// The data admit the straight line through zero. The interval for its
    /// slope (inverse time) is conditional on that linear model.
    Slope { slope: f64, interval: [f64; 2] },
    /// A constant rate fits as well. The low-concentration slope is unknown.
    Plateau,
}

// 95th percentile of chi-square with one degree of freedom.
const DELTA: f64 = 3.841458820694124;

struct Profile {
    amplitude: f64,
    information: f64,
    cost: f64,
}

// Eliminate the amplitude exactly for a fixed shape. Use a separate linear
// shape at infinity so a search bound can never become a reported K.
fn profile(runs: &[Run], k: f64) -> Profile {
    let shape = |r: &Run| {
        if k.is_infinite() {
            r.concentration
        } else {
            1. / (1. + k / r.concentration)
        }
    };
    let mut information = 0.;
    let mut cross = 0.;
    for r in runs {
        let x = shape(r) / r.se;
        information += x * x;
        cross += x * (r.rate / r.se);
    }
    let amplitude = (cross / information).max(0.);
    let cost = runs
        .iter()
        .map(|r| {
            let z = (r.rate - amplitude * shape(r)) / r.se;
            z * z
        })
        .sum();
    Profile {
        amplitude,
        information,
        cost,
    }
}

fn slope(p: Profile) -> Option<Fit> {
    let slope = p.amplitude;
    let half = libm::sqrt(DELTA / p.information);
    (slope > 0. && half > 0. && (slope + half).is_finite()).then_some(Fit::Slope {
        slope,
        interval: [(slope - half).max(0.), slope + half],
    })
}

fn boundary(runs: &[Run], mut inside: f64, mut outside: f64, cutoff: f64) -> f64 {
    for _ in 0..64 {
        let mid = (inside + outside) * 0.5;
        if profile(runs, libm::exp(mid)).cost <= cutoff {
            inside = mid;
        } else {
            outside = mid;
        }
    }
    libm::exp(inside)
}

/// Fit one matrix. Keep replicate runs separate. Require three distinct
/// positive concentrations. Invalid input or unresolved numerical bounds
/// return None, never a fitted value at the edge of the search.
pub fn fit(runs: &[Run]) -> Option<Fit> {
    let mut min = f64::INFINITY;
    let mut max: f64 = 0.;
    for r in runs {
        if ![r.concentration, r.se]
            .iter()
            .all(|v| v.is_finite() && *v > 0.)
            || !r.rate.is_finite()
        {
            return None;
        }
        min = min.min(r.concentration);
        max = max.max(r.concentration);
    }
    if !runs
        .iter()
        .any(|r| r.concentration > min && r.concentration < max)
    {
        return None;
    }
    let line = profile(runs, f64::INFINITY);
    let flat = profile(runs, 0.);
    if !line.cost.is_finite() || !flat.cost.is_finite() {
        return None;
    }

    // Locate the best basin on a log scale before local refinement.
    let low = libm::log(min) - 24.;
    let high = libm::log(max) + 24.;
    if libm::exp(low) == 0. || !libm::exp(high).is_finite() {
        return None;
    }
    let cost = |x| profile(runs, libm::exp(x)).cost;
    let mut best = low;
    let mut least = cost(low);
    let mut x = low;
    while x < high {
        x = (x + 0.5).min(high);
        let v = cost(x);
        if v < least {
            best = x;
            least = v;
        }
    }
    let mut a = (best - 0.5).max(low);
    let mut b = (best + 0.5).min(high);
    for _ in 0..64 {
        let d = (b - a) / 3.;
        if cost(a + d) < cost(b - d) {
            b -= d;
        } else {
            a += d;
        }
    }
    let center = (a + b) * 0.5;
    let k = libm::exp(center);
    let curve = profile(runs, k);
    let cutoff = curve.cost.min(line.cost).min(flat.cost) + DELTA;
    if line.cost <= cutoff {
        return slope(line);
    }
    if flat.cost <= cutoff {
        return Some(Fit::Plateau);
    }
    if !curve.amplitude.is_finite()
        || curve.amplitude <= 0.
        || !curve.cost.is_finite()
        || cost(low) <= cutoff
        || cost(high) <= cutoff
    {
        return None;
    }
    let lo = boundary(runs, center, low, cutoff);
    let hi = boundary(runs, center, high, cutoff);
    (lo < k && k < hi).then_some(Fit::Saturation {
        rmax: curve.amplitude,
        k,
        k_interval: [lo, hi],
    })
}

#[cfg(test)]
mod tests;
