//! Blank and sample contrasts for independent rates with known standard errors.
//! The probe constant is treated as fixed and must use the reciprocal of the
//! concentration and time units used for both series.

use super::curve::{fit, Fit, Run};

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Maximum {
    Shared,
    Separate,
}

/// Rmax is in concentration per time. K is in concentration units.
#[derive(Clone, Copy, Debug)]
pub struct Matrix {
    pub rmax: f64,
    pub k: f64,
}

/// Blank first, sample second. The signed difference is sample minus blank.
/// The approximate 95% interval uses local Gaussian error propagation.
#[derive(Debug)]
pub struct Contrast<'a> {
    pub matrices: [Matrix; 2],
    pub maximum: Maximum,
    pub probe_constant: f64,
    pub source: &'a str,
    pub scavenging: [f64; 2],
    pub difference: f64,
    pub interval: [f64; 2],
}

fn resolved(runs: &[Run]) -> Option<Matrix> {
    match fit(runs)? {
        Fit::Saturation { rmax, k, .. } => Some(Matrix { rmax, k }),
        _ => None,
    }
}

// Weighted derivatives with respect to Rmax and K for one matrix.
// Eliminate the K column before solving for the common amplitude.
struct Block {
    cost: f64,
    info: f64,
    score: f64,
    kk: f64,
    coupling: f64,
    step: f64,
}

fn block(runs: &[Run], m: Matrix) -> Option<Block> {
    let (mut aa, mut ak, mut kk) = (0., 0., 0.);
    let (mut cost, mut a, mut k) = (0., 0., 0.);
    for r in runs {
        let shape = r.concentration / (r.concentration + m.k);
        let residual = (r.rate - m.rmax * shape) / r.se;
        let x = shape / r.se;
        let y = -m.rmax * x / (r.concentration + m.k);
        cost += residual * residual;
        aa += x * x;
        ak += x * y;
        kk += y * y;
        a += x * residual;
        k += y * residual;
    }
    let coupling = ak / kk;
    let info = aa - coupling * ak;
    let score = a - coupling * k;
    let step = k / kk;
    (info > aa * 1e-12
        && kk > 0.
        && [cost, info, score, kk, coupling, step]
            .iter()
            .all(|v| v.is_finite()))
    .then_some(Block {
        cost,
        info,
        score,
        kk,
        coupling,
        step,
    })
}

fn shared(series: [&[Run]; 2], mut m: [Matrix; 2]) -> Option<[Matrix; 2]> {
    let mean = 0.5 * m[0].rmax + 0.5 * m[1].rmax;
    for item in &mut m {
        item.rmax = mean;
    }
    for _ in 0..80 {
        let b = [block(series[0], m[0])?, block(series[1], m[1])?];
        let da = (b[0].score + b[1].score) / (b[0].info + b[1].info);
        let dk = b.each_ref().map(|v| v.step - v.coupling * da);
        // Stop when the predicted weighted cost reduction is below roundoff in the residuals.
        let gain = da * da * (b[0].info + b[1].info)
            + b.iter().map(|v| v.step * v.step * v.kk).sum::<f64>();
        if gain <= 1e-12 {
            return Some(m);
        }
        m = (0..32).find_map(|j| {
            let scale = 1. / f64::from(1u32 << j);
            let next = [0, 1].map(|i| Matrix {
                rmax: m[i].rmax + scale * da,
                k: m[i].k + scale * dk[i],
            });
            if next.iter().any(|v| v.rmax <= 0. || v.k <= 0.) {
                return None;
            }
            let cost = block(series[0], next[0])?.cost + block(series[1], next[1])?.cost;
            (cost <= b[0].cost + b[1].cost).then_some(next)
        })?;
    }
    None
}

/// Require independently resolved curvature in both matrices. If either
/// admits a straight line or a plateau, use curve::fit for that series and
/// do not infer scavenging from a forced common maximum.
pub fn compare<'a>(
    blank: &[Run],
    sample: &[Run],
    maximum: Maximum,
    probe_constant: f64,
    source: &'a str,
) -> Option<Contrast<'a>> {
    if !probe_constant.is_finite() || probe_constant <= 0. || source.trim().is_empty() {
        return None;
    }
    let mut matrices = [resolved(blank)?, resolved(sample)?];
    if maximum == Maximum::Shared {
        matrices = shared([blank, sample], matrices)?;
    }
    let b = block(blank, matrices[0])?;
    let s = block(sample, matrices[1])?;
    // The inverse normal matrix gives conditional K variances plus the
    // uncertainty in the amplitude(s). A common amplitude induces covariance.
    let extra = match maximum {
        Maximum::Shared => {
            let d = s.coupling - b.coupling;
            d * d / (b.info + s.info)
        }
        Maximum::Separate => b.coupling * b.coupling / b.info + s.coupling * s.coupling / s.info,
    };
    let half = 1.959963984540054 * probe_constant * libm::sqrt(1. / b.kk + 1. / s.kk + extra);
    let scavenging = matrices.map(|v| v.k * probe_constant);
    let difference = (matrices[1].k - matrices[0].k) * probe_constant;
    let interval = [difference - half, difference + half];
    (scavenging.iter().all(|x| x.is_finite() && *x > 0.)
        && interval[0].is_finite()
        && interval[1].is_finite()
        && interval[0] < difference
        && difference < interval[1])
        .then_some(Contrast {
            matrices,
            maximum,
            probe_constant,
            source,
            scavenging,
            difference,
            interval,
        })
}

#[cfg(test)]
mod tests;
