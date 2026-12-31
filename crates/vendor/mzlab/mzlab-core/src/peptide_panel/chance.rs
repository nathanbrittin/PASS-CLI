//! What chance alone explains in a weak trace: ions arrive one by one, so a peak of 20 ions never has its exact share or shape. The size of one ion
//! comes from the trace itself, whatever unit the maker writes.

use super::median;
use crate::srm::Trace;

/// A difference counts when it is this many times what chance explains.
pub(super) const TIMES: f64 = 3.0;
/// Fewest points that give the size of one ion.
const FEW: usize = 5;

/// The height one ion adds to a trace. Counts divided by a dwell time lie on a ladder: its step. A detector with pulses of any height has no ladder:
/// the middle of the points that stand alone between two zeros. `None` when the trace shows neither.
pub(super) fn one_ion(y: &[f64]) -> Option<f64> {
    let mut v: Vec<f64> = y.iter().copied().filter(|x| *x > 0.0).collect();
    crate::sortc::slice_by(&mut v, f64::total_cmp);
    let first = *v.first()?;
    let points = v.len();
    v.dedup();
    let step = v.windows(2).map(|w| w[1] - w[0]).fold(first, f64::min);
    // the makers round the values: a step a little shorter than the first value is that value
    let step = if step >= 0.8 * first { first } else { step };
    // a very weak trace has few heights, and all of them are whole numbers of ions
    let whole = |x: &f64| (x / step - (x / step).round()).abs() < 0.05;
    if step >= 0.05 * first && (v.len() >= FEW || points >= FEW && v.iter().all(whole)) {
        return Some(step);
    }
    let lone: Vec<f64> = (y.windows(3))
        .filter(|w| w[0] <= 0.0 && w[1] > 0.0 && w[2] <= 0.0)
        .map(|w| w[1])
        .collect();
    (lone.len() >= FEW).then(|| median(lone)).flatten()
}

/// The part of the variance of `y` that is the arrival of the ions and the noise.
fn random_part(y: &[f64], ion: f64, noise: f64) -> f64 {
    let n = y.len() as f64;
    let mean = y.iter().sum::<f64>() / n;
    let whole = y.iter().map(|x| (x - mean) * (x - mean)).sum::<f64>() / n;
    if whole > 0.0 {
        ((ion * mean.max(0.0) + noise * noise) / whole).min(1.0)
    } else {
        1.0
    }
}

/// The lowest correlation that two traces of the same shape can have by chance, for `parts` of random variance over `n` points.
pub(super) fn lowest_r(parts: [f64; 2], n: usize) -> f64 {
    let same = ((1.0 - parts[0]) * (1.0 - parts[1])).max(0.0).sqrt();
    let lost = (1.0 - same) * (1.0 + TIMES * (2.0 / n as f64).sqrt());
    (1.0 - lost).max(-1.0)
}

/// How one trace varies by chance.
#[derive(Debug, Clone, Copy)]
pub(super) struct Chance {
    /// Height of one ion, zero when unknown.
    pub ion: f64,
    pub noise: f64,
}

impl Chance {
    pub fn of(t: &Trace, noise: f64) -> Chance {
        let ion = one_ion(&t.y).unwrap_or(0.0);
        Chance { ion, noise }
    }

    pub fn part(&self, y: &[f64]) -> f64 {
        random_part(y, self.ion, self.noise)
    }

    /// Whether two points of the trace differ by more than chance.
    pub fn apart(&self, high: f64, low: f64) -> bool {
        let var = self.ion * (high + low).max(0.0) + 2.0 * self.noise * self.noise;
        high - low > TIMES * var.sqrt()
    }
}

#[cfg(test)]
#[path = "chance_tests.rs"]
mod tests;
