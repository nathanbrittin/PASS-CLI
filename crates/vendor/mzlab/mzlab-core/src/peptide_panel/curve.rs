//! A calibration of one peptide: ratio to the standard against known amount, read back only with the range the standards cover.

use crate::calib::{fit, Fit, FitError, Model, Weight};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Range {
    Inside,
    /// Under the lowest standard: the amount is an extrapolation.
    Below,
    Above,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Reading {
    pub amount: f64,
    pub range: Range,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Curve {
    pub fit: Fit,
    /// The lowest and the highest standard in the fit.
    pub lo: f64,
    pub hi: f64,
    /// Points the weight has no value for (an amount or a ratio of 0 with 1/x or 1/y), left out of the fit.
    pub left_out: usize,
}

impl Curve {
    /// From `(amount, ratio)` of each standard.
    pub fn of(points: &[(f64, f64)], weight: Weight, model: Model) -> Result<Curve, FitError> {
        let used: Vec<(f64, f64, f64)> = (points.iter())
            .filter_map(|&(x, y)| Some((x, y, weight.of(x, y)?)))
            .collect();
        let part = |f: fn(&(f64, f64, f64)) -> f64| used.iter().map(f).collect::<Vec<f64>>();
        let x = part(|v| v.0);
        Ok(Curve {
            fit: fit(&x, &part(|v| v.1), &part(|v| v.2), model, false)?,
            lo: x.iter().copied().fold(f64::INFINITY, f64::min),
            hi: x.iter().copied().fold(f64::NEG_INFINITY, f64::max),
            left_out: points.len() - used.len(),
        })
    }

    /// The amount of a ratio; `None` when the curve never reaches it.
    pub fn read(&self, ratio: f64) -> Option<Reading> {
        let amount = self.fit.inverse_on(ratio, self.lo, self.hi)?;
        let range = match amount {
            // the lowest and the highest standard are inside whatever the rounding of the fit
            a if a < self.lo * (1.0 - 1e-9) => Range::Below,
            a if a > self.hi * (1.0 + 1e-9) => Range::Above,
            _ => Range::Inside,
        };
        Some(Reading { amount, range })
    }
}
