//! The spill-over rule of a +1 channel, one function for both routes: `features.companions` (a pair of table rows, `companions/iso.rs`) and `raw isotopes`
//! (the bins of one Q1 scan, `rawiso_found.rs`). The correlation floor decides first: a +1 signal that does not follow M is never an isotope or its spill.
//! Then a ratio of +1 to M inside `spill_min`..`spill_max` is the instrument channel, not an isotope. The ratio bounds of an isotope stay with the callers.

/// Defaults of the rule (`--set`): the band of the +1/M ratio and the least Pearson r of +1 with M.
pub const SPILL_MIN: f64 = 0.5;
pub const SPILL_MAX: f64 = 0.8;
pub const ISO_MIN_CORR: f64 = 0.5;

/// What the rule says of one +1 channel.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Spill {
    /// The correlation or the ratio is not a number: nothing can be said.
    Untested,
    /// r under the floor: the +1 signal does not follow M.
    RejectedCorr,
    /// The ratio is in the band and +1 follows M: instrument spill-over.
    Spillover,
    /// The ratio is outside the band: not spill-over (an isotope check is the caller's).
    OutsideBand,
}

impl Spill {
    /// The word written in the JSON of both routes.
    pub fn name(self) -> &'static str {
        match self {
            Spill::Untested => "untested",
            Spill::RejectedCorr => "rejected_corr",
            Spill::Spillover => "spillover",
            Spill::OutsideBand => "outside_band",
        }
    }
}

/// The rule: `r` is the correlation of +1 with M, `ratio` the +1/M ratio; the band is inclusive at both ends.
pub fn judge(r: f64, ratio: f64, min_corr: f64, spill_min: f64, spill_max: f64) -> Spill {
    if !r.is_finite() {
        return Spill::Untested;
    }
    if r < min_corr {
        return Spill::RejectedCorr;
    }
    if !ratio.is_finite() {
        return Spill::Untested;
    }
    if ratio >= spill_min && ratio <= spill_max {
        Spill::Spillover
    } else {
        Spill::OutsideBand
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_correlation_floor_decides_before_the_band() {
        let d = |r, q| judge(r, q, ISO_MIN_CORR, SPILL_MIN, SPILL_MAX);
        assert_eq!(d(0.9, 0.65), Spill::Spillover);
        assert_eq!(d(0.3, 0.65), Spill::RejectedCorr);
        assert_eq!(d(0.9, 0.2), Spill::OutsideBand);
        assert_eq!(d(f64::NAN, 0.65), Spill::Untested);
        assert_eq!(d(0.9, f64::NAN), Spill::Untested);
        assert_eq!(d(0.9, 0.5), Spill::Spillover);
        assert_eq!(d(0.9, 0.8), Spill::Spillover);
    }
}
