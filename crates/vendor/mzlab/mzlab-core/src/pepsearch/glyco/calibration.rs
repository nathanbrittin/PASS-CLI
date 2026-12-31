//! The mass error of a run, learned from its sure readings, chooses between compositions of nearly the same mass.

use super::matching::{chosen, GlycoHit};

/// Peptide score of a sure reading, how many are enough, and the least width, ppm.
const GOOD: f64 = 50.0;
const ENOUGH: usize = 20;
const NARROW: f64 = 1.0;
/// Widths of the mass error of the run a reading may be off.
const FAR: f64 = 5.0;

/// The mass error of a run: its middle and its width, ppm, from the readings that are sure without it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Calibration {
    pub middle: f64,
    pub width: f64,
}

impl Calibration {
    /// `None` when too few readings are sure: then no mass is preferred to another inside the tolerance.
    fn of(all: &[Vec<GlycoHit>]) -> Option<Calibration> {
        let best = all.iter().filter_map(|a| a.first());
        let sure = best.filter(|h| !h.decoy && !h.glycan_decoy && h.peptide_score >= GOOD);
        let mut ppm: Vec<f64> = sure.map(|h| h.error_ppm).collect();
        if ppm.len() < ENOUGH {
            return None;
        }
        let middle = crate::sortc::select_median(&mut ppm)?;
        let mut off: Vec<f64> = ppm.iter().map(|p| (p - middle).abs()).collect();
        let width = 1.4826 * crate::sortc::select_median(&mut off)?;
        Some(Calibration {
            middle,
            width: width.max(NARROW),
        })
    }

    /// What a mass error costs; none when it is too far to be of this run.
    fn cost(&self, ppm: f64) -> Option<f64> {
        let d = (ppm - self.middle) / self.width;
        (d.abs() <= FAR).then_some(d * d / 2.0)
    }
}

/// The match of each spectrum. Compositions of nearly the same mass (one NeuAc, two dHex less one 13C) differ by a few ppm: the error of the run chooses.
pub fn settled(mut all: Vec<Vec<GlycoHit>>) -> (Vec<GlycoHit>, Option<Calibration>) {
    let calibration = Calibration::of(&all);
    if let Some(c) = calibration {
        for h in &mut all {
            h.retain_mut(|h| {
                let cost = c.cost(h.error_ppm);
                h.glycan_score -= cost.unwrap_or(0.0);
                cost.is_some()
            });
        }
    }
    (all.into_iter().filter_map(chosen).collect(), calibration)
}
