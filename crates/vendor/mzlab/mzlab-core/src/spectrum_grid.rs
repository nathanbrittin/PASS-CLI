//! The fixed-step cue of the spectrum type: a quadrupole or ion trap scan saved with its zeros left out keeps the points of one grid (every gap a whole
//! number of steps) and many of them are still neighbours, one step apart. A centroid list has no common step: this is asked before the density of the
//! points, so a profile with most of its zeros missing is not taken for ion counts.
use super::{FINE_STEP, MAX_STEP};

/// Gaps compared with the step: longer ones add the rounding of the step up.
const NEAR_STEPS: f64 = 20.0;
/// A gap is a whole number of steps within this share of a step.
const STEP_TOL: f64 = 0.1;
/// Share of the near gaps that must be whole numbers of steps (chance gives about 0.2).
pub const GRID_SHARE: f64 = 0.95;
/// Share of all the gaps that are one step: neighbours of the grid. Zero-suppressed scans of triple quads and traps start at 0.11.
pub const NEIGHBOUR_SHARE: f64 = 0.1;
/// Gaps of one step a level needs at least (as the points of `SHORT_MIN_POINTS`).
pub const NEIGHBOUR_MIN: usize = 9;
/// Gaps kept per level: enough to judge a grid, and a dense file does not grow the memory.
const KEPT: usize = 1 << 15;

/// The neighbour spacings of the scans of one MS level that may be steps of a grid.
#[derive(Clone, Default)]
pub(super) struct Grid {
    near: Vec<f64>,
    gaps: usize,
}

impl Grid {
    /// One more spacing, above zero. The ones under `FINE_STEP` have their own rule and only count.
    pub fn add(&mut self, gap: f64) {
        if self.near.len() == KEPT {
            return;
        }
        self.gaps += 1;
        if (FINE_STEP..=NEAR_STEPS * MAX_STEP).contains(&gap) {
            self.near.push(gap);
        }
    }

    /// The share of the spacings that are one step of the grid they are all on; `None` when there is no grid.
    pub fn neighbours(&self) -> Option<f64> {
        let step = self.near.iter().copied().fold(f64::INFINITY, f64::min);
        if step > MAX_STEP {
            return None;
        }
        let steps = || {
            self.near
                .iter()
                .map(|g| g / step)
                .filter(|n| *n <= NEAR_STEPS)
        };
        let near = steps().count();
        let on = steps()
            .filter(|n| (n - n.round()).abs() <= STEP_TOL)
            .count();
        let one = steps().filter(|n| *n <= 1.0 + STEP_TOL).count();
        (one >= NEIGHBOUR_MIN && on as f64 >= GRID_SHARE * near as f64)
            .then(|| one as f64 / self.gaps as f64)
    }

    /// The points are a profile on a fixed step, however many zeros are missing.
    pub fn is_profile(&self) -> bool {
        self.neighbours().is_some_and(|s| s >= NEIGHBOUR_SHARE)
    }
}

/// Points a scan needs to be judged by its axis.
const AXIS_POINTS: usize = 500;
/// Every spacing in sqrt(m/z) is within this share of their mean: the calibration bends the axis by less.
const AXIS_TOL: f64 = 0.05;
/// The last spacing in m/z is at least this many times the first: nominal masses, all 1 apart, are no such axis.
const AXIS_GROWTH: f64 = 1.1;

/// Whether `mz` (ascending) holds every sample of a time-of-flight digitizer: equal steps of time are equal steps of sqrt(m/z). A linear MALDI spectrum of heavy
/// ions is such a profile with its points more than `MAX_STEP` apart.
pub(super) fn is_flight_axis(mz: &[f64]) -> bool {
    let n = mz.len();
    if n < AXIS_POINTS || mz[0] <= 0.0 || mz[n - 1] - mz[n - 2] < AXIS_GROWTH * (mz[1] - mz[0]) {
        return false;
    }
    let mean = (mz[n - 1].sqrt() - mz[0].sqrt()) / (n - 1) as f64;
    mz.windows(2)
        .all(|w| ((w[1].sqrt() - w[0].sqrt()) / mean - 1.0).abs() <= AXIS_TOL)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_samples_of_a_digitizer_are_an_axis() {
        // as single precision keeps them, from 2 000 to 20 000 with steps of 0.4 to 1.3
        let tof: Vec<f64> = (0..20_000)
            .map(|i| f64::from((44.7 + f64::from(i) * 0.0048f64).powi(2) as f32))
            .collect();
        assert!(is_flight_axis(&tof));
        assert!(!is_flight_axis(&tof[..400]));
        let nominal: Vec<f64> = (0..2000).map(|i| 5000.0 + f64::from(i)).collect();
        assert!(!is_flight_axis(&nominal));
        // one sample missing in every hundred: the zeros were taken out
        let holes: Vec<f64> = (0..20_000)
            .filter(|i| i % 100 != 7)
            .map(|i| tof[i])
            .collect();
        assert!(!is_flight_axis(&holes));
    }
}
