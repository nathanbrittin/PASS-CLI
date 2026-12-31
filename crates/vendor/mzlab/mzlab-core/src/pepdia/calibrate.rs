//! What a run is like, measured on the precursors found without knowing it: the times of the library on its own scale, the error of its m/z, and how
//! wide its peaks are.

use mzlab_picchi::signal::{interp, median_or};

/// The times of the library on the scale of the run: straight lines between medians.
#[derive(Debug, Clone, PartialEq, Default)]
pub(super) struct Curve {
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    /// Spread of the points around it (1.4826 x the median distance), minutes.
    pub spread: f64,
    /// Half the width that holds nearly all of them.
    pub window: f64,
}

/// Points for each knot, and the most knots.
const EACH: usize = 20;
const KNOTS: usize = 60;
/// Narrower windows are not used, in spreads.
const WINDOW: f64 = 6.0;

impl Curve {
    /// `points`: time in the library, time in the run.
    pub fn of(points: &[(f64, f64)]) -> Option<Curve> {
        let mut p = points.to_vec();
        crate::sortc::by(&mut p, |a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));
        let mut c = Curve::default();
        // twice: the second time without the points far from the first curve
        for _ in 0..2 {
            let knots = (p.len() / EACH).min(KNOTS);
            if knots < 2 {
                return None;
            }
            let (mut x, mut y): (Vec<f64>, Vec<f64>) = (vec![], vec![]);
            for k in 0..knots {
                let part = &p[k * p.len() / knots..(k + 1) * p.len() / knots];
                let at = median_or(&part.iter().map(|v| v.0).collect::<Vec<_>>(), 0.0);
                let to = median_or(&part.iter().map(|v| v.1).collect::<Vec<_>>(), 0.0);
                if x.last().is_none_or(|l| at > *l) {
                    x.push(at);
                    y.push(to.max(y.last().copied().unwrap_or(f64::NEG_INFINITY)));
                }
            }
            if x.len() < 2 {
                return None;
            }
            c.x = x;
            c.y = y;
            let far: Vec<f64> = p.iter().map(|v| (c.at(v.0) - v.1).abs()).collect();
            c.spread = (1.4826 * median_or(&far, 0.0)).max(1e-3);
            c.window = WINDOW * c.spread;
            p = p
                .iter()
                .zip(&far)
                .filter(|(_, d)| **d <= c.window)
                .map(|(v, _)| *v)
                .collect();
        }
        Some(c)
    }

    pub fn at(&self, t: f64) -> f64 {
        let n = self.x.len();
        let line = |a: usize, b: usize| {
            let slope = (self.y[b] - self.y[a]) / (self.x[b] - self.x[a]);
            self.y[a] + slope * (t - self.x[a])
        };
        if t < self.x[0] {
            line(0, 1.max(n / 10).min(n - 1))
        } else if t > self.x[n - 1] {
            line(n - 1 - 1.max(n / 10).min(n - 1), n - 1)
        } else {
            interp(t, &self.x, &self.y)
        }
    }
}

/// Middle and half width of the errors, ppm.
pub(super) fn errors(ppm: &[f64], (least, most): (f64, f64)) -> (f64, f64) {
    let middle = median_or(ppm, 0.0);
    let far: Vec<f64> = ppm.iter().map(|e| (e - middle).abs()).collect();
    let half = 4.0 * 1.4826 * median_or(&far, 0.0);
    (half.clamp(least, most), middle)
}
