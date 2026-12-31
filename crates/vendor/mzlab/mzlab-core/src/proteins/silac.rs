//! The forms of a SILAC peptide in the survey scans: the plain one and the heavier ones leave the column together, so one pair of ends holds for all, and
//! what each form shows is told apart from the 13C peaks of the lighter ones.

use super::areas::{peak, traces, AROUND, ISOTOPES};
use super::mixture::Shares;
use crate::elements::C13_STEP;
use crate::error::Result;
use crate::idxread::ReadAt;
use crate::pepsearch::Tolerance;
use crate::routes::Routes;

/// A peptide ion in all its forms.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Family {
    /// m/z of the plain form without 13C.
    pub mz: f64,
    pub charge: i32,
    /// Of each form: how much heavier it is, Da, and its isotopes, as shares of the molecules.
    pub forms: Vec<(f64, Vec<f64>)>,
    /// When its spectra were taken, min.
    pub rt: Vec<f64>,
}

/// What was read of a family.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Forms {
    /// Of each form, the area of its first isotopes; none where the form is not there.
    pub areas: Vec<Option<f64>>,
    /// The part of the measured area that the forms explain, 1 = all: lower when another peptide is on the same m/z.
    pub fit: f64,
}

/// A form is there when what it shows, without the part of the other forms, follows the common peak with at least this correlation. On mixtures of known
/// ratio it tells noise from a form much better than the height or the fit.
const FOLLOWS: f64 = 0.7;
/// Rounds in which the common peak is found; it does not change after them.
const ROUNDS: usize = 3;
/// Isotopes of a lighter form that can reach a heavier one.
pub(crate) const REACH: usize = 16;

/// The area over the straight line between the two ends, counts x s; the times are in min.
fn area(rt: &[f64], y: &[f64]) -> f64 {
    let (n, mut sum) = (rt.len(), 0.0);
    if n < 2 {
        return 0.0;
    }
    let slope = (y[n - 1] - y[0]) / (rt[n - 1] - rt[0]).max(f64::MIN_POSITIVE);
    let base = |t: f64| (y[0] + slope * (t - rt[0])).max(0.0);
    for i in 1..n {
        let (a, b) = (y[i - 1] - base(rt[i - 1]), y[i] - base(rt[i]));
        sum += (a + b) / 2.0 * (rt[i] - rt[i - 1]) * 60.0;
    }
    sum.max(0.0)
}

fn middle(y: &[f64]) -> Vec<f64> {
    let mean = y.iter().sum::<f64>() / y.len().max(1) as f64;
    y.iter().map(|v| v - mean).collect()
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

/// How much of the peak `p` is in `y`, and how well `y` follows it. A constant background and a neighbour with another shape count for little.
fn slope(y: &[f64], p: &[f64]) -> (f64, f64) {
    let (y, p) = (middle(y), middle(p));
    let (both, py, pp) = (dot(&y, &p), dot(&y, &y), dot(&p, &p));
    if both <= 0.0 || pp <= 0.0 {
        return (0.0, 0.0);
    }
    (both / pp, both / libm::sqrt(py * pp))
}

/// The peak the traces have in common: their sum, in which the ones that follow it count more at each round.
fn common(y: &[&[f64]]) -> Vec<f64> {
    let sum = |weights: &[f64]| {
        let mut out = vec![0.0; y[0].len()];
        for (y, w) in y.iter().zip(weights) {
            out.iter_mut().zip(*y).for_each(|(o, v)| *o += v * w);
        }
        out
    };
    let mut p = sum(&vec![1.0; y.len()]);
    for _ in 0..ROUNDS {
        let of = |y: &&[f64]| {
            let (much, follows) = slope(y, &p);
            much * follows * follows * follows * follows
        };
        let weights: Vec<f64> = y.iter().map(of).collect();
        if weights.iter().all(|w| *w <= 0.0) {
            break;
        }
        p = sum(&weights);
    }
    p
}

impl Family {
    /// What a unit of each form gives in the first isotopes of every form.
    fn shares(&self, within: Tolerance) -> Shares {
        let n = self.forms.len();
        let z = f64::from(self.charge.max(1));
        let mut shares = vec![0.0; n * ISOTOPES * n];
        for (c, (heavier, _)) in self.forms.iter().enumerate() {
            for k in 0..ISOTOPES {
                let mz = self.mz + (heavier + k as f64 * C13_STEP) / z;
                for (from, (shift, isotopes)) in self.forms.iter().enumerate() {
                    for (j, share) in isotopes.iter().enumerate() {
                        let at = self.mz + (shift + j as f64 * C13_STEP) / z;
                        if (at - mz).abs() <= within.at(mz) {
                            shares[(c * ISOTOPES + k) * n + from] += share;
                        }
                    }
                }
            }
        }
        Shares { n, shares }
    }

    fn read(&self, rt: &[f64], y: &[&[f64]], within: Tolerance) -> Option<Forms> {
        let mut all = vec![0.0; rt.len()];
        for one in y {
            all.iter_mut().zip(*one).for_each(|(a, b)| *a += b);
        }
        let top = peak(rt, &all, &self.rt)?;
        let (from, to) = (
            rt.partition_point(|t| *t < top.from),
            rt.partition_point(|t| *t <= top.to),
        );
        let y: Vec<&[f64]> = y.iter().map(|y| &y[from..to]).collect();
        let shape = common(&y);
        let measured: Vec<f64> = y.iter().map(|y| slope(y, &shape).0).collect();
        let shares = self.shares(within);
        let amounts = shares.unmix(&measured)?;
        let given = shares.give(&amounts);
        let off = measured.iter().zip(&given).map(|(a, b)| (a - b).abs());
        let off = off.sum::<f64>();
        let sum: f64 = measured.iter().sum();
        let whole = area(&rt[from..to], &shape);
        let areas = (amounts.iter().zip(&self.forms).enumerate())
            .map(|(c, (x, (_, isotopes)))| {
                let own = c * ISOTOPES..(c + 1) * ISOTOPES;
                // the form without the isotopes of the others
                let mut left = vec![0.0; to - from];
                for k in own {
                    let others = given[k] - shares.shares[k * shares.n + c] * x;
                    let y = y[k].iter().zip(&shape).map(|(y, p)| y - others * p);
                    left.iter_mut().zip(y).for_each(|(l, v)| *l += v);
                }
                let there = slope(&left, &shape).1 >= FOLLOWS;
                let first: f64 = isotopes.iter().take(ISOTOPES).sum();
                Some(x * first * whole).filter(|a| there && *a > 0.0)
            })
            .collect();
        Some(Forms {
            areas,
            fit: (1.0 - off / sum.max(f64::MIN_POSITIVE)).clamp(0.0, 1.0),
        })
    }
}

impl<R: ReadAt> Routes<R> {
    /// The forms of each of `wanted` in the survey scans; none where there is no peak at the time of its spectra.
    pub(crate) fn silac_areas(
        &mut self,
        wanted: &[Family],
        within: Tolerance,
    ) -> Result<Vec<Option<Forms>>> {
        let mut windows = vec![];
        for w in wanted {
            let first = w.rt.iter().copied().fold(f64::INFINITY, f64::min) - AROUND;
            let last = w.rt.iter().copied().fold(f64::NEG_INFINITY, f64::max) + AROUND;
            let step = C13_STEP / f64::from(w.charge.max(1));
            for (heavier, _) in &w.forms {
                let mz = w.mz + heavier / f64::from(w.charge.max(1));
                windows.extend((0..ISOTOPES).map(|k| (mz + k as f64 * step, first, last)));
            }
        }
        let Some((rt, read)) = traces(self, &windows, within)? else {
            return Ok(vec![None; wanted.len()]);
        };
        let mut rest = read.as_slice();
        let mut out = vec![];
        for w in wanted {
            let (mine, left) = rest.split_at(w.forms.len() * ISOTOPES);
            rest = left;
            let from = mine[0].from;
            let y: Vec<&[f64]> = mine.iter().map(|m| m.y.as_slice()).collect();
            out.push(w.read(&rt[from..from + y[0].len()], &y, within));
        }
        Ok(out)
    }
}
