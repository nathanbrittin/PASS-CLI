//! Amounts that were measured mixed: what a channel shows is a known share of each label. The amounts that explain the measured values best, none below
//! zero, are the answer (Lawson and Hanson 1974, "Solving Least Squares Problems", chapter 23).

use mzlab_picchi::signal::solve;

use crate::isoscore::isotopes_of;
use crate::peptide::Atoms;

/// `shares[row * n + k]`: how much of a unit of `k` is measured in `row`.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Shares {
    pub n: usize,
    pub shares: Vec<f64>,
}

impl Shares {
    fn row(&self, r: usize) -> &[f64] {
        &self.shares[r * self.n..(r + 1) * self.n]
    }

    /// What amounts `x` give in each row.
    pub fn give(&self, x: &[f64]) -> Vec<f64> {
        let one = |r: &[f64]| r.iter().zip(x).map(|(a, b)| a * b).sum();
        self.shares.chunks(self.n).map(one).collect()
    }

    /// The least-squares amounts of the columns `of`, the others zero.
    fn fit(&self, y: &[f64], of: &[usize]) -> Option<Vec<f64>> {
        let n = of.len();
        let (mut m, mut v) = (vec![0.0; n * n], vec![0.0; n]);
        for (r, y) in y.iter().enumerate() {
            let row = self.row(r);
            for (i, a) in of.iter().enumerate() {
                v[i] += row[*a] * y;
                for (j, b) in of.iter().enumerate() {
                    m[i * n + j] += row[*a] * row[*b];
                }
            }
        }
        let found = solve(m, v, n)?;
        let mut out = vec![0.0; self.n];
        of.iter().zip(found).for_each(|(k, x)| out[*k] = x);
        Some(out)
    }

    /// The amounts, none below zero, that explain `y` best; none when the columns cannot be told apart.
    pub fn unmix(&self, y: &[f64]) -> Option<Vec<f64>> {
        let all: Vec<usize> = (0..self.n).collect();
        let first = self.fit(y, &all)?;
        if first.iter().all(|x| *x >= 0.0) {
            return Some(first);
        }
        let (mut x, mut used) = (vec![0.0; self.n], vec![false; self.n]);
        let most = y.iter().fold(0.0f64, |a, b| a.max(b.abs()));
        // each round adds one column, so the loop ends; the bound is for numbers that do not settle
        for _ in 0..3 * self.n {
            let left: Vec<f64> = y.iter().zip(self.give(&x)).map(|(a, b)| a - b).collect();
            let pull = |k: usize| -> f64 {
                let each = left.iter().enumerate();
                each.map(|(r, l)| self.row(r)[k] * l).sum()
            };
            let next = (0..self.n)
                .filter(|k| !used[*k])
                .max_by(|a, b| pull(*a).total_cmp(&pull(*b)));
            let Some(next) = next.filter(|k| pull(*k) > most * 1e-12) else {
                break;
            };
            used[next] = true;
            loop {
                let of: Vec<usize> = (0..self.n).filter(|k| used[*k]).collect();
                let new = self.fit(y, &of)?;
                if of.iter().all(|k| new[*k] > 0.0) {
                    x = new;
                    break;
                }
                // go toward the new answer until the first amount is zero, and leave that one out
                let step = of.iter().filter(|k| new[**k] <= 0.0);
                let step = step.map(|k| x[*k] / (x[*k] - new[*k]).max(f64::MIN_POSITIVE));
                let step = step.fold(1.0f64, f64::min);
                for k in &of {
                    x[*k] += step * (new[*k] - x[*k]);
                    if x[*k] <= most * 1e-12 {
                        x[*k] = 0.0;
                        used[*k] = false;
                    }
                }
                if !used.contains(&true) {
                    break;
                }
            }
        }
        Some(x)
    }
}

/// The share of the molecules with 0, 1, 2... neutrons more than the lightest natural ones, `n` of them. `counts` may take atoms away (a label
/// puts 13C in the place of carbon); the atoms of one isotope add nothing.
pub(crate) fn envelope(atoms: &Atoms, change: Option<&Atoms>, n: usize) -> Vec<f64> {
    let mut out = vec![0.0; n];
    out[0] = 1.0;
    for (el, count) in &atoms.counts {
        let less = change.and_then(|c| c.counts.get(el)).copied().unwrap_or(0);
        let Some(all) = isotopes_of(el).filter(|v| v.len() > 1) else {
            continue;
        };
        let mut one = vec![0.0; n];
        for (m, p) in all {
            let k = (m - all[0].0).round() as usize;
            if let Some(x) = one.get_mut(k) {
                *x += p;
            }
        }
        // by squares
        let mut left = (count + less).max(0);
        while left > 0 {
            if left % 2 == 1 {
                out = times(&out, &one);
            }
            one = times(&one, &one);
            left /= 2;
        }
    }
    out
}

fn times(a: &[f64], b: &[f64]) -> Vec<f64> {
    (0..a.len())
        .map(|k| (0..=k).map(|i| a[i] * b[k - i]).sum())
        .collect()
}
