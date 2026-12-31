//! The compositions whose ion fits an m/z: a bounded walk over the residues, the last one solved by division.

use super::residues::{add, carried, mass, Chem, Counts, N};
use crate::formula_any::grammar::Adduct;

pub type Limits = [(u8, u8); N];

/// Steps of one search: wide limits on a heavy ion end here and the answer says `truncated`.
const BUDGET: u64 = 4_000_000;

#[derive(Clone, Debug)]
pub struct Found {
    pub counts: Counts,
    /// Index in the list of adducts.
    pub adduct: usize,
    pub neutral: f64,
    pub mz: f64,
    pub err_ppm: f64,
}

struct Walk<'a> {
    lim: &'a Limits,
    unit: [f64; N],
    lo: f64,
    hi: f64,
    steps: u64,
    out: Vec<Counts>,
}

impl Walk<'_> {
    /// Residues `i..` still free, `m` = mass so far; residue 0 (Hex) closes the mass.
    fn go(&mut self, i: usize, c: &mut Counts, m: f64) {
        self.steps += 1;
        if self.steps > BUDGET || m > self.hi {
            return;
        }
        if i == 0 {
            let (lo, hi) = self.lim[0];
            let u = self.unit[0];
            let from = libm::ceil((self.lo - m) / u).max(f64::from(lo));
            let to = libm::floor((self.hi - m) / u).min(f64::from(hi));
            let mut n = from;
            while n <= to {
                c[0] = n as u8;
                if carried(c) {
                    self.out.push(*c);
                }
                n += 1.0;
            }
            c[0] = 0;
            return;
        }
        let (lo, hi) = self.lim[i];
        for n in lo..=hi {
            c[i] = n;
            self.go(i - 1, c, m + f64::from(n) * self.unit[i]);
        }
        c[i] = 0;
    }
}

/// Every composition inside the limits, by adduct; the flag says that the walk was cut.
pub fn find(
    chem: &Chem,
    lim: &Limits,
    adducts: &[Adduct],
    mz: f64,
    tol: impl Fn(f64) -> f64,
) -> (Vec<Found>, bool) {
    let (mut out, mut cut) = (Vec::new(), false);
    let end = mass(&chem.end_atoms);
    for (ai, a) in adducts.iter().enumerate() {
        let (z, k) = (f64::from(a.z.abs()), a.k as f64);
        let target = (mz * z - a.shift) / k - end;
        let w = tol(mz) * z / k;
        let mut walk = Walk {
            lim,
            unit: std::array::from_fn(|i| chem.residue(i).map_or(0.0, mass)),
            lo: target - w,
            hi: target + w,
            steps: 0,
            out: Vec::new(),
        };
        walk.go(N - 1, &mut [0; N], 0.0);
        cut |= walk.steps > BUDGET;
        for counts in walk.out {
            let neutral = mass(&add(&chem.chain(&counts), &chem.end_atoms, 1));
            let calc = a.mz(neutral);
            out.push(Found {
                counts,
                adduct: ai,
                neutral,
                mz: calc,
                err_ppm: (mz - calc) / calc * 1e6,
            });
        }
    }
    (out, cut)
}
