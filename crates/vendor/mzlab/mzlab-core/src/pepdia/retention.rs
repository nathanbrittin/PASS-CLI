//! When a peptide should elute, from its residues: a sum of one number for each kind of residue, another for the ones near the free end, learned on the
//! peptides the run already gave. A decoy has the residues of its peptide, so nothing here favours a target.

use mzlab_picchi::signal::{median_or, solve};

const KINDS: usize = 26;
/// Residues at the start with a number of their own.
const NEAR: usize = 3;
/// 1, the residues, the ones at the start, the logarithm of the length, the modifications.
const TERMS: usize = 1 + KINDS + KINDS + 2;
const FEWEST: usize = 200;

pub(super) struct Retention {
    w: Vec<f64>,
    /// Spread of the peptides around it, minutes.
    pub spread: f64,
}

fn terms(peptide: &str, sequence: &str) -> [f64; TERMS] {
    let mut x = [0.0; TERMS];
    x[0] = 1.0;
    let n = sequence.len().max(1) as f64;
    for (i, c) in sequence
        .bytes()
        .enumerate()
        .filter(|(_, c)| c.is_ascii_uppercase())
    {
        let k = usize::from(c - b'A');
        // a residue counts less in a long chain
        x[1 + k] += 1.0 / n.sqrt();
        if i < NEAR {
            x[1 + KINDS + k] += 1.0 / (i as f64 + 1.0) / n.sqrt();
        }
    }
    x[TERMS - 2] = libm::log(n);
    // the oxidised ones and the like: carbamidomethyl is on every cysteine
    let odd = peptide.matches('[').count() - peptide.matches("[Carbamidomethyl]").count();
    x[TERMS - 1] = odd as f64;
    x
}

impl Retention {
    /// `rows`: the text, the sequence and the time of peptides that are sure.
    pub fn learn(rows: &[(&str, &str, f64)]) -> Option<Retention> {
        let mut keep: Vec<([f64; TERMS], f64)> =
            rows.iter().map(|r| (terms(r.0, r.1), r.2)).collect();
        let mut out = None;
        for _ in 0..3 {
            if keep.len() < FEWEST {
                return out;
            }
            let mut a = vec![0.0; TERMS * TERMS];
            let mut b = vec![0.0; TERMS];
            for (x, t) in &keep {
                for i in (0..TERMS).filter(|i| x[*i] != 0.0) {
                    b[i] += x[i] * t;
                    for j in 0..TERMS {
                        a[i * TERMS + j] += x[i] * x[j];
                    }
                }
            }
            for i in 0..TERMS {
                a[i * TERMS + i] += 1e-2;
            }
            let mut r = Retention {
                w: solve(a, b, TERMS)?,
                spread: 1.0,
            };
            let far = |r: &Retention, x: &[f64; TERMS], t: f64| (r.sum(x) - t).abs();
            let all: Vec<f64> = keep.iter().map(|(x, t)| far(&r, x, *t)).collect();
            r.spread = (1.4826 * median_or(&all, 0.0)).max(1e-3);
            keep.retain(|(x, t)| far(&r, x, *t) <= 4.0 * r.spread);
            out = Some(r);
        }
        out
    }

    fn sum(&self, x: &[f64; TERMS]) -> f64 {
        self.w.iter().zip(x).map(|(a, b)| a * b).sum()
    }

    pub fn at(&self, peptide: &str, sequence: &str) -> f64 {
        self.sum(&terms(peptide, sequence))
    }
}
