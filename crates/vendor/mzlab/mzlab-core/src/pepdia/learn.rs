//! One score from the evidence, learned on the run itself: a linear discriminant between the decoys and the targets that are already sure (as mProphet,
//! Reiter et al. 2011, 10.1038/nmeth.1584). A precursor is always scored with weights learned without it nor its decoy.

use super::candidates::FEATURES;

/// Parts the precursors are split in.
const PARTS: usize = 3;
const ROUNDS: usize = 8;
/// Kept on the diagonal, as a share of the variance.
const RIDGE: f64 = 1e-3;
/// Error rate of the targets that teach.
const SURE: f64 = 0.01;
/// With fewer of them the first weights stay.
const FEWEST: usize = 50;

/// Before anything is learned: coelution, spectrum, survey, and the distance from the expected time.
const START: [f64; FEATURES] = [
    6.0, 1.0, 2.0, 2.0, 1.0, 1.0, -1.0, -1.0, 0.0, -0.3, 0.0, 2.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0,
    0.0, 0.0, 0.0,
];

/// The candidates of one precursor, as target or as decoy.
pub(super) struct Side<'a> {
    pub candidates: &'a [super::candidates::Candidate],
}

/// The best candidate of each side and its score, by pair (target, decoy).
pub(super) type Best = Vec<[Option<(usize, f64)>; 2]>;

fn dot(w: &[f64; FEATURES], f: &[f32; FEATURES]) -> f64 {
    w.iter().zip(f).map(|(a, b)| a * f64::from(*b)).sum()
}

fn best(w: &[f64; FEATURES], s: &Side) -> Option<(usize, f64)> {
    let mut out: Option<(usize, f64)> = None;
    for (k, c) in s.candidates.iter().enumerate() {
        let v = dot(w, &c.features);
        if out.is_none_or(|b| v > b.1) {
            out = Some((k, v));
        }
    }
    out
}

/// The targets of `parts` that win over their decoy under `SURE`, and all the decoys.
fn teachers<'a>(
    pairs: &'a [[Side<'a>; 2]],
    part: usize,
    w: &[f64; FEATURES],
) -> (Vec<&'a [f32; FEATURES]>, Vec<&'a [f32; FEATURES]>) {
    let mut won: Vec<(f64, bool, &[f32; FEATURES])> = vec![];
    let mut decoys = vec![];
    for (k, pair) in pairs.iter().enumerate() {
        if k % PARTS == part {
            continue;
        }
        let [t, d] = [best(w, &pair[0]), best(w, &pair[1])];
        if let Some((i, _)) = d {
            decoys.push(&pair[1].candidates[i].features);
        }
        let score = |s: Option<(usize, f64)>| s.map_or(f64::NEG_INFINITY, |s| s.1);
        let decoy = score(d) >= score(t);
        let side = usize::from(decoy);
        if let Some((i, v)) = [t, d][side] {
            won.push((v, decoy, &pair[side].candidates[i].features));
        }
    }
    let q = crate::pepsearch::q_values(&won.iter().map(|x| (x.0, x.1)).collect::<Vec<_>>());
    let sure = won.iter().zip(q).filter(|(x, q)| !x.1 && *q <= SURE);
    (sure.map(|(x, _)| x.2).collect(), decoys)
}

/// Mean and the sum of the products around it.
fn moments(rows: &[&[f32; FEATURES]]) -> ([f64; FEATURES], Vec<f64>) {
    let n = rows.len() as f64;
    let mut mean = [0.0; FEATURES];
    for r in rows {
        for (m, v) in mean.iter_mut().zip(*r) {
            *m += f64::from(*v);
        }
    }
    mean.iter_mut().for_each(|m| *m /= n);
    let mut s = vec![0.0; FEATURES * FEATURES];
    for r in rows {
        let mut d = [0.0; FEATURES];
        for i in 0..FEATURES {
            d[i] = f64::from(r[i]) - mean[i];
        }
        for i in 0..FEATURES {
            for j in 0..=i {
                s[i * FEATURES + j] += d[i] * d[j];
            }
        }
    }
    for i in 0..FEATURES {
        for j in 0..i {
            s[j * FEATURES + i] = s[i * FEATURES + j];
        }
    }
    s.iter_mut().for_each(|v| *v /= n);
    (mean, s)
}

fn discriminant(sure: &[&[f32; FEATURES]], decoys: &[&[f32; FEATURES]]) -> Option<[f64; FEATURES]> {
    let ((mt, st), (md, sd)) = (moments(sure), moments(decoys));
    let mut s: Vec<f64> = st.iter().zip(&sd).map(|(a, b)| 0.5 * (a + b)).collect();
    for i in 0..FEATURES {
        // evidence that never changes in this run gets no weight
        s[i * FEATURES + i] = s[i * FEATURES + i] * (1.0 + RIDGE) + 1e-9;
    }
    let d: Vec<f64> = mt.iter().zip(&md).map(|(a, b)| a - b).collect();
    let w = mzlab_picchi::signal::solve(s, d, FEATURES)?;
    w.iter().all(|v| v.is_finite()).then(|| {
        let mut out = [0.0; FEATURES];
        out.copy_from_slice(&w);
        out
    })
}

/// The scores of the parts are put on one scale: the decoys of the learning have median 0 and the sure targets median 1.
fn scaled(
    w: &[f64; FEATURES],
    sure: &[&[f32; FEATURES]],
    decoys: &[&[f32; FEATURES]],
) -> (f64, f64) {
    let middle = |rows: &[&[f32; FEATURES]]| {
        let mut v: Vec<f64> = rows.iter().map(|r| dot(w, r)).collect();
        mzlab_picchi::signal::median_or_in(&mut v, 0.0)
    };
    let (t, d) = (middle(sure), middle(decoys));
    (d, if t > d { t - d } else { 1.0 })
}

/// The score of one part, on the common scale.
pub(super) struct Score {
    weights: [f64; FEATURES],
    scale: (f64, f64),
}

impl Score {
    pub fn of(&self, c: &super::candidates::Candidate) -> f64 {
        (dot(&self.weights, &c.features) - self.scale.0) / self.scale.1
    }
}

pub(super) struct Learned {
    pub best: Best,
    pub weights: Vec<[f64; FEATURES]>,
    /// By part: the one of a pair is its place modulo their number.
    pub scores: Vec<Score>,
}

/// The best candidate of every side, with the weights learned without it.
pub(super) fn learn(pairs: &[[Side; 2]]) -> Learned {
    let mut out: Best = vec![[None, None]; pairs.len()];
    let (mut all, mut scores) = (vec![], vec![]);
    for part in 0..PARTS {
        let mut w = START;
        let mut scale = (0.0, 1.0);
        for _ in 0..ROUNDS {
            let (sure, decoys) = teachers(pairs, part, &w);
            if sure.len() < FEWEST || decoys.len() < FEWEST {
                break;
            }
            let Some(next) = discriminant(&sure, &decoys) else {
                break;
            };
            w = next;
            scale = scaled(&w, &sure, &decoys);
        }
        for (k, pair) in pairs.iter().enumerate().filter(|(k, _)| k % PARTS == part) {
            for side in 0..2 {
                out[k][side] = best(&w, &pair[side]).map(|(i, v)| (i, (v - scale.0) / scale.1));
            }
        }
        all.push(w);
        scores.push(Score { weights: w, scale });
    }
    Learned {
        best: out,
        weights: all,
        scores,
    }
}
