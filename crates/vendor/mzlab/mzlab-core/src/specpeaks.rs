//! Peaks of a unit-resolution mass spectrum: the same rules, in the same order of operations, as `mzlab/peaks.py`
//! (`profile_peaks`, `merge_unit`, `pad_zeros`). Parity: `tests/specpeaks_parity.rs`.

/// Stable permutation of `0..key.len()` sorting `key` by `total_cmp` (descending when `desc`).
/// The one std index sort of the engine: `#[inline(never)]` keeps a single copy in the `.wasm`.
/// Descending sorts the negated keys: `-x` reverses the total order exactly, ties included.
#[inline(never)]
pub(crate) fn order_by_f64(key: &[f64], desc: bool) -> Vec<usize> {
    let neg: Vec<f64>;
    let k = if desc {
        neg = key.iter().map(|&x| -x).collect();
        &neg[..]
    } else {
        key
    };
    let mut o: Vec<usize> = (0..k.len()).collect();
    // hot path: per-point/per-peak sort, std is ~2x faster than sortc (docs/agenti/wasm-caps.md, «Ordinamenti std nei percorsi caldi»)
    #[allow(clippy::disallowed_methods)]
    o.sort_by(|&a, &b| k[a].total_cmp(&k[b]));
    o
}

pub const XIC_BELOW: f64 = 0.2;
const SG5: [f64; 5] = [
    -3.0 / 35.0,
    12.0 / 35.0,
    17.0 / 35.0,
    12.0 / 35.0,
    -3.0 / 35.0,
];

/// Nominal mass of the unit window that holds m/z.
pub fn nominal(mz: f64) -> i64 {
    (mz + XIC_BELOW).floor() as i64
}

/// Index of the first element of each run of equal nominal masses, and the run (group) of each point.
fn groups(nom: &[i64]) -> (Vec<usize>, Vec<usize>) {
    let mut starts = vec![];
    let mut g = Vec::with_capacity(nom.len());
    for i in 0..nom.len() {
        if i == 0 || nom[i] != nom[i - 1] {
            starts.push(i);
        }
        g.push(starts.len() - 1);
    }
    (starts, g)
}

const TIE_REL: f64 = 1e-12;

/// The Savitzky-Golay smoothing of `y`, never below zero: np.convolve(y, kernel, "same") with a symmetric kernel, terms added by growing index of y.
fn smooth(y: &[f64]) -> Vec<f64> {
    let n = y.len();
    (0..n)
        .map(|i| {
            let mut a = 0.0;
            for m in i.saturating_sub(2)..(i + 3).min(n) {
                a += y[m] * SG5[i + 2 - m];
            }
            a.max(0.0)
        })
        .collect()
}

/// The highest top of each group of points of one nominal mass: (its index, the group), in the order of the points.
fn group_tops(s: &[f64], g: &[usize], ng: usize, tie: f64) -> Vec<(usize, usize)> {
    let n = s.len();
    let top: Vec<f64> = (0..n)
        .map(|i| {
            let left = if i > 0 { s[i - 1] } else { f64::NEG_INFINITY };
            let right = if i + 1 < n {
                s[i + 1]
            } else {
                f64::NEG_INFINITY
            };
            if s[i] >= left - tie && s[i] > right + tie && s[i] > 0.0 {
                s[i]
            } else {
                0.0
            }
        })
        .collect();
    let mut gmax = vec![0.0f64; ng];
    for i in 0..n {
        if top[i] > gmax[g[i]] {
            gmax[g[i]] = top[i];
        }
    }
    let mut jg: Vec<(usize, usize)> = vec![];
    let mut seen = vec![false; ng];
    for i in 0..n {
        if top[i] > 0.0 && top[i] >= gmax[g[i]] - tie && !seen[g[i]] {
            seen[g[i]] = true;
            jg.push((i, g[i]));
        }
    }
    jg
}

/// The centroid of the run of points at half height around the top of each group.
fn half_height_centroids(
    mz: &[f64],
    s: &[f64],
    g: &[usize],
    ng: usize,
    jg: &[(usize, usize)],
) -> Vec<f64> {
    let n = s.len();
    let mut half = vec![f64::INFINITY; ng];
    for &(j, gj) in jg {
        half[gj] = 0.5 * s[j];
    }
    let m: Vec<bool> = (0..n).map(|i| s[i] >= half[g[i]]).collect();
    let mut rid = vec![0usize; n];
    for i in 0..n {
        rid[i] = if i == 0 {
            1
        } else {
            rid[i - 1] + (m[i] != m[i - 1]) as usize
        };
    }
    let mut rj = vec![usize::MAX; ng];
    for &(j, gj) in jg {
        rj[gj] = rid[j];
    }
    let mut sw = vec![0.0f64; ng];
    let mut sm = vec![0.0f64; ng];
    for i in 0..n {
        if m[i] && rid[i] == rj[g[i]] {
            sw[g[i]] += s[i];
            sm[g[i]] += s[i] * mz[i];
        }
    }
    jg.iter().map(|&(_, gj)| sm[gj] / sw[gj]).collect()
}

/// Peaks of a profile spectrum: (m/z, height), one per nominal mass (smoothed, highest real top, centroid above half height).
pub fn profile_peaks(mz: &[f64], y: &[f64], min_rel: f64) -> (Vec<f64>, Vec<f64>) {
    let n = mz.len();
    if n == 0 {
        return (vec![], vec![]);
    }
    if n < 5 {
        let keep: Vec<usize> = (0..n).filter(|&i| y[i] > 0.0).collect();
        return (
            keep.iter().map(|&i| mz[i]).collect(),
            keep.iter().map(|&i| y[i]).collect(),
        );
    }
    let s = smooth(y);
    // Ties: smoothed values equal in exact arithmetic can differ in the last bits with the summation order, so two values closer than
    // TIE_REL x the highest smoothed value are equal (the same rule as mzlab/peaks.py; the result never depends on the order of the sums).
    let smax = s.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let tie = TIE_REL * smax;
    let nom: Vec<i64> = mz.iter().map(|&m| nominal(m)).collect();
    let (starts, g) = groups(&nom);
    let ng = starts.len();
    let mut jg = group_tops(&s, &g, ng, tie);
    let thr = min_rel * smax;
    jg.retain(|&(j, _)| s[j] >= thr);
    if jg.is_empty() {
        return (vec![], vec![]);
    }
    (
        half_height_centroids(mz, &s, &g, ng, &jg),
        jg.iter().map(|&(j, _)| s[j]).collect(),
    )
}

/// Centroids of the same unit window become one peak (intensity = sum, m/z = weighted mean).
pub fn merge_unit(mz: &[f64], y: &[f64]) -> (Vec<f64>, Vec<f64>) {
    if mz.len() < 2 {
        return (mz.to_vec(), y.to_vec());
    }
    let o = order_by_f64(mz, false);
    let (mzs, ys): (Vec<f64>, Vec<f64>) = o.iter().map(|&i| (mz[i], y[i])).unzip();
    let nom: Vec<i64> = mzs.iter().map(|&m| nominal(m)).collect();
    let (starts, _g) = groups(&nom);
    // np.add.reduceat takes the first element of a run and adds the pairwise sum of the others to it
    let ra = |v: &[f64]| {
        if v.len() > 1 {
            v[0] + crate::stats::psum(&v[1..])
        } else {
            v[0]
        }
    };
    let mut sy = Vec::with_capacity(starts.len());
    let mut sx = Vec::with_capacity(starts.len());
    let mut prod = Vec::new();
    for (k, &a) in starts.iter().enumerate() {
        let b = starts.get(k + 1).copied().unwrap_or(mzs.len());
        sy.push(ra(&ys[a..b]));
        prod.clear();
        prod.extend((a..b).map(|i| mzs[i] * ys[i]));
        sx.push(ra(&prod));
    }
    // a run whose intensities do not add up to more than zero has no weights: its m/z is the plain mean of the m/z of the run
    let smz = (0..starts.len())
        .map(|k| match sy[k] > 0.0 {
            true => sx[k] / sy[k],
            false => {
                let hi = starts.get(k + 1).copied().unwrap_or(mzs.len());
                ra(&mzs[starts[k]..hi]) / (hi - starts[k]) as f64
            }
        })
        .collect();
    (smz, sy)
}

/// Profile points with the zeros that the converter left out put back next to each gap; a single point gets one on each side (a line through one
/// point draws nothing: a sparse product-ion scan of one bin stayed blank).
pub fn pad_zeros(mz: &[f64], y: &[f64], step: f64) -> (Vec<f64>, Vec<f64>) {
    if let ([m], [v]) = (mz, y)
        && step > 0.0
    {
        return (vec![m - step, *m, m + step], vec![0.0, *v, 0.0]);
    }
    if mz.len() < 2 || step == 0.0 {
        return (mz.to_vec(), y.to_vec());
    }
    let gap: Vec<usize> = (0..mz.len() - 1)
        .filter(|&i| mz[i + 1] - mz[i] > 1.5 * step)
        .collect();
    if gap.is_empty() {
        return (mz.to_vec(), y.to_vec());
    }
    let mut om = mz.to_vec();
    let mut oy = y.to_vec();
    om.extend(gap.iter().map(|&i| mz[i] + step));
    om.extend(gap.iter().map(|&i| mz[i + 1] - step));
    oy.resize(om.len(), 0.0);
    let o = order_by_f64(&om, false);
    (
        o.iter().map(|&i| om[i]).collect(),
        o.iter().map(|&i| oy[i]).collect(),
    )
}

#[cfg(test)]
mod tests;
