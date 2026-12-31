//! The shape class of a series of `raw profile`: Spearman's rho, the shares of the maximum, the fold per step and the thresholds that decide.
//! Files of the same time are replicates: they count as one point with their mean, so a ratio between two of them is never a step of time.

use super::Shape;
use crate::json::round;

/// Average ranks (ties share their mean rank), 1-based.
fn ranks(y: &[f64]) -> Vec<f64> {
    let mut idx: Vec<usize> = (0..y.len()).collect();
    crate::sortc::slice_by(&mut idx, |a, b| y[*a].total_cmp(&y[*b]));
    let mut r = vec![0.0; y.len()];
    let mut k = 0;
    while k < idx.len() {
        let mut e = k;
        while e + 1 < idx.len() && y[idx[e + 1]] == y[idx[k]] {
            e += 1;
        }
        let mean = (k + e) as f64 / 2.0 + 1.0;
        for &j in &idx[k..=e] {
            r[j] = mean;
        }
        k = e + 1;
    }
    r
}

/// Spearman's rho of `y` against its order (Pearson on average ranks); None under 3 points or with every value equal.
pub fn spearman(y: &[f64]) -> Option<f64> {
    let n = y.len();
    if n < 3 {
        return None;
    }
    let (a, b) = ((1..=n).map(|i| i as f64).collect::<Vec<_>>(), ranks(y));
    let m = (n as f64 + 1.0) / 2.0;
    let (mut sab, mut saa, mut sbb) = (0.0, 0.0, 0.0);
    for i in 0..n {
        let (da, db) = (a[i] - m, b[i] - m);
        sab += da * db;
        saa += da * da;
        sbb += db * db;
    }
    (sbb > 0.0).then(|| sab / (saa * sbb).sqrt())
}

/// The class of one series, with the evidence and the rule.
pub struct Class {
    pub shape: &'static str,
    pub rule: String,
    pub rho: Option<f64>,
    pub max: Option<f64>,
    /// The point of `max` (index of `Levels::means`).
    pub max_at: Option<usize>,
    pub first_frac: Option<f64>,
    pub last_frac: Option<f64>,
    pub max_min_ratio: Option<f64>,
    pub fold_per_step: Option<f64>,
}

fn r4(x: f64) -> f64 {
    round(x, 4)
}

/// The points of the shape: one per time, with the mean of the values of its files (`means`), whether one of them is a `peak` (`peak`) and the
/// point each file belongs to (`of`). Files without a time (ordered by injection) are a point each.
pub struct Levels {
    pub means: Vec<f64>,
    pub peak: Vec<bool>,
    pub of: Vec<usize>,
}

/// Groups the values `y` of a series sorted by `x`; `timed` is false when `x` is the injection order.
pub fn levels(xs: &[f64], y: &[f64], peak: &[bool], timed: bool) -> Levels {
    let mut l = Levels {
        means: Vec::new(),
        peak: Vec::new(),
        of: Vec::new(),
    };
    let mut count = 0.0;
    let mut last = None;
    for ((x, v), p) in xs.iter().zip(y).zip(peak) {
        let same = timed && last == Some(*x);
        last = Some(*x);
        match (l.means.last_mut(), l.peak.last_mut()) {
            (Some(m), Some(q)) if same => {
                *m = (*m * count + v) / (count + 1.0);
                *q |= *p;
                count += 1.0;
            }
            _ => {
                l.means.push(*v);
                l.peak.push(*p);
                count = 1.0;
            }
        }
        l.of.push(l.means.len() - 1);
    }
    l
}

/// The evidence of a series with at least one peak: max, its point, the ends as shares of it and max/min over the points with a peak.
fn evidence(y: &[f64], peak: &[bool], c: &mut Class) {
    let n = y.len();
    let mx = y.iter().copied().fold(f64::MIN, f64::max);
    let mn = (0..n)
        .filter(|&i| peak[i])
        .map(|i| y[i])
        .fold(f64::MAX, f64::min);
    c.max = Some(mx);
    c.max_at = y.iter().position(|v| *v == mx);
    if mx > 0.0 {
        c.first_frac = Some(r4(y[0] / mx));
        c.last_frac = Some(r4(y[n - 1] / mx));
    }
    c.max_min_ratio = (mn > 0.0).then(|| r4(mx / mn));
}

/// The text of a number that may be missing.
fn or_na(v: Option<f64>) -> String {
    v.map_or("n/a".to_string(), |r| r.to_string())
}

/// The class of the points `l` of a series; `all` = every one of its files is a `peak` (a flat series needs it).
pub fn classify(l: &Levels, all: bool, s: &Shape) -> Class {
    let (y, peak) = (l.means.as_slice(), l.peak.as_slice());
    let (n, k) = (y.len(), peak.iter().filter(|p| **p).count());
    let mut c = Class {
        shape: "absent",
        rule: String::new(),
        rho: spearman(y).map(r4),
        max: None,
        max_at: None,
        first_frac: None,
        last_frac: None,
        max_min_ratio: None,
        fold_per_step: None,
    };
    let head = format!("peak at {k} of {n} points");
    if k == 0 {
        c.rule = format!("{head} -> absent");
        return c;
    }
    evidence(y, peak, &mut c);
    if 2 * k < n && !(1..n).any(|i| peak[i] && peak[i - 1]) {
        c.shape = "sporadic";
        c.rule = format!("{head} (fewer than half), none next to another -> sporadic");
        return c;
    }
    let (first, last) = (c.first_frac.unwrap_or(0.0), c.last_frac.unwrap_or(0.0));
    let (end, at, rho) = (r4(1.0 - s.end_frac), c.max_at.unwrap_or(0), or_na(c.rho));
    let ratio = c.max_min_ratio.unwrap_or(f64::INFINITY);
    (c.shape, c.rule) = if all && k == n && ratio <= s.flat_ratio {
        (
            "flat",
            format!(
                "{head}; max/min {ratio} <= flat_ratio {} -> flat",
                s.flat_ratio
            ),
        )
    } else if c.rho.is_some_and(|r| r >= s.rho_min) && last >= end {
        (
            "rise",
            format!(
                "{head}; rho {rho} >= rho_min {}; last {last} of max >= 1 - end_frac {end} -> rise",
                s.rho_min
            ),
        )
    } else if c.rho.is_some_and(|r| r <= -s.rho_min) && first >= end {
        let mut folds: Vec<f64> = (1..n)
            .filter(|&i| y[i] > 0.0 && y[i - 1] > 0.0)
            .map(|i| y[i - 1] / y[i])
            .collect();
        c.fold_per_step = crate::signal::median_opt(&mut folds).map(r4);
        ("decay", format!("{head}; rho {rho} <= -rho_min -{}; first {first} of max >= 1 - end_frac {end} -> decay", s.rho_min))
    } else if at > 0 && at + 1 < n && first < s.inner_frac && last < s.inner_frac {
        ("rise_fall", format!("{head}; max at inner point {}; first {first} and last {last} of max < inner_frac {} -> rise_fall", at + 1, s.inner_frac))
    } else {
        ("irregular", format!(
            "{head}; max/min {} (flat needs a peak at every point and <= {}); rho {rho} (rise and decay need |rho| >= {} with the end at >= {end} of max: first {first}, last {last}); max at point {} (rise_fall needs it inner with both ends < {}) -> irregular",
            or_na(c.max_min_ratio), s.flat_ratio, s.rho_min, at + 1, s.inner_frac
        ))
    };
    c
}
