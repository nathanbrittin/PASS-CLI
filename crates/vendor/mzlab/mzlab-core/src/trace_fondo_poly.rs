//! Polynomial baseline of a chromatogram trace: a least-squares polynomial pulled down iteratively under the peaks,
//! then lowered so that a chosen percent of the points lies below it. Only `+ - * /` (exact in IEEE), so site and app give the same bytes.
//! The time axis is scaled to -1..1 before the fit; the fitted curve is returned (never clipped corrected values are made by the caller).

/// Highest order accepted: more makes the fit follow the peaks and the normal equations lose digits.
pub const MAX_ORDER: usize = 8;
/// Most refits before the loop stops (it normally stops on the tolerance well before).
const MAX_ITER: usize = 2000;

/// Least-squares polynomial of `order` through `(t, y)` (t in -1..1), coefficients from the constant term up. `None` when the system is singular.
fn polyfit(t: &[f64], y: &[f64], order: usize) -> Option<Vec<f64>> {
    let m = order + 1;
    let mut a = vec![vec![0.0; m + 1]; m];
    for (&ti, &yi) in t.iter().zip(y) {
        let mut pw = vec![1.0; 2 * m];
        for k in 1..2 * m {
            pw[k] = pw[k - 1] * ti;
        }
        for r in 0..m {
            for c in 0..m {
                a[r][c] += pw[r + c];
            }
            a[r][m] += pw[r] * yi;
        }
    }
    for col in 0..m {
        let mut p = col;
        for r in col + 1..m {
            if a[r][col].abs() > a[p][col].abs() {
                p = r;
            }
        }
        if a[p][col].abs() < 1e-12 {
            return None;
        }
        a.swap(col, p);
        let piv = a[col].clone();
        for r in col + 1..m {
            let f = a[r][col] / a[col][col];
            for (x, v) in a[r][col..].iter_mut().zip(&piv[col..]) {
                *x -= f * v;
            }
        }
    }
    let mut x = vec![0.0; m];
    for r in (0..m).rev() {
        let mut s = a[r][m];
        for c in r + 1..m {
            s -= a[r][c] * x[c];
        }
        x[r] = s / a[r][r];
    }
    Some(x)
}

fn eval(c: &[f64], t: f64) -> f64 {
    c.iter().rev().fold(0.0, |acc, k| acc * t + k)
}

/// The curve after the refits: each pass fits the points, then caps them at the curve, until the curve moves less than `tol` (relative).
fn pull_down(t: &[f64], y: &[f64], order: usize, tol: f64) -> Option<Vec<f64>> {
    let n = t.len();
    let mut work = y.to_vec();
    let mut fit = vec![0.0; n];
    for it in 0..MAX_ITER {
        let c = polyfit(t, &work, order)?;
        let next: Vec<f64> = t.iter().map(|&ti| eval(&c, ti)).collect();
        let (mut d, mut s) = (0.0, 0.0);
        for (a, b) in next.iter().zip(&fit) {
            d += (a - b) * (a - b);
            s += a * a;
        }
        fit = next;
        for (w, f) in work.iter_mut().zip(&fit) {
            if *w > *f {
                *w = *f;
            }
        }
        // The first pass always repeats: `fit` was zeros, so its change says nothing.
        if it > 0 && d <= tol * tol * s.max(f64::MIN_POSITIVE) {
            break;
        }
    }
    Some(fit)
}

/// Baseline of `y` over `x` (min): order `order` (1..=8), `below` percent of the points under the curve (0..=100), `tol` the relative change
/// of the curve at which the refits stop. `None` for too few points, a flat time axis or bad parameters.
pub fn poly_baseline(x: &[f64], y: &[f64], order: usize, below: f64, tol: f64) -> Option<Vec<f64>> {
    let n = x.len();
    if n != y.len() || order == 0 || order > MAX_ORDER || n < order + 2 {
        return None;
    }
    if !(0.0..=100.0).contains(&below) || !tol.is_finite() || tol <= 0.0 {
        return None;
    }
    let (lo, hi) = (x[0], x[n - 1]);
    if hi <= lo {
        return None;
    }
    let t: Vec<f64> = x.iter().map(|v| 2.0 * (v - lo) / (hi - lo) - 1.0).collect();
    let fit = pull_down(&t, y, order, tol)?;
    let mut r: Vec<f64> = y.iter().zip(&fit).map(|(v, f)| v - f).collect();
    crate::sortc::slice_by(&mut r, |p, q| {
        p.partial_cmp(q).unwrap_or(std::cmp::Ordering::Equal)
    });
    let k = ((below / 100.0) * (n - 1) as f64).round() as usize;
    let shift = r[k.min(n - 1)];
    Some(fit.iter().map(|f| f + shift).collect())
}

#[cfg(test)]
#[path = "trace_fondo_poly_tests.rs"]
mod tests;
