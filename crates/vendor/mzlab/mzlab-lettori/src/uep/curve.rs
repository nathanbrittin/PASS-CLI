//! From a position on the detector to an m/z: the smoothing spline UNIFI draws through the reference masses. The square root of the m/z is a natural cubic
//! spline of the position, with a knot at each observed position, each weighted by its error, and straight lines beyond the first and the last.
//! How stiff it is was found from the peak lists UNIFI keeps in a public package, which hold the position and the m/z of each peak: with the rule of
//! `stiffness` the two agree within a part in 10^11. Only sums, products, quotients and square roots: the same bits in the site and in the app.

/// More reference masses than a calibration has: a false count costs no time.
const MOST: usize = 256;
/// Error of a position (steps of the detector) when the file gives none.
const ERROR: f64 = 0.1;

pub(super) struct Curve {
    x: Vec<f64>,
    /// Value and second derivative at each knot.
    y: Vec<f64>,
    bend: Vec<f64>,
}

impl Curve {
    /// `None` when the points make no calibration: fewer than two, or positions or masses that do not grow.
    pub(super) fn new(masses: &[f64], positions: &[f64], errors: &[f64]) -> Option<Curve> {
        let n = masses.len();
        let grows =
            |v: &[f64]| v.windows(2).all(|w| w[0] < w[1]) && v.iter().all(|x| x.is_finite());
        if !(2..=MOST).contains(&n)
            || positions.len() != n
            || !grows(masses)
            || !grows(positions)
            || masses[0] <= 0.0
        {
            return None;
        }
        let root: Vec<f64> = masses.iter().map(|m| m.sqrt()).collect();
        let good = errors.len() == n && errors.iter().all(|e| *e > 0.0 && e.is_finite());
        let errors = if good {
            errors.to_vec()
        } else {
            vec![ERROR; n]
        };
        let y = smooth(positions, &root, &errors);
        let bend = bends(positions, &y);
        Some(Curve {
            x: positions.to_vec(),
            y,
            bend,
        })
    }

    pub(super) fn mz(&self, position: f64) -> f64 {
        let last = self.x.len() - 1;
        let i = self.x.partition_point(|x| *x <= position).clamp(1, last) - 1;
        let (x0, x1) = (self.x[i], self.x[i + 1]);
        let h = x1 - x0;
        let slope = (self.y[i + 1] - self.y[i]) / h;
        let (b0, b1) = (self.bend[i], self.bend[i + 1]);
        let root = if position < x0 {
            self.y[i] + (position - x0) * (slope - h * (2.0 * b0 + b1) / 6.0)
        } else if position > x1 {
            self.y[i + 1] + (position - x1) * (slope + h * (b0 + 2.0 * b1) / 6.0)
        } else {
            let (a, b) = (x1 - position, position - x0);
            (a * self.y[i] + b * self.y[i + 1]) / h
                - a * b / 6.0 * (b0 * (1.0 + a / h) + b1 * (1.0 + b / h))
        };
        // a line that has gone below zero has no mass
        if root > 0.0 {
            root * root
        } else {
            0.0
        }
    }
}

/// The second derivatives of the natural cubic spline through the points.
fn bends(x: &[f64], y: &[f64]) -> Vec<f64> {
    let n = x.len();
    let mut out = vec![0.0; n];
    // forward sweep of the tridiagonal system: the ratio and the right side of each row
    let (mut ratio, mut right) = (vec![0.0; n], vec![0.0; n]);
    for i in 1..n - 1 {
        let (a, b) = (x[i] - x[i - 1], x[i + 1] - x[i]);
        let turn = (y[i + 1] - y[i]) / b - (y[i] - y[i - 1]) / a;
        let pivot = (a + b) / 3.0 - a / 6.0 * ratio[i - 1];
        ratio[i] = b / 6.0 / pivot;
        right[i] = (turn - a / 6.0 * right[i - 1]) / pivot;
    }
    for i in (1..n - 1).rev() {
        out[i] = right[i] - ratio[i] * out[i + 1];
    }
    out
}

/// The slope of the straight line nearest to the points.
fn slope(x: &[f64], y: &[f64]) -> f64 {
    let n = x.len() as f64;
    let (mx, my) = (x.iter().sum::<f64>() / n, y.iter().sum::<f64>() / n);
    let both = x
        .iter()
        .zip(y)
        .map(|(a, b)| (a - mx) * (b - my))
        .sum::<f64>();
    both / x.iter().map(|a| (a - mx) * (a - mx)).sum::<f64>()
}

/// The values at the knots of the smoothing spline through `y`.
fn smooth(x: &[f64], y: &[f64], errors: &[f64]) -> Vec<f64> {
    let n = x.len();
    let span = x[n - 1] - x[0];
    let at: Vec<f64> = x.iter().map(|v| (v - x[0]) / span).collect();
    // in steps of the detector, as the errors; from the line of the ends, so that no digit is lost to it
    let step = slope(x, y);
    let line = |i: usize| y[0] + (y[n - 1] - y[0]) * at[i];
    let scaled: Vec<f64> = (0..n)
        .map(|i| (y[i] - line(i)) / step / errors[i])
        .collect();
    let mut bending = energy(&at);
    for i in 0..n {
        for j in 0..n {
            bending[i][j] *= errors[i] * errors[j];
        }
    }
    let (values, vectors) = eigen(bending);
    let part: Vec<f64> = (0..n)
        .map(|k| (0..n).map(|i| vectors[i][k] * scaled[i]).sum())
        .collect();
    let stiff = stiffness(&values, &part);
    let kept: Vec<f64> = (0..n)
        .map(|k| part[k] / (1.0 + stiff * values[k]))
        .collect();
    (0..n)
        .map(|i| {
            let v: f64 = (0..n).map(|k| vectors[i][k] * kept[k]).sum();
            line(i) + v * errors[i] * step
        })
        .collect()
}

/// The weight of the bending: where it equals the degrees of freedom of the curve less 2.5. Those go from the number of points to 2, the straight line,
/// while the bending is 0 at both ends, so there is one.
fn stiffness(values: &[f64], part: &[f64]) -> f64 {
    let top = values.iter().fold(0.0, |a: f64, b| a.max(*b));
    if top <= 0.0 {
        return 0.0;
    }
    let too_stiff = |s: f64| {
        let (mut bending, mut freedom) = (0.0, 0.0);
        for (v, p) in values.iter().zip(part) {
            let d = 1.0 + s * v;
            bending += s * v * p * p / (d * d);
            freedom += 1.0 / d;
        }
        bending > freedom - 2.5
    };
    let (mut low, mut high) = (1e-9 / top, 1e15 / top);
    for _ in 0..80 {
        let middle = low.sqrt() * high.sqrt();
        if too_stiff(middle) {
            high = middle;
        } else {
            low = middle;
        }
    }
    low.sqrt() * high.sqrt()
}

/// The matrix K for which y K y is the integral of the squared second derivative of the natural spline through y.
fn energy(x: &[f64]) -> Vec<Vec<f64>> {
    let n = x.len();
    let mut k = vec![vec![0.0; n]; n];
    for j in 0..n {
        let mut unit = vec![0.0; n];
        unit[j] = 1.0;
        let bend = bends(x, &unit);
        // the jump of the third derivative at each knot
        let jump = |i: usize| (bend[i + 1] - bend[i]) / (x[i + 1] - x[i]);
        for (i, row) in k.iter_mut().enumerate() {
            let before = if i > 0 { jump(i - 1) } else { 0.0 };
            let after = if i + 1 < n { jump(i) } else { 0.0 };
            row[j] = after - before;
        }
    }
    k
}

/// The eigenvalues of a symmetric matrix with none below zero, and its eigenvectors as columns (Jacobi).
fn eigen(mut a: Vec<Vec<f64>>) -> (Vec<f64>, Vec<Vec<f64>>) {
    let n = a.len();
    let mut v = vec![vec![0.0; n]; n];
    for (i, row) in v.iter_mut().enumerate() {
        row[i] = 1.0;
    }
    for _ in 0..60 {
        let mut turned = false;
        for p in 0..n {
            for q in p + 1..n {
                let off = (a[p][q] + a[q][p]) / 2.0;
                if off.abs() <= 1e-17 * (a[p][p].abs() * a[q][q].abs()).sqrt() || off == 0.0 {
                    continue;
                }
                turned = true;
                let theta = (a[q][q] - a[p][p]) / (2.0 * off);
                let sign = if theta < 0.0 { -1.0 } else { 1.0 };
                let t = sign / (theta.abs() + (theta * theta + 1.0).sqrt());
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for row in a.iter_mut().chain(v.iter_mut()) {
                    let (x, y) = (row[p], row[q]);
                    row[p] = c * x - s * y;
                    row[q] = s * x + c * y;
                }
                let (above, below) = a.split_at_mut(q);
                for (one, two) in above[p].iter_mut().zip(below[0].iter_mut()).take(n) {
                    let (x, y) = (*one, *two);
                    *one = c * x - s * y;
                    *two = s * x + c * y;
                }
            }
        }
        if !turned {
            break;
        }
    }
    // the two of the straight lines are zero but for the rounding
    let top = (0..n).fold(0.0, |m: f64, i| m.max(a[i][i]));
    let clean = |i: usize| Some(a[i][i]).filter(|x| *x > top * 1e-13).unwrap_or(0.0);
    ((0..n).map(clean).collect(), v)
}
