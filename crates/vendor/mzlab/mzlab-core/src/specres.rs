//! Resolving power of the peaks of one profile spectrum, for the label field "resolution" (`spec-deconv/1`, member `resolution`): m / FWHM, with the FWHM read
//! from the profile line around each peak by linear interpolation at half the apex. A peak whose half height is not reached inside the line (cut at an
//! edge, or no profile around it) has no value; the rest of the answer does not change.

/// The first index of `x` (sorted) not below `v`.
fn lower(x: &[f64], v: f64) -> usize {
    x.partition_point(|a| *a < v)
}

/// The x where the line from (x0, y0) to (x1, y1) is at `h`.
fn cross(x0: f64, y0: f64, x1: f64, y1: f64, h: f64) -> f64 {
    if (y1 - y0).abs() < f64::EPSILON {
        x0
    } else {
        x0 + (h - y0) * (x1 - x0) / (y1 - y0)
    }
}

/// `(fwhm, m / fwhm)` of the profile peak under the centroid `m`: the apex is the highest point within `reach` Da of `m`, then the line is walked down each way
/// to half the apex. None when the line is empty, unsorted or too short, or the half height is not reached on one side.
pub fn at(pmz: &[f64], py: &[f64], m: f64, reach: f64) -> Option<(f64, f64)> {
    if pmz.len() < 3
        || pmz.len() != py.len()
        || !m.is_finite()
        || m <= 0.0
        || !reach.is_finite()
        || reach <= 0.0
    {
        return None;
    }
    let (a, b) = (lower(pmz, m - reach), lower(pmz, m + reach).min(pmz.len()));
    let apex = (a..b).max_by(|i, j| py[*i].total_cmp(&py[*j]))?;
    let h = py[apex] / 2.0;
    if !h.is_finite() || h <= 0.0 {
        return None;
    }
    let mut lo = apex;
    while lo > 0 && py[lo - 1] > h {
        lo -= 1;
    }
    let mut hi = apex;
    while hi + 1 < py.len() && py[hi + 1] > h {
        hi += 1;
    }
    if lo == 0 || hi + 1 >= py.len() {
        return None;
    }
    let left = cross(pmz[lo - 1], py[lo - 1], pmz[lo], py[lo], h);
    let right = cross(pmz[hi], py[hi], pmz[hi + 1], py[hi + 1], h);
    let w = right - left;
    (w > 0.0 && w.is_finite()).then(|| (w, m / w))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A Gaussian of FWHM `w` at `c`, sampled every `step`.
    fn gauss(c: f64, w: f64, step: f64) -> (Vec<f64>, Vec<f64>) {
        let s = w / 2.3548;
        let x: Vec<f64> = (-200..=200).map(|i| c + i as f64 * step).collect();
        let y = x
            .iter()
            .map(|v| 1000.0 * (-0.5 * ((v - c) / s).powi(2)).exp())
            .collect();
        (x, y)
    }

    #[test]
    fn a_gaussian_gives_its_width_and_resolving_power() {
        let (x, y) = gauss(500.0, 0.005, 0.0005);
        let (w, r) = at(&x, &y, 500.001, 0.01).unwrap();
        assert!((w - 0.005).abs() < 2e-5, "{w}");
        assert!((r - 100_000.0).abs() < 500.0, "{r}");
    }

    #[test]
    fn a_peak_cut_by_the_edge_or_without_a_line_has_no_value() {
        let (x, y) = gauss(500.0, 0.005, 0.0005);
        assert!(at(&x[..205], &y[..205], 500.0, 0.01).is_none());
        assert!(at(&[], &[], 500.0, 0.01).is_none());
        assert!(at(&x, &y[..10], 500.0, 0.01).is_none());
    }
}
