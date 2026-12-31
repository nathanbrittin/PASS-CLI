//! The peaks of a stretch of a profile MS1 scan, for the purity and the isotope fit of `raw ms2 checks`. In a profile scan a peak is many points, and only
//! the few at its top lie within 5 ppm of the ion: read point by point, a pure precursor looks co-isolated. Here each peak becomes one (m/z, height).

/// Two maxima are two peaks when the valley between them falls under this share of the lower one; a shallower dip is noise on one peak.
const VALLEY: f64 = 0.5;

/// The peaks of the profile points `v`: m/z (between the points, from the top and its two neighbours) and height, in m/z order.
pub(super) fn pick(mut v: Vec<(f64, f64)>) -> Vec<(f64, f64)> {
    crate::sortc::slice_by(&mut v, |a, b| a.0.total_cmp(&b.0));
    let y = |i: usize| v.get(i).map_or(0.0, |p| p.1);
    // spacing under which two points are neighbours: a scan written without its zeros has a gap between two peaks
    let mut gaps: Vec<f64> = v.windows(2).map(|w| w[1].0 - w[0].0).collect();
    let step = 3.0 * crate::signal::median_opt(&mut gaps).unwrap_or(0.0);
    // the top of each peak and the lowest point since it
    let mut tops: Vec<usize> = Vec::new();
    let mut low = f64::INFINITY;
    for i in 0..v.len() {
        if i > 0 && v[i].0 - v[i - 1].0 > step {
            low = 0.0;
        }
        match tops.last_mut() {
            Some(t) if low >= VALLEY * y(*t).min(y(i)) => {
                if y(i) > y(*t) {
                    (*t, low) = (i, f64::INFINITY);
                }
            }
            // the signal rises again out of a valley (or this is the first point): a new peak
            _ if y(i) > 0.0 => {
                tops.push(i);
                low = f64::INFINITY;
            }
            _ => {}
        }
        low = low.min(y(i));
    }
    tops.into_iter()
        .map(|t| (centre(&v, t, step), y(t)))
        .collect()
}

/// The m/z of the peak with its top at point `t`: the top of a parabola through the logarithms of `t` and its neighbours, exact for a Gaussian peak.
fn centre(v: &[(f64, f64)], t: usize, step: f64) -> f64 {
    let (mz, _) = v[t];
    let ln = |p: Option<&(f64, f64)>| {
        p.filter(|p| p.1 > 0.0 && (p.0 - mz).abs() <= step)
            .map(|p| (p.0, libm::log(p.1)))
    };
    let before = t.checked_sub(1).and_then(|i| v.get(i));
    match (ln(before), ln(v.get(t)), ln(v.get(t + 1))) {
        (Some((a, l)), Some((_, c)), Some((b, r))) if 2.0 * c > l + r => {
            mz + 0.25 * (l - r) / (l + r - 2.0 * c) * (b - a)
        }
        _ => mz,
    }
}

#[cfg(test)]
#[path = "peaks_tests.rs"]
mod tests;
