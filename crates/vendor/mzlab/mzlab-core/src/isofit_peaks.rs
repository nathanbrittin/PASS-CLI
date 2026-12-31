//! The observed peaks of `isofit`: the points of one spectrum inside the cluster window, as they are for centroid data, or the apexes of a
//! profile with the centroid of their upper half. Whether the points are a profile is given by the caller or read from their spacing.

/// One observed peak: its m/z (the centroid of a profile peak) and its height.
#[derive(Clone, Copy, PartialEq, Debug)]
pub struct Obs {
    pub mz: f64,
    pub y: f64,
}

pub struct Seen {
    pub peaks: Vec<Obs>,
    pub profile: bool,
    /// Median distance between two neighbouring points of the window, Da.
    pub step: Option<f64>,
    /// Highest point of the window.
    pub top: f64,
    /// Full width at half height of each peak, Da (a profile apex with both flanks below half its height; none for centroids).
    pub widths: Vec<Option<f64>>,
}

/// The peaks of the points inside `window`. `half`: two points closer than this belong to one profile peak (`None`: the width is not known, so the
/// points are centroids unless the caller says otherwise). `profile`: the caller's word, or `None` to read it from the median spacing.
pub fn observed(
    mz: &[f64],
    y: &[f64],
    window: (f64, f64),
    half: Option<f64>,
    profile: Option<bool>,
) -> Seen {
    let mut pts: Vec<(f64, f64)> = mz
        .iter()
        .zip(y)
        .filter(|(m, v)| m.is_finite() && v.is_finite() && **m >= window.0 && **m <= window.1)
        .map(|(m, v)| (*m, v.max(0.0)))
        .collect();
    crate::sortc::by(&mut pts, |a, b| a.0.total_cmp(&b.0));
    let top = pts.iter().map(|p| p.1).fold(0.0, f64::max);
    let mut gaps: Vec<f64> = pts.windows(2).map(|w| w[1].0 - w[0].0).collect();
    crate::sortc::by(&mut gaps, |a, b| a.total_cmp(b));
    let step = (!gaps.is_empty()).then(|| gaps[gaps.len() / 2]);
    let is_profile = profile.unwrap_or(matches!((step, half), (Some(s), Some(h)) if s < h));
    let (peaks, widths) = match (is_profile, half) {
        (true, Some(h)) => apexes(&pts, h),
        // a profile of unknown width: every local maximum
        (true, None) => apexes(&pts, 0.0),
        _ => pts
            .iter()
            .filter(|p| p.1 > 0.0)
            .map(|p| (Obs { mz: p.0, y: p.1 }, None))
            .unzip(),
    };
    Seen {
        peaks,
        profile: is_profile,
        step,
        top,
        widths,
    }
}

/// The intensity-weighted m/z of the line through `pts`, from where it crosses `half` on the `left` to where it does on the `right`. Without the ends of
/// the line the centre moves with the sampling: up to 2 ppm at six points per peak width.
fn centre(pts: &[(f64, f64)], left: Option<f64>, right: Option<f64>, half: f64) -> Option<f64> {
    let line = left
        .map(|x| (x, half))
        .into_iter()
        .chain(pts.iter().copied())
        .chain(right.map(|x| (x, half)));
    let (mut sw, mut sm, mut last) = (0.0, 0.0, None::<(f64, f64)>);
    for p in line {
        if let Some(q) = last {
            let d = p.0 - q.0;
            sw += d * (p.1 + q.1);
            sm += d * (p.0 * p.1 + q.0 * q.1);
        }
        last = Some(p);
    }
    (sw > 0.0).then(|| sm / sw)
}

/// The apexes of a profile: a point above zero that no point within `half` exceeds (the first one of a flat top), with the intensity-weighted
/// m/z of its line at or above half its height, and its full width at half height (linear between the points that straddle it).
fn apexes(pts: &[(f64, f64)], half: f64) -> (Vec<Obs>, Vec<Option<f64>>) {
    let (mut out, mut widths) = (Vec::new(), Vec::new());
    for (i, &(m, v)) in pts.iter().enumerate() {
        if v <= 0.0 {
            continue;
        }
        let near = |j: usize| (pts[j].0 - m).abs() <= half || j + 1 == i || j == i + 1;
        let before = (0..i).rev().take_while(|&j| near(j)).any(|j| pts[j].1 >= v);
        let after = (i + 1..pts.len())
            .take_while(|&j| near(j))
            .any(|j| pts[j].1 > v);
        if before || after {
            continue;
        }
        let (mut lo, mut hi) = (i, i);
        while lo > 0 && pts[lo - 1].1 >= v / 2.0 && pts[lo - 1].1 <= pts[lo].1 {
            lo -= 1;
        }
        while hi + 1 < pts.len() && pts[hi + 1].1 >= v / 2.0 && pts[hi + 1].1 <= pts[hi].1 {
            hi += 1;
        }
        // where the line between a point under half the height and its neighbour above crosses it
        let cross =
            |a: (f64, f64), b: (f64, f64)| a.0 + (b.0 - a.0) * (v / 2.0 - a.1) / (b.1 - a.1);
        let left = (lo > 0 && pts[lo - 1].1 < v / 2.0).then(|| cross(pts[lo - 1], pts[lo]));
        let right =
            (hi + 1 < pts.len() && pts[hi + 1].1 < v / 2.0).then(|| cross(pts[hi + 1], pts[hi]));
        out.push(Obs {
            mz: centre(&pts[lo..=hi], left, right, v / 2.0).unwrap_or(m),
            y: v,
        });
        widths.push(left.zip(right).map(|(l, r)| r - l));
    }
    (out, widths)
}
