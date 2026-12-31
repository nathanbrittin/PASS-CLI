//! Local evidence from one extracted trace around an aligned retention time.
//! The caller chooses the time window and supplies the adjacent flanks.
//! Measurements carry no promotion or rejection policy.

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Evidence {
    /// Time of the highest corrected sample minus the aligned time.
    pub offset: f64,
    /// Signed height above the line joining the two flank medians.
    pub height: f64,
    /// Median absolute distance of flank samples from that line.
    pub flank_error: f64,
    /// Immediate neighbours inside the window, in acquisition order.
    pub neighbours: [Option<Neighbour>; 2],
    /// Typical interval across the supplied trace, including flanks.
    pub median_step: f64,
    /// A sampled window bracketed by at least two scans on either side.
    pub covered: bool,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Neighbour {
    /// Time separation from the apex, including any missing scans.
    pub separation: f64,
    /// Signed height above the same line at this scan's time.
    pub height: f64,
}

// All callers supply nonempty finite samples.
fn median(mut values: Vec<f64>) -> f64 {
    let mid = values.len() / 2;
    let even = values.len().is_multiple_of(2);
    let (lower, centre, _) = values.select_nth_unstable_by(mid, f64::total_cmp);
    if even {
        let left = lower.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        left.midpoint(*centre)
    } else {
        *centre
    }
}

/// Inspect scans within `radius` of `aligned` (inclusive). Use all supplied
/// scans outside this interval as local flanks. Keep zero readings in place.
/// Missing coverage on either side, an empty window or invalid data give None.
pub fn measure(time: &[f64], signal: &[f64], aligned: f64, radius: f64) -> Option<Evidence> {
    if time.len() != signal.len()
        || !aligned.is_finite()
        || !radius.is_finite()
        || radius < 0.0
        || time.iter().chain(signal).any(|v| !v.is_finite())
        || time.windows(2).any(|w| w[0] >= w[1])
    {
        return None;
    }
    let start = time.partition_point(|&t| t < aligned - radius);
    let end = time.partition_point(|&t| t <= aligned + radius);
    if start == 0 || start == end || end == time.len() {
        return None;
    }
    let anchor = |range: std::ops::Range<usize>| {
        (
            median(time[range.clone()].to_vec()),
            median(signal[range].to_vec()),
        )
    };
    let (t0, y0) = anchor(0..start);
    let (t1, y1) = anchor(end..time.len());
    if !(t1 - t0).is_finite() {
        return None;
    }
    let corrected = |i: usize| {
        let weight = (time[i] - t0) / (t1 - t0);
        signal[i] - (y0 + weight * (y1 - y0))
    };
    let residuals: Vec<_> = (0..time.len()).map(corrected).collect();
    if residuals.iter().any(|x| !x.is_finite()) {
        return None;
    }
    let apex = (start..end).max_by(|&a, &b| residuals[a].total_cmp(&residuals[b]))?;
    let neighbour = |i: usize| Neighbour {
        separation: (time[i] - time[apex]).abs(),
        height: residuals[i],
    };
    let flanks = (0..start).chain(end..time.len());
    let median_step = median(time.windows(2).map(|w| w[1] - w[0]).collect());
    let covered = start >= 2
        && time.len() - end >= 2
        && end - start >= 3
        && time[start - 1..=end]
            .windows(2)
            .all(|w| w[1] - w[0] <= 1.5 * median_step);
    Some(Evidence {
        offset: time[apex] - aligned,
        height: residuals[apex],
        flank_error: median(flanks.map(|i| residuals[i].abs()).collect()),
        neighbours: [
            (apex > start).then(|| neighbour(apex - 1)),
            (apex + 1 < end).then(|| neighbour(apex + 1)),
        ],
        median_step,
        covered,
    })
}

#[cfg(test)]
#[test]
fn matched_area_on_a_drifting_baseline() {
    let time = [0., 1., 2., 3., 4., 5., 6., 7., 8.];
    for scale in [1.0 / 1024., 1., 1024.] {
        let observe = |centre: [f64; 3]| {
            let mut signal = time.map(|t| scale * (2. + t));
            for (v, extra) in signal[3..6].iter_mut().zip(centre) {
                *v += scale * extra;
            }
            measure(&time, &signal, 4., 1.).unwrap()
        };
        let peak = observe([1., 5., 2.]);
        let spike = observe([0., 8., 0.]);
        assert_eq!(peak.height, 5. * scale);
        assert_eq!(
            peak.neighbours.map(|n| n.unwrap().height),
            [scale, 2. * scale]
        );
        assert_eq!(spike.neighbours.map(|n| n.unwrap().height), [0., 0.]);
        assert_eq!(observe([0.; 3]).height, 0.);
    }
}

#[cfg(test)]
#[test]
fn irregular_sampling_and_zero_readings_stay_visible() {
    let time = [0., 1., 2., 3., 4., 7., 8., 9., 10.];
    let signal = [1., 3., 2., 0., 7., 4., 3., 1., 2.];
    let e = measure(&time, &signal, 5., 2.).unwrap();
    assert_eq!(e.offset, -1.);
    assert_eq!(e.median_step, 1.);
    assert_eq!(e.flank_error, 1.);
    assert_eq!(e.neighbours[0].unwrap().height, -2.);
    assert_eq!(e.neighbours[1].unwrap().separation, 3.);
    let single = measure(&time, &signal, 4., 0.).unwrap();
    assert_eq!(single.neighbours, [None, None]);
}

#[cfg(test)]
#[test]
fn unknown_when_coverage_is_missing_or_invalid() {
    let t = [0., 1., 2.];
    assert!(measure(&t, &t, 0., 0.).is_none());
    assert!(measure(&t, &t, 2., 0.).is_none());
    assert!(measure(&t, &t, 0.5, 0.).is_none());
    assert!(measure(&t, &t[..2], 1., 0.).is_none());
    assert!(measure(&[0., 1., 1.], &t, 1., 0.).is_none());
    assert!(measure(&t, &[0., f64::NAN, 0.], 1., 0.).is_none());
}

/// Local observations only. An isolated scan is not proof of background.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Support {
    Coherent,
    Uncertain,
    NoProminence,
}

impl Evidence {
    /// The one of two observations whose apex rose higher above its baseline.
    pub fn higher(self, other: Evidence) -> Evidence {
        if other.height > self.height {
            other
        } else {
            self
        }
    }

    /// Require a neighbouring rise above the flank variation for positive
    /// support. A gap or an isolated apex cannot justify removing a row.
    pub fn support(&self) -> Support {
        let adjacent = |n: &Neighbour| n.separation <= 1.5 * self.median_step;
        if self.height > self.flank_error
            && self
                .neighbours
                .iter()
                .flatten()
                .any(|n| adjacent(n) && n.height > self.flank_error)
        {
            return Support::Coherent;
        }
        if self.height <= 0.0 && self.covered && self.flank_error == 0.0 {
            return Support::NoProminence;
        }
        Support::Uncertain
    }
}

/// Any credible observation wins. Only unanimous measured background can
/// exclude automatic promotion. An empty series has no negative evidence.
pub fn across_files(files: impl IntoIterator<Item = Option<Evidence>>) -> Support {
    let mut result = None;
    for evidence in files {
        match evidence.map(|e| e.support()) {
            Some(Support::Coherent) => return Support::Coherent,
            Some(Support::NoProminence) if result.is_none() => result = Some(Support::NoProminence),
            Some(Support::NoProminence) => {}
            _ => result = Some(Support::Uncertain),
        }
    }
    result.unwrap_or(Support::Uncertain)
}

#[cfg(test)]
#[path = "support_tests.rs"]
mod support_tests;
