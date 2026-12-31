//! The lock mass correction. The reference is sprayed every few seconds or minutes, and its measured m/z over the true one is the error of the instrument at
//! that time. UNIFI keeps what it measured in a table, and corrects each peak by the ratio at its retention time: on the straight line between two rows,
//! the ratio of the nearest row before the first and after the last. In a package without that table (a run not processed) mzLab measures the reference itself.

use crate::lockratio::Ratios;

/// Scans of the reference summed for one measure, as UNIFI does.
const TOGETHER: usize = 3;
/// How far from the reference its peak is looked for, m/z.
pub(super) const WINDOW: f64 = 0.5;
/// Steps of the detector on each side of the top that make the centroid.
const SIDE: i64 = 8;

#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Origin {
    /// The table UNIFI wrote.
    Table,
    /// The scans of the reference, measured by mzLab.
    Scans,
}

#[derive(Debug, Clone)]
pub(super) struct Lock {
    pub(super) ratios: Ratios,
    pub(super) origin: Origin,
}

impl Lock {
    /// `None` without a measure.
    pub(super) fn new(rows: impl Iterator<Item = (f64, f64, f64)>, origin: Origin) -> Option<Lock> {
        let all = rows
            .filter(|(rt, reference, found)| {
                rt.is_finite() && *reference > 0.0 && (found - reference).abs() <= WINDOW
            })
            .map(|(rt, reference, found)| (rt, reference / found))
            .collect();
        Ratios::new(all).map(|ratios| Lock { ratios, origin })
    }
}

/// The mean time and the position of the highest peak of each `TOGETHER` scans of the reference; a scan is its time and its points near the reference.
pub(super) fn centres(scans: &[(f64, Vec<(i64, i64)>)]) -> Vec<(f64, f64)> {
    let one = |group: &[(f64, Vec<(i64, i64)>)]| {
        let mut points: Vec<(i64, i64)> = group.iter().flat_map(|s| s.1.iter().copied()).collect();
        mzlab_core::sortc::slice_by(&mut points, |a, b| a.0.cmp(&b.0));
        let mut sum: Vec<(i64, i64)> = Vec::new();
        for (at, y) in points {
            match sum.last_mut().filter(|l| l.0 == at) {
                Some(l) => l.1 += y,
                None => sum.push((at, y)),
            }
        }
        let top = sum
            .iter()
            .fold((0, 0), |m, p| if p.1 > m.1 { *p } else { m });
        if top.1 <= 0 {
            return None;
        }
        let near = sum.iter().filter(|p| (p.0 - top.0).abs() <= SIDE);
        let (mut all, mut moment) = (0.0, 0.0);
        for p in near {
            all += p.1 as f64;
            moment += (p.0 - top.0) as f64 * p.1 as f64;
        }
        let rt = group.iter().map(|s| s.0).sum::<f64>() / group.len() as f64;
        Some((rt, top.0 as f64 + moment / all))
    };
    scans.chunks(TOGETHER).filter_map(one).collect()
}
