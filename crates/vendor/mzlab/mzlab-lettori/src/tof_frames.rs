//! A frame of an ion-mobility run on a TOF (`uimf`, `mbi`): its points by bin of the flight time and by scan, as one profile spectrum and as points with their drift time.

use mzlab_core::mzml::Spectrum;
#[cfg(any(feature = "mobility", feature = "uimf"))]
use mzlab_core::mzmlwrite::{self, Frame};
use mzlab_core::readers::ScanEntry;

/// A bin, the scan it comes from and its counts.
pub type Point = (u32, u32, i32);

/// The points of a frame as its reader found them, sorted, with the zeros beside the peaks and without the bins that `mz` gives no mass.
pub fn finished(mut points: Vec<Point>, mz: impl Fn(u32) -> Option<f64>) -> Vec<Point> {
    points.sort_unstable_by_key(|p| (p.0, p.1));
    let mut out = with_zeros(&points);
    out.retain(|p| mz(p.0).is_some());
    out
}

/// The points of a frame, sorted by bin, with a point of no counts on the empty bins beside them: a profile starts and ends every peak at zero.
/// The added points take the scan of their neighbour.
fn with_zeros(points: &[Point]) -> Vec<Point> {
    let mut out: Vec<Point> = Vec::with_capacity(points.len() * 2);
    for &(bin, scan, y) in points {
        match out.last().copied() {
            Some((last, _, _)) if bin <= last + 1 => {}
            Some((last, s, _)) => {
                out.push((last + 1, s, 0));
                if bin > last + 2 {
                    out.push((bin - 1, scan, 0));
                }
            }
            None if bin > 0 => out.push((bin - 1, scan, 0)),
            None => {}
        }
        out.push((bin, scan, y));
    }
    if let Some(&(bin, scan, _)) = out.last() {
        out.push((bin.saturating_add(1), scan, 0));
    }
    out
}

/// The bins of a frame with the counts of all its scans.
pub fn sum(points: &[Point]) -> Vec<(u32, f64)> {
    let mut out: Vec<(u32, f64)> = Vec::new();
    for &(bin, _, y) in points {
        match out.last_mut().filter(|l| l.0 == bin) {
            Some(l) => l.1 += f64::from(y),
            None => out.push((bin, f64::from(y))),
        }
    }
    out
}

/// The highest of the counts of `sum`.
pub fn top(bins: &[(u32, f64)]) -> f64 {
    bins.iter().fold(0.0, |m: f64, p| m.max(p.1))
}

/// Row `k` of the index, with the points of `sum`.
pub fn spectrum(
    k: usize,
    e: &ScanEntry,
    bins: &[(u32, f64)],
    mz: impl Fn(u32) -> Option<f64>,
) -> Spectrum {
    let y: Vec<f64> = bins.iter().map(|p| p.1).collect();
    Spectrum {
        index: k,
        id: e.id.clone(),
        level: e.livello,
        rt: e.rt,
        polarity: e.polarita,
        profile: true,
        filter: e.filtro.clone(),
        precursor: None,
        mz: bins.iter().map(|p| mz(p.0).unwrap_or(0.0)).collect(),
        intensity: y.iter().map(|&v| v as f32).collect(),
        wide: y.iter().any(|&v| f64::from(v as f32) != v).then_some(y),
    }
}

/// The points with their drift time, `step` ms for each scan.
#[cfg(any(feature = "mobility", feature = "uimf"))]
pub fn drift(points: &[Point], step: f64, mz: impl Fn(u32) -> Option<f64>) -> Frame {
    let mut last = (0, 0.0);
    Frame {
        // the scans of a bin follow each other: one m/z for all of them
        mz: points
            .iter()
            .map(|p| {
                if last.0 != p.0 || last.1 == 0.0 {
                    last = (p.0, mz(p.0).unwrap_or(0.0));
                }
                last.1
            })
            .collect(),
        intensity: points.iter().map(|p| p.2 as f32).collect::<Vec<_>>().into(),
        mobility: points
            .iter()
            .map(|p| (f64::from(p.1) * step) as f32)
            .collect::<Vec<_>>()
            .into(),
        array: mzmlwrite::DRIFT_ARRAY,
        curve: None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_peak_starts_and_ends_at_zero() {
        let p = [(0, 1, 3), (1, 1, 4), (3, 2, 5), (9, 1, 6), (9, 2, 7)];
        let bins: Vec<(u32, i32)> = with_zeros(&p).iter().map(|x| (x.0, x.2)).collect();
        let want = [
            (0, 3),
            (1, 4),
            (2, 0),
            (3, 5),
            (4, 0),
            (8, 0),
            (9, 6),
            (9, 7),
            (10, 0),
        ];
        assert_eq!(bins, want);
    }
}
