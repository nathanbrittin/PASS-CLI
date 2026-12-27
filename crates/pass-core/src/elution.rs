//! When each ion elutes, and one averaged MS2 spectrum per ion. Together they
//! turn the similarity of single scans into areas of retention time.

use crate::features::{Feature, Traces};
use crate::preprocess::merge;
use crate::raw::{mz_window, RawStore};
use crate::similarity::within;
use crate::{SpectrumMeta, SpectrumSet, Tolerance};

/// The stretch of the run over which an ion is seen, in minutes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Span {
    pub from: f32,
    pub to: f32,
    /// How long the ion stays without interruption. Longer than `to - from`
    /// where another feature of the same ion takes over; long for a background
    /// ion.
    pub width: f32,
}

/// Part of the apex intensity below which an ion no longer counts as eluting.
const EDGE: f32 = 0.1;

/// The [`Span`] of each of `features`, which come from
/// [`crate::features::find`] with the same `tolerance`: from the apex outwards
/// while the ion keeps a tenth of its apex intensity, and at most to the middle
/// between it and the next feature of the same ion. An ion that no MS1 spectrum
/// shows spans its MS2 scans.
pub fn spans(raw: &RawStore, features: &[Feature], tolerance: Tolerance) -> Vec<Span> {
    let traces = Traces::new(raw);
    let rt = |scan: u32| raw.scans().rt[scan as usize];
    let mut by_mz: Vec<u32> = (0..features.len() as u32).collect();
    let mz = |k: u32| features[k as usize].precursor_mz;
    by_mz.sort_unstable_by(|&a, &b| mz(a).total_cmp(&mz(b)));

    features
        .iter()
        .map(|own| {
            if own.apex_intensity <= 0.0 {
                let times = own.scans.iter().map(|&scan| rt(scan));
                let from = times.clone().fold(f32::INFINITY, f32::min);
                let to = times.fold(f32::NEG_INFINITY, f32::max);
                return Span {
                    from,
                    to,
                    width: to - from,
                };
            }
            let window = mz_window(own.precursor_mz.into(), tolerance.da.into(), tolerance.ppm.into());
            let (mut from, mut to) = traces.extent(window, own.polarity, own.rt_apex, EDGE * own.apex_intensity);
            let width = to - from;
            // Generous bounds: `within` applies the exact test.
            let margin = 2.0 * tolerance.at(own.precursor_mz) + own.precursor_mz * f32::EPSILON;
            let start = by_mz.partition_point(|&k| mz(k) < own.precursor_mz - margin);
            for &k in by_mz[start..]
                .iter()
                .take_while(|&&k| mz(k) <= own.precursor_mz + margin)
            {
                let other = &features[k as usize];
                if other.polarity != own.polarity
                    || other.charge != own.charge
                    || !within(other.precursor_mz, own.precursor_mz, tolerance)
                {
                    continue;
                }
                let middle = (other.rt_apex + own.rt_apex) / 2.0;
                if other.rt_apex < own.rt_apex {
                    from = from.max(middle);
                } else if other.rt_apex > own.rt_apex {
                    to = to.min(middle);
                }
            }
            Span { from, to, width }
        })
        .collect()
}

/// One averaged spectrum per feature, in the same order.
///
/// `set` holds the prepared MS2 spectra and `ids` the index in the run of each
/// of them, ascending. Every spectrum of a feature is scaled to a base peak of 1
/// and the peaks are merged as in [`crate::preprocess`]. Only peaks found in at
/// least half of the spectra are kept, at their mean intensity over all of them,
/// so that noise in single scans does not count. A feature with one spectrum
/// keeps it unchanged. `rt_s`, `tic` and `bpi` describe the MS1 apex.
pub fn averages(set: &SpectrumSet, ids: &[u32], features: &[Feature], tolerance: Tolerance) -> SpectrumSet {
    let mut out = SpectrumSet::default();
    // Reused for every feature.
    let mut members: Vec<usize> = Vec::new();
    let mut order: Vec<u32> = Vec::new();
    let mut peaks: Vec<(f32, f32)> = Vec::new();
    let mut merged: Vec<(f32, f32)> = Vec::new();
    let mut mz: Vec<f32> = Vec::new();
    let mut intensity: Vec<f32> = Vec::new();
    let twice = Tolerance {
        da: 2.0 * tolerance.da,
        ppm: 2.0 * tolerance.ppm,
    };
    for feature in features {
        members.clear();
        // Spectra without peaks are not in `ids`, those that lost all of them say nothing.
        let positions = feature.scans.iter().filter_map(|scan| ids.binary_search(scan).ok());
        members.extend(positions.filter(|&i| !set.range(i).is_empty()));
        mz.clear();
        intensity.clear();
        if let [only] = members[..] {
            let (own_mz, own_intensity) = set.peaks(only);
            mz.extend_from_slice(own_mz);
            intensity.extend_from_slice(own_intensity);
        } else {
            peaks.clear();
            for &i in &members {
                let (own_mz, own_intensity) = set.peaks(i);
                let base = own_intensity.iter().copied().fold(0.0, f32::max);
                peaks.extend(own_mz.iter().zip(own_intensity).map(|(&m, &h)| (m, h / base)));
            }
            peaks.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
            merge(&mut peaks, &mut merged, &mut order, tolerance);
            for &(center, sum) in &peaks {
                let holds = |i: usize| {
                    let own = set.peaks(i).0;
                    let at = own.partition_point(|&m| m < center);
                    own[at.saturating_sub(1)..]
                        .iter()
                        .take(2)
                        .any(|&m| within(m, center, twice))
                };
                let found = members.iter().filter(|&&i| holds(i)).count();
                if 2 * found >= members.len() {
                    mz.push(center);
                    intensity.push(sum / members.len() as f32);
                }
            }
        }
        out.push(
            SpectrumMeta {
                scan: ids
                    .binary_search(&feature.best_scan)
                    .map_or(feature.best_scan + 1, |i| set.meta[i].scan),
                rt_s: feature.rt_apex * 60.0,
                precursor_mz: feature.precursor_mz,
                charge: feature.charge,
                tic: feature.apex_intensity,
                bpi: feature.apex_intensity,
                raw_peaks: mz.len() as u32,
                polarity: feature.polarity,
            },
            &mz,
            &intensity,
        );
    }
    out
}
