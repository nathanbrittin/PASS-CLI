//! Features: the MS2 scans that fragmented one ion, where that precursor peaks
//! in the MS1 spectra, and how intense it is there in a blank run.

use crate::raw::{mz_window, RawStore};
use crate::similarity::within;
use crate::{Error, RawSpectrum, Result, Tolerance};

/// One ion and the MS2 scans that fragmented it. Every scan index is a position
/// in the [`RawStore`] of the run.
#[derive(Debug, Clone, PartialEq)]
pub struct Feature {
    /// Precursor m/z of `best_scan`.
    pub precursor_mz: f32,
    /// 0 when unknown.
    pub charge: u8,
    /// 1 positive, -1 negative, 0 unknown.
    pub polarity: i8,
    /// Retention time in minutes of the apex of the precursor's ion
    /// chromatogram; that of `best_scan` when no MS1 spectrum shows the ion.
    pub rt_apex: f32,
    /// 0 when no MS1 spectrum shows the ion.
    pub apex_intensity: f32,
    /// Apex within the same retention time window of the blank. None without a
    /// blank, or when the blank has no MS1 spectrum to compare there.
    pub blank_intensity: Option<f32>,
    /// The MS2 scans, ascending.
    pub scans: Vec<u32>,
    /// The MS2 scan of highest TIC.
    pub best_scan: u32,
}

impl Feature {
    /// Apex intensity over blank intensity: infinite for an ion absent from the
    /// blank, None without a blank or when neither run shows the ion.
    pub fn fold_change(&self) -> Option<f32> {
        let blank = self.blank_intensity?;
        (blank > 0.0 || self.apex_intensity > 0.0).then_some(self.apex_intensity / blank)
    }
}

/// Group the MS2 scans of `raw` that have a precursor m/z into features,
/// ordered by apex retention time, then precursor m/z.
///
/// Scans of one feature have the same polarity and charge, a precursor m/z
/// within `tolerance` of that of the most intense of them (by TIC, ties by
/// position) and follow one another at most `rt_window` minutes apart. The apex
/// is searched from `rt_window` before the first of them to `rt_window` after
/// the last, but not past the midpoint to another feature of the same ion, so
/// two features never claim one chromatographic peak.
pub fn find(raw: &RawStore, tolerance: Tolerance, rt_window: f32) -> Result<Vec<Feature>> {
    if !(rt_window.is_finite() && rt_window >= 0.0) {
        return Err(Error::InvalidParams(
            "the retention time window of features must be at least 0".into(),
        ));
    }
    let scans = raw.scans();
    let ion = |i: u32| (scans.polarity[i as usize], scans.charge[i as usize]);
    let mz = |i: u32| scans.precursor_mz[i as usize];
    let rt = |i: u32| scans.rt[i as usize];
    let tic = |i: u32| scans.tic[i as usize];

    let mut by_mz: Vec<u32> = (0..raw.len() as u32)
        .filter(|&i| scans.level[i as usize] == 2 && mz(i).is_finite() && mz(i) > 0.0)
        .collect();
    by_mz.sort_unstable_by(|&a, &b| ion(a).cmp(&ion(b)).then(mz(a).total_cmp(&mz(b))).then(a.cmp(&b)));
    let mut by_tic = by_mz.clone();
    by_tic.sort_unstable_by(|&a, &b| tic(b).total_cmp(&tic(a)).then(a.cmp(&b)));
    // The scans of the ion of `scan` whose precursor m/z could be within tolerance of its own.
    let neighbours = |scan: u32| {
        let centre = mz(scan);
        // Generous bounds: `within` applies the exact test.
        let margin = 2.0 * tolerance.at(centre) + centre * f32::EPSILON;
        let from = by_mz.partition_point(|&i| ion(i).cmp(&ion(scan)).then(mz(i).total_cmp(&(centre - margin))).is_lt());
        by_mz[from..]
            .iter()
            .copied()
            .take_while(move |&i| ion(i) == ion(scan) && mz(i) <= centre + margin)
            .filter(move |&i| within(centre, mz(i), tolerance))
    };

    const UNASSIGNED: u32 = u32::MAX;
    let mut group = vec![UNASSIGNED; raw.len()];
    // Per group: its most intense scan and the times of its first and last.
    let mut groups: Vec<(u32, f32, f32)> = Vec::new();
    let mut near = Vec::new();
    for &anchor in &by_tic {
        if group[anchor as usize] != UNASSIGNED {
            continue;
        }
        near.clear();
        near.extend(neighbours(anchor).filter(|&i| group[i as usize] == UNASSIGNED));
        near.sort_unstable_by(|&a, &b| rt(a).total_cmp(&rt(b)).then(a.cmp(&b)));
        let at = near.iter().position(|&i| i == anchor).unwrap_or(0);
        // The unbroken chain around the anchor.
        let breaks = |k: usize| rt(near[k]) - rt(near[k - 1]) > rt_window;
        let first = (1..=at).rev().find(|&k| breaks(k)).unwrap_or(0);
        let end = (at + 1..near.len()).find(|&k| breaks(k)).unwrap_or(near.len());
        for &i in &near[first..end] {
            group[i as usize] = groups.len() as u32;
        }
        groups.push((anchor, rt(near[first]), rt(near[end - 1])));
    }

    // Members of each group, in acquisition order.
    let mut members: Vec<Vec<u32>> = vec![Vec::new(); groups.len()];
    for (i, &g) in group.iter().enumerate() {
        if g != UNASSIGNED {
            members[g as usize].push(i as u32);
        }
    }

    let sample = Traces::new(raw);
    let blank = raw.blank.as_deref().map(Traces::new);
    let mut features: Vec<Feature> = groups
        .iter()
        .zip(members)
        .enumerate()
        .map(|(g, (&(anchor, first, last), members))| {
            let (mut from, mut to) = (first - rt_window, last + rt_window);
            for other in neighbours(anchor).filter(|&i| group[i as usize] != g as u32) {
                if rt(other) < first {
                    from = from.max((rt(other) + first) / 2.0);
                } else if rt(other) > last {
                    to = to.min((last + rt(other)) / 2.0);
                }
            }
            let window = mz_window(mz(anchor).into(), tolerance.da.into(), tolerance.ppm.into());
            let polarity = scans.polarity[anchor as usize];
            let (apex_intensity, rt_apex) = sample
                .apex(window, polarity, from, to)
                .filter(|&(intensity, _)| intensity > 0.0)
                .unwrap_or((0.0, rt(anchor)));
            Feature {
                precursor_mz: mz(anchor),
                charge: scans.charge[anchor as usize],
                polarity,
                rt_apex,
                apex_intensity,
                blank_intensity: blank
                    .as_ref()
                    .and_then(|blank| blank.apex(window, polarity, from, to))
                    .map(|(intensity, _)| intensity),
                scans: members,
                best_scan: anchor,
            }
        })
        .collect();
    features.sort_unstable_by(|a, b| {
        a.rt_apex
            .total_cmp(&b.rt_apex)
            .then(a.precursor_mz.total_cmp(&b.precursor_mz))
            .then(a.best_scan.cmp(&b.best_scan))
    });
    Ok(features)
}

/// An ion missing from this many MS1 spectra in a row has not stopped eluting.
const MAX_MISSING: usize = 2;
/// Minutes to either side of its apex over which an ion is followed. One that is
/// there for longer is a background ion, and how long does not matter.
const MAX_REACH: f32 = 10.0;

/// The MS1 spectra of a run in retention time order.
pub(crate) struct Traces<'a> {
    raw: &'a RawStore,
    ms1: Vec<u32>,
}

impl<'a> Traces<'a> {
    pub(crate) fn new(raw: &'a RawStore) -> Self {
        let scans = raw.scans();
        let mut ms1: Vec<u32> = (0..raw.len() as u32)
            .filter(|&i| scans.level[i as usize] == 1)
            .collect();
        ms1.sort_by(|&a, &b| scans.rt[a as usize].total_cmp(&scans.rt[b as usize]));
        Self { raw, ms1 }
    }

    /// `(intensity, rt)` of the highest point, the earliest of equals, of the
    /// ion chromatogram of the m/z `window` over the MS1 spectra of a
    /// compatible polarity from `from` to `to` minutes. None when there is no
    /// such spectrum.
    fn apex(&self, window: (f64, f64), polarity: i8, from: f32, to: f32) -> Option<(f32, f32)> {
        let scans = self.raw.scans();
        let start = self.ms1.partition_point(|&i| scans.rt[i as usize] < from);
        let mut best: Option<(f32, f32)> = None;
        for i in self.ms1[start..].iter().map(|&i| i as usize) {
            if scans.rt[i] > to {
                break;
            }
            let own = scans.polarity[i];
            if polarity != 0 && own != 0 && own != polarity {
                continue;
            }
            let intensity = self.raw.summed(i, window);
            if best.is_none_or(|(highest, _)| intensity > highest) {
                best = Some((intensity, scans.rt[i]));
            }
        }
        best
    }

    /// How far, in minutes, the ion of the m/z `window` keeps an intensity of
    /// at least `floor` before and after its apex at `apex_rt`.
    pub(crate) fn extent(&self, window: (f64, f64), polarity: i8, apex_rt: f32, floor: f32) -> (f32, f32) {
        let rt = |i: u32| self.raw.scans().rt[i as usize];
        let before = self.ms1.partition_point(|&i| rt(i) < apex_rt);
        let after = self.ms1.partition_point(|&i| rt(i) <= apex_rt);
        let reach = |scans: &mut dyn Iterator<Item = &u32>| {
            let (mut last, mut missing) = (apex_rt, 0);
            for &i in scans {
                let own = self.raw.scans().polarity[i as usize];
                if polarity != 0 && own != 0 && own != polarity {
                    continue;
                }
                if (rt(i) - apex_rt).abs() > MAX_REACH {
                    break;
                }
                if self.raw.summed(i as usize, window) >= floor {
                    last = rt(i);
                    missing = 0;
                } else {
                    missing += 1;
                    if missing > MAX_MISSING {
                        break;
                    }
                }
            }
            last
        };
        (
            reach(&mut self.ms1[..before].iter().rev()),
            reach(&mut self.ms1[after..].iter()),
        )
    }
}

/// Collects what features need of a blank run: its MS1 peaks near the
/// precursors of the sample, so that a large blank costs little memory.
pub(crate) struct BlankRun {
    /// Disjoint m/z ranges, ascending.
    wanted: Vec<(f64, f64)>,
    kept: RawStore,
    /// Reused for every spectrum.
    buffer: RawSpectrum,
}

impl BlankRun {
    pub(crate) fn new(sample: &RawStore, tolerance: Tolerance) -> Self {
        let scans = sample.scans();
        let mut wanted: Vec<(f64, f64)> = scans
            .level
            .iter()
            .zip(&scans.precursor_mz)
            .filter(|&(&level, &mz)| level == 2 && mz.is_finite() && mz > 0.0)
            .map(|(_, &mz)| {
                let (low, high) = mz_window(mz.into(), tolerance.da.into(), tolerance.ppm.into());
                // Room for the rounding of stored peaks to f32; `apex` applies the exact window.
                let slack = f64::from(mz) * 2e-7;
                (low - slack, high + slack)
            })
            .collect();
        wanted.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        wanted.dedup_by(|next, previous| {
            let overlaps = next.0 <= previous.1;
            if overlaps {
                previous.1 = previous.1.max(next.1);
            }
            overlaps
        });
        Self {
            wanted,
            kept: RawStore::default(),
            buffer: RawSpectrum::default(),
        }
    }

    /// Takes the next spectrum of the blank, with or without peaks.
    pub(crate) fn push(&mut self, spectrum: &RawSpectrum) -> Result<()> {
        if spectrum.ms_level != 1 {
            return Ok(());
        }
        let buffer = &mut self.buffer;
        buffer.ms_level = 1;
        buffer.rt_s = spectrum.rt_s;
        buffer.polarity = spectrum.polarity;
        buffer.mz.clear();
        buffer.intensity.clear();
        let n = spectrum.mz.len().min(spectrum.intensity.len());
        let (mz, intensity) = (&spectrum.mz[..n], &spectrum.intensity[..n]);
        let mut from = 0;
        for &(low, high) in &self.wanted {
            from += mz[from..].partition_point(|&m| m < low);
            if from == n {
                break;
            }
            let to = from + mz[from..].partition_point(|&m| m <= high);
            buffer.mz.extend_from_slice(&mz[from..to]);
            buffer.intensity.extend_from_slice(&intensity[from..to]);
            from = to;
        }
        self.kept.push(buffer)
    }

    pub(crate) fn finish(self) -> RawStore {
        self.kept
    }
}
