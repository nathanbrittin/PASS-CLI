//! The reporter ions of TMT and iTRAQ: read in the spectrum that identified the peptide or in the MS3 made from it, corrected for the impurities of the
//! reagents, with the share of the isolated ions that is the peptide itself. Another peptide isolated together gives the same reporters, and pulls every
//! ratio toward the one of the mixture (Ting et al. 2011, 10.1038/nmeth.1714).

use std::collections::BTreeMap;

use super::label::Reporter;
use super::mixture::Shares;
use crate::elements::C13_STEP;
use crate::error::Result;
use crate::idxread::{ReadAt, Scan};
use crate::pepsearch::{Spectrum, Tolerance};
use crate::routes::Routes;
use mzlab_picchi::signal::median_or;

/// How far a reporter may be from its m/z: before, and after, the middle error of the run is taken away. Two reporters of TMT10 are 6.3 mDa apart.
const CLOSE: [f64; 2] = [0.003, 0.0025];
/// The same where all are 1 Da apart.
const APART: [f64; 2] = [0.02, 0.01];
/// 13C peaks of the peptide that count as its own in the isolated window, beyond the first.
const OWN_ISOTOPES: i32 = 6;

/// What one matched spectrum says of the samples.
#[derive(Debug, Clone, PartialEq, Default)]
pub(crate) struct Reading {
    /// Of each channel, corrected; none where there was no ion or nothing is left of it.
    pub channels: Vec<Option<f64>>,
    /// The share of the ions in the isolated window that belong to the peptide; none when the file does not say the window.
    pub purity: Option<f64>,
}

/// A matched spectrum: its scan, and the ion it is.
pub(crate) struct Matched {
    pub scan: usize,
    pub mz: f64,
    pub charge: i32,
}

pub(crate) struct Readings {
    pub each: Vec<Reading>,
    /// Middle error of the reporters, m/z.
    pub shift: f64,
    /// Whether they were read in MS3 scans.
    pub ms3: bool,
}

/// The MS2 scan each MS3 scan was made from: the last one before it that isolated the same ion.
fn origins(scans: &[Scan]) -> BTreeMap<usize, Vec<usize>> {
    const BACK: usize = 200;
    let mut out: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (k, s) in scans.iter().enumerate().filter(|(_, s)| s.level == 3) {
        let Some(first) = s.path.as_ref().and_then(|p| p.first()).map(|p| p.0) else {
            continue;
        };
        let same = |m: &Scan| {
            let picked = m.path.as_ref().and_then(|p| p.first()).map(|p| p.0);
            let near = |v: Option<f64>| v.is_some_and(|v| (v - first).abs() < 0.02);
            m.level == 2 && (near(picked) || near(m.isolated_ion()))
        };
        let from = (k.saturating_sub(BACK)..k).rev().find(|i| same(&scans[*i]));
        if let Some(from) = from {
            out.entry(from).or_default().push(k);
        }
    }
    out
}

/// The tallest peak within `t` of `mz`.
fn tallest(s: &Spectrum, mz: f64, t: f64) -> Option<(f64, f64)> {
    let from = s.mz.partition_point(|m| *m < mz - t);
    let near = s.mz[from..].iter().zip(&s.intensity[from..]);
    let near = near
        .take_while(|(m, _)| **m <= mz + t)
        .filter(|(_, y)| **y > 0.0);
    near.max_by(|a, b| a.1.total_cmp(b.1))
        .map(|(m, y)| (*m, *y))
}

/// The amounts of each spectrum, and the middle error they were read with.
fn read(
    spectra: &[Vec<&Spectrum>],
    reporters: &[Reporter],
    close: bool,
    shares: Option<&Shares>,
) -> (Vec<Vec<Option<f64>>>, f64) {
    let [wide, narrow] = if close { CLOSE } else { APART };
    let mut errors = vec![];
    for s in spectra.iter().flatten() {
        let near = reporters
            .iter()
            .filter_map(|r| Some(tallest(s, r.mz, wide)?.0 - r.mz));
        errors.extend(near);
    }
    let shift = median_or(&errors, 0.0);
    let one = |of: &Vec<&Spectrum>| -> Vec<Option<f64>> {
        let seen: Vec<f64> = (reporters.iter())
            .map(|r| {
                let each = of.iter().filter_map(|s| tallest(s, r.mz + shift, narrow));
                each.map(|p| p.1).sum()
            })
            .collect();
        let fixed = shares.and_then(|s| s.unmix(&seen));
        let given = |k: usize| fixed.as_ref().map_or(seen[k], |f| f[k]);
        // a channel without a peak has nothing to correct
        (0..seen.len())
            .map(|k| Some(given(k)).filter(|v| seen[k] > 0.0 && *v > 0.0))
            .collect()
    };
    (spectra.iter().map(one).collect(), shift)
}

impl<R: ReadAt> Routes<R> {
    /// Whether the scans that hold the reporters, the MS3 where there are any, were measured at high resolution.
    pub(crate) fn sharp_reporters(&self) -> bool {
        let scans = &self.idx.scans;
        let third = scans.iter().any(|s| s.level == 3);
        crate::iteminfo::level_is_hr(scans, if third { 3 } else { 2 })
    }

    /// The reporters of the spectra `matched`, `ms2` being the ones the search read, by scan.
    pub(crate) fn reporters(
        &mut self,
        matched: &[Matched],
        ms2: &BTreeMap<usize, &Spectrum>,
        (reporters, close): (&[Reporter], bool),
        shares: Option<&Shares>,
        within: Tolerance,
    ) -> Result<Readings> {
        let from = origins(&self.idx.scans);
        let third = match from.is_empty() {
            true => None,
            false => Some(self.spectra_at(3)?),
        };
        let of_ms3: BTreeMap<usize, &Spectrum> =
            third.iter().flatten().map(|(k, s)| (*k, s)).collect();
        let spectra: Vec<Vec<&Spectrum>> = matched
            .iter()
            .map(|m| match &third {
                None => ms2.get(&m.scan).copied().into_iter().collect(),
                Some(_) => {
                    let of = from.get(&m.scan).map_or(&[][..], Vec::as_slice);
                    of.iter().filter_map(|k| of_ms3.get(k).copied()).collect()
                }
            })
            .collect();
        let (channels, shift) = read(&spectra, reporters, close, shares);
        let purity = self.purities(matched, within)?;
        let each = channels.into_iter().zip(purity);
        Ok(Readings {
            each: each
                .map(|(channels, purity)| Reading { channels, purity })
                .collect(),
            shift,
            ms3: third.is_some(),
        })
    }

    /// Of the ions in the window each spectrum isolated, the share in the peaks of its peptide, in the survey scan before it.
    fn purities(&mut self, matched: &[Matched], within: Tolerance) -> Result<Vec<Option<f64>>> {
        let mut out = vec![None; matched.len()];
        let Some(si) = self
            .idx
            .section_of(1, Some(1))
            .or_else(|| self.idx.section_of(1, None))
        else {
            return Ok(out);
        };
        let (arrays, scans) = self.idx.arrays_scans(si)?;
        // the survey scans by scan number, those of each voltage of a FAIMS run apart
        let voltage = |s: &Scan| {
            let at = s.filter.find("cv=")?;
            s.filter[at..].split_whitespace().next().map(String::from)
        };
        let mut surveys: BTreeMap<Option<String>, Vec<(usize, usize)>> = BTreeMap::new();
        for (pos, id) in arrays.scan_ids.iter().enumerate() {
            let id = usize::try_from(*id).unwrap_or(usize::MAX);
            if let Some(s) = scans.get(id) {
                surveys.entry(voltage(s)).or_default().push((id, pos));
            }
        }
        surveys
            .values_mut()
            .for_each(|v| crate::sortc::slice_ord(v));
        // for each survey scan, the windows to add up in it, by where they start
        let mut windows: Vec<Vec<(f64, f64, usize)>> = vec![vec![]; arrays.scan_ids.len()];
        for (i, m) in matched.iter().enumerate() {
            let s = &scans[m.scan];
            let Some(((a, b), all)) = s.iso.filter(|(a, b)| b > a).zip(surveys.get(&voltage(s)))
            else {
                continue;
            };
            let before = all.partition_point(|(id, _)| *id < m.scan);
            if let Some((_, pos)) = before.checked_sub(1).and_then(|k| all.get(k)) {
                windows[*pos].push((a, b, i));
            }
        }
        for w in &mut windows {
            crate::sortc::slice_by(w, |a, b| a.0.total_cmp(&b.0));
        }
        let mut sums = vec![[0.0f64; 2]; matched.len()];
        let mut open: Vec<Vec<(f64, usize)>> = vec![vec![]; windows.len()];
        let mut next = vec![0; windows.len()];
        let n = self.idx.sections[si].n_peaks;
        self.idx.each_peak(si, 0, n, |pos, mz, y| {
            let (Some(all), Some(open)) = (windows.get(pos), open.get_mut(pos)) else {
                return;
            };
            while let Some((from, to, i)) = all.get(next[pos]).filter(|w| w.0 <= mz) {
                debug_assert!(from <= to);
                open.push((*to, *i));
                next[pos] += 1;
            }
            open.retain(|w| w.0 >= mz);
            for (_, i) in open.iter() {
                let m = &matched[*i];
                let step = C13_STEP / f64::from(m.charge.max(1));
                let k = ((mz - m.mz) / step).round();
                let own = (0.0..=f64::from(OWN_ISOTOPES)).contains(&k)
                    && (mz - m.mz - k * step).abs() <= within.at(mz);
                sums[*i][0] += y;
                sums[*i][1] += if own { y } else { 0.0 };
            }
        })?;
        for (o, [all, own]) in out.iter_mut().zip(sums) {
            *o = (all > 0.0).then(|| own / all);
        }
        Ok(out)
    }
}
