//! The MS2 spectra of a run as the search takes them, read from its index: every format mzLab opens has one.

use std::collections::BTreeMap;

use super::matching::Spectrum;
use crate::centroids::{centroids, estimate, Buf, HR_FALLBACK_FWHM};
use crate::error::Result;
use crate::idxread::{ReadAt, Scan};
use crate::iteminfo::{group_is_hr, level_is_hr};
use crate::routes::Routes;

/// Profile scans the peak width is measured on, spread over the run.
const PROBES: usize = 64;

/// The spectra of a run, and the MS2 scans that are not one to search.
#[derive(Debug, Default)]
pub(crate) struct Run {
    pub spectra: Vec<Spectrum>,
    /// The scan of each spectrum: its position in the scan table.
    pub scans: Vec<usize>,
    pub ms2: usize,
    /// The reasons, by name: `dia`, `lock`, `negative`, `noPrecursor`.
    pub left: BTreeMap<&'static str, usize>,
    /// Spectra that were profile.
    pub centroided: usize,
}

/// Why a scan is not searched. Peptides are looked for as positive ions, one precursor for each spectrum.
fn out_of_place(s: &Scan) -> Option<&'static str> {
    if s.is_lock() {
        Some("lock")
    } else if s.polarity < 0 {
        Some("negative")
    } else if s.wide_window().is_some() {
        Some("dia")
    } else if s.fixed_shift().is_some() || s.isolated_ion().is_none() {
        Some("noPrecursor")
    } else {
        None
    }
}

/// `ETD`, `EThcD`, `ETciD`, `ECD`.
fn by_electrons(activation: &str) -> bool {
    let name = activation.to_ascii_uppercase();
    name.contains("ET") || name.contains("ECD")
}

impl<R: ReadAt> Routes<R> {
    /// Whether the survey and the product-ion scans are high resolution; a run without survey scans has them as its product ions.
    pub(crate) fn sharpness(&self) -> (bool, bool) {
        let scans = &self.idx.scans;
        let product = level_is_hr(scans, 2);
        let survey = scans.iter().any(|s| s.level == 1);
        (
            if survey {
                group_is_hr(scans, true)
            } else {
                product
            },
            product,
        )
    }

    pub(crate) fn ms2_run(&mut self) -> Result<Run> {
        let mut run = Run::default();
        for s in self.idx.scans.iter().filter(|s| s.level == 2) {
            run.ms2 += 1;
            if let Some(why) = out_of_place(s) {
                *run.left.entry(why).or_default() += 1;
            }
        }
        // scans that do not say their polarity are in the section of the positive ones too
        let section = self.idx.section_of(2, Some(1));
        let Some(si) = section.or_else(|| self.idx.section_of(2, None)) else {
            return Ok(run);
        };
        let (arrays, scans) = self.idx.arrays_scans(si)?;
        let ids: Vec<usize> = arrays
            .scan_ids
            .iter()
            .map(|i| usize::try_from(*i).unwrap_or(usize::MAX))
            .collect();
        let mut place = vec![usize::MAX; ids.len()];
        for (pos, id) in ids.iter().enumerate() {
            let Some(s) = scans.get(*id).filter(|s| out_of_place(s).is_none()) else {
                continue;
            };
            place[pos] = run.spectra.len();
            run.scans.push(*id);
            run.spectra.push(Spectrum {
                precursor_mz: s.isolated_ion().unwrap_or(0.0),
                electrons: s.act.as_deref().is_some_and(by_electrons),
                charge: s.charge.and_then(|z| i32::try_from(z.abs()).ok()),
                ..Spectrum::default()
            });
        }
        let n = self.idx.sections[si].n_peaks;
        self.idx.each_peak(si, 0, n, |pos, mz, y| {
            if let Some(s) = place.get(pos).and_then(|k| run.spectra.get_mut(*k)) {
                s.mz.push(mz);
                s.intensity.push(y);
            }
        })?;
        self.sharpen(&mut run, 2);
        Ok(run)
    }

    /// The spectra of a level in positive mode, each with its scan, as peaks.
    pub(crate) fn spectra_at(&mut self, level: u8) -> Result<Vec<(usize, Spectrum)>> {
        let mut run = Run::default();
        let section = self.idx.section_of(level, Some(1));
        let Some(si) = section.or_else(|| self.idx.section_of(level, None)) else {
            return Ok(vec![]);
        };
        let (arrays, scans) = self.idx.arrays_scans(si)?;
        let known = |i: &i64| usize::try_from(*i).ok().filter(|i| *i < scans.len());
        run.scans = arrays.scan_ids.iter().filter_map(known).collect();
        run.spectra = vec![Spectrum::default(); arrays.scan_ids.len()];
        if run.scans.len() < run.spectra.len() {
            return Ok(vec![]);
        }
        let n = self.idx.sections[si].n_peaks;
        self.idx.each_peak(si, 0, n, |pos, mz, y| {
            if let Some(s) = run.spectra.get_mut(pos) {
                s.mz.push(mz);
                s.intensity.push(y);
            }
        })?;
        self.sharpen(&mut run, level);
        Ok(run.scans.into_iter().zip(run.spectra).collect())
    }

    /// The profile spectra as centroids: one peak for each ion, or its flanks would be counted as other peaks.
    fn sharpen(&self, run: &mut Run, level: u8) {
        let scans = &self.idx.scans;
        let profile: Vec<usize> = (0..run.spectra.len())
            .filter(|k| scans[run.scans[*k]].profile && !run.spectra[*k].mz.is_empty())
            .collect();
        if profile.is_empty() {
            return;
        }
        let probes: Vec<(&[f64], &[f64])> = profile
            .iter()
            .step_by(profile.len().div_ceil(PROBES))
            .map(|k| &run.spectra[*k])
            .map(|s| (s.mz.as_slice(), s.intensity.as_slice()))
            .collect();
        let width = match level_is_hr(scans, level) {
            true => HR_FALLBACK_FWHM,
            false => 0.7,
        };
        let params = estimate(&probes, width).params;
        let mut buf = Buf::default();
        for k in &profile {
            let s = &mut run.spectra[*k];
            let peaks = centroids(&s.mz, &s.intensity, &params, &mut buf);
            s.mz = peaks.iter().map(|c| c.mz).collect();
            s.intensity = peaks.iter().map(|c| c.value).collect();
        }
        run.centroided = profile.len();
    }
}
