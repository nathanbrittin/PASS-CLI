//! The window of a `raw xic` question that gives no `da`: 0.5 Da, or 10 ppm when the analyzer of the scans is a high-resolution one. A mass written
//! with few digits keeps what they leave open, so that `429.2` still finds its ion.

use super::Ask;
use crate::error::Result;
use crate::idxread::ReadAt;
use crate::rawms2::{high_resolution, TOL_PPM};
use crate::routes::{Query, Routes};

/// Half of the last digit of a mass as it was written: 0.05 for `429.2`, 0.5 for `429`.
fn half_digit(text: &str) -> f64 {
    let t = text.trim();
    let digits = t.split_once('.').map_or(0, |(_, d)| d.len());
    0.5 * 10f64.powi(-(digits.min(9) as i32))
}

/// `Ask::open` of a question.
pub(super) fn open_of(q: &Query) -> Vec<f64> {
    match (q.some("da"), q.some("mz")) {
        (None, Some(v)) => v.split(',').map(half_digit).collect(),
        _ => Vec::new(),
    }
}

impl Ask {
    /// The question for the scans of `analyzer`: with no `da`, a high-resolution one takes 10 ppm instead of 0.5 Da, or what the digits of the mass leave open.
    pub(crate) fn for_analyzer(&self, analyzer: Option<String>) -> Ask {
        let hr = !self.open.is_empty() && high_resolution(analyzer.as_deref());
        Ask {
            analyzer: analyzer.filter(|_| hr),
            ..self.clone()
        }
    }

    /// The half window (Da) of mass `i`.
    pub(crate) fn half(&self, i: usize) -> f64 {
        match (&self.analyzer, self.open.get(i)) {
            (Some(_), Some(open)) => (self.mz[i] * TOL_PPM * 1e-6).max(*open),
            _ => self.da,
        }
    }

    /// The masses `keep` of this question.
    pub(super) fn part(&self, keep: &[usize]) -> Ask {
        let of = |v: &[f64]| keep.iter().filter_map(|&i| v.get(i).copied()).collect();
        Ask {
            mz: of(&self.mz),
            open: of(&self.open),
            ..self.clone()
        }
    }

    /// The window of every mass: its centre moved by `shift`, and its half width.
    pub(crate) fn windows(&self, shift: f64) -> Vec<(f64, f64)> {
        let all = self.mz.iter().enumerate();
        all.map(|(i, &m)| (m + shift, self.half(i))).collect()
    }
}

impl<R: ReadAt> Routes<R> {
    /// The analyzer of the scans of `level` in this sample: the first one a scan names.
    pub(crate) fn level_analyzer(&mut self, level: u8) -> Result<Option<String>> {
        let Some(si) = self.idx.trace_section(level, self.pol) else {
            return Ok(None);
        };
        let (ar, scans) = self.idx.arrays_scans(si)?;
        let mut names = (ar.scan_ids.iter()).filter_map(|&k| scans.get(k as usize)?.an.clone());
        Ok(names.find(|a| !a.is_empty() && a != "?"))
    }

    /// Whether the scans of `level` are of high resolution, as `raw xic` decides its window; `None` without scans of that level.
    pub fn level_is_hr(&mut self, level: u8) -> Result<Option<bool>> {
        if self.idx.trace_section(level, self.pol).is_none() {
            return Ok(None);
        }
        Ok(Some(high_resolution(
            self.level_analyzer(level)?.as_deref(),
        )))
    }

    /// The half window of the MS1 trace of `m` for the products of `ask`: the MS1 scans of a hybrid may be of another analyzer than its MS2 ones.
    pub(crate) fn survey_half(&mut self, ask: &Ask, m: f64) -> Result<f64> {
        Ok(match ask.for_analyzer(self.level_analyzer(1)?).analyzer {
            Some(_) => m * TOL_PPM * 1e-6,
            None => ask.da,
        })
    }
}
