//! The isolation windows of a DIA run, each with its scans in time.

use std::collections::BTreeMap;

use crate::error::{Error, Result};
use crate::idxread::ReadAt;
use crate::routes::Routes;

/// A window comes back at least this often: a precursor picked from a survey scan does not.
const TURNS: usize = 20;

#[derive(Debug, Clone, PartialEq)]
pub(super) struct Window {
    pub low: f64,
    pub high: f64,
    /// Positions in the section of the MS2 scans, in time order.
    pub scans: Vec<usize>,
    /// Minutes.
    pub rt: Vec<f64>,
    /// The numbers of the scans, as the instrument software shows them.
    pub numbers: Vec<i64>,
}

/// Where the peaks of the run are.
#[derive(Debug, Default)]
pub(super) struct Layout {
    /// The section of the MS2 scans.
    pub section: usize,
    pub windows: Vec<Window>,
    /// The section of the survey scans, and their times.
    pub survey: Option<(usize, Window)>,
    /// MS2 scans that are in no window.
    pub left: usize,
}

impl<R: ReadAt> Routes<R> {
    pub(super) fn dia_layout(&mut self) -> Result<Layout> {
        let none = || Error::new("err.pepdia.noDia");
        let of = |idx: &crate::idxread::Index<R>, level: u8| {
            idx.section_of(level, Some(1))
                .or_else(|| idx.section_of(level, None))
        };
        let mut out = Layout {
            section: of(&self.idx, 2).ok_or_else(none)?,
            ..Layout::default()
        };
        let (arrays, scans) = self.idx.arrays_scans(out.section)?;
        let mut by: BTreeMap<(i64, i64), Window> = BTreeMap::new();
        let at = |id: &i64| usize::try_from(*id).ok().and_then(|i| scans.get(i));
        for (pos, id) in arrays.scan_ids.iter().enumerate() {
            let Some(s) = at(id).filter(|s| s.polarity >= 0 && !s.is_lock()) else {
                continue;
            };
            let Some((low, high)) = s.iso.filter(|w| w.1 > w.0) else {
                out.left += 1;
                continue;
            };
            let key = ((low * 100.0).round() as i64, (high * 100.0).round() as i64);
            let w = by.entry(key).or_insert_with(|| Window {
                low,
                high,
                scans: vec![],
                rt: vec![],
                numbers: vec![],
            });
            w.scans.push(pos);
            w.rt.push(s.rt);
            w.numbers.push(s.number(usize::try_from(*id).unwrap_or(0)));
        }
        for w in by.into_values() {
            match w.scans.len() >= TURNS {
                true => out.windows.push(w),
                false => out.left += w.scans.len(),
            }
        }
        if out.windows.is_empty() {
            return Err(none());
        }
        if let Some(si) = of(&self.idx, 1) {
            let (arrays, scans) = self.idx.arrays_scans(si)?;
            let mut w = Window {
                low: 0.0,
                high: f64::INFINITY,
                scans: vec![],
                rt: vec![],
                numbers: vec![],
            };
            for (pos, id) in arrays.scan_ids.iter().enumerate() {
                let s = usize::try_from(*id).ok().and_then(|i| scans.get(i));
                if let Some(s) = s.filter(|s| !s.is_lock() && !s.is_narrow()) {
                    w.scans.push(pos);
                    w.rt.push(s.rt);
                }
            }
            out.survey = (!w.scans.is_empty()).then_some((si, w));
        }
        Ok(out)
    }
}

impl Layout {
    /// The window a precursor is read in: of several that hold it, the one whose edges are farthest.
    pub fn window_of(&self, mz: f64) -> Option<usize> {
        let inner = |w: &Window| (mz - w.low).min(w.high - mz);
        let mut best: Option<(usize, f64)> = None;
        for (k, w) in self.windows.iter().enumerate() {
            let d = inner(w);
            if d >= 0.0 && best.is_none_or(|b| d > b.1) {
                best = Some((k, d));
            }
        }
        best.map(|b| b.0)
    }
}

#[cfg(test)]
mod tests {
    use super::{Layout, Window};

    #[test]
    fn a_precursor_goes_to_the_window_whose_edges_are_farthest() {
        let window = |low, high| Window {
            low,
            high,
            scans: vec![],
            rt: vec![],
            numbers: vec![],
        };
        let l = Layout {
            windows: vec![
                window(400.0, 425.0),
                window(412.5, 437.5),
                window(450.0, 475.0),
            ],
            ..Layout::default()
        };
        let of = [401.0, 412.6, 424.9, 437.5, 440.0, 475.0].map(|mz| l.window_of(mz));
        assert_eq!(of, [Some(0), Some(0), Some(1), Some(1), None, Some(2)]);
    }
}
