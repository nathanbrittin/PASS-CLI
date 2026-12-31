//! Runs that write full scans and SIM scans in turn at one MS level (GC-MS Scan/SIM, Orbitrap full MS with targeted SIM). A trace that joins the points
//! of both is zero in every second point where only one type measures the ion, and jumps between two scales where both do. Such a trace holds one type:
//! the full scans, or the SIM scans where the full scans have no signal at that m/z. `filt=channel:ID` picks a type by hand.

use std::borrow::Cow;
use std::sync::Arc;

use crate::error::Result;
use crate::idxread::ReadAt;
use crate::routes::Routes;
use crate::routes_sweep::Sweep;

/// What a scan of a mixed run is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Turn {
    Full,
    /// A SIM scan that takes turns with full scans.
    Sim,
    /// A SIM scan of a stretch with no full scan: nothing else measures that time, so every trace keeps it.
    Alone,
}

/// A stretch of SIM scans this many times longer than the usual one between two full scans is a segment of its own.
const STRETCH: usize = 4;

/// The turns of the scans of a section from `sim[i]` (scan `i` is a SIM scan); `None` when the types do not take turns: one type alone, or time segments.
pub fn turns(sim: &[bool]) -> Option<Vec<Turn>> {
    let n_sim = sim.iter().filter(|s| **s).count();
    let least = n_sim.min(sim.len() - n_sim);
    let changes = sim.windows(2).filter(|w| w[0] != w[1]).count();
    if least < 2 || changes < least {
        return None;
    }
    let runs = || sim.chunk_by(|a, b| a == b);
    let long = || runs().filter(|r| r[0]).map(<[bool]>::len);
    // the median, from the shortest stretch up: a sort of the standard library weighs in every module that looks for features
    let mid = long().count() / 2;
    let mut usual = 0;
    while long().filter(|n| *n <= usual).count() <= mid {
        usual = long().filter(|n| *n > usual).min().unwrap_or(usize::MAX);
    }
    let mut out = Vec::with_capacity(sim.len());
    for r in runs() {
        let turn = match r[0] {
            false => Turn::Full,
            true if r.len() > STRETCH * usual => Turn::Alone,
            true => Turn::Sim,
        };
        out.extend(std::iter::repeat_n(turn, r.len()));
    }
    Some(out)
}

/// The type the trace `y` keeps: the full scans unless only the SIM scans have signal.
pub fn choose(turns: &[Turn], y: &[f64]) -> Turn {
    let seen = |t: Turn| turns.iter().zip(y).any(|(k, v)| *k == t && *v > 0.0);
    if !seen(Turn::Full) && seen(Turn::Sim) {
        Turn::Sim
    } else {
        Turn::Full
    }
}

/// The points of `v` that a trace of type `keep` holds.
pub fn kept(turns: &[Turn], keep: Turn, v: &[f64]) -> Vec<f64> {
    (turns.iter().zip(v))
        .filter(|(t, _)| **t == keep || **t == Turn::Alone)
        .map(|(_, x)| *x)
        .collect()
}

/// `(rt, y)` with the points of one type (`choose`).
pub fn one_type(turns: Option<&[Turn]>, rt: Vec<f64>, y: Vec<f64>) -> (Vec<f64>, Vec<f64>) {
    let Some(t) = turns else {
        return (rt, y);
    };
    let keep = choose(t, &y);
    (kept(t, keep, &rt), kept(t, keep, &y))
}

/// `one_type` for a total or a base peak trace with the m/z of its points (`mz` empty: none asked).
pub(crate) fn one_type_mz(
    t: &[Turn],
    rt: &[f64],
    y: &[f64],
    mz: &[f64],
) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let keep = choose(t, y);
    (kept(t, keep, rt), kept(t, keep, y), kept(t, keep, mz))
}

/// The matrix of a sweep read column by column, each with the points of its own type of scan.
pub struct ByType {
    turns: Option<Arc<Vec<Turn>>>,
    m: Arc<Sweep>,
    smooth: Option<usize>,
}

impl ByType {
    /// Whether the level has no scan.
    pub fn is_empty(&self) -> bool {
        self.m.rt.is_empty()
    }

    /// `(rt, y)` of centre `i`, not rounded: what `xic_raw` gives for it alone, smoothed as asked.
    pub fn column(&self, i: usize) -> (Cow<'_, [f64]>, Cow<'_, [f64]>) {
        let y = &self.m.y[i];
        let Some(t) = &self.turns else {
            return (Cow::Borrowed(&self.m.rt), Cow::Borrowed(y));
        };
        let keep = choose(t, y);
        let one = kept(t, keep, y);
        // the filter runs along the points of one type, so it comes after the choice
        let one = self
            .smooth
            .map_or(one.clone(), |k| crate::peak1d::smooth(&one, k));
        (Cow::Owned(kept(t, keep, &self.m.rt)), Cow::Owned(one))
    }
}

/// The turns of each section asked so far, by section.
pub(crate) type Memo = Vec<(usize, Option<Arc<Vec<Turn>>>)>;

impl<R: ReadAt> Routes<R> {
    /// The turns of the scans of `level` (`None`: they do not take turns), worked out once per section.
    pub fn turns(&mut self, level: u8) -> Result<Option<Arc<Vec<Turn>>>> {
        let Some(si) = self
            .idx
            .trace_section(level, self.pol)
            .filter(|_| level == 1)
        else {
            return Ok(None);
        };
        if let Some(m) = self.turned.iter().find(|m| m.0 == si) {
            return Ok(m.1.clone());
        }
        let ids = self.idx.arrays(si)?.scan_ids.clone();
        let scans = &self.idx.scans;
        let sim: Vec<bool> = (ids.iter())
            .map(|&i| (scans.get(i as usize)).is_some_and(crate::idxread::Scan::is_narrow))
            .collect();
        let t = turns(&sim).map(Arc::new);
        self.turned.push((si, t.clone()));
        Ok(t)
    }

    /// `sweep_matrix` with each column in one type of scan.
    pub fn sweep_by_type(
        &mut self,
        centres: &[f64],
        tols: &[f64],
        level: u8,
        smooth: Option<usize>,
    ) -> Result<ByType> {
        let turns = self.turns(level)?;
        let whole = smooth.filter(|_| turns.is_none());
        let m = self.sweep_matrix(centres, tols, level, whole)?;
        Ok(ByType { turns, m, smooth })
    }

    /// The type of scan the XIC of `mz` holds in a run that takes turns, for the evidence of an answer: `full` or `sim`; `None` in any other run.
    pub fn xic_type(&mut self, mz: f64, tol: f64, level: u8) -> Result<Option<&'static str>> {
        if self.turns(level)?.is_none() {
            return Ok(None);
        }
        Ok(Some(self.type_at(mz, tol, level)?.name()))
    }
}

#[path = "scanturn_view.rs"]
mod view;

#[cfg(test)]
#[path = "scanturn_tests.rs"]
mod tests;
