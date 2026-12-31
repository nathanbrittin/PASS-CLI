//! Runs with polarity switching: positive and negative scans in turn at one MS level. A trace of both is zero in every second point where only one
//! polarity has the ion, so a peak ends at its first scan. A question that names no polarity is asked in one of them (`Routes::in_polarity`): the one
//! where the ion is taller (`Routes::top_in`).

use crate::error::Result;
use crate::idxread::{Index, ReadAt};
use crate::routes::Routes;

/// Stretches of one polarity up to this many scans long are turns; longer ones are segments of the run, whose traces are whole.
const STRETCH: usize = 10;

/// Whether the scans change polarity in turns: `pol` of each scan, 0 = not said (it goes with both).
pub fn takes_turns(pol: impl Iterator<Item = i8>) -> bool {
    let (mut n, mut negative, mut changes, mut last) = (0, 0, 0, 0);
    for p in pol.filter(|p| *p != 0) {
        n += 1;
        negative += usize::from(p < 0);
        changes += usize::from(last != 0 && p != last);
        last = p;
    }
    let least = negative.min(n - negative);
    least >= 2 && (changes >= least || n <= STRETCH * (changes + 1))
}

/// The polarity of the taller signal; the positive one when they are equal.
pub fn taller(positive: f64, negative: f64) -> i8 {
    if negative > positive {
        -1
    } else {
        1
    }
}

/// `+` or `-`.
pub fn sign(pol: i8) -> &'static str {
    if pol > 0 {
        "+"
    } else {
        "-"
    }
}

impl<R: ReadAt> Index<R> {
    /// Whether the scans of `level` change polarity in turns.
    pub fn switches(&mut self, level: u8) -> Result<bool> {
        let Some(si) = self.trace_section(level, None) else {
            return Ok(false);
        };
        let (ar, scans) = self.arrays_scans(si)?;
        let of = |i: &i64| scans.get(*i as usize).map(|s| s.polarity);
        Ok(takes_turns(ar.scan_ids.iter().filter_map(of)))
    }
}

impl<R: ReadAt> Routes<R> {
    /// Whether a trace of `level` would join scans of both polarities that take turns: no polarity is set and the run switches.
    pub fn mixes_polarities(&mut self, level: u8) -> Result<bool> {
        Ok(self.pol.is_none() && self.idx.switches(level)?)
    }

    /// Runs `ask` on the scans of polarity `pol` alone.
    pub fn in_polarity<T>(
        &mut self,
        pol: i8,
        ask: impl FnOnce(&mut Self) -> Result<T>,
    ) -> Result<T> {
        let before = self.pol.replace(pol);
        self.forget_sweep();
        let out = ask(self);
        self.pol = before;
        self.forget_sweep();
        out
    }

    /// The highest point of the trace of `mz` between `lo` and `hi` (min); 0 with no scan there.
    pub fn top_in(&mut self, mz: f64, tol: f64, level: u8, (lo, hi): (f64, f64)) -> Result<f64> {
        let (rt, y) = self.xic_raw(mz, tol, level)?;
        let inside = rt.iter().zip(&y).filter(|(t, _)| **t >= lo && **t <= hi);
        Ok(inside.fold(0.0, |m, (_, v)| v.max(m)))
    }

    /// The polarity where `mz` is taller between `lo` and `hi` when the trace would join both; `None` when it would not.
    pub fn polarity_of(
        &mut self,
        mz: f64,
        tol: f64,
        level: u8,
        win: (f64, f64),
    ) -> Result<Option<i8>> {
        if !self.mixes_polarities(level)? {
            return Ok(None);
        }
        let mut top = |p| self.in_polarity(p, |r| r.top_in(mz, tol, level, win));
        Ok(Some(taller(top(1)?, top(-1)?)))
    }
}

#[cfg(test)]
#[path = "polturn_tests.rs"]
mod tests;
