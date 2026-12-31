//! One type of scan of a run that takes turns, as if the file held no other (`Routes::in_type`): the level is read through a view of its section, so the
//! probe, the sweep, the scan count and the means of a question all follow the choice made once.

use super::{choose, Turn};
use crate::error::Result;
use crate::idxread::{Index, ReadAt};
use crate::idxsample::OUT;
use crate::routes::Routes;

impl<R: ReadAt> Index<R> {
    /// The scans of the section `si` (of the turns `t`) that a question on the type `keep` reads, as a section of its own.
    pub(crate) fn part_of(&mut self, si: usize, t: &[Turn], keep: Turn) -> usize {
        let mut left = 0;
        let mut place = |i: usize| {
            if !t.get(i).is_some_and(|k| *k == keep || *k == Turn::Alone) {
                return OUT;
            }
            left += 1;
            left - 1
        };
        let view = match self.sections[si].view.as_deref() {
            None => (0..t.len()).map(place).collect(),
            Some(v) => (v.iter())
                .map(|&i| if i == OUT { OUT } else { place(i as usize) })
                .collect(),
        };
        self.push_view(si, left as usize, view, false)
    }
}

impl<R: ReadAt> Routes<R> {
    /// Runs `ask` with the survey level holding the scans of type `keep` alone. As it is in a run that does not take turns.
    pub fn in_type<T>(
        &mut self,
        level: u8,
        keep: Turn,
        ask: impl FnOnce(&mut Self) -> Result<T>,
    ) -> Result<T> {
        let (Some(t), Some(si)) = (self.turns(level)?, self.idx.trace_section(level, self.pol))
        else {
            return ask(self);
        };
        let known = self.typed.iter().find(|v| (v.0, v.1) == (si, keep));
        let to = match known {
            Some(v) => v.2,
            None => {
                let to = self.idx.part_of(si, &t, keep);
                self.typed.push((si, keep, to));
                to
            }
        };
        // the matrix of a sweep is kept by its question, which does not say the type
        self.forget_sweep();
        self.idx.only = Some((si, to));
        let out = ask(self);
        self.idx.only = None;
        self.forget_sweep();
        out
    }

    /// The type of scan that answers for the m/z `mz` (`choose`); `Turn::Full` in a run that does not take turns.
    pub fn type_at(&mut self, mz: f64, tol: f64, level: u8) -> Result<Turn> {
        let Some(t) = self.turns(level)? else {
            return Ok(Turn::Full);
        };
        let (_, y) = self.xic_own(mz, tol, level)?;
        Ok(choose(&t, &y))
    }

    /// The type of scan the spectrum of a window is made of: the full scans, or the SIM scans when it has no other.
    pub fn type_in(&mut self, level: u8, (lo, hi): (f64, f64)) -> Result<Turn> {
        let (Some(t), Some(si)) = (self.turns(level)?, self.idx.trace_section(level, self.pol))
        else {
            return Ok(Turn::Full);
        };
        let rt = &self.idx.arrays(si)?.rt;
        let mut inside = t.iter().zip(rt).filter(|(_, x)| **x >= lo && **x <= hi);
        let sim = inside.clone().next().is_some() && inside.all(|(k, _)| *k == Turn::Sim);
        Ok(if sim { Turn::Sim } else { Turn::Full })
    }

    /// Which scans of the file a mean over a window of `level` takes (by scan number); `None` when the scans do not take turns.
    pub(crate) fn scans_of_mean(
        &mut self,
        level: u8,
        win: (f64, f64),
    ) -> Result<Option<Vec<bool>>> {
        if self.turns(level)?.is_none() {
            return Ok(None);
        }
        let keep = self.type_in(level, win)?;
        self.in_type(level, keep, |r| {
            let mut of = vec![false; r.idx.scans.len()];
            if let Some(si) = r.idx.trace_section(level, r.pol) {
                for &k in &r.idx.arrays(si)?.scan_ids {
                    if let Some(x) = of.get_mut(k as usize) {
                        *x = true;
                    }
                }
            }
            Ok(Some(of))
        })
    }
}

impl Turn {
    /// The name an answer gives the type.
    pub fn name(self) -> &'static str {
        match self {
            Turn::Sim => "sim",
            _ => "full",
        }
    }
}
