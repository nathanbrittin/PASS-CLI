//! The scan a question is about (`at=RT` of `raw ms2 checks`): which isotope peak of the precursor it isolated and, when that was not M, the scan of the same
//! chromatographic peak that isolated M where the precursor was highest.

use super::{Pick, Routes};
use crate::error::Result;
use crate::idxread::ReadAt;
use crate::isolated_ion::{isotope_isolated, isotope_reach};
use crate::json::{round, Out};
use crate::rawms2::Ask;

/// How far from the scan another one is looked for (min).
const AROUND: f64 = 0.5;
/// Between two scans of one chromatographic peak the MS1 trace stays above this share of the lower one.
const VALLEY: f64 = 0.5;
/// The precursor of a better scan has at least this share of the intensity it had in the scan asked: M is at least that much stronger than M+1 alone.
const WORTH: f64 = 0.25;

/// One scan: its number in the section and its time.
type At = (i64, f64);

/// What the scan nearest to `at` isolated.
pub(super) struct Isolated {
    at: At,
    /// 0 is M, 1 is M+1.
    isotope: u8,
    /// Whether M itself lies in the window.
    mono: bool,
    better: Option<At>,
}

impl<R: ReadAt> Routes<R> {
    /// The scan of `ask` nearest to `at`; `None` when no scan of the precursor with a window of its own is near.
    pub(super) fn isolated(
        &mut self,
        ask: &Ask,
        at: f64,
        (prec, half): (f64, f64),
        ms1: (&[f64], &[i8]),
    ) -> Result<Option<Isolated>> {
        let mut near = ask.clone();
        near.rt = Some((at - AROUND, at + AROUND));
        let picks = self.ms2_picks(&near, (prec, half), ms1)?.0;
        let far = |p: &&Pick| (p.rt - at).abs();
        let Some(own) = picks.iter().min_by(|a, b| far(a).total_cmp(&far(b))) else {
            return Ok(None);
        };
        if own.assumed {
            return Ok(None);
        }
        let on = |p: &Pick| match isotope_reach(prec, p.charge, p.window) {
            Some(_) => isotope_isolated(prec, p.charge, p.window),
            None => 0,
        };
        let isotope = on(own);
        let better = if isotope == 0 {
            None
        } else {
            let trace = self.ms1_trace(prec, 2.0 * half, (at - 2.0 * AROUND, at + 2.0 * AROUND))?;
            let on_m = picks.iter().filter(|p| !p.assumed && on(p) == 0);
            trace.and_then(|t| best(&t, own, on_m, ms1.0))
        };
        Ok(Some(Isolated {
            at: (own.sid, own.rt),
            isotope,
            mono: (own.window.0..=own.window.1).contains(&prec),
            better,
        }))
    }
}

/// Of `others`, the scan of the same chromatographic peak as `own` with the highest precursor in the MS1 trace `(t, y)`.
fn best<'a>(
    (t, y): &(Vec<f64>, Vec<f64>),
    own: &Pick,
    others: impl Iterator<Item = &'a Pick>,
    ms1_rt: &[f64],
) -> Option<At> {
    // the scan of the trace that `Pick::ms1` names: the trace has its times rounded
    let pos = |p: &Pick| {
        let want = round(ms1_rt[p.ms1], 4);
        t.iter().position(|x| (x - want).abs() < 1e-6)
    };
    // one empty scan is no valley
    let level = |i: usize| {
        let (a, b) = (i.saturating_sub(1), (i + 2).min(y.len()));
        y[a..b].iter().copied().fold(0.0, f64::max)
    };
    let i = pos(own)?;
    let (mut found, mut top) = (None, WORTH * level(i));
    for p in others {
        let Some(j) = pos(p) else { continue };
        let floor = VALLEY * level(i).min(level(j));
        let one_peak = (i.min(j)..=i.max(j)).all(|k| level(k) > 0.0 && level(k) >= floor);
        if one_peak && level(j) > top {
            top = level(j);
            found = Some((p.sid, p.rt));
        }
    }
    found
}

/// `,"isolated":{…}` of the row.
pub(super) fn write(o: &mut Out, s: &Option<Isolated>) {
    let Some(s) = s else {
        o.raw(",\"isolated\":null");
        return;
    };
    let one = |o: &mut Out, (sid, rt): At| {
        o.raw("\"scan\":")
            .int(sid)
            .raw(",\"rt\":")
            .num(round(rt, 4));
    };
    o.raw(",\"isolated\":{");
    one(o, s.at);
    o.raw(",\"isotope\":").int(i64::from(s.isotope));
    o.raw(",\"monoisotopic\":")
        .raw(if s.mono { "true" } else { "false" });
    o.raw(",\"better\":");
    match s.better {
        Some(b) => {
            o.raw("{");
            one(o, b);
            o.raw("}")
        }
        None => o.raw("null"),
    };
    o.raw("}");
}
