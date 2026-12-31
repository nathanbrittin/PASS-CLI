//! `raw companions` (`/api/rawcomp`, `docs/agenti/raw-access.md`): which other whole masses rise and fall with M? The trace of every bin of a range is
//! correlated with the trace of M over M's peak region (pointwise Pearson), its apex compared with M's, its net counts tested against the Currie L_D,
//! and each kept bin named by every relation of the mass-difference table that fits (`massdiff`, shared with `features.companions`). Nothing is merged
//! or removed. The CLI, the app (`rawinfo::handle`) and the site (the lazy `.wasm` `raw`) answer through here, so the bytes are one.

use crate::error::{Error, Result};
use crate::idxread::ReadAt;
use crate::json::round;
use crate::massdiff::{self, Ions, Rel};
use crate::mzcal::{Offset, Spec};
use crate::rawxic::query::Checked;
use crate::rawxic::{self, PROBE};
use crate::routes::{Query, Routes};
use crate::scanturn::Turn;

/// Defaults (`--set`): the least r of a companion and of a weak row, the most apex shift in scans, the least r of an isotope (`spillrule`).
pub const MIN_R: f64 = 0.8;
pub const WEAK_R: f64 = 0.6;
pub const MAX_SHIFT: usize = 1;
pub use crate::spillrule::ISO_MIN_CORR;
/// Most bins of one question: each bin is one trace held in memory.
pub const MAX_BINS: usize = 1500;
/// Rows of a result by default (`limit=0`: every row); the summary always counts them all.
pub const LIMIT: usize = 50;

/// The error key of a parameter outside its range.
const PARAM: &str = "err.raw.companions.param";

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Params {
    pub min_r: f64,
    pub weak_r: f64,
    pub max_shift: usize,
    pub iso_min_corr: f64,
    pub x: rawxic::Thresholds,
}

impl Default for Params {
    fn default() -> Self {
        Params {
            min_r: MIN_R,
            weak_r: WEAK_R,
            max_shift: MAX_SHIFT,
            iso_min_corr: ISO_MIN_CORR,
            x: rawxic::Thresholds::default(),
        }
    }
}

fn params_of(c: &Checked) -> Result<Params> {
    let d = Params::default();
    let r = |k: &str, d: f64, lo: f64, hi: f64| c.range(k, d, lo, hi);
    let p = Params {
        min_r: r("min_r", d.min_r, -1.0, 1.0)?,
        weak_r: r("weak_r", d.weak_r, -1.0, 1.0)?,
        max_shift: c.whole("max_shift_scans", d.max_shift, 0.0)?,
        iso_min_corr: r("iso_min_corr", d.iso_min_corr, -1.0, 1.0)?,
        x: c.thresholds(d.x)?,
    };
    // a weak row is a near miss of a companion: its floor cannot be above the companion's
    if p.weak_r > p.min_r {
        return Err(c.bad("weak_r", &p.weak_r.to_string()));
    }
    Ok(p)
}

/// The question of `raw companions` as the route reads it.
#[derive(Clone, Debug, PartialEq)]
pub struct Ask {
    pub mz: f64,
    pub rt: (f64, f64),
    /// The whole masses searched, `lo..=hi` (default M - 100 to 2M + 50, never under 1 nor more than `MAX_BINS`).
    pub lo: i64,
    pub hi: i64,
    /// Whether the range is the default one (logged as a choice).
    pub range_default: bool,
    pub level: u8,
    pub offset: Option<Spec>,
    /// The adducts and losses of `rel=` (a user list), else `None` and the defaults of the polarity.
    pub rel: Option<Vec<Rel>>,
    /// Rows written per result (`n_rows` and `truncated` say what was cut); 0 = every row.
    pub limit: usize,
    pub p: Params,
}

impl Ask {
    /// `mz=M&rt=A,B[&mz_range=LO,HI][&ms_level=N][&mz_offset=TEXT][&rel=NAME:DA,...][&limit=N][&min_r=..&weak_r=..&max_shift_scans=..&iso_min_corr=..&min_sn=..
    /// &min_points=..&alpha=..&side_min=..&gap_min=..]`; a value out of its range is refused, so is a range of more than `MAX_BINS` whole masses.
    pub fn of(q: &Query) -> Result<Ask> {
        let c = Checked { q, err: PARAM };
        let mz = c.mz()?;
        let rt = c.pair("rt")?.ok_or_else(|| c.bad("rt", ""))?;
        let m = mz.round();
        let given = c.pair("mz_range")?;
        let low = (m - 100.0).max(1.0);
        // the default question is never refused: a heavy ion is asked over as many masses as there may be
        let high = (2.0 * m + 50.0).min(low + MAX_BINS as f64 - 1.0);
        let (lo, hi) = given.unwrap_or((low, high));
        let (lo, hi) = (lo.round().max(1.0) as i64, hi.round() as i64);
        if hi < lo || (hi - lo + 1) as usize > MAX_BINS {
            return Err(Error::new("err.raw.companions.range")
                .with("lo", lo)
                .with("hi", hi)
                .with("max", MAX_BINS as i64));
        }
        let level = match c.num("ms_level")? {
            None => 1,
            Some(x) if (1.0..=10.0).contains(&x) && x.fract() == 0.0 => x as u8,
            Some(x) => return Err(c.bad("ms_level", &x.to_string())),
        };
        Ok(Ask {
            mz,
            rt,
            lo,
            hi,
            range_default: given.is_none(),
            level,
            offset: q.some("mz_offset").map(Spec::parse).transpose()?,
            rel: q.some("rel").map(massdiff::parse_rel).transpose()?,
            limit: c.whole("limit", LIMIT, 0.0)?,
            p: params_of(&c)?,
        })
    }

    /// Whether the masses searched reach the dimers of M.
    pub fn dimers(&self) -> bool {
        self.hi as f64 >= 2.0 * self.mz.round()
    }

    /// The relations in force for `ions`: isotopes and dimers, then the user list or the default adducts and losses.
    pub fn relations(&self, ions: Ions) -> Vec<(Rel, &'static str)> {
        let shifts = self.rel.clone().map_or_else(
            || {
                massdiff::shifts(ions)
                    .into_iter()
                    .map(|r| (r, "default"))
                    .collect::<Vec<_>>()
            },
            |v| v.into_iter().map(|r| (r, "list")).collect(),
        );
        massdiff::fixed(ions)
            .into_iter()
            .map(|r| (r, "fixed"))
            .chain(shifts)
            .collect()
    }
}

/// What one sample answered: the members (no braces), the `result` object and the net counts of M and of every bin (for `across`).
pub struct CompOut {
    pub members: String,
    pub result: String,
    pub nets: crate::rawcomp_found::Nets,
}

impl<R: ReadAt> Routes<R> {
    /// `/api/rawcomp?mz=M&rt=A,B[...]`: the members of `raw-companions/1` for this sample and its `result`.
    pub fn raw_companions_route(&mut self, q: &Query) -> Result<Option<String>> {
        let o = self.raw_companions(&Ask::of(q)?)?;
        Ok(Some(format!("{{{},\"result\":{}}}", o.members, o.result)))
    }

    /// The answer of `ask` on this sample (its polarity `pol`).
    pub fn raw_companions(&mut self, ask: &Ask) -> Result<CompOut> {
        let keep = self.mz_off;
        // the full scans of a run that takes turns: the ions of one scan type are the ones that can be companions
        let r = self.in_type(ask.level, Turn::Full, |r| r.raw_companions_at(ask));
        self.mz_off = keep;
        r
    }

    /// The ions of the scans of `level`: electron ionization when a filter names it, else the polarity asked, else negative when no scan is positive.
    fn ions_of(&self, level: u8) -> Ions {
        let scans = || self.idx.scans.iter().filter(|s| s.level == level);
        let has = |p: i8| scans().any(|s| s.polarity == p);
        if scans().any(|s| crate::ei::in_filter(&s.filter)) {
            Ions::Ei
        } else if self.pol == Some(-1) || (self.pol.is_none() && has(-1) && !has(1)) {
            Ions::Neg
        } else {
            Ions::Pos
        }
    }

    fn raw_companions_at(&mut self, ask: &Ask) -> Result<CompOut> {
        let off: Option<Offset> = ask
            .offset
            .as_ref()
            .map(|s| s.resolve(&mut self.idx, self.pol))
            .transpose()?;
        if let Some(o) = &off {
            self.mz_off = o.da;
        }
        let probe = self.probe(ask.level, PROBE)?;
        let counting = self.counting(&probe, PROBE)?;
        let centres: Vec<f64> = (ask.lo..=ask.hi).map(|b| b as f64).collect();
        let n = self.xic_len(ask.level);
        self.forget_sweep();
        let (rt, y): (Vec<f64>, Vec<Vec<f64>>) = if n == 0 {
            (Vec::new(), vec![Vec::new(); centres.len()])
        } else {
            let m = self.sweep_matrix(&centres, &vec![0.5; centres.len()], ask.level, None)?;
            (
                m.rt.iter().map(|&x| round(x, 4)).collect(),
                m.y.iter().map(|c| crate::smallint::rounded(c)).collect(),
            )
        };
        self.forget_sweep();
        let ions = self.ions_of(ask.level);
        let rels = ask.relations(ions);
        let found = crate::rawcomp_found::found_of(ask, &rt, &y, &rels, counting.by());
        Ok(CompOut {
            members: crate::rawcomp_json::members_json(
                ask,
                n,
                &counting,
                off.as_ref(),
                ions,
                &rels,
            ),
            result: crate::rawcomp_json::result_json(ask, &found),
            nets: found.nets,
        })
    }
}

#[cfg(test)]
#[path = "rawcomp_tests.rs"]
mod tests;
