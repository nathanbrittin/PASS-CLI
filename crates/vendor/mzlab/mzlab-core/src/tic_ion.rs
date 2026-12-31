//! `/api/tic_ion?rt=T[&level=N][&hr=0]` (`tic-ion/1`): the ion that makes the total ion current rise at a time. It is not the base peak, which is often a
//! background ion: it is the ion that rises most above its own signal on both sides of that time. None where the total ion current does not rise.
//! The candidates are the strongest ions of the three scans around T, read from the source; their traces come from the index.

use crate::error::Result;
use crate::idxread::ReadAt;
use crate::iteminfo::hr_profile;
use crate::json::Out;
use crate::routes::{Query, Routes};
use crate::signal::median_or_in;
use crate::source::Scansioni;
use std::ops::Range;

/// The peak widths tried (min), the narrowest first.
const WIDTHS: [f64; 4] = [0.05, 0.1, 0.2, 0.4];
/// A wider window replaces a narrower one only when its rise is larger by this factor.
const GROW: f64 = 1.3;
/// The strongest ions that are tried.
const IONS: usize = 30;
/// The rise of an ion: at least this share of its height, this many times the noise of its sides, this share of the scan noise of the total ion current.
const SHARE: f64 = 0.5;
const NOISE: f64 = 5.0;
const TIC_NOISE: f64 = 0.5;
/// Half window of an ion in high resolution.
const PPM: f64 = 10e-6;
const LEAST_DA: f64 = 0.001;
/// MAD to standard deviation.
const MAD: f64 = 1.4826;

/// An ion of the three scans: its strongest point, the limits of its window and at most how high the median scan has it.
struct Ion {
    mz: f64,
    lo: f64,
    hi: f64,
    top: f64,
}

/// How far an ion rises: height, signal of the higher side, difference.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Rise {
    pub top: f64,
    pub base: f64,
    pub rise: f64,
}

/// The scans that count as the peak and as its two sides, for one width.
struct Zones {
    core: Range<usize>,
    left: Range<usize>,
    right: Range<usize>,
    /// Where the scan noise of the total ion current is measured.
    around: Range<usize>,
}

impl Zones {
    fn new(n: usize, k: usize, width: f64, dt: f64) -> Zones {
        let scans = |w: f64, least: usize| {
            ((w / dt).round_ties_even() as usize)
                .max(least)
                .min(n.max(least))
        };
        let (half, quiet) = (scans(1.5 * width, 4), scans(0.75 * width, 3));
        Zones {
            core: k.saturating_sub(1)..(k + 2).min(n),
            left: k.saturating_sub(half)..k.saturating_sub(quiet),
            right: (k + quiet + 1).min(n)..(k + half + 1).min(n),
            around: k.saturating_sub(2 * half)..(k + 2 * half + 1).min(n),
        }
    }
}

fn median(mut v: Vec<f64>) -> f64 {
    median_or_in(&mut v, 0.0)
}

/// 1.4826 times the median distance from the median.
fn spread(v: Vec<f64>) -> f64 {
    let m = median(v.clone());
    MAD * median(v.iter().map(|x| (x - m).abs()).collect())
}

fn mean(v: &[f64]) -> f64 {
    v.iter().sum::<f64>() / v.len().max(1) as f64
}

/// The scan noise of the total ion current when it rises above both sides by at least that much; `None` where it does not rise.
fn tic_rises(tic: &[f64], z: &Zones) -> Option<f64> {
    let steps = tic[z.around.clone()].windows(2).map(|w| w[1] - w[0]);
    let noise = spread(steps.collect()) / std::f64::consts::SQRT_2;
    let side = mean(&tic[z.left.clone()]).max(mean(&tic[z.right.clone()]));
    let rise = mean(&tic[z.core.clone()]) - side;
    (rise > 0.0 && rise >= noise).then_some(noise)
}

/// The height of the ion in the scans of the peak: the median of three, the mean of two at an end of the run.
fn height(core: &[f64]) -> f64 {
    match core.len() {
        3 => median(core.to_vec()),
        _ => mean(core),
    }
}

/// `y[i - from]` is the ion in scan `i`.
fn ion_rises(y: &[f64], from: usize, z: &Zones, tic_noise: f64) -> Option<Rise> {
    let part = |r: &Range<usize>| &y[r.start - from..(r.end - from).max(r.start - from)];
    let (left, right) = (part(&z.left), part(&z.right));
    let top = height(part(&z.core));
    let base = median(left.to_vec()).max(median(right.to_vec()));
    let rise = top - base;
    let ok = rise > 0.0
        && rise >= SHARE * top
        && rise >= TIC_NOISE * tic_noise
        && rise >= NOISE * spread([left, right].concat());
    ok.then_some(Rise { top, base, rise })
}

/// The strongest ions of the scans (`points`: scan 0..`n`, m/z, intensity), the one that is highest in the median scan first.
fn ions_of(mut points: Vec<(usize, f64, f64)>, n: usize, hr: bool) -> Vec<Ion> {
    points.retain(|p| p.1 > 0.0 && p.2 > 0.0);
    crate::sortc::slice_by(&mut points, |a, b| a.1.total_cmp(&b.1));
    let at = |m: f64| points.partition_point(|p| p.1 < m);
    let sum = |r: Range<usize>| points[r].iter().map(|p| p.2).sum::<f64>();
    let strongest = |r: Range<usize>, used: &[bool]| {
        r.filter(|&i| !used.get(i).copied().unwrap_or(false))
            .reduce(|a, b| if points[b].2 > points[a].2 { b } else { a })
    };
    let mut found: Vec<(usize, Range<usize>, f64, f64)> = Vec::new();
    if hr {
        // the strongest point left takes every point of its window
        let mut used = vec![false; points.len()];
        while let Some(i) = strongest(0..points.len(), &used).filter(|_| found.len() < IONS) {
            let m = points[i].1;
            let d = (m * PPM).max(LEAST_DA);
            let r = at(m - d)..points.partition_point(|p| p.1 <= m + d);
            used[r.clone()].fill(true);
            found.push((i, r, m - d, m + d));
        }
    } else {
        // nominal masses: [n - 0.2, n + 0.8), moved by 0.1 mDa so a point on the limit falls on one side whatever its precision
        let mut a = 0;
        while a < points.len() {
            let n = (points[a].1 + 0.2001).floor();
            let (lo, hi) = (n - 0.2001, n + 0.7999);
            let b = at(hi).max(a + 1);
            found.extend(strongest(a..b, &[]).map(|i| (i, a..b, lo, hi)));
            a = b;
        }
        crate::sortc::slice_by(&mut found, |a, b| {
            sum(b.1.clone()).total_cmp(&sum(a.1.clone()))
        });
        found.truncate(IONS);
    }
    let top = |r: Range<usize>| {
        let mut of = vec![0.0; n];
        points[r].iter().for_each(|p| of[p.0] += p.2);
        height(&of)
    };
    let mut out: Vec<Ion> = found
        .into_iter()
        .map(|(i, r, lo, hi)| Ion {
            mz: points[i].1,
            lo,
            hi,
            top: top(r),
        })
        .collect();
    crate::sortc::slice_by(&mut out, |a, b| b.top.total_cmp(&a.top));
    out
}

/// What the answer says: the ion, its rise and the width it was found with, or why there is none.
type Found = std::result::Result<(f64, Rise, f64), &'static str>;

impl<R: ReadAt> Routes<R> {
    pub(crate) fn tic_ion<M: Scansioni + ?Sized>(
        &mut self,
        q: &Query,
        source: &mut M,
    ) -> Result<Option<String>> {
        let Some(rt) = q.num("rt")? else {
            return Ok(None);
        };
        let level = q.level();
        let hr = hr_profile(&self.idx.scans, level == 1, q.get("hr") != Some("0")).on;
        let mut o = Out::default();
        o.raw("{\"schema\":\"tic-ion/1\",\"level\":")
            .int(i64::from(level));
        let (at, found) = self.rising_ion(rt, level, hr, source)?;
        match at {
            Some((t, sid)) => o
                .raw(",\"rt\":")
                .num(crate::json::round(t, 4))
                .raw(",\"sid\":")
                .int(sid),
            None => o.raw(",\"rt\":null,\"sid\":null"),
        };
        match found {
            Ok((mz, r, width)) => {
                let one = crate::smallint::rounded_one;
                o.raw(",\"ion\":{\"mz\":")
                    .num(crate::json::round(mz, if hr { 5 } else { 2 }));
                o.raw(",\"height\":").num(one(r.top));
                o.raw(",\"side\":").num(one(r.base));
                o.raw(",\"rise\":").num(one(r.rise));
                o.raw(",\"width_min\":").num(width).raw("},\"none\":null}")
            }
            Err(why) => o.raw(",\"ion\":null,\"none\":").str(why).raw("}"),
        };
        Ok(Some(o.0))
    }

    /// The scan nearest to `rt` on the axis of the chromatogram (time, row) and what rises there.
    fn rising_ion<M: Scansioni + ?Sized>(
        &mut self,
        rt: f64,
        level: u8,
        hr: bool,
        source: &mut M,
    ) -> Result<(Option<(f64, i64)>, Found)> {
        let Some(si) = self.idx.trace_cycles(level, self.pol) else {
            return Ok((None, Err("scan")));
        };
        // the scans of the chromatogram: those of one type when full scans and SIM scans take turns
        let turns = self.turns(level)?;
        let ar = self.idx.arrays(si)?;
        let keep = turns
            .as_deref()
            .map(|t| (t, crate::scanturn::choose(t, &ar.sumint)));
        let kept = |i: usize| {
            keep.is_none_or(|(t, k)| {
                t.get(i)
                    .is_some_and(|x| *x == k || *x == crate::scanturn::Turn::Alone)
            })
        };
        let places: Vec<usize> = (0..ar.rt.len()).filter(|&i| kept(i)).collect();
        let time = |j: usize| ar.rt[places[j]];
        let n = places.len();
        let near = (0..n).reduce(|a, b| {
            if (time(b) - rt).abs() < (time(a) - rt).abs() {
                b
            } else {
                a
            }
        });
        let Some(k) = near else {
            return Ok((None, Err("scan")));
        };
        let at = Some((time(k), ar.scan_ids[places[k]]));
        let dt = median((1..n).map(|j| time(j) - time(j - 1)).collect());
        // NaN too: a file without times has no width
        if dt.is_nan() || dt <= 0.0 {
            return Ok((at, Err("tic")));
        }
        let tic: Vec<f64> = places.iter().map(|&i| ar.sumint[i]).collect();
        let zones: Vec<(f64, Zones, f64)> = WIDTHS
            .iter()
            .filter_map(|&w| {
                let z = Zones::new(n, k, w, dt);
                tic_rises(&tic, &z).map(|noise| (w, z, noise))
            })
            .collect();
        let Some(widest) = zones.last() else {
            return Ok((at, Err("tic")));
        };
        let span = widest.1.left.start..widest.1.right.end.max(widest.1.core.end);
        let core = widest.1.core.clone();
        let points = self.points_at(si, &places[core.clone()], level, source)?;
        let ions = ions_of(points, core.len(), hr);

        let mut place = vec![usize::MAX; self.idx.sections[si].n_scans];
        for j in span.clone() {
            place[places[j]] = j - span.start;
        }
        let best = self.largest_rise(si, &ions, &zones, &place, &span, hr)?;
        Ok((at, best.ok_or("ion")))
    }

    /// The ion that rises most: the narrowest width, unless a wider one finds a rise `GROW` times as large. `place` numbers the scans of `span`.
    fn largest_rise(
        &mut self,
        si: usize,
        ions: &[Ion],
        zones: &[(f64, Zones, f64)],
        place: &[usize],
        span: &Range<usize>,
        hr: bool,
    ) -> Result<Option<(f64, Rise, f64)>> {
        let mut traces: Vec<Option<Vec<f64>>> = ions.iter().map(|_| None).collect();
        let mut best: Option<(f64, Rise, f64)> = None;
        for (w, z, noise) in zones {
            let mut here: Option<(f64, Rise)> = None;
            for (ion, y) in ions.iter().zip(&mut traces) {
                // no ion rises more than its height: the rest, less high, cannot win (the slack is the precision of the index)
                if here.is_some_and(|h| ion.top * (1.0 + 1e-6) <= h.1.rise) {
                    break;
                }
                if y.is_none() {
                    *y = Some(self.ion_near(si, ion, place, span.len(), hr)?);
                }
                let y = y.as_deref().unwrap_or_default();
                if let Some(r) = ion_rises(y, span.start, z, *noise)
                    .filter(|r| here.is_none_or(|h| r.rise > h.1.rise))
                {
                    here = Some((ion.mz, r));
                }
            }
            if let Some((mz, r)) = here.filter(|h| best.is_none_or(|b| h.1.rise > GROW * b.1.rise))
            {
                best = Some((mz, r, *w));
            }
        }
        Ok(best)
    }

    /// The peaks of the scans at `places` of section `si` (of every voltage of a FAIMS cycle), each with its number in `places`.
    fn points_at<M: Scansioni + ?Sized>(
        &mut self,
        si: usize,
        places: &[usize],
        level: u8,
        source: &mut M,
    ) -> Result<Vec<(usize, f64, f64)>> {
        let joins = self.idx.trace_joins(level, self.pol);
        let rows: Vec<(usize, i64)> = match joins.zip(self.idx.trace_section(level, self.pol)) {
            Some(((of, _), own)) => {
                let ids = &self.idx.arrays(own)?.scan_ids;
                let which = |g: u32| places.iter().position(|&p| p == g as usize);
                (of.iter().zip(ids))
                    .filter_map(|(&g, &id)| Some((which(g)?, id)))
                    .collect()
            }
            None => {
                let ids = &self.idx.arrays(si)?.scan_ids;
                (places.iter().enumerate())
                    .map(|(j, &p)| (j, ids[p]))
                    .collect()
            }
        };
        let mut out = Vec::new();
        for (j, id) in rows {
            if let Some(s) = self.idx.scans.get(id as usize) {
                let (mz, y) = source.spettro(s)?;
                out.extend(mz.into_iter().zip(y).map(|(m, v)| (j, m, v)));
            }
        }
        Ok(out)
    }

    /// The trace of an ion in the scans that have a place (`place[scan]`, `usize::MAX`: none).
    fn ion_near(
        &mut self,
        si: usize,
        ion: &Ion,
        place: &[usize],
        n: usize,
        closed: bool,
    ) -> Result<Vec<f64>> {
        let a = self.idx.search(si, ion.lo, false)?;
        let b = self.idx.search(si, ion.hi, closed)?;
        let mut y = vec![0.0; n];
        if a < b {
            self.idx.each_inten(si, a, b, |p, v| {
                if let Some(t) = place.get(p).and_then(|&j| y.get_mut(j)) {
                    *t += v;
                }
            })?;
        }
        Ok(y)
    }
}

#[cfg(test)]
#[path = "tic_ion_tests.rs"]
mod tests;
