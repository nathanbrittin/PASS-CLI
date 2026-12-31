//! The areas of the identified peptides in the survey scans of their run: one pass over the peaks for all of them, each in its own m/z and time window.

use crate::error::Result;
use crate::idxcycle::join_points;
use crate::idxread::ReadAt;
use crate::peakq_lrauto::{lr_auto_integrate, LrAutoParams};
use crate::pepsearch::Tolerance;
use crate::routes::Routes;
use crate::sortc;

/// A peptide ion to measure.
#[derive(Debug, Clone, PartialEq)]
pub struct Wanted {
    /// m/z of the ion without 13C.
    pub mz: f64,
    pub charge: i32,
    /// When its spectra were taken, min.
    pub rt: Vec<f64>,
}

/// The peak of a peptide ion.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Area {
    /// Counts x s over the straight line between the two ends.
    pub area: f64,
    pub height: f64,
    /// Top, start and end, min.
    pub rt: f64,
    pub from: f64,
    pub to: f64,
}

/// Minutes before the first and after the last spectrum of the ion that are read: enough for the background on both sides of a peak.
pub const AROUND: f64 = 2.0;
/// Isotopes added together. With three, fewer peptides are left without a peak than with the first alone, and replicates agree a little better.
pub const ISOTOPES: usize = 3;
/// A peak counts when a spectrum of the ion was taken inside it, or at most this many min from it.
const NEAR: f64 = 0.1;

/// An m/z window and the points of the trace it is read at.
pub(super) struct Window {
    mz: (f64, f64),
    pub from: usize,
    pub y: Vec<f64>,
}

/// The traces of `wanted` in the survey scans, each an m/z, a start and an end in min, and the times all of them are read at; none without survey scans.
pub(super) fn traces<R: ReadAt>(
    r: &mut Routes<R>,
    wanted: &[(f64, f64, f64)],
    within: Tolerance,
) -> Result<Option<(Vec<f64>, Vec<Window>)>> {
    let positive = r.idx.trace_section(1, Some(1)).map(|si| (si, Some(1)));
    let any = positive.or_else(|| r.idx.trace_section(1, None).map(|si| (si, None)));
    let Some((si, pol)) = any else {
        return Ok(None);
    };
    let joins = r.idx.trace_joins(1, pol);
    let own = r.idx.arrays(si)?.rt.clone();
    let rt = joins
        .as_ref()
        .map_or_else(|| own.clone(), |c| join_points(c, &own, true));
    // a high-resolution survey keeps its m/z in f32
    let f4 = r.idx.sections[si].f4;
    let cut = |v: f64| if f4 { f64::from(v as f32) } else { v };
    let mut windows: Vec<Window> = wanted
        .iter()
        .map(|(mz, first, last)| {
            let from = rt.partition_point(|t| t < first);
            let to = rt.partition_point(|t| t <= last).max(from);
            let t = within.at(*mz);
            Window {
                mz: (cut(mz - t), cut(mz + t)),
                from,
                y: vec![0.0; to - from],
            }
        })
        .collect();
    r.fill(si, joins.as_ref().map(|c| c.0.as_slice()), &mut windows)?;
    Ok(Some((rt, windows)))
}

impl<R: ReadAt> Routes<R> {
    /// The peak of each of `wanted` in the survey scans; none where there is no peak at the time of its spectra.
    pub(crate) fn peptide_areas(
        &mut self,
        wanted: &[Wanted],
        within: Tolerance,
    ) -> Result<Vec<Option<Area>>> {
        let each = wanted.iter().flat_map(|w| {
            let first = w.rt.iter().copied().fold(f64::INFINITY, f64::min) - AROUND;
            let last = w.rt.iter().copied().fold(f64::NEG_INFINITY, f64::max) + AROUND;
            let step = crate::elements::C13_STEP / f64::from(w.charge.max(1));
            (0..ISOTOPES).map(move |k| (w.mz + k as f64 * step, first, last))
        });
        let each: Vec<(f64, f64, f64)> = each.collect();
        let Some((rt, windows)) = traces(self, &each, within)? else {
            return Ok(vec![None; wanted.len()]);
        };
        Ok(wanted
            .iter()
            .zip(windows.chunks(ISOTOPES))
            .map(|(w, of)| {
                let mut y = of[0].y.clone();
                for more in &of[1..] {
                    y.iter_mut().zip(&more.y).for_each(|(a, b)| *a += b);
                }
                let from = of[0].from;
                peak(&rt[from..from + y.len()], &y, &w.rt)
            })
            .collect())
    }

    /// The sum of the peaks of each window in every scan. The table is in order of m/z: a window opens and closes once.
    fn fill(&mut self, si: usize, place: Option<&[u32]>, windows: &mut [Window]) -> Result<()> {
        let mut order: Vec<usize> = (0..windows.len()).collect();
        sortc::slice_by(&mut order, |a, b| {
            windows[*a].mz.0.total_cmp(&windows[*b].mz.0)
        });
        let n = self.idx.sections[si].n_peaks;
        let (mut next, mut open) = (0, Vec::<usize>::new());
        self.idx.each_peak(si, 0, n, |pos, mz, y| {
            while next < order.len() && windows[order[next]].mz.0 <= mz {
                open.push(order[next]);
                next += 1;
            }
            open.retain(|w| windows[*w].mz.1 >= mz);
            let at = place.map_or(pos, |p| p.get(pos).map_or(usize::MAX, |c| *c as usize));
            for w in &open {
                let w = &mut windows[*w];
                if let Some(v) = at.checked_sub(w.from).and_then(|k| w.y.get_mut(k)) {
                    *v += y;
                }
            }
        })
    }
}

/// The peak one of the spectra `at` was taken on; between several, the tallest.
pub(super) fn peak(rt: &[f64], y: &[f64], at: &[f64]) -> Option<Area> {
    let found = lr_auto_integrate(
        rt,
        y,
        f64::NEG_INFINITY,
        f64::INFINITY,
        LrAutoParams::default(),
    );
    let on = |from: f64, to: f64| at.iter().any(|t| *t >= from - NEAR && *t <= to + NEAR);
    found
        .peaks
        .iter()
        .filter(|p| p.area > 0.0 && on(rt[p.lo], rt[p.hi]))
        .max_by(|a, b| a.height.total_cmp(&b.height))
        .map(|p| Area {
            area: p.area,
            height: p.height,
            rt: rt[p.apex],
            from: rt[p.lo],
            to: rt[p.hi],
        })
}
