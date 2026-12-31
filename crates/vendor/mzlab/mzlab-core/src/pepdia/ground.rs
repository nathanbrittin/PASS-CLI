//! The run as it is looked at: its windows one after the other, each with its peaks in memory only while the work on it goes on.

use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

use super::assay::Assay;
use super::calibrate::Curve;
use super::candidates::{Asked, Candidate, Place, Scale, Work};
use super::free::Free;
use super::peaks::{self, Peaks};
use super::run::Params;
use super::windows::{Layout, Window};
use crate::error::{Error, Result};
use crate::idxread::ReadAt;
use crate::routes::Routes;

/// Turns on each side of an apex, before the width of the peaks is known.
pub(super) const HALF: usize = 4;

pub(super) type Sides = [Vec<Candidate>; 2];

/// A pair in the list of the assays: the one of the target, the one of the decoy (the same in a library), and their candidates.
pub(super) struct Pair {
    pub of: [usize; 2],
    pub sides: Sides,
}

/// The run, ready to be looked at.
pub(super) struct Ground {
    pub layout: Layout,
    survey: Option<Peaks>,
    /// For each window, the survey scan next to each of its turns.
    near: Vec<Vec<u32>>,
    threads: usize,
    budget: usize,
}

pub(super) fn stopped() -> Error {
    Error::new("err.load.cancelled")
}

/// `work` on every item, on some threads; the results in the order of the items.
fn shared<T: Send, O: Send>(
    items: Vec<T>,
    threads: usize,
    work: impl Fn(T) -> O + Sync,
) -> Result<Vec<O>> {
    if threads <= 1 {
        return Ok(items.into_iter().map(work).collect());
    }
    let n = items.len();
    let items: Vec<Mutex<Option<T>>> = items.into_iter().map(|i| Mutex::new(Some(i))).collect();
    let next = AtomicUsize::new(0);
    let one = || {
        let mut out = vec![];
        loop {
            let k = next.fetch_add(1, Ordering::Relaxed);
            let Some(cell) = items.get(k) else { return out };
            if let Some(i) = cell.lock().ok().and_then(|mut c| c.take()) {
                out.push((k, work(i)));
            }
        }
    };
    let mut done: Vec<(usize, O)> = std::thread::scope(|sc| {
        let all: Vec<_> = (0..threads.min(n)).map(|_| sc.spawn(one)).collect();
        all.into_iter()
            .map(|t| {
                t.join()
                    .map_err(|_| Error::work_stopped("peptide extraction"))
            })
            .collect::<Result<Vec<_>>>()
    })?
    .into_iter()
    .flatten()
    .collect();
    crate::sortc::slice_by_key(&mut done, |d| d.0);
    Ok(done.into_iter().map(|d| d.1).collect())
}

impl Ground {
    pub fn new<R: ReadAt>(r: &mut Routes<R>, p: &Params) -> Result<Ground> {
        let layout = r.dia_layout()?;
        let mut near = vec![vec![]; layout.windows.len()];
        let mut survey = None;
        if let Some((si, all)) = &layout.survey {
            let told = r.told(1);
            let raw = peaks::read(&mut r.idx, *si, &[all], told)?.pop();
            survey = raw.map(|w| w.ready());
            for (w, near) in layout.windows.iter().zip(&mut near) {
                *near = w.rt.iter().map(|t| nearest(&all.rt, *t)).collect();
            }
        }
        Ok(Ground {
            layout,
            survey,
            near,
            threads: p.threads,
            budget: p.budget,
        })
    }

    /// `work` on each window that has something to look for. Its peaks are in memory only then.
    pub fn windows<R: ReadAt, O: Send>(
        &self,
        r: &mut Routes<R>,
        wanted: impl Fn(usize) -> bool,
        step: &mut dyn FnMut(f64) -> bool,
        work: impl Fn(usize, &Place) -> O + Sync,
    ) -> Result<Vec<(usize, O)>> {
        let all: Vec<usize> = (0..self.layout.windows.len())
            .filter(|w| wanted(*w))
            .collect();
        let peaks = r.idx.sections[self.layout.section].n_peaks as usize;
        let scans: usize = self.layout.windows.iter().map(|w| w.scans.len()).sum();
        let each = peaks / scans.max(1) + 1;
        let told = r.told(2);
        let mut out = vec![];
        let mut from = 0;
        while from < all.len() {
            let (mut to, mut size) = (from, 0);
            while to < all.len() && (to == from || size < self.budget) {
                size += each * self.layout.windows[all[to]].scans.len();
                to += 1;
            }
            let part = &all[from..to];
            let windows: Vec<&Window> = part.iter().map(|w| &self.layout.windows[*w]).collect();
            let raw = peaks::read(&mut r.idx, self.layout.section, &windows, told)?;
            let items: Vec<_> = part.iter().copied().zip(raw).collect();
            out.extend(shared(items, self.threads, |(w, raw)| {
                let peaks = raw.ready();
                let place = Place {
                    peaks: &peaks,
                    rt: &self.layout.windows[w].rt,
                    survey: self.survey.as_ref().map(|s| (s, self.near[w].as_slice())),
                };
                (w, work(w, &place))
            })?);
            from = to;
            if !step(from as f64 / all.len() as f64) {
                return Err(stopped());
            }
        }
        Ok(out)
    }

    /// The candidates of the assays `take` names, with those of their decoys.
    pub fn look<R: ReadAt>(
        &self,
        r: &mut Routes<R>,
        (assays, of): (&[Assay], &[Vec<usize>]),
        scale: &Scale,
        curve: Option<&Curve>,
        take: impl Fn(usize) -> bool + Sync,
        step: &mut dyn FnMut(f64) -> bool,
    ) -> Result<Vec<Pair>> {
        let some = |w: usize| of[w].iter().any(|a| take(*a));
        let found = self.windows(r, some, step, |w, place| {
            let mut work = Work::default();
            let mut out = vec![];
            for k in of[w].iter().copied().filter(|k| take(*k)) {
                let assay = &assays[k];
                let rt = curve.and_then(|c| assay.rt.map(|t| c.at(t)));
                let side = |decoy, work: &mut Work| {
                    place.candidates(&Asked { assay, decoy, rt }, scale, work)
                };
                out.push(Pair {
                    of: [k, k],
                    sides: [side(false, &mut work), side(true, &mut work)],
                });
            }
            out
        })?;
        let mut all: Vec<_> = found.into_iter().flat_map(|f| f.1).collect();
        crate::sortc::slice_by_key(&mut all, |a| a.of[0]);
        Ok(all)
    }

    /// What is taken for the run before anything is known.
    pub fn start(&self, p: &Params) -> Scale {
        let long = self
            .layout
            .windows
            .iter()
            .filter_map(|w| Some(w.rt.last()? - w.rt.first()?));
        let long = long.fold(0.0, f64::max);
        Scale {
            fragment: (p.fragment, 0.0),
            survey: (p.survey, 0.0),
            half: HALF,
            window: long,
            spread: long,
        }
    }

    pub fn window_of(&self, a: &Assay) -> usize {
        self.layout.window_of(a.mz).unwrap_or(0)
    }

    /// The peptides of a FASTA file in the windows `take` names; their assays go into `assays`.
    pub fn search<R: ReadAt>(
        &self,
        r: &mut Routes<R>,
        free: &Free,
        scale: &Scale,
        take: impl Fn(usize) -> bool,
        assays: &mut Vec<Assay>,
        step: &mut dyn FnMut(f64) -> bool,
    ) -> Result<Vec<Pair>> {
        let found = self.windows(r, take, step, |w, place| {
            let own = &self.layout.windows[w];
            free.window(place, scale, (own.low, own.high), |mz| {
                self.layout.window_of(mz) == Some(w)
            })
        })?;
        let mut out = vec![];
        for pair in found.into_iter().flat_map(|f| f.1) {
            let mut p = Pair {
                of: [0, 0],
                sides: [vec![], vec![]],
            };
            for (side, seen) in pair.into_iter().enumerate() {
                if let Some(s) = seen {
                    p.of[side] = assays.len();
                    p.sides[side].push(s.candidate);
                    assays.push(s.assay);
                }
            }
            out.push(p);
        }
        Ok(out)
    }
}

/// The place of the time nearest to `t`.
fn nearest(rt: &[f64], t: f64) -> u32 {
    let k = rt.partition_point(|r| *r < t);
    let before = k > 0 && (k == rt.len() || t - rt[k - 1] <= rt[k] - t);
    (if before { k - 1 } else { k }) as u32
}

impl<R: ReadAt> Routes<R> {
    /// Whether the scans of a level are profile, and at high resolution.
    fn told(&self, level: u8) -> (bool, bool) {
        let of = self.idx.scans.iter().filter(|s| s.level == level);
        let (n, profile) = of.fold((0, 0), |(n, p), s| (n + 1, p + usize::from(s.profile)));
        (
            profile * 2 > n,
            crate::iteminfo::group_is_hr(&self.idx.scans, level == 1),
        )
    }
}
