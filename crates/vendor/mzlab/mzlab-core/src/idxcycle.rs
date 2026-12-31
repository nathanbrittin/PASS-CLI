//! One survey per cycle. A run that switches the FAIMS voltage takes one survey scan per voltage in turn, and an ion passes at some of them only: read scan by
//! scan its trace is a saw. A run that scans one mass range after the other (two SIM scans with their own windows, a survey in two halves) is the same case:
//! an ion is in one of them only (`by_range`). The features and the traces read the scans of one cycle as one survey (`survey_of`), at the mean of their
//! times, with the intensities added. What belongs to a single scan (the purity of an MS2) reads `own_of`, where each scan has its place.

use std::sync::Arc;

use crate::idxread::{Index, ReadAt, Scan, ScanArrays, Section};
use crate::idxsample::OUT;
use crate::idxscan::faims_cv;
use crate::mzml::Run;
use crate::scanturn::{turns, Turn};

/// Peaks of two scans of a cycle this close are the same ion.
const SAME_PPM: f64 = 5.0;

impl Scan {
    /// The FAIMS compensation voltage of the scan, as its filter writes it.
    pub fn voltage(&self) -> Option<&str> {
        faims_cv(&self.filter)
    }
}

/// The filter without its voltage: the surveys of a cycle differ in the voltage alone.
fn but_voltage<'a>(filter: &'a str, v: &str) -> Option<(&'a str, &'a str)> {
    let (a, b) = filter.split_once("cv=")?;
    Some((a, b.strip_prefix(v)?))
}

/// The cycle of each scan (filter and polarity), from 0, and how many there are: a cycle ends at a voltage it already has, at a scan with none or at one of
/// another kind.
fn by_voltage(scans: &[(&str, i8)]) -> (Vec<u32>, usize) {
    let (mut of, mut n, mut from) = (Vec::with_capacity(scans.len()), 0usize, 0usize);
    for (k, &(f, pol)) in scans.iter().enumerate() {
        let v = faims_cv(f);
        let joins = k > from
            && v.is_some_and(|v| {
                scans[from..k].iter().all(|&(of, op)| {
                    let kind = |o| o != v && but_voltage(of, o) == but_voltage(f, v);
                    op == pol && faims_cv(of).is_some_and(kind)
                })
            });
        if !joins {
            from = k;
            n += 1;
        }
        of.push(n as u32 - 1);
    }
    (of, n)
}

/// The kind of a scan and its mass ranges, from its filter: `FTMS + p NSI SIM ms [400.0-405.0, 550.0-555.0]`.
fn ranges(filter: &str) -> Option<(&str, Vec<(f64, f64)>)> {
    let (kind, r) = filter.split_once('[')?;
    let one = |t: &str| {
        let (lo, hi) = t.split_once('-')?;
        Some((lo.trim().parse().ok()?, hi.trim().parse().ok()?))
    };
    let all: Option<Vec<_>> = r
        .trim_end()
        .strip_suffix(']')?
        .split(',')
        .map(one)
        .collect();
    Some((kind, all?))
}

/// Whether two scans measure different masses: they share less than a quarter of the narrower one. Windows drawn side by side overlap a little.
fn apart(a: &[(f64, f64)], b: &[(f64, f64)]) -> bool {
    let wide = |r: &[(f64, f64)]| r.iter().map(|x| x.1 - x.0).sum::<f64>();
    let both: f64 = (a.iter())
        .flat_map(|x| b.iter().map(move |y| x.1.min(y.1) - x.0.max(y.0)))
        .filter(|w| *w > 0.0)
        .sum();
    both < 0.25 * wide(a).min(wide(b))
}

/// The cycles of a run whose scans of one kind go through several mass ranges: a cycle ends at a range that one of its scans already measured. Every scan alone
/// when the ranges do not come in turn: they are then stretches of the run, and only the scans at a border would join.
fn by_range(scans: &[(&str, i8)]) -> (Vec<u32>, usize) {
    let read: Vec<_> = scans.iter().map(|s| ranges(s.0)).collect();
    let (mut of, mut n, mut from) = (Vec::with_capacity(scans.len()), 0usize, 0usize);
    for (k, s) in scans.iter().enumerate() {
        let joins = k > from
            && (read[from..k].iter().zip(&scans[from..k])).all(|(o, os)| match (o, &read[k]) {
                (Some(o), Some(r)) => o.0 == r.0 && os.1 == s.1 && apart(&o.1, &r.1),
                _ => false,
            });
        if !joins {
            from = k;
            n += 1;
        }
        of.push(n as u32 - 1);
    }
    if n * 3 > scans.len() * 2 {
        return ((0..scans.len() as u32).collect(), scans.len());
    }
    (of, n)
}

/// The cycles of the survey scans of a run: of voltages, else of mass ranges.
fn cycles(scans: &[(&str, i8)]) -> (Vec<u32>, usize) {
    let v = by_voltage(scans);
    if v.1 < scans.len() {
        v
    } else {
        by_range(scans)
    }
}

/// Which points of a trace are one: the cycle of each and how many cycles there are.
pub(crate) type Cycles = (Vec<u32>, usize);

/// The cycles of the points of a trace of `level`, from the filter and the polarity of each; `None` when no two are one. The ranges count for surveys only:
/// product ion scans of one precursor each have their own channel.
pub(crate) fn cycles_of(level: u8, scans: &[(&str, i8)]) -> Option<Cycles> {
    let (of, n) = if level == 1 {
        cycles(scans)
    } else {
        by_voltage(scans)
    };
    (n < of.len()).then_some((of, n))
}

/// The points of a trace with those of each cycle as one: the mean time, or (`mean` false) the sum.
pub(crate) fn join_points((of, n): &Cycles, v: &[f64], mean: bool) -> Vec<f64> {
    let (mut out, mut size) = (vec![0.0; *n], vec![0u32; *n]);
    for (&g, x) in of.iter().zip(v) {
        out[g as usize] += x;
        size[g as usize] += 1;
    }
    if mean {
        for (x, &m) in out.iter_mut().zip(&size) {
            *x /= f64::from(m.max(1));
        }
    }
    out
}

/// The member an answer gives a trace that adds up scans of several voltages, `,"voltages":["-45.00","-65.00"]`, or of several mass ranges,
/// `,"mass_ranges":["400.0-405.0","550.0-555.0"]`, in the order of the run.
pub(crate) fn joined_scans<'a>(filters: impl Iterator<Item = &'a str>) -> String {
    let mut seen: [Vec<&str>; 2] = Default::default();
    for f in filters {
        let range = f.split_once('[').map(|x| x.1.trim_end_matches(']'));
        for (all, v) in seen.iter_mut().zip([faims_cv(f), range]) {
            if let Some(v) = v.filter(|v| !all.contains(v)) {
                all.push(v);
            }
        }
    }
    let (name, all) = match &seen {
        [v, _] if v.len() > 1 => ("voltages", v),
        [_, r] => ("mass_ranges", r),
    };
    let mut o = crate::json::Out::default();
    o.raw(",\"").raw(name).raw("\":[");
    for (k, v) in all.iter().enumerate() {
        o.raw(if k > 0 { "," } else { "" }).str(v);
    }
    o.raw("]");
    o.0
}

/// The survey scans of `run` with those of each cycle as one, as `survey_of` gives them: the first scan at the mean time, with the peaks of all.
pub fn join_run(run: &mut Run) {
    let mut ms1: Vec<usize> = (0..run.spectra.len())
        .filter(|&k| run.spectra[k].level == 1)
        .collect();
    let sim: Vec<bool> = (ms1.iter())
        .map(|&k| crate::ionscale::has_sim(&run.spectra[k].filter))
        .collect();
    if let Some(t) = turns(&sim) {
        for (&k, _) in ms1.iter().zip(&t).filter(|(_, t)| **t == Turn::Sim) {
            let s = &mut run.spectra[k];
            (s.level, s.mz, s.intensity) = (0, Vec::new(), Vec::new());
        }
        ms1.retain(|&k| run.spectra[k].level == 1);
    }
    let kinds: Vec<(&str, i8)> = (ms1.iter())
        .map(|&k| (run.spectra[k].filter.as_str(), run.spectra[k].polarity))
        .collect();
    let (of, n) = cycles(&kinds);
    if n == ms1.len() {
        return;
    }
    let mut at = 0;
    for g in of.chunk_by(|a, b| a == b) {
        let group = &ms1[at..at + g.len()];
        at += g.len();
        if group.len() < 2 {
            continue;
        }
        let of_all = group.iter().map(|&k| &run.spectra[k]);
        let rt = of_all.clone().map(|s| s.rt).sum::<f64>() / group.len() as f64;
        let mut peaks: Vec<(f64, f64)> = of_all
            .flat_map(|s| s.mz.iter().zip(&s.intensity))
            .map(|(m, y)| (*m, f64::from(*y)))
            .collect();
        crate::sortc::by(&mut peaks, |a, b| a.0.total_cmp(&b.0));
        let (mut mz, mut it): (Vec<f64>, Vec<f64>) = peaks.into_iter().unzip();
        merge_close(&mut mz, &mut it);
        for &k in &group[1..] {
            // no peaks: the level takes it out of the surveys
            let s = &mut run.spectra[k];
            (s.level, s.mz, s.intensity) = (0, Vec::new(), Vec::new());
        }
        let first = &mut run.spectra[group[0]];
        first.rt = rt;
        first.mz = mz;
        first.intensity = it.iter().map(|&y| y as f32).collect();
        first.wide = None;
    }
}

impl Section {
    /// Whether a scan of this view is a cycle of FAIMS voltages or mass ranges: it can hold an ion twice (`merge_close`).
    pub fn joins(&self) -> bool {
        self.joined
    }
}

impl<R: ReadAt> Index<R> {
    /// The survey scans the features read: `own_of(1, pol)` with the scans of each cycle as one and, in a run that takes full and SIM scans in turn
    /// (`scanturn`), without the SIM scans: a trace through both is zero at every second point.
    pub fn survey_of(&mut self, pol: Option<i8>) -> Option<usize> {
        let own = self.own_of(1, pol)?;
        if let Some(c) = self.cycles.iter().find(|c| c.0 == own) {
            return Some(c.1);
        }
        let full = self.full_scans(own, pol).unwrap_or(own);
        let to = self.joined(full, pol).unwrap_or(full);
        self.cycles.push((own, to));
        Some(to)
    }

    /// The section `own` without the SIM scans that take turns with its full scans; `None` in any other run.
    fn full_scans(&mut self, own: usize, pol: Option<i8>) -> Option<usize> {
        let whole = self.sections.get(own)?;
        let sim: Vec<bool> = (self.survey_scans(pol).enumerate())
            .filter(|(k, _)| {
                whole
                    .view
                    .as_deref()
                    .is_none_or(|v| v.get(*k) != Some(&OUT))
            })
            .map(|(_, s)| s.is_narrow())
            .collect();
        if sim.len() != whole.n_scans {
            return None;
        }
        let t = turns(&sim)?;
        Some(self.part_of(own, &t, Turn::Full))
    }

    /// The section a trace of the level is drawn from: `trace_section`, with the surveys of each cycle of voltages as one, as the features read them. A run
    /// that also takes full and SIM scans in turn keeps a point for every scan, because each trace chooses its type first (`scanturn`).
    pub fn trace_cycles(&mut self, level: u8, pol: Option<i8>) -> Option<usize> {
        let si = self.trace_section(level, pol)?;
        if level != 1 {
            return Some(si);
        }
        if let Some(t) = self.traced.iter().find(|t| t.0 == si) {
            return Some(t.1);
        }
        // the view of one type of scan (`Index::only`) belongs to a run that takes turns
        let whole = self.only.is_none() && self.own_of(1, pol) == Some(si);
        let to = if whole && self.full_scans(si, pol).is_none() {
            self.survey_of(pol).unwrap_or(si)
        } else {
            si
        };
        self.traced.push((si, to));
        Some(to)
    }

    /// The cycle of each scan of `trace_section`, when a trace of the level joins them.
    pub(crate) fn trace_joins(&mut self, level: u8, pol: Option<i8>) -> Option<Cycles> {
        let si = self.trace_cycles(level, pol)?;
        let n = self.sections.get(si).filter(|s| s.joins())?.n_scans;
        Some((self.survey_places(pol)?, n))
    }

    /// What scans a trace of the level adds up (`joined_scans`); empty when it adds none.
    pub fn trace_adds(&mut self, level: u8, pol: Option<i8>) -> String {
        if self.trace_joins(level, pol).is_none() {
            return String::new();
        }
        joined_scans(self.survey_scans(pol).map(|s| s.filter.as_str()))
    }

    fn joined(&mut self, own: usize, pol: Option<i8>) -> Option<usize> {
        let whole = self.sections.get(own)?;
        let all: Vec<&Scan> = self.survey_scans(pol).collect();
        let place = |k: usize| whole.view.as_deref().map_or(k as u32, |v| v[k]);
        if all.len() != whole.stored() {
            return None;
        }
        let kept: Vec<(&str, i8)> = (all.iter().enumerate())
            .filter(|(k, _)| place(*k) != OUT)
            .map(|(_, s)| (s.filter.as_str(), s.polarity))
            .collect();
        let (of, n) = cycles(&kept);
        if n == kept.len() {
            return None;
        }
        let view = (0..all.len())
            .map(|k| of.get(place(k) as usize).copied().unwrap_or(OUT))
            .collect();
        Some(self.push_view(own, n, view, true))
    }

    /// For each scan of `own_of(1, pol)` its place in `survey_of(pol)`, for a scan left out there that of the one before it; `None` when they are the same.
    pub fn survey_places(&mut self, pol: Option<i8>) -> Option<Vec<u32>> {
        let (own, to) = (self.own_of(1, pol)?, self.survey_of(pol)?);
        if own == to {
            return None;
        }
        let view: Arc<Vec<u32>> = self.sections[to].view.clone()?;
        let mine = self.sections[own].view.clone();
        let mut last = 0;
        let places = (view.iter().enumerate())
            .filter(|(k, _)| mine.as_deref().is_none_or(|v| v[*k] != OUT))
            .map(|(_, &at)| {
                if at != OUT {
                    last = at;
                }
                last
            });
        Some(places.collect())
    }
}

impl ScanArrays {
    /// The arrays of the file with the scans of each cycle as one: the mean time, the first scan, the signal of all and the highest base peak.
    pub(crate) fn by_cycle(self, view: &[u32], n: usize) -> ScanArrays {
        let mut out = ScanArrays {
            rt: vec![0.0; n],
            scan_ids: vec![-1; n],
            sumint: vec![0.0; n],
            bp_mz: vec![0.0; n],
            bp_inten: vec![f64::NEG_INFINITY; n],
        };
        let mut size = vec![0u32; n];
        for (k, &g) in view.iter().enumerate().filter(|x| *x.1 != OUT) {
            let g = g as usize;
            size[g] += 1;
            out.rt[g] += self.rt[k];
            out.sumint[g] += self.sumint[k];
            if size[g] == 1 {
                out.scan_ids[g] = self.scan_ids[k];
            }
            if size[g] == 1 || self.bp_inten[k] > out.bp_inten[g] {
                (out.bp_mz[g], out.bp_inten[g]) = (self.bp_mz[k], self.bp_inten[k]);
            }
        }
        for (t, &m) in out.rt.iter_mut().zip(&size) {
            *t /= f64::from(m.max(1));
        }
        out
    }
}

/// One peak for each ion of a spectrum that joins the scans of a cycle: neighbours within `SAME_PPM` become their sum at the mean m/z weighted by intensity.
/// `mz` ascending.
pub fn merge_close(mz: &mut Vec<f64>, it: &mut Vec<f64>) {
    let mut n = 0;
    for k in 0..mz.len().min(it.len()) {
        let (m, y) = (mz[k], it[k]);
        if n > 0 && m - mz[n - 1] <= m * SAME_PPM * 1e-6 {
            let sum = it[n - 1] + y;
            if sum > 0.0 {
                mz[n - 1] = (mz[n - 1] * it[n - 1] + m * y) / sum;
            }
            it[n - 1] = sum;
        } else {
            (mz[n], it[n]) = (m, y);
            n += 1;
        }
    }
    mz.truncate(n);
    it.truncate(n);
}

#[cfg(test)]
#[path = "idxcycle_tests.rs"]
mod tests;
