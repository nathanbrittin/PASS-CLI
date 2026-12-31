//! The spectra of a folder: the index of the scans of the scanning functions in the order of time (`build_index`) and, once before the first read
//! through it, the check of their records (`ready`): a scan with a record no acquisition writes is left out, counted and named, the others are read.

use super::dat::{sum_a, whole, Encoding};
use super::drift::Drift;
use super::idx;
use super::inf::Mode;
use super::mrm::off_tic;
use super::reader::WatersReader;
use mzlab_core::error::Result;
use mzlab_core::readers::{Position, Reader, ScanEntry};
use mzlab_core::sortc::slice_by;

/// How far the ion counts of a scan of 6-byte records may lie from the TIC of the index, as a part of it: their rounding is below 1e-4.
const TIC_PART: f64 = 1e-3;

/// The experiment as MassLynx names it, after the function number in the filter (`scanname.rs` reads it); an unknown kind adds nothing.
fn mode_name(m: Mode) -> &'static str {
    match m {
        Mode::Ms => " MS",
        Mode::Parent => " MSe",
        Mode::Msms | Mode::Figlie => " MS/MS",
        _ => "",
    }
}

impl WatersReader {
    /// The spectra: every scan of a scanning function (the lock mass included, marked in its filter), in the order of time. One written with no points
    /// is an empty spectrum with its time and precursor, as msconvert writes it: without it the cycle would look shorter than it was.
    pub(super) fn build_index(&mut self) {
        let mut v: Vec<(f32, usize, usize)> = Vec::new();
        for (i, f) in self.funs.iter().enumerate() {
            if f.cod.is_none() || f.dat.is_none() {
                continue;
            }
            v.extend(
                f.righe
                    .iter()
                    .enumerate()
                    .filter(|(_, r)| r.acquired())
                    .map(|(k, r)| (r.rt, i, k)),
            );
        }
        slice_by(&mut v, |a, b| {
            a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)).then(a.2.cmp(&b.2))
        });
        for &(_, i, k) in &v {
            let f = &self.funs[i];
            let r = f.righe[k];
            let precursor = (f.livello == 2)
                .then(|| {
                    f.sts
                        .as_ref()
                        .and_then(|t| t.value("Set Mass", k))
                        .filter(|&m| m > 0.0)
                        .or(f.ext.set_mass)
                })
                .flatten();
            self.indice.push(ScanEntry {
                id: format!("function={} process=0 scan={}", f.f.indice, k + 1),
                rt: f64::from(r.rt),
                livello: f.livello,
                polarita: f.polarita,
                tic: f64::from(r.tic),
                base_peak: None,
                filtro: if f.f.riferimento() {
                    format!("function {} lock mass", f.f.indice)
                } else {
                    format!("function {}{}", f.f.indice, mode_name(f.ext.mode))
                },
                precursore: precursor,
                position: f.dat.map(|m| Position {
                    membro: u16::try_from(m).unwrap_or(0),
                    offset: r.offset,
                    length: u32::try_from(
                        u64::from(r.count) * f.cod.map_or(0, |c| c.width() as u64),
                    )
                    .unwrap_or(u32::MAX),
                }),
            });
            self.map.push((i, k));
        }
    }

    /// Every scan of the index read once, its records checked and, in the 6-byte ones, their sum against the TIC of the index: a damaged one leaves the index, is counted in `bad` (`warn.waters.damaged`) and
    /// named per function in a notice. Runs before the first read through the index, so the index, the counts and the reads agree.
    pub(super) fn ready(&mut self) -> Result<()> {
        if self.checked {
            return Ok(());
        }
        self.lock = super::lockmass::of(&mut self.c, &self.funs, &self.ext)?;
        if let super::lockmass::State::Left(why) = &self.lock {
            super::reader::note(&mut self.warnings, &self.c.name, why.clone());
        }
        let mut keep = Vec::with_capacity(self.map.len());
        // the damaged scans of each function, and of the scans of 6-byte records: function, place in `map`, sum of the counts
        let mut per = vec![0usize; self.funs.len()];
        let mut sums: Vec<(usize, usize, f64)> = Vec::new();
        for &(i, r) in &self.map {
            let f = &self.funs[i];
            let ok = match (f.cod, f.dat) {
                (Some(cod), Some(dat)) => {
                    match idx::extension(&f.righe, r, cod.width() as u64, f.dat_len) {
                        Ok((off, len)) => {
                            let b = self.c.read_from(dat, off, len)?;
                            let ok = whole(cod, &b);
                            if ok && cod == Encoding::A {
                                sums.push((i, keep.len(), sum_a(&b)));
                            }
                            ok
                        }
                        Err(_) => false,
                    }
                }
                _ => true,
            };
            per[i] += usize::from(!ok);
            keep.push(ok);
        }
        for (i, bad) in per.iter_mut().enumerate() {
            let of = || sums.iter().filter(|s| s.0 == i);
            let v: Vec<(f64, f32)> = of()
                .map(|s| (s.2, self.funs[i].righe[self.map[s.1].1].tic))
                .collect();
            for (s, _) in of().zip(off_tic(&v, TIC_PART)).filter(|x| x.1) {
                keep[s.1] = false;
                *bad += 1;
            }
        }
        let mut k = keep.iter();
        self.indice.retain(|_| *k.next().unwrap_or(&true));
        let mut k = keep.iter();
        self.map.retain(|_| *k.next().unwrap_or(&true));
        self.bad += per.iter().sum::<usize>();
        for (f, x) in self.funs.iter().zip(per).filter(|p| p.1 > 0) {
            let n = f.f.indice;
            let a = format!("{}: function {n}: {x} damaged scans left out", self.c.name);
            self.warnings.push(("meta.notDecoded".into(), a));
        }
        if let Some(s) = self.samples.first_mut() {
            s.scansioni = self.indice.len();
        }
        self.checked = true;
        self.drifts();
        Ok(())
    }

    /// Whether one of three scans of function `i`, the first, the middle one and the last with points, has its frame.
    fn fits(&mut self, i: usize) -> bool {
        let points = |m: &(usize, usize)| m.0 == i && self.funs[i].righe[m.1].count > 0;
        let v: Vec<usize> = (0..self.map.len())
            .filter(|&k| points(&self.map[k]))
            .collect();
        let some = [v.first(), v.get(v.len() / 2), v.last()];
        let some: Vec<usize> = some.into_iter().flatten().copied().collect();
        some.is_empty()
            || some.into_iter().any(|k| {
                self.scan(0, k).is_ok() && self.last.as_ref().is_some_and(|l| l.1.is_some())
            })
    }

    /// The drift times of the ion-mobility functions; a function without them, whole or in part, is named in a notice and read summed over them.
    fn drifts(&mut self) {
        let mut absent = false;
        let mut notes = Vec::new();
        for i in 0..self.funs.len() {
            let f = &self.funs[i];
            if f.ext.sonar || f.cod.is_none() || f.dat.is_none() {
                absent |= f.ext.mobilita && !f.ext.sonar;
                continue;
            }
            let step = super::drift::step(&self.funs, f, &self.ext);
            let n = f.f.indice;
            match Drift::of(&mut self.c, f, step) {
                Ok(Some(d)) => {
                    let mine = || self.map.iter().filter(|m| m.0 == i);
                    let lost = mine().filter(|m| !d.has(m.1)).count();
                    if lost > 0 {
                        let all = mine().count();
                        notes.push(format!(
                            "function {n}: drift times of {lost} of {all} scans"
                        ));
                    }
                    self.funs[i].drift = (lost < mine().count()).then_some(d);
                }
                Ok(None) => absent |= f.ext.mobilita,
                Err(why) => notes.push(format!("function {n}: drift times, {why}")),
            }
        }
        if absent {
            notes.push("ion mobility".into());
        }
        for i in 0..self.funs.len() {
            if self.funs[i].drift.is_some() && !self.fits(i) {
                self.funs[i].drift = None;
                let n = self.funs[i].f.indice;
                notes.push(format!(
                    "function {n}: drift times, other points than _FUNC{n:03}.DAT"
                ));
            }
        }
        self.last = None;
        if self.funs.iter().any(|f| f.drift.is_some()) {
            let cal = super::mobcal::of(&mut self.c).unwrap_or_else(|why| {
                notes.push(format!("CCS calibration, {why}"));
                None
            });
            let with = self.funs.iter_mut().filter_map(|f| f.drift.as_mut());
            with.for_each(|d| d.cal = cal);
        }
        let name = &self.c.name;
        let told = notes
            .into_iter()
            .map(|a| ("meta.notDecoded".into(), format!("{name}: {a}")));
        self.warnings.extend(told);
    }
}
