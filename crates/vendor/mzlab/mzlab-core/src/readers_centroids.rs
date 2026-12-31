//! A reader whose profile scans are reduced to one point per peak (`centroidi`, MS:1000035), as the conversion of a SCIEX `.wiff` with `centroid`
//! does (`wiff::Wiff::to_mzml_progress`): the parameters of each sample come from at most 64 equally spaced scans of its index (`centroids::estimate`).
//! Everything else is the reader's.

use crate::centroids::{self, Buf, Estimate, Note, Over, Params};
use crate::error::{Error, Result};
use crate::mzml::{Chromatogram, Spectrum};
use crate::mzmlwrite::{Header, SpectrumExtra};
use crate::readers::{damages_one, ChromatogramEntry, Field, Format, Reader, Sample, ScanEntry};
use crate::scantable::Sharp;

#[cfg(not(target_os = "unknown"))]
mod shared;
#[cfg(not(target_os = "unknown"))]
pub use shared::Shared;

pub struct Centroidato {
    l: Box<dyn Reader>,
    params: Vec<Option<Estimate>>,
    /// Values given in place of the estimate.
    over: Over,
    /// Per sample the scans whose flagged centroids were counted: one read again, or looked at before the others, is counted once.
    counted: Vec<Vec<bool>>,
    buf: Buf,
    /// The scan last given by `grezza`, kept for the `scansione` that asks for the same one (the two versions of an index from one decoding).
    last: Option<(usize, usize, Spectrum)>,
    /// Per sample, whether its profile scans are too many for an index (`readers_heavy`), asked once; `None`: every sample is reduced.
    heavy: Option<Vec<Option<bool>>>,
    /// What the readers of the other threads of a build know too (`Reader::share`).
    #[cfg(not(target_os = "unknown"))]
    shared: Option<std::sync::Arc<Shared>>,
}

impl Centroidato {
    pub fn nuovo(l: Box<dyn Reader>) -> Centroidato {
        let n = l.samples().len();
        Centroidato {
            l,
            params: vec![None; n],
            over: Over::default(),
            counted: vec![Vec::new(); n],
            buf: Buf::default(),
            last: None,
            heavy: None,
            #[cfg(not(target_os = "unknown"))]
            shared: None,
        }
    }

    /// A reader that reduces only the samples whose profile would make too large an index (`readers_heavy::fitted`).
    pub(crate) fn only_heavy(l: Box<dyn Reader>) -> Centroidato {
        let heavy = Some(vec![None; l.samples().len()]);
        Centroidato {
            heavy,
            ..Centroidato::with(l, crate::readers_heavy::picking())
        }
    }

    /// Are the profile scans of sample `c` reduced?
    fn takes(&mut self, c: usize) -> Result<bool> {
        let Some(v) = &mut self.heavy else {
            return Ok(true);
        };
        match v.get(c) {
            Some(Some(known)) => Ok(*known),
            Some(None) => {
                let l = &mut *self.l;
                let mut look = || crate::readers_heavy::too_heavy(l, c);
                #[cfg(not(target_os = "unknown"))]
                let heavy = match &self.shared {
                    Some(s) => s.heavy(c, look)?,
                    None => look()?,
                };
                #[cfg(target_os = "unknown")]
                let heavy = look()?;
                v[c] = Some(heavy);
                Ok(heavy)
            }
            None => Ok(false),
        }
    }

    /// `nuovo` with the values of `over` in place of what the estimate finds.
    pub fn with(l: Box<dyn Reader>, over: Over) -> Centroidato {
        Centroidato {
            over,
            ..Centroidato::nuovo(l)
        }
    }

    /// Does one of at most 64 equally spaced scans of sample `c` come as profile from the reader? The centroids of the maker are not profile, also when the
    /// file keeps the profile points beside them.
    pub fn has_profile(&mut self, c: usize) -> Result<bool> {
        let len = self.l.index_without_tic(c)?.len();
        let n = len.min(64);
        for i in 0..n {
            match self.l.scan(c, i * len / n) {
                Ok(s) if s.profile => return Ok(true),
                Err(e) if !damages_one(&e) => return Err(e),
                _ => {}
            }
        }
        Ok(false)
    }

    /// The parameters the scans of sample `c` read so far were reduced with and their flagged centroids; `None` when none was profile.
    pub fn used(&self, c: usize) -> Option<&Estimate> {
        self.params.get(c)?.as_ref()
    }

    /// The reader underneath: the one of the version with the scans as the file has them (profile stays profile).
    pub fn simple(&mut self) -> &mut dyn Reader {
        &mut *self.l
    }

    /// Scan `k` of sample `c` as the reader gives it, decoded now and kept: the next `scansione(c, k)` centroids this one instead of decoding it again.
    pub fn grezza(&mut self, c: usize, k: usize) -> Result<Spectrum> {
        let s = self.l.scan(c, k)?;
        self.last = Some((c, k, s.clone()));
        Ok(s)
    }

    fn params(&mut self, c: usize) -> Result<Params> {
        if let Some(Some(p)) = self.params.get(c) {
            return Ok(p.params.clone());
        }
        let (l, over) = (&mut *self.l, &self.over);
        let mut make = || {
            let mut e = stima(l, c)?;
            over.apply(&mut e.params);
            Ok(e)
        };
        #[cfg(not(target_os = "unknown"))]
        let e = match &self.shared {
            Some(s) => s.params(c, make)?,
            None => make()?,
        };
        #[cfg(target_os = "unknown")]
        let e: Estimate = make()?;
        let p = e.params.clone();
        if let Some(slot) = self.params.get_mut(c) {
            *slot = Some(e);
        }
        Ok(p)
    }

    /// Adds the flagged centroids of scan `k`, once.
    fn count(&mut self, c: usize, k: usize, (merged, saturated): (usize, usize)) {
        if let (Some(done), Some(Some(e))) = (self.counted.get_mut(c), self.params.get_mut(c)) {
            if done.len() <= k {
                done.resize(k + 1, false);
            }
            if std::mem::replace(&mut done[k], true) {
                return;
            }
            e.merged += merged;
            e.saturated += saturated;
        }
    }
}

#[derive(Default)]
struct Probe {
    scans: Vec<(Vec<f64>, Vec<f64>)>,
    sharp: Sharp,
    any_ok: bool,
    first_err: Option<Error>,
}

fn probe_scan(l: &mut dyn Reader, c: usize, k: usize, st: &mut Probe) -> Result<bool> {
    match crate::readers_mzml::profile_of(l, c, k) {
        Ok(Some(s)) => {
            st.any_ok = true;
            st.sharp.add(&s);
            let y = s
                .wide
                .unwrap_or_else(|| s.intensity.iter().map(|&v| f64::from(v)).collect());
            st.scans.push((s.mz, y));
            Ok(true)
        }
        Ok(None) => {
            st.any_ok = true;
            Ok(false)
        }
        Err(e) if damages_one(&e) => {
            st.first_err.get_or_insert(e);
            Ok(false)
        }
        Err(e) => Err(e),
    }
}

/// Profile peak-picking estimate for `c`, falling back across all scans if the spaced probe finds none; `None` when all readable scans lack profile.
pub(crate) fn stima_profile(l: &mut dyn Reader, c: usize) -> Result<Option<centroids::Estimate>> {
    let len = l.index_without_tic(c)?.len();
    if len == 0 {
        return Ok(None);
    }
    let n = len.min(64);
    let mut st = Probe::default();
    for i in 0..n {
        let _ = probe_scan(l, c, i * len / n, &mut st)?;
    }
    if st.scans.is_empty() && len > n {
        let mut p = 0usize;
        for k in 0..len {
            while p < n && p * len / n < k {
                p += 1;
            }
            if p < n && p * len / n == k {
                continue;
            }
            if probe_scan(l, c, k, &mut st)? {
                break;
            }
        }
    }
    if st.scans.is_empty() {
        if !st.any_ok
            && let Some(e) = st.first_err
        {
            return Err(e);
        }
        return Ok(None);
    }
    let refs: Vec<(&[f64], &[f64])> = st
        .scans
        .iter()
        .map(|(a, b)| (a.as_slice(), b.as_slice()))
        .collect();
    let high = || Ok(st.sharp.high(&crate::readers_mzml::table_header(l, c)?));
    centroids::estimate_run(&refs, high).map(Some)
}

/// What a profile mzML of sample `c` holds: `None` when no scan has profile points; else whether a scan among 64 equally spaced ones has centroids only. The
/// other scans are looked at only while no profile is found. A scan that does not decode says nothing.
pub(crate) fn profile_kinds(l: &mut dyn Reader, c: usize) -> Result<Option<bool>> {
    let len = l.index_without_tic(c)?.len();
    if len == 0 {
        return Ok(Some(false));
    }
    let n = len.min(64);
    let (mut profile, mut centroid, mut err) = (false, false, None);
    let spaced = (0..n).map(|i| (true, i * len / n));
    for (probe, k) in spaced.chain((0..len).map(|k| (false, k))) {
        if profile && (centroid || !probe) {
            break;
        }
        match crate::readers_mzml::profile_of(l, c, k) {
            Ok(Some(_)) => profile = true,
            Ok(None) => centroid = true,
            Err(e) => err = err.or(Some(e)),
        }
    }
    match err {
        Some(e) if !profile && !centroid => Err(e),
        _ => Ok(profile.then_some(centroid)),
    }
}

/// The estimate of the peak picking of sample `c` on at most 64 equally spaced profile scans of its index (`peaks` 0: the width is the fallback).
pub(crate) fn stima(l: &mut dyn Reader, c: usize) -> Result<centroids::Estimate> {
    Ok(stima_profile(l, c)?.unwrap_or_else(|| centroids::estimate(&[], 0.7)))
}

/// `s` as centroids when it is a profile scan, with the parameters `p`; a scan already centroided stays as it is. Gives its centroids flagged
/// (merged, saturated).
pub(crate) fn picchi(s: &mut Spectrum, p: &Params, buf: &mut Buf) -> (usize, usize) {
    if !s.profile {
        return (0, 0);
    }
    let y = s
        .wide
        .take()
        .unwrap_or_else(|| s.intensity.iter().map(|&v| f64::from(v)).collect());
    let cs = centroids::centroids(&s.mz, &y, p, buf);
    let flagged = |f: u8| cs.iter().filter(|c| c.flags & f != 0).count();
    let counts = (flagged(centroids::MERGED), flagged(centroids::SATURATED));
    s.mz = cs.iter().map(|c| c.mz).collect();
    let v: Vec<f64> = cs.iter().map(|c| c.value).collect();
    s.intensity = v.iter().map(|&x| narrow(x)).collect();
    s.wide = Some(v);
    s.profile = false;
    counts
}

/// The intensity kept in 32 bits, as the mzML of the conversion writes it.
#[allow(clippy::cast_possible_truncation)]
fn narrow(x: f64) -> f32 {
    x as f32
}

impl Reader for Centroidato {
    fn worker_cache_bytes(&self) -> usize {
        self.l.worker_cache_bytes()
    }
    fn leave_lock_mass(&mut self, c: usize) -> Result<bool> {
        self.last = None;
        self.l.leave_lock_mass(c)
    }
    fn leave_profiles(&mut self) -> usize {
        // the scans have other numbers from here on
        self.last = None;
        self.counted.fill(Vec::new());
        self.l.leave_profiles()
    }
    fn format(&self) -> Format {
        self.l.format()
    }
    fn samples(&self) -> &[Sample] {
        self.l.samples()
    }
    fn index(&mut self, c: usize) -> Result<&[ScanEntry]> {
        self.l.index(c)
    }
    fn index_without_tic(&mut self, c: usize) -> Result<&[ScanEntry]> {
        self.l.index_without_tic(c)
    }
    // the scans change: what was worked out on the old ones goes
    fn join_moving_windows(&mut self, c: usize) -> Result<Option<(usize, usize)>> {
        let joined = self.l.join_moving_windows(c)?;
        if joined.is_some() {
            self.params[c] = None;
            self.counted[c].clear();
            self.last = None;
        }
        Ok(joined)
    }
    #[cfg(not(target_os = "unknown"))]
    fn share(&mut self, with: &std::sync::Arc<Shared>) {
        self.shared = Some(with.clone());
    }
    // An uncentroided worker result must never pass: without a `Shared` a reduced sample is the caller's.
    fn worker_scan(&mut self, c: usize, k: usize, input_limit: usize) -> Option<Spectrum> {
        match self.takes(c) {
            Ok(false) => self.l.worker_scan(c, k, input_limit),
            #[cfg(not(target_os = "unknown"))]
            Ok(true) => self.reduced_scan(c, k, input_limit),
            _ => None,
        }
    }
    fn scan(&mut self, c: usize, k: usize) -> Result<Spectrum> {
        let mut s = match self.last.take() {
            Some((cc, kk, s)) if cc == c && kk == k => s,
            _ => self.l.scan(c, k)?,
        };
        if s.profile && self.takes(c)? {
            let p = self.params(c)?;
            let flagged = picchi(&mut s, &p, &mut self.buf);
            self.count(c, k, flagged);
        }
        Ok(s)
    }
    fn scan_data(&mut self, c: usize, k: usize) -> Result<Spectrum> {
        if self.takes(c)? {
            self.scan(c, k)
        } else {
            self.l.scan_data(c, k)
        }
    }
    fn scan_header(&mut self, c: usize, k: usize) -> Result<Vec<Field>> {
        self.l.scan_header(c, k)
    }
    fn chromatograms(&mut self, c: usize) -> Result<Vec<ChromatogramEntry>> {
        self.l.chromatograms(c)
    }
    fn centroids_note(&self, c: usize) -> Option<String> {
        let given = self.over.fwhm.is_some();
        self.used(c).map(|e| Note::of(e, given).json())
    }
    fn missing(&mut self, c: usize) -> usize {
        self.l.missing(c)
    }
    fn refused(&mut self, c: usize) -> Option<crate::Error> {
        self.l.refused(c)
    }
    fn losses(&mut self, c: usize) -> Result<crate::readers::Losses> {
        let reduced = self.heavy.is_some() && self.used(c).is_some();
        Ok(self.l.losses(c)?.with_reduced(reduced))
    }
    fn chromatogram(&mut self, c: usize, id: &str) -> Result<Chromatogram> {
        self.l.chromatogram(c, id)
    }
    fn method(&mut self, c: usize) -> Result<String> {
        self.l.method(c)
    }
    /// The header of the reader, marked as centroided (the step of the processing the mzML names).
    fn mzml_header(&mut self, c: usize) -> Result<Option<Header>> {
        let centroided = self.takes(c)?;
        let h = self.l.mzml_header(c)?;
        Ok(h.map(|h| Header {
            centroided: centroided || h.centroided,
            ..h
        }))
    }
    fn table_header(&mut self, c: usize) -> Result<Option<Header>> {
        let centroided = self.takes(c)?;
        let h = self.l.table_header(c)?;
        Ok(h.map(|h| Header {
            centroided: centroided || h.centroided,
            ..h
        }))
    }
    /// The vendor's own profile points are not reduced: the inner reader answers.
    fn scan_profile(&mut self, c: usize, k: usize) -> Result<Option<Spectrum>> {
        self.l.scan_profile(c, k)
    }
    fn dad_map(&mut self, c: usize) -> Result<Option<String>> {
        self.l.dad_map(c)
    }
    fn dad_spectrum(&mut self, c: usize, rt0: f64, rt1: f64) -> Result<Option<String>> {
        self.l.dad_spectrum(c, rt0, rt1)
    }
    fn dad_wavelength(&mut self, c: usize, nm0: f64, nm1: f64) -> Result<Option<String>> {
        self.l.dad_wavelength(c, nm0, nm1)
    }
    #[rustfmt::skip]    fn dad_propose(&mut self, c: usize, rt0: f64, rt1: f64) -> Result<Option<String>> { self.l.dad_propose(c, rt0, rt1) }
    #[cfg(any(not(target_family = "wasm"), feature = "uv-out", feature = "mappa-dad"))]
    fn dad_data(&mut self, c: usize) -> Result<Option<crate::wiff::dad::DadData>> {
        self.l.dad_data(c)
    }
    fn not_carried(&self) -> &'static [(&'static str, &'static str)] {
        self.l.not_carried()
    }
    #[rustfmt::skip]    fn unindexed(&self) -> (usize, usize) { self.l.unindexed() }
    #[cfg(not(target_os = "unknown"))]
    fn decoded_elsewhere(&mut self, c: usize, k: usize, s: &Spectrum) -> Result<()> {
        self.reduced_elsewhere(c, k, s)
    }
    #[rustfmt::skip]    fn listing(&mut self) -> crate::readers::Listing { self.l.listing() }
    #[cfg(feature = "sciex")]
    fn variant(&mut self, c: usize) -> bool {
        self.l.variant(c)
    }
    fn extra_mzml(&self, s: &Spectrum) -> SpectrumExtra {
        self.l.extra_mzml(s)
    }
    fn scan_extra(&mut self, c: usize, k: usize, s: &Spectrum) -> SpectrumExtra {
        self.l.scan_extra(c, k, s)
    }
    fn row_extra(&mut self, c: usize, k: usize, s: &Spectrum) -> SpectrumExtra {
        self.l.row_extra(c, k, s)
    }
}

/// `l` with its profile scans as centroids.
pub fn centroidato(l: Box<dyn Reader>) -> Box<dyn Reader> {
    Box::new(Centroidato::nuovo(l))
}

#[cfg(test)]
mod tests;
