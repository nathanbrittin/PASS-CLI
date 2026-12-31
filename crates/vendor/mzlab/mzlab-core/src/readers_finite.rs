//! The guard every reader is opened through (`readers::open` of the engine, `open_bare` of mzlab-lettori, the single-sample `.wiff` opens of both
//! modules): a retention time, TIC, m/z, intensity or chromatogram point that is NaN or infinite is a damaged file
//! (`err.file.nonFinite`, `err.file.nonFiniteTrace`, with the scan or trace and what is wrong), never a number passed on to the index, the charts or the mzML. The exception is a row of the index whose RT or TIC alone is not finite while other rows are: it stays in place with no TIC, counts as a damaged scan and its scan is not read (`check_rows`). A finite but odd value (negative RT, RT out
//! of order) is the file's own and goes through. A scan whose data do not decode, or decode to an implausible array (`readers::plausible`), is noted
//! and counted in `losses` (`readers::Skips` leaves it out), and so is a chromatogram (`readers_mzml::chromatograms` leaves it out).
use crate::error::{Error, Result};
use crate::json::{self, Value};
use crate::mzml::{Chromatogram, Spectrum};
use crate::mzmlwrite::{Header, SpectrumExtra};
use crate::readers::{
    damages_one, ChromatogramEntry, Field, FileSet, Format, Limits, Losses, Reader, Sample,
    ScanEntry, SPECTRUM_DAMAGED,
};

pub struct Finished {
    inner: Box<dyn Reader>,
    /// The samples whose index has been checked (an index is read once and asked for many times).
    seen: Vec<bool>,
    /// (sample, scan) whose data did not decode (`readers::damages_one`): left out of a whole-sample read, counted in `losses`.
    damaged: Vec<(usize, usize)>,
    /// (sample, id) of the chromatograms whose data did not decode, counted in `losses` as well.
    bad_traces: Vec<(usize, String)>,
    /// The index of a sample with a row whose RT or TIC is NaN or infinite, as it is given on (the row left in place with a usable RT and a TIC of 0).
    fixed: Vec<Option<Vec<ScanEntry>>>,
    /// (sample, row, what, value) of those rows: the scan of such a row is not read (`err.file.nonFinite`), so it counts as damaged like any other.
    bad_rows: Vec<(usize, usize, &'static str, f64)>,
    /// The file that was copied in text mode and is read as its original (`meta.textCopy` in the warnings of the method document).
    pub text_copy: Option<String>,
    /// Bytes of the files the dataset was opened from (0: not said): the size in the listing of a reader that does not measure it itself.
    bytes: u64,
}

impl Finished {
    pub fn new(inner: Box<dyn Reader>) -> Self {
        Finished {
            inner,
            seen: Vec::new(),
            damaged: Vec::new(),
            bad_traces: Vec::new(),
            fixed: Vec::new(),
            bad_rows: Vec::new(),
            text_copy: None,
            bytes: 0,
        }
    }
    /// The method document `doc` with the note of a copy in text mode, when the file is one. The note is put in the text: `doc` is what a reader just wrote,
    /// one object without spaces whose only "warnings" is its own list.
    fn noted(&self, mut doc: String) -> String {
        let Some(file) = &self.text_copy else {
            return doc;
        };
        let mut note = json::Out::default();
        let of = [("key", "meta.textCopy"), ("place", file.as_str())];
        let of = of.map(|(k, v)| (k.to_string(), Value::Str(v.to_string())));
        json::write_value(&mut note, &Value::Obj(of.to_vec()));
        const LIST: &str = "\"warnings\":[";
        if let Some(at) = doc.find(LIST).map(|k| k + LIST.len()) {
            if !doc[at..].starts_with(']') {
                note.0.push(',');
            }
            doc.insert_str(at, &note.0);
        } else if doc.ends_with('}') {
            doc.insert_str(doc.len() - 1, &(",".to_string() + LIST + &note.0 + "]"));
        }
        doc
    }
    fn noted_header(&self, mut h: Option<Header>) -> Option<Header> {
        for p in h.iter_mut().flat_map(|h| &mut h.run_params) {
            if p.0 == crate::method::USERPARAM {
                p.1 = self.noted(std::mem::take(&mut p.1));
            }
        }
        h
    }
    pub fn of_size(self, bytes: u64) -> Self {
        Finished { bytes, ..self }
    }
    /// Checks the rows of the index of sample `c` (`full`: with the TIC). A row with a non-finite RT or TIC stays in place, with the RT of the row before
    /// (0 for the first) and no TIC, and counts as a damaged scan; the file is refused (`err.file.nonFinite`) only when no row is usable.
    fn check_rows(&mut self, c: usize, full: bool) -> Result<()> {
        if self.fixed.get(c).is_some_and(|f| f.is_some()) {
            return Ok(());
        }
        let rows = if full {
            self.inner.index(c)?
        } else {
            self.inner.index_without_tic(c)?
        };
        let odd = |v: &ScanEntry| {
            [("rt", v.rt), ("tic", v.tic)]
                .into_iter()
                .find(|x| !x.1.is_finite())
        };
        let bad: Vec<(usize, &'static str, f64)> = rows
            .iter()
            .enumerate()
            .filter_map(|(k, v)| odd(v).map(|(w, x)| (k, w, x)))
            .collect();
        let Some(&(first, what, x)) = bad.first() else {
            return Ok(());
        };
        if bad.len() == rows.len() {
            return Err(broken("scan", &rows[first].id, what, x));
        }
        let mut fixed = rows.to_vec();
        let mut last = 0.0;
        for v in &mut fixed {
            if !v.rt.is_finite() {
                v.rt = last;
            }
            if !v.tic.is_finite() {
                v.tic = 0.0;
            }
            last = v.rt;
        }
        for (k, w, x) in bad {
            self.bad_rows.push((c, k, w, x));
            if !self.damaged.contains(&(c, k)) {
                self.damaged.push((c, k));
            }
        }
        self.fixed.resize(self.fixed.len().max(c + 1), None);
        self.fixed[c] = Some(fixed);
        Ok(())
    }
    /// The error of scan `k` of sample `c` when its row of the index is the damaged one (`check_rows`).
    fn row_error(&self, c: usize, k: usize) -> Option<crate::Error> {
        let &(_, _, what, x) = self.bad_rows.iter().find(|b| (b.0, b.1) == (c, k))?;
        Some(broken("scan", &(k + 1).to_string(), what, x))
    }
    /// mzML, mzXML and their kin: one m/z many times in a row is data there (an ion mobility frame holds an ion once for each mobility), not the junk
    /// it is in a vendor's packet.
    fn open_arrays(&self) -> bool {
        let id = self.inner.format().id();
        id.starts_with("mz") || id == "imzml"
    }
    /// Notes scan `k` of sample `c` when its read failed with `e` because its data do not decode (one copy: three readers call it).
    #[inline(never)]
    fn note(&mut self, (c, k): (usize, usize), e: Option<&crate::Error>) {
        if e.is_some_and(damages_one) && !self.damaged.contains(&(c, k)) {
            self.damaged.push((c, k));
        }
    }
}

/// A SCIEX pair opened for sample `c` only (`wiff::reader::open_only`), behind the guard: the index worker of the site's engine and of the readers
/// module open a `.wiff` this way, the registry (`readers::open`, `open_bare`) for every sample.
pub fn wiff_sample(fs: FileSet, limits: &Limits, c: usize) -> Result<Box<dyn Reader>> {
    #[cfg(feature = "wiff-reader")]
    {
        let l = crate::wiff::reader::open_only(fs, limits, Some(c))?;
        Ok(Box::new(Finished::new(l)))
    }
    #[cfg(not(feature = "wiff-reader"))]
    {
        let _ = (limits, c);
        Err(fs.not_accepted())
    }
}

fn broken(location: &str, who: &str, what: &str, v: f64) -> Error {
    let (key, param) = if location == "scan" {
        ("err.file.nonFinite", "scan")
    } else {
        ("err.file.nonFiniteTrace", "trace")
    };
    Error::new(key)
        .with(param, who)
        .with("what", what)
        .with("value", v)
}

/// The chromatogram `id` when all its points are finite.
fn finite(t: Chromatogram, id: &str) -> Result<Chromatogram> {
    for (what, v) in [("time", &t.time), ("intensity", &t.intensity)] {
        if let Some(v) = v.iter().find(|x| !x.is_finite()) {
            return Err(broken("trace", id, what, *v));
        }
    }
    Ok(t)
}

/// The checks of a scan, whose intensities stay 64-bit only when they need it (`Spectrum::narrow`).
/// `open`: a format whose arrays the file names and counts (`Finished::open_arrays`).
fn spectrum(s: Result<Spectrum>, k: usize, open: bool) -> Result<Spectrum> {
    let mut s = s?;
    let who = || {
        if s.id.is_empty() {
            (k + 1).to_string()
        } else {
            s.id.clone()
        }
    };
    if !s.rt.is_finite() {
        return Err(broken("scan", &who(), "rt", s.rt));
    }
    if let Some(v) = s.mz.iter().find(|x| !x.is_finite()) {
        return Err(broken("scan", &who(), "mz", *v));
    }
    if let Some(v) = s.intensity.iter().find(|x| !x.is_finite()) {
        return Err(broken("scan", &who(), "intensity", f64::from(*v)));
    }
    if let Some(v) = s.wide.iter().flatten().find(|x| !x.is_finite()) {
        return Err(broken("scan", &who(), "intensity", *v));
    }
    // junk bytes that decode to finite numbers no instrument writes: the scan is damaged (left out and counted), never data
    let check = crate::readers::plausible::implausible(&s);
    if let Some(check) = check.filter(|c| !(open && *c == "mz.repeat")) {
        return Err(Error::new("err.file.scanImplausible")
            .with("scan", who())
            .with("check", check));
    }
    s.narrow();
    Ok(s)
}

impl Reader for Finished {
    fn format(&self) -> Format {
        self.inner.format()
    }
    fn samples(&self) -> &[Sample] {
        self.inner.samples()
    }
    fn index(&mut self, c: usize) -> Result<&[ScanEntry]> {
        if !self.seen.get(c).copied().unwrap_or(false) {
            self.check_rows(c, true)?;
            if self.seen.len() <= c {
                self.seen.resize(c + 1, false);
            }
            self.seen[c] = true;
        }
        match self.fixed.get(c) {
            Some(Some(f)) => Ok(f),
            _ => self.inner.index(c),
        }
    }
    // the same check on the rows the reader gives; `visti` stays unset, the full rows of `indice` are checked when asked for
    fn index_without_tic(&mut self, c: usize) -> Result<&[ScanEntry]> {
        if !self.seen.get(c).copied().unwrap_or(false) {
            self.check_rows(c, false)?;
        }
        match self.fixed.get(c) {
            Some(Some(f)) => Ok(f),
            _ => self.inner.index_without_tic(c),
        }
    }
    // the rows change: the check of the old ones is worth nothing
    fn join_moving_windows(&mut self, c: usize) -> Result<Option<(usize, usize)>> {
        let joined = self.inner.join_moving_windows(c)?;
        if joined.is_some() {
            self.seen.clear();
            self.fixed.clear();
            self.bad_rows.clear();
            self.damaged.clear();
        }
        Ok(joined)
    }
    // the rows hold no m/z that was corrected but the base peak: they are checked again
    fn leave_lock_mass(&mut self, c: usize) -> Result<bool> {
        self.seen.clear();
        self.fixed.clear();
        self.inner.leave_lock_mass(c)
    }
    fn leave_profiles(&mut self) -> usize {
        self.seen.clear();
        self.fixed.clear();
        self.inner.leave_profiles()
    }
    fn worker_cache_bytes(&self) -> usize {
        self.inner.worker_cache_bytes()
    }
    fn worker_scan(&mut self, c: usize, k: usize, limit: usize) -> Option<Spectrum> {
        if self.row_error(c, k).is_some() {
            return None; // the caller's reader refuses it and counts it
        }
        let s = self.inner.worker_scan(c, k, limit)?;
        spectrum(Ok(s), k, self.open_arrays()).ok()
    }
    #[rustfmt::skip]    fn decoded_elsewhere(&mut self, c: usize, k: usize, s: &Spectrum) -> Result<()> { self.inner.decoded_elsewhere(c, k, s) }
    fn scan(&mut self, c: usize, k: usize) -> Result<Spectrum> {
        if let Some(e) = self.row_error(c, k) {
            return Err(e);
        }
        let s = spectrum(self.inner.scan(c, k), k, self.open_arrays());
        self.note((c, k), s.as_ref().err());
        s
    }
    fn scan_data(&mut self, c: usize, k: usize) -> Result<Spectrum> {
        if let Some(e) = self.row_error(c, k) {
            return Err(e);
        }
        let s = spectrum(self.inner.scan_data(c, k), k, self.open_arrays());
        self.note((c, k), s.as_ref().err());
        s
    }
    fn scan_profile(&mut self, c: usize, k: usize) -> Result<Option<Spectrum>> {
        if let Some(e) = self.row_error(c, k) {
            return Err(e);
        }
        let open = self.open_arrays();
        let s = self
            .inner
            .scan_profile(c, k)
            .and_then(|s| s.map(|s| spectrum(Ok(s), k, open)).transpose());
        self.note((c, k), s.as_ref().err());
        s
    }
    fn scan_header(&mut self, c: usize, k: usize) -> Result<Vec<Field>> {
        self.inner.scan_header(c, k)
    }
    fn chromatograms(&mut self, c: usize) -> Result<Vec<ChromatogramEntry>> {
        self.inner.chromatograms(c)
    }
    fn chromatogram(&mut self, c: usize, id: &str) -> Result<Chromatogram> {
        let t = self.inner.chromatogram(c, id).and_then(|t| finite(t, id));
        if t.as_ref().err().is_some_and(damages_one)
            && !self.bad_traces.iter().any(|b| b.0 == c && b.1 == id)
        {
            self.bad_traces.push((c, id.to_string()));
        }
        t
    }
    fn dad_map(&mut self, c: usize) -> Result<Option<String>> {
        self.inner.dad_map(c)
    }
    fn dad_spectrum(&mut self, c: usize, rt0: f64, rt1: f64) -> Result<Option<String>> {
        self.inner.dad_spectrum(c, rt0, rt1)
    }
    fn dad_wavelength(&mut self, c: usize, nm0: f64, nm1: f64) -> Result<Option<String>> {
        self.inner.dad_wavelength(c, nm0, nm1)
    }
    fn dad_propose(&mut self, c: usize, rt0: f64, rt1: f64) -> Result<Option<String>> {
        self.inner.dad_propose(c, rt0, rt1)
    }
    #[cfg(any(not(target_family = "wasm"), feature = "uv-out", feature = "mappa-dad"))]
    fn dad_data(&mut self, c: usize) -> Result<Option<crate::wiff::dad::DadData>> {
        self.inner.dad_data(c)
    }
    fn method(&mut self, c: usize) -> Result<String> {
        let doc = self.inner.method(c)?;
        Ok(self.noted(doc))
    }
    fn mzml_header(&mut self, c: usize) -> Result<Option<Header>> {
        let h = self.inner.mzml_header(c)?;
        Ok(self.noted_header(h))
    }
    fn table_header(&mut self, c: usize) -> Result<Option<Header>> {
        let h = self.inner.table_header(c)?;
        Ok(self.noted_header(h))
    }
    fn extra_mzml(&self, s: &Spectrum) -> SpectrumExtra {
        self.inner.extra_mzml(s)
    }
    fn scan_extra(&mut self, c: usize, k: usize, s: &Spectrum) -> SpectrumExtra {
        self.inner.scan_extra(c, k, s)
    }
    fn row_extra(&mut self, c: usize, k: usize, s: &Spectrum) -> SpectrumExtra {
        self.inner.row_extra(c, k, s)
    }
    fn not_carried(&self) -> &'static [(&'static str, &'static str)] {
        self.inner.not_carried()
    }
    #[rustfmt::skip]    fn unindexed(&self) -> (usize, usize) { self.inner.unindexed() }
    fn listing(&mut self) -> crate::readers::Listing {
        let mut l = self.inner.listing();
        if l.bytes == 0 {
            l.bytes = self.bytes;
        }
        l
    }
    fn missing(&mut self, c: usize) -> usize {
        self.inner.missing(c)
    }
    fn refused(&mut self, c: usize) -> Option<crate::Error> {
        self.inner.refused(c)
    }
    // the spectra left out because their data do not decode count as not read, the chromatograms as damaged; a cut file keeps its own cause
    fn losses(&mut self, c: usize) -> Result<Losses> {
        let mut l = self.inner.losses(c)?;
        let bad = self.damaged.iter().filter(|d| d.0 == c).count();
        if bad > 0 && !l.partial() {
            l.cause = SPECTRUM_DAMAGED;
        }
        l.read = l.read.saturating_sub(bad);
        let l = l.with_traces(self.bad_traces.iter().filter(|b| b.0 == c).count());
        Ok(l.with_text_copy(self.text_copy.is_some()))
    }
    #[cfg(feature = "sciex")]
    fn variant(&mut self, c: usize) -> bool {
        self.inner.variant(c)
    }
}

#[cfg(test)]
#[path = "readers_finite_tests.rs"]
mod tests;
