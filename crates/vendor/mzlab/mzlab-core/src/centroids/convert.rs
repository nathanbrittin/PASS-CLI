//! A profile mzML already in the browser -> a copy with one point per peak (`MS:1000035`): the original is read twice (parameters first, then the spectra one at a time) and never held.
//! Spectra that are already centroids and every chromatogram are copied as they are; every scan keeps what its header says (charge, window, activation, energy, ...).

use std::io::{Read, Write};

use super::head::{head_text, header_of};
use super::{centroids, estimate_run, Buf, Estimate, Params, MERGED, SATURATED};
use crate::error::Result;
use crate::mzml::{self, Item};
use crate::mzmlsrm::ChromTerms;
use crate::mzmlwrite::{Header, MzmlWriter, Options, SpectrumExtra};
use crate::scantable::Sharp;

/// The f32 copy of a value written as f64 (`Spectrum::intensity` next to `wide`).
#[allow(clippy::cast_possible_truncation)]
fn narrow(x: f64) -> f32 {
    x as f32
}

/// Kept for the estimate: at most 128 profile scans, spread over the run (the list is halved whenever it is full, so it holds every 2^k-th scan).
struct Sample {
    scans: Vec<(Vec<f64>, Vec<f64>)>,
    every: usize,
    seen: usize,
    sharp: Sharp,
}

impl Sample {
    fn push(&mut self, s: &mzml::Spectrum) {
        if self.seen.is_multiple_of(self.every) && !s.mz.is_empty() {
            self.sharp.add(s);
            self.scans.push((
                s.mz.clone(),
                (0..s.mz.len()).map(|i| s.intensity_f64(i)).collect(),
            ));
            if self.scans.len() >= 128 {
                self.scans = self.scans.drain(..).step_by(2).collect();
                self.every *= 2;
            }
        }
        self.seen += 1;
    }
}

/// The estimate of the centroids from the profile scans of a stream with the header `h` (`None`: there is no profile scan) and the number of spectra.
fn params_of<R: Read>(reader: R, h: &Header) -> Result<(Option<Estimate>, usize)> {
    let mut sample = Sample {
        scans: Vec::new(),
        every: 1,
        seen: 0,
        sharp: Sharp::default(),
    };
    let mut count = 0;
    mzml::parse(reader, |item| {
        if let Item::Spectrum(s) = item {
            count += 1;
            if s.profile {
                sample.push(&s);
            }
        }
    })?;
    if sample.scans.is_empty() {
        return Ok((None, count));
    }
    let n = sample.scans.len().min(64);
    let refs: Vec<(&[f64], &[f64])> = (0..n)
        .map(|i| &sample.scans[i * sample.scans.len() / n])
        .map(|(a, b)| (a.as_slice(), b.as_slice()))
        .collect();
    Ok((
        Some(estimate_run(&refs, || Ok(sample.sharp.high(h)))?),
        count,
    ))
}

/// Values that replace what the estimate finds from the file; `None` keeps the estimate (the `spectra.centroid` step of the Flow).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Over {
    /// FWHM of a peak, Da.
    pub fwhm: Option<f64>,
    /// Threshold in sigma.
    pub threshold: Option<f64>,
}

impl Over {
    /// Writes the given values into the estimated parameters `p`.
    pub fn apply(&self, p: &mut Params) {
        if let Some(w) = self.fwhm {
            // a width given in the plan holds for every m/z
            p.w = w;
            p.wm = None;
        }
        p.k = self.threshold.unwrap_or(p.k);
    }
}

/// Writes `name` as a centroid mzML. `open()` gives the file from its start (called three times: the header, parameters and count, the spectra); `progress(done, total)` after every few spectra, `total` = spectra of the file.
/// Returns false when the file has no profile spectrum (nothing was written).
pub fn mzml_to_centroids<R: Read, W: Write>(
    open: impl FnMut() -> Result<R>,
    out: W,
    name: &str,
    progress: &mut dyn FnMut(usize, usize),
) -> Result<bool> {
    Ok(mzml_to_centroids_with(open, out, name, Over::default(), progress)?.is_some())
}

/// `mzml_to_centroids` with `over` applied to the estimated parameters; returns the estimate with the parameters used (`peaks` 0: the width is the
/// fallback, not measured), `None` when the file has no profile spectrum.
pub fn mzml_to_centroids_with<R: Read, W: Write>(
    mut open: impl FnMut() -> Result<R>,
    out: W,
    name: &str,
    over: Over,
    progress: &mut dyn FnMut(usize, usize),
) -> Result<Option<Estimate>> {
    let original = header_of(&head_text(open()?)?, name);
    let (e, count) = params_of(open()?, &original.header)?;
    let Some(mut e) = e else {
        return Ok(None);
    };
    over.apply(&mut e.params);
    let p = &e.params;
    let mut flagged = (0, 0);
    // indexed, like every converted file: offsets of each spectrum and chromatogram and the SHA-1 of the file
    let mut w = MzmlWriter::indicizzato(out, &original.header, Options::default())?;
    let mut buf = Buf::default();
    let mut chroms = Vec::new();
    let mut terms = ChromTerms::default();
    let mut done = 0;
    let mut failed = None;
    progress(0, count);
    if count > 0 {
        w.open_spectra(count)?;
    }
    let mut extras = Vec::new();
    let mut said = SpectrumExtra::default();
    mzml::parse_whole(open()?, |item| {
        if failed.is_some() {
            return;
        }
        match item {
            Item::Spectrum(mut s) => {
                let was_profile = s.profile;
                if was_profile {
                    reduce(&mut s, p, &mut buf, &mut flagged);
                }
                // the extra arrays follow their peaks: a reduced spectrum has other peaks, so they are left out then
                let arrays = std::mem::take(&mut extras);
                let extra = SpectrumExtra {
                    arrays: if was_profile { Vec::new() } else { arrays },
                    ..std::mem::take(&mut said)
                };
                if let Err(e) = w.spectrum_with(&s, &extra) {
                    failed = Some(e);
                }
                done += 1;
                if done % 32 == 0 {
                    progress(done, count);
                }
            }
            Item::Terms(t) => terms = t,
            Item::Chromatogram(c) => chroms.push((c, std::mem::take(&mut terms))),
            Item::Extra(e) => extras.push(e),
            Item::Header(h) => {
                said = h.extra;
                said.ic = original.config(h.ic.as_deref());
            }
            Item::Analyzer(_) | Item::Mobility(_) | Item::Damaged { .. } | Item::Rewidth => {}
        }
    })?;
    if let Some(e) = failed {
        return Err(e);
    }
    progress(count, count);
    if count > 0 {
        w.close_spectra()?;
    }
    w.chromatogram_list(&chroms)?;
    w.finish()?;
    Ok(Some(Estimate {
        merged: flagged.0,
        saturated: flagged.1,
        ..e
    }))
}

/// Profile scan `s` as its centroids, adding to `flagged` its centroids flagged (merged, saturated).
pub(super) fn reduce(
    s: &mut mzml::Spectrum,
    p: &super::Params,
    buf: &mut Buf,
    flagged: &mut (usize, usize),
) {
    let y: Vec<f64> = (0..s.mz.len()).map(|i| s.intensity_f64(i)).collect();
    let c = centroids(&s.mz, &y, p, buf);
    flagged.0 += c.iter().filter(|c| c.flags & MERGED != 0).count();
    flagged.1 += c.iter().filter(|c| c.flags & SATURATED != 0).count();
    s.mz = c.iter().map(|c| c.mz).collect();
    let v: Vec<f64> = c.iter().map(|c| c.value).collect();
    s.intensity = v.iter().map(|&x| narrow(x)).collect();
    s.wide = Some(v);
    s.profile = false;
}
