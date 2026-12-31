//! The one mzML writer on top of `Lettore`: any reader of the registry gives the same file layout (spectra, then chromatograms).
use std::io::Write;

#[cfg(not(target_family = "wasm"))]
use crate::centroids::{Buf, Params};
use crate::dad_delay::{self, Applied};
use crate::error::{Error, Result};
use crate::mzml::Spectrum;
use crate::mzmlwrite::{file_content, Header, MzmlWriter, Options, ProcStep};
use crate::readers::{damages_one, Reader, ScanEntry, Skips};
use crate::readers_centroids::profile_kinds;
#[cfg(not(target_family = "wasm"))]
use crate::readers_centroids::{picchi, stima_profile};
use crate::spectrum_type::{self, SpectrumType, TypeChoice};

/// The header when the reader gives none: the run is the sample, the program is mzLab.
fn simple(l: &dyn Reader, c: usize) -> Header {
    let name = l
        .samples()
        .get(c)
        .map(|s| s.name.clone())
        .unwrap_or_default();
    Header {
        run: name.clone(),
        sources: vec![name],
        software: ("mzLab".into(), env!("CARGO_PKG_VERSION").into()),
        ..Header::default()
    }
}

/// The header `write` writes for sample `c`.
pub(crate) fn file_header(l: &mut dyn Reader, c: usize) -> Result<Header> {
    Ok(match l.mzml_header(c)? {
        Some(h) => h,
        None => simple(l, c),
    })
}

/// `file_header` with the `fileContent` of a plain conversion: what is shown of a file that was not converted.
pub(crate) fn shown_header(l: &mut dyn Reader, c: usize) -> Result<Header> {
    let mut h = file_header(l, c)?;
    let plain = TypeChoice::keep(SpectrumType::Auto, spectrum_type::Basis::Reader);
    Conversion::default().content(l, c, plain, (false, false), &mut h)?;
    Ok(h)
}

/// The header the scan table reads (`Lettore::table_header`).
pub(crate) fn table_header(l: &mut dyn Reader, c: usize) -> Result<Header> {
    let mut h = match l.table_header(c)? {
        Some(h) => h,
        None => simple(l, c),
    };
    crate::scantable::reader_names_it(l, c, &mut h)?;
    Ok(h)
}

/// Which points of a scan the file gets.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Peaks {
    /// The scans as the reader gives them (the centroids of the maker where it has them).
    #[default]
    File,
    /// The profile points of the file (`Lettore::scan_profile`, else the scans of the reader that are profile); a scan without them stays as it is, a sample
    /// with none refuses (`err.conv.noProfile`).
    Profilo,
    /// Our own centroids (`lettori_centroidi`): the profile points of each scan (`Lettore::scan_profile`, else the scan when it is profile) are reduced
    /// to one point per peak with parameters estimated on the sample, a scan with no profile stays as it is; the file says so (`MS:1000035`, the
    /// parameters in a userParam of the run). A sample with no profile at all refuses (`err.conv.mzlabNoProfile`): the maker's centroids are never
    /// written as ours.
    Mzlab,
}

/// The parameters of our own centroids when at least one probed scan of sample `c` is profile; the header then says so (`MS:1000035`, the parameters in a userParam,
/// with `w_basis` = `measured` on N isolated peaks or `fallback`: a fallback width is never written as measured).
#[cfg(not(target_family = "wasm"))]
fn centroids_of(l: &mut dyn Reader, c: usize, h: &mut Header) -> Result<Option<Params>> {
    if l.index_without_tic(c)?.is_empty() {
        return Ok(None);
    }
    let Some(e) = stima_profile(l, c)? else {
        return Err(Error::new("err.conv.mzlabNoProfile"));
    };
    let p = e.params;
    let basis = if e.peaks > 0 {
        format!("measured on {} isolated peaks", e.peaks)
    } else {
        "fallback".to_string()
    };
    h.centroided = true;
    h.run_params.push((
        "mzLab centroids".into(),
        format!(
            "mode={:?}; unit={}; step={}; w={}; w_basis={basis}; k={}",
            p.mode, p.unit, p.step, p.w, p.k
        ),
    ));
    Ok(Some(p))
}

/// The profile points of scan `(c, k)`: those the reader keeps apart (`scan_profile`, the maker's centroids being the scan), else the scan when it is
/// profile; `None` when the file has only centroids for it.
pub(crate) fn profile_of(l: &mut dyn Reader, c: usize, k: usize) -> Result<Option<Spectrum>> {
    if let Some(s) = l.scan_profile(c, k)?.filter(|s| s.profile) {
        return Ok(Some(s));
    }
    Ok(Some(l.scan(c, k)?).filter(|s| s.profile))
}

/// The profile points of scan `(c, k)`, else the scan as it is, with its own type.
fn profile_or_scan(l: &mut dyn Reader, c: usize, k: usize) -> Result<Spectrum> {
    match l.scan_profile(c, k)?.filter(|s| s.profile) {
        Some(s) => Ok(s),
        None => l.scan(c, k),
    }
}

/// What the peak picking of our own centroids needs while the scans go by, and its centroids flagged (merged, saturated); nothing in the browser build,
/// which has none.
#[cfg(not(target_family = "wasm"))]
struct Pick(Option<Params>, Buf, (usize, usize));
#[cfg(target_family = "wasm")]
struct Pick;

/// The `Pick` of a conversion: the parameters only when `peaks` asks for our centroids and the sample is profile.
#[cfg(not(target_family = "wasm"))]
fn pick_di(peaks: Peaks, l: &mut dyn Reader, c: usize, h: &mut Header) -> Result<Pick> {
    let p = match peaks {
        Peaks::Mzlab => centroids_of(l, c, h)?,
        _ => None,
    };
    Ok(Pick(p, Buf::default(), (0, 0)))
}

#[cfg(not(target_family = "wasm"))]
fn flagged(pick: &Pick) -> (usize, usize) {
    pick.2
}

#[cfg(target_family = "wasm")]
fn flagged(_: &Pick) -> (usize, usize) {
    (0, 0)
}

#[cfg(target_family = "wasm")]
fn pick_di(_: Peaks, _: &mut dyn Reader, _: usize, _: &mut Header) -> Result<Pick> {
    Ok(Pick)
}

/// Scan `(c, k)` as `peaks` says; the browser build has no peak picking.
#[cfg(not(target_family = "wasm"))]
fn scansione_di(
    peaks: Peaks,
    l: &mut dyn Reader,
    (c, k): (usize, usize),
    pick: &mut Pick,
) -> Result<Spectrum> {
    match peaks {
        Peaks::File => l.scan(c, k),
        Peaks::Mzlab => {
            let mut s = match profile_of(l, c, k)? {
                Some(s) => s,
                None => l.scan(c, k)?,
            };
            if let Some(p) = &pick.0 {
                let (m, sat) = picchi(&mut s, p, &mut pick.1);
                pick.2 .0 += m;
                pick.2 .1 += sat;
            }
            Ok(s)
        }
        Peaks::Profilo => profile_or_scan(l, c, k),
    }
}

#[cfg(target_family = "wasm")]
fn scansione_di(
    peaks: Peaks,
    l: &mut dyn Reader,
    (c, k): (usize, usize),
    _: &mut Pick,
) -> Result<Spectrum> {
    match peaks {
        Peaks::Profilo => profile_or_scan(l, c, k),
        _ => l.scan(c, k),
    }
}

/// The optical matrix of sample `c` when `opz.dad` asks for it (in the browser only the readers modules with `uv-out` write it; the engine has none).
#[cfg(any(not(target_family = "wasm"), feature = "uv-out"))]
fn dad_di(opz: Options, l: &mut dyn Reader, c: usize) -> Result<Option<crate::wiff::dad::DadData>> {
    if opz.dad {
        l.dad_data(c)
    } else {
        Ok(None)
    }
}

#[cfg(all(target_family = "wasm", not(feature = "uv-out")))]
fn dad_di(_: Options, _: &mut dyn Reader, _: usize) -> Result<Option<crate::wiff::dad::DadData>> {
    Ok(None)
}

/// The rows of the optical matrix as `MS:1000804` spectra, after the scans.
#[cfg(any(not(target_family = "wasm"), feature = "uv-out"))]
fn uv_spettri<W: Write>(
    w: &mut MzmlWriter<W>,
    dad: Option<&crate::wiff::dad::DadData>,
    shift: f64,
) -> Result<()> {
    if let Some(d) = dad {
        for (i, &t) in d.time_min.iter().enumerate() {
            let t = if shift == 0.0 { t } else { t + shift };
            w.uv_spectrum(i, t, &d.wavelengths_nm, d.spectrum_at(i).unwrap_or(&[]))?;
        }
    }
    Ok(())
}

#[cfg(all(target_family = "wasm", not(feature = "uv-out")))]
fn uv_spettri<W: Write>(
    _: &mut MzmlWriter<W>,
    _: Option<&crate::wiff::dad::DadData>,
    _: f64,
) -> Result<()> {
    Ok(())
}

/// A conversion of one sample to mzML: the one entry of every route (`write*` are its short forms).
#[derive(Debug, Clone, Copy, Default)]
pub struct Conversion<'a> {
    pub peaks: Peaks,
    pub opz: Options,
    /// `Some`: the `indexedmzML` form with one `processingMethod` per step after the conversion.
    pub steps: Option<&'a [ProcStep]>,
    /// The spectrum-type term (MS:1000127 / MS:1000128): `auto` keeps the reader's flag unless the points are sparse counts (`spectrum_type.rs`).
    pub spectrum: SpectrumType,
    /// The decision already taken for the sample (`type_choice`), so a caller that logs it does not make it twice; `None`: taken in `write_counted`.
    pub decided: Option<TypeChoice>,
    /// The detector delay already decided for the sample (`delay_choice`); `None`: decided in `write_counted` from `opz.dad_delay`.
    pub delay: Option<Applied>,
}

impl Conversion<'_> {
    /// The decision of the spectrum-type term for sample `c`: the one `write_counted` takes (same inputs, same answer).
    pub fn type_choice(&self, l: &mut dyn Reader, c: usize) -> Result<TypeChoice> {
        spectrum_type::choose(self.spectrum, self.peaks, l, c)
    }

    /// The detector delay of sample `c` (`dad_delay::decide`): `None` when `opz.dad_delay` is off, so the file keeps its bytes. In the site only the
    /// modules with `dad-delay` (`sciex`, `thermo`) carry it: the others refuse a delay at their entry (`to_mzml_with`), and here
    /// answer none, so none of its code is in them.
    #[cfg(any(not(target_family = "wasm"), feature = "dad-delay"))]
    pub fn delay_choice(&self, l: &mut dyn Reader, c: usize) -> Result<Option<Applied>> {
        match self.delay {
            Some(a) => Ok(Some(a)),
            None => dad_delay::decide(self.opz.dad_delay, l, c),
        }
    }

    #[cfg(all(target_family = "wasm", not(feature = "dad-delay")))]
    pub fn delay_choice(&self, _: &mut dyn Reader, _: usize) -> Result<Option<Applied>> {
        Ok(None)
    }

    /// `fileContent` as this conversion writes sample `c` (`mzmlwrite::file_content`).
    fn content(
        &self,
        l: &mut dyn Reader,
        c: usize,
        choice: TypeChoice,
        (optical, mixed): (bool, bool),
        h: &mut Header,
    ) -> Result<()> {
        let traces = l.chromatograms(c)?;
        let scans = l.index_without_tic(c)?;
        // the levels of isolated counts are written as centroid whatever the reader said of the file
        let sparse = |v: &ScanEntry| !choice.keeps(true, v.livello);
        let file = self.peaks == Peaks::File && choice.force.is_none();
        let profile = choice.force.or(match self.peaks {
            Peaks::Profilo => Some(true),
            Peaks::Mzlab => Some(false),
            Peaks::File => scans.iter().all(sparse).then_some(false),
        });
        file_content(h, scans, profile, optical, &traces);
        let centroid = ("MS:1000127".to_string(), "centroid spectrum".to_string());
        let some = mixed && choice.force.is_none() || file && scans.iter().any(sparse);
        if some && !h.content.contains(&centroid) {
            h.content.push(centroid);
        }
        Ok(())
    }

    /// Writes sample `c` of `l` to `out`; `progress(done, total)` counts the spectra.
    pub fn write<W: Write>(
        &self,
        l: &mut dyn Reader,
        c: usize,
        out: W,
        progress: &mut dyn FnMut(usize, usize),
    ) -> Result<W> {
        self.write_counted(l, c, out, progress).map(|(w, _)| w)
    }

    /// `write` that also gives the centroids of our own peak picking flagged (merged, saturated): (0, 0) for any other `peaks`. The counts are not in
    /// the file, whose bytes are the same.
    pub fn write_counted<W: Write>(
        &self,
        l: &mut dyn Reader,
        c: usize,
        out: W,
        progress: &mut dyn FnMut(usize, usize),
    ) -> Result<(W, (usize, usize))> {
        if c >= l.samples().len() {
            return Err(Error::new("error.badIndex").with("c", c));
        }
        let mut h = file_header(l, c)?;
        // a reader that picks the peaks itself says so of its scans, not of the points of the file
        h.centroided &= self.peaks != Peaks::Profilo;
        // scans with centroids only among those of a profile mzML
        let mixed = self.peaks == Peaks::Profilo
            && profile_kinds(l, c)?.ok_or_else(|| Error::new("err.conv.noProfile"))?;
        let mut pick = pick_di(self.peaks, l, c, &mut h)?;
        let choice = match self.decided {
            Some(d) => d,
            None => self.type_choice(l, c)?,
        };
        if choice.recorded() {
            h.run_params
                .push(("mzLab spectrum type".into(), choice.text()));
        }
        h.run_params
            .push(("mzLab conversion/1".into(), crate::conv::resoconto(l, c)?));
        let delay = self.delay_choice(l, c)?;
        if let Some(a) = &delay {
            h.run_params.push(("mzLab dad delay".into(), a.json()));
        }
        let shift = Applied::shift(delay.as_ref());
        let dad = dad_di(self.opz, l, c)?;
        let uv = dad.as_ref().map_or(0, |d| d.points());
        self.content(l, c, choice, (uv > 0, mixed), &mut h)?;
        let mut w = match self.steps {
            Some(steps) => {
                h.steps = steps.to_vec();
                MzmlWriter::indicizzato(out, &h, self.opz)?
            }
            None => MzmlWriter::with_options(out, &h, self.opz)?,
        };
        let n = l.index_without_tic(c)?.len();
        if n + uv > 0 {
            w.open_spectra(n + uv)?;
        }
        progress(0, n);
        spettri(&mut w, l, (c, n), (self.peaks, &mut pick, choice), progress)?;
        progress(n, n);
        uv_spettri(&mut w, dad.as_ref(), shift)?;
        if n + uv > 0 {
            w.close_spectra()?;
        }
        chromatograms(l, c, &mut w, shift)?;
        Ok((w.finish()?, flagged(&pick)))
    }
}

/// The `n` scans of sample `c` into `w`: with `Opzioni::thread` above 1 the reading stays on this thread and the encoding goes to the pool of the writer
/// (`MzmlWriter::spettri`), otherwise one scan at a time. The file is the same; `progress` counts the scans read. A scan whose data do not decode is
/// written with no points (`readers::Skips`).
fn spettri<W: Write>(
    w: &mut MzmlWriter<W>,
    l: &mut dyn Reader,
    (c, n): (usize, usize),
    (peaks, pick, choice): (Peaks, &mut Pick, TypeChoice),
    progress: &mut dyn FnMut(usize, usize),
) -> Result<()> {
    #[cfg(not(target_family = "wasm"))]
    if w.thread() > 1 {
        let mut skips = Skips::default();
        w.spettri((0..n).map(|k| {
            let s = scansione_di(peaks, l, (c, k), pick);
            let mut s = skips.take(l, (c, k), s)?;
            choice.apply(&mut s);
            let extra = l.scan_extra(c, k, &s);
            if (k + 1) % 32 == 0 {
                progress(k + 1, n);
            }
            Ok((s, extra))
        }))?;
        return skips.end(n);
    }
    let mut skips = Skips::default();
    for k in 0..n {
        let s = scansione_di(peaks, l, (c, k), pick);
        let mut s = skips.take(l, (c, k), s)?;
        choice.apply(&mut s);
        let extra = l.scan_extra(c, k, &s);
        w.spectrum_with(&s, &extra)?;
        if (k + 1) % 32 == 0 {
            progress(k + 1, n);
        }
    }
    skips.end(n)
}

/// Writes sample `c` of `l` as mzML to `out`; `progress(done, total)` counts the spectra.
pub fn write<W: Write>(
    l: &mut dyn Reader,
    c: usize,
    out: W,
    progress: &mut dyn FnMut(usize, usize),
) -> Result<W> {
    Conversion::default().write(l, c, out, progress)
}

/// `write` with the zlib level and the numpress choice of `opz` (`mzmlwrite::Opzioni`).
pub fn write_with<W: Write>(
    l: &mut dyn Reader,
    c: usize,
    out: W,
    progress: &mut dyn FnMut(usize, usize),
    opz: Options,
) -> Result<W> {
    let conv = Conversion {
        opz,
        ..Conversion::default()
    };
    conv.write(l, c, out, progress)
}

/// The mzML of the `convert.mzml` step: `indexedmzML` (PSI-MS 4.2.6, offsets, SHA-1 checksum) with one `processingMethod` per entry of `steps`
/// after the conversion. The spectra and chromatograms are those of `write_con`.
pub fn write_indexed<W: Write>(
    l: &mut dyn Reader,
    c: usize,
    out: W,
    progress: &mut dyn FnMut(usize, usize),
    opz: Options,
    steps: &[ProcStep],
) -> Result<W> {
    let conv = Conversion {
        opz,
        steps: Some(steps),
        ..Conversion::default()
    };
    conv.write(l, c, out, progress)
}

/// The chromatograms of sample `c` that hold points, numbered again from 0 as `write` writes them. One whose data do not decode is left out
/// (`readers_finite` counts it); a sample with no spectrum and no other chromatogram is refused with its cause.
fn chromatograms<W: Write>(
    l: &mut dyn Reader,
    c: usize,
    w: &mut MzmlWriter<W>,
    shift: f64,
) -> Result<()> {
    let mut traces = Vec::new();
    let mut first = None;
    for v in l.chromatograms(c)? {
        let mut t = match l.chromatogram(c, &v.id) {
            Ok(t) => t,
            Err(e) if damages_one(&e) => {
                first.get_or_insert(e);
                continue;
            }
            Err(e) => return Err(e),
        };
        // the optical traces on the MS clock when a detector delay was asked for (0: untouched)
        if shift != 0.0 && v.tipo == crate::mzml::ChromKind::Pda {
            t.time.iter_mut().for_each(|x| *x += shift);
        }
        if !t.time.is_empty() {
            t.index = traces.len();
            traces.push((t, v.terms));
        }
    }
    if let Some(e) = first
        && traces.is_empty()
        && l.index_without_tic(c)?.is_empty()
    {
        return Err(e);
    }
    w.chromatogram_list(&traces)
}

/// The mzML of sample `c` without its spectra: the header and the chromatograms exactly as `write` writes them, then a comment that names the
/// polarities of the scans (what a whole mzML says of them where `mzmlhead::Mzml::header_polarity` looks). What the routes that read the header
/// and the chromatograms of a file (`mzmlhead::Mzml`) read for a vendor file; its scans come from the reader (`ReadAt::lettore`).
pub fn guscio(l: &mut dyn Reader, c: usize) -> Result<Vec<u8>> {
    if c >= l.samples().len() {
        return Err(Error::new("error.badIndex").with("c", c));
    }
    let mut w = MzmlWriter::new(Vec::new(), &shown_header(l, c)?)?;
    let n = l.index_without_tic(c)?.len();
    if n > 0 {
        w.open_spectra(n)?;
        w.close_spectra()?;
    }
    chromatograms(l, c, &mut w, 0.0)?;
    let (pos, neg) = l
        .index_without_tic(c)?
        .iter()
        .fold((false, false), |(p, q), v| {
            (p || v.polarita > 0, q || v.polarita < 0)
        });
    let mut doc = w.finish()?;
    let tail = b"</run>\n</mzML>\n".len();
    let end = doc.len().saturating_sub(tail);
    let mut note = String::new();
    if pos || neg {
        note += "<!-- scans:";
        if pos {
            note += " accession=\"MS:1000130\"";
        }
        if neg {
            note += " accession=\"MS:1000129\"";
        }
        note += " -->\n";
    }
    doc.splice(end..end, note.into_bytes());
    Ok(doc)
}
