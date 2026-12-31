//! An mzML whose arrays are MS-Numpress (msconvert `--numpressLinear/--numpressPic/--numpressSlof/--numpressAll`), as a `Lettore`. The engine of the page refuses it
//! (`err.file.numpress`); the module reads it and `readers_mzml::write` writes it again as a plain mzML (zlib) in OPFS (rule R, docs/agenti/readers-module.md).
//! The index comes from one pass over the offsets (`mzlab_core::scantable`, the headers only); `scansione(c, k)` reads the bytes of spectrum `k` and gives them to `mzml::parse`,
//! whose numpress decoding is on in this build (`mzlab_core::numpress`, feature `estesi`). Reference of the codecs: the MS-Numpress documentation; the code is written from it.

use std::cell::RefCell;

use mzlab_core::error::{Error, Result};
use mzlab_core::idxread::ReadAt;
use mzlab_core::method::{self, sha1_hex};
use mzlab_core::mzml::{self, ChromKind, Chromatogram, Extra, Item, Mobility, Spectrum};
use mzlab_core::mzmlhead::{Chrom, Mzml};
use mzlab_core::mzmlwrite::{Header, SpectrumExtra};
use mzlab_core::readers::{
    losses_if_cut, ChromatogramEntry, Field, FileSet, Format, Limits, Losses, Position, Reader,
    ReaderEntry, Sample, ScanEntry, CONTRATTO,
};
use mzlab_core::scantable::{self, Row};
use mzlab_core::source;
use mzlab_core::wiff::dad::DadData;

use super::cut_end::cut_mzml;
use super::mzml_extra::{by_id, extra_di, known_parents, param_list};
use super::mzml_header::header_from;
use super::np_rewrite::{self, root_tag};

#[path = "np_recognize.rs"]
mod np_recognize;
use np_recognize::recognize;
#[path = "srm_spectra.rs"]
mod srm_spectra;

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "mzml-numpress",
    contratto: CONTRATTO,
    estensioni: &[".mzml"],
    riconosci: recognize,
    open,
};

/// A spectrum with its extra arrays, whether it is damaged and its ion mobility.
type Parsed = (Option<Spectrum>, Vec<Extra>, bool, Option<Mobility>);

/// A borrowed `ReadAt` (`Mzml` owns its reader).
struct Loan<'a>(&'a mut dyn ReadAt);

impl ReadAt for Loan<'_> {
    fn read_at(&mut self, off: u64, buf: &mut [u8]) -> Result<()> {
        self.0.read_at(off, buf)
    }
}

pub struct NumpressReader {
    data: Box<dyn ReadAt>,
    dim: u64,
    name: String,
    limits: Limits,
    /// The file header up to `<run`: the terms of its param groups are replayed into each spectrum read alone.
    groups: String,
    campioni: Vec<Sample>,
    rows: Vec<Row>,
    /// Spectra the run header declares (0: not declared), to count those a truncated file lacks.
    declared: usize,
    /// Spectra whose header states a value that is no number, or no time where the others state one (`scantable::read_written`).
    damaged: usize,
    /// No spectrum states a retention time.
    untimed: bool,
    /// The file does not end with its closing tag: a TIC lost with the cut is built from the whole scans.
    cut: bool,
    indice: Vec<ScanEntry>,
    /// The positions of `indice` sorted by id, built at the first scan with a precursor.
    by_id: Option<Vec<u32>>,
    traces: Option<Vec<Chrom>>,
    /// SHA-1 of the file, read the first time the header of the mzML is asked for (`Some(None)`: it could not be read).
    sha1: Option<Option<String>>,
    /// The extra of the spectrum `scansione` read last (the writer asks for it right after).
    last: RefCell<Option<(usize, SpectrumExtra)>>,
    /// Where arrays that are not in the XML come from (mzMLb, imzML), put into each spectrum and chromatogram before it is read.
    external: Option<Box<dyn np_rewrite::Externals>>,
    /// Where the optical spectra of the file are (`mzml_uv`): they are no scans.
    pub(super) optical: Vec<(u64, u64)>,
    format: &'static str,
}

impl NumpressReader {
    fn one(&self, c: usize) -> Result<()> {
        (c == 0)
            .then_some(())
            .ok_or_else(|| Error::new("error.badIndex").with("c", c))
    }

    /// The bytes of spectrum `k`, with the terms of its param groups in place.
    fn byte(&mut self, k: usize) -> Result<Vec<u8>> {
        let r = self
            .rows
            .get(k)
            .ok_or_else(|| Error::new("error.badIndex").with("k", k))?;
        let (a, b) = (r.start, r.end);
        self.element(a, b)
    }

    /// The bytes `a..b` of the file, one spectrum, with the terms of its param groups and its external arrays in place.
    pub(super) fn element(&mut self, a: u64, b: u64) -> Result<Vec<u8>> {
        let raw = mzml::in_utf8(self.raw(a, b)?, self.groups.as_bytes());
        let xml = np_rewrite::expand(raw, &self.groups);
        self.filled(xml)
    }

    fn filled(&mut self, xml: Vec<u8>) -> Result<Vec<u8>> {
        match self.external.as_mut() {
            Some(e) => e.fill(xml),
            None => Ok(xml),
        }
    }

    fn raw(&mut self, start: u64, end: u64) -> Result<Vec<u8>> {
        let n = end.saturating_sub(start);
        if n > self.limits.byte {
            return Err(Error::fixed_limit("mzML spectrum", self.limits.byte));
        }
        let mut b = Vec::new();
        b.try_reserve_exact(n as usize)
            .map_err(|_| Error::memory_budget())?;
        b.resize(n as usize, 0);
        self.data.read_at(start, &mut b)?;
        Ok(b)
    }

    pub(super) fn chromatograms_of_the_file(&mut self) -> Result<&[Chrom]> {
        if self.traces.is_none() {
            let fine = self.rows.last().map_or(0, |r| r.end);
            let mut m = Mzml::new(Loan(&mut *self.data), self.dim);
            let mut all = m.chromatograms(fine)?;
            all.iter_mut().for_each(super::trace_id::spell);
            all.extend(self.uv_row(&all));
            self.traces = Some(all);
        }
        Ok(self.traces.as_deref().unwrap_or_default())
    }

    fn head_xml(&mut self) -> Result<String> {
        Mzml::new(Loan(&mut *self.data), self.dim).run_head(mzlab_core::method_fit::DOC_MAX as u64)
    }
}

fn field(name: &str, value: impl ToString, units: Option<&str>, cv: Option<&str>) -> Field {
    Field {
        name: name.into(),
        valore: value.to_string(),
        unita: units.map(str::to_string),
        cv: cv.map(str::to_string),
    }
}

impl NumpressReader {
    /// The chromatograms of the file with their kind and unit.
    fn trace_entries(&mut self) -> Result<Vec<ChromatogramEntry>> {
        let traces = self.chromatograms_of_the_file()?.to_vec();
        let mut out = Vec::new();
        if self.tic_from_the_index(&traces) {
            out.push(ChromatogramEntry {
                id: "TIC".into(),
                tipo: ChromKind::Tic,
                unita: UNITS_TIC.into(),
                terms: Default::default(),
            });
        }
        let mut m = Mzml::new(Loan(&mut *self.data), self.dim);
        for t in traces {
            let (unita, terms) = m.chromatogram_says(&t)?;
            out.push(ChromatogramEntry {
                tipo: source::kind(&t),
                unita,
                id: t.id,
                terms,
            });
        }
        Ok(out)
    }

    /// The chromatogram `id`, read from its bytes with the numpress arrays plain.
    pub(super) fn trace(&mut self, id: &str) -> Result<Chromatogram> {
        // one trace copied, not the list: the index and the conversion ask for each of them
        let listed = self.chromatograms_of_the_file()?;
        let Some(t) = listed.iter().find(|t| t.id == id).cloned() else {
            let traces = listed.to_vec();
            if id == "TIC" && self.tic_from_the_index(&traces) {
                return Ok(self.index_tic());
            }
            return Err(Error::new("err.channel.unknown").with("id", id));
        };
        // the bytes of the chromatogram with its numpress arrays plain, read as a file of its own
        if t.end <= t.start || t.end - t.start > self.limits.byte {
            return Err(Error::fixed_limit("mzML chromatogram", self.limits.byte));
        }
        let mut piece =
            vec![0u8; usize::try_from(t.end - t.start).map_err(|_| Error::memory_budget())?];
        self.data.read_at(t.start, &mut piece)?;
        let piece = np_rewrite::expand(mzml::in_utf8(piece, self.groups.as_bytes()), &self.groups);
        let piece = self.filled(piece)?;
        let simple = np_rewrite::rewrite(&piece, &self.limits)?.into_owned();
        let length = simple.len() as u64;
        let local = Chrom {
            start: 0,
            end: length,
            ..t.clone()
        };
        let mut m = Mzml::new(simple, length);
        let unit = m.chromatogram_unit(&local)?;
        let (time, intensity) = if self.sums_spectra(&t) {
            self.uv_total()?
        } else {
            m.chromatogram(&local)?
        };
        Ok(Chromatogram {
            index: t.index,
            id: t.id.clone(),
            kind: source::kind(&t),
            q1: t.q1,
            q3: t.q3,
            unit,
            time,
            intensity,
        })
    }
}

/// The unit of a TIC built from the `totIonCurrent` of the scans (as the mzXML reader gives it).
const UNITS_TIC: &str = "number of detector counts";

impl NumpressReader {
    /// Yes when a cut took the TIC of the file away and scans are left to build it from.
    fn tic_from_the_index(&self, traces: &[Chrom]) -> bool {
        self.cut
            && !self.indice.is_empty()
            && !traces.iter().any(|t| t.kind == "tic" || t.id == "TIC")
    }

    /// The TIC of the whole scans: the `totIonCurrent` of each, in the order of the file (an mzML TIC covers every scan of the run).
    fn index_tic(&self) -> Chromatogram {
        let (time, intensity) = self.indice.iter().map(|v| (v.rt, v.tic)).unzip();
        Chromatogram {
            index: 0,
            id: "TIC".into(),
            kind: ChromKind::Tic,
            q1: None,
            q3: None,
            unit: UNITS_TIC.into(),
            time,
            intensity,
        }
    }
}

impl NumpressReader {
    /// The spectrum of `byte` read by the engine's parser with plain arrays, with its extra arrays and whether it is damaged.
    pub(super) fn parsed(&self, byte: &[u8]) -> Result<Parsed> {
        let simple = np_rewrite::rewrite(byte, &self.limits)?;
        // a pre-1.0 draft says its byte order on the root tag, which a spectrum read alone lacks: the root is put back in front of it
        let root = root_tag(&self.groups);
        let end = if root.is_empty() { "" } else { "</mzML>" };
        let whole = [root.as_bytes(), &simple[..], end.as_bytes()].concat();
        let (mut spettro, mut arrays, mut mobility) = (None, Vec::new(), None);
        let losses = mzml::parse_one(&whole, |it| match it {
            Item::Spectrum(s) => spettro = Some(s),
            Item::Extra(e) => arrays.push(e),
            Item::Mobility(m) => mobility = Some(m),
            _ => {}
        })?;
        Ok((
            spettro,
            arrays,
            losses.cause == mzlab_core::readers::SPECTRUM_DAMAGED,
            mobility,
        ))
    }

    /// Spectrum `k`: its bytes with the numpress arrays plain, read by the engine's parser; its extra is kept for the writer.
    fn spectrum(&mut self, k: usize) -> Result<Spectrum> {
        let byte = self.byte(k)?;
        let (spettro, mut arrays, damaged, mobility) = self.parsed(&byte)?;
        // arrays the parser could not read (a type the file does not say, wrong lengths) are an error here, never a spectrum with no points
        // (a spectrum damaged only in its header, like an infinite time, keeps its points and is counted by the caller)
        if damaged && spettro.as_ref().is_none_or(|s| s.mz.is_empty()) {
            return Err(Error::new("err.file.xml").with(
                "detail",
                format!(
                    "the arrays of spectrum {} cannot be read",
                    self.indice[k].id
                ),
            ));
        }
        let mut s = spettro
            .ok_or_else(|| Error::new("err.file.xml").with("detail", "no spectrum in its bytes"))?;
        // a spectrum without an id keeps the one of the index (`index={k}`), or `extra_mzml` would not find its extra
        s.index = k;
        if s.id.is_empty() {
            s.id = self.indice[k].id.clone();
        }
        let mut extra = extra_di(&byte);
        extra.untimed = self.untimed;
        if !extra.precursors.is_empty() {
            let ids = self.by_id.get_or_insert_with(|| by_id(&self.indice));
            known_parents(&mut extra.precursors, &self.indice, ids);
        }
        #[cfg(feature = "mobility")]
        if let Some(m) = mobility {
            extra.frame = super::mzml_frame::take(&mut s, &mut arrays, m, &byte);
        }
        #[cfg(not(feature = "mobility"))]
        drop(mobility);
        crate::order::sort_points(&mut s, &mut arrays);
        extra.arrays = arrays;
        *self.last.borrow_mut() = Some((k, extra));
        Ok(s)
    }

    /// The header of the mzML we write (`header_from`), with the SHA-1 of the file when the original names no source.
    fn file_header(&mut self) -> Result<Header> {
        let head = self.head_xml()?;
        let mut h = header_from(&head, &self.name, &self.limits)?;
        if h.sources.is_empty() {
            // the whole-file SHA-1 is only worth reading when the original names no source
            if self.sha1.is_none() {
                let dim = self.dim;
                self.sha1 = Some(sha1_hex(&mut self.data, dim).ok());
            }
            h.sources = vec![self.name.clone()];
            h.source_sha1 = self.sha1.clone().flatten().into_iter().collect();
        }
        if let Some(doc) = method::from_userparam(&head) {
            h.run_params.retain(|(k, _)| k != method::USERPARAM);
            h.run_params.push((method::USERPARAM.to_string(), doc));
        }
        let own = self.external.as_ref().map(|e| e.run_params());
        h.run_params.extend(own.unwrap_or_default());
        Ok(h)
    }
}

impl Reader for NumpressReader {
    fn format(&self) -> Format {
        Format::Altro(self.format)
    }

    fn not_carried(&self) -> &'static [(&'static str, &'static str)] {
        crate::not_carried::NUMPRESS
    }

    fn samples(&self) -> &[Sample] {
        &self.campioni
    }

    fn missing(&mut self, c: usize) -> usize {
        if c != 0 {
            return 0;
        }
        self.declared.saturating_sub(self.rows.len())
    }

    fn losses(&mut self, c: usize) -> Result<Losses> {
        let (members, cause) = self.external.as_ref().map_or((0, ""), |e| e.damaged());
        Ok(losses_if_cut(self.cut, self, c)?
            .with_damaged(self.damaged, 0)
            .with_members(members, cause)
            .with_no_times(self.untimed))
    }

    fn index(&mut self, c: usize) -> Result<&[ScanEntry]> {
        self.one(c)?;
        Ok(&self.indice)
    }

    fn scan(&mut self, c: usize, k: usize) -> Result<Spectrum> {
        self.one(c)?;
        self.spectrum(k)
    }

    fn scan_header(&mut self, c: usize, k: usize) -> Result<Vec<Field>> {
        self.one(c)?;
        let byte = self.byte(k)?;
        Ok(param_list(&byte)
            .into_iter()
            .map(|p| field(&p.name, p.value, p.units.as_deref(), Some(&p.acc)))
            .collect())
    }

    fn chromatograms(&mut self, c: usize) -> Result<Vec<ChromatogramEntry>> {
        self.one(c)?;
        self.trace_entries()
    }

    fn chromatogram(&mut self, c: usize, id: &str) -> Result<Chromatogram> {
        self.one(c)?;
        self.trace(id)
    }

    fn dad_data(&mut self, c: usize) -> Result<Option<DadData>> {
        self.one(c)?;
        self.uv_matrix()
    }

    /// The `method/1` document the mzML carries (written by mzLab); an mzML of another program has none (`{}`: no section).
    fn method(&mut self, c: usize) -> Result<String> {
        self.one(c)?;
        let head = self.head_xml()?;
        Ok(method::from_userparam(&head).unwrap_or_else(|| "{}".to_string()))
    }

    fn mzml_header(&mut self, c: usize) -> Result<Option<Header>> {
        self.one(c)?;
        self.file_header().map(Some)
    }

    fn extra_mzml(&self, s: &Spectrum) -> SpectrumExtra {
        match self.last.borrow().as_ref() {
            Some((k, e)) if self.indice.get(*k).is_some_and(|v| v.id == s.id) => e.clone(),
            _ => SpectrumExtra::default(),
        }
    }
}

pub(super) fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    // an mzML draft named `.xml` is read by `mzml_xml`, which hands it here
    let i = fs
        .find(".mzml")
        .or_else(|| fs.find(".xml"))
        .ok_or_else(|| fs.not_accepted())?;
    let refused = fs.not_accepted();
    let m = fs.members.get_mut(i).ok_or(refused)?;
    let name = m
        .name
        .rsplit(['/', '\\'])
        .next()
        .unwrap_or("x.mzML")
        .to_string();
    let dim = m.dim;
    let data: Box<dyn ReadAt> = std::mem::replace(&mut m.data, Box::new(Vec::<u8>::new()));
    open_data(name, data, dim, limits, None)
}

/// The reader over the XML `data` of `dim` bytes; `external` supplies the arrays the XML does not hold (mzMLb, imzML), with the format of the file that holds
/// them and whether that file is cut short.
pub(crate) fn open_data(
    name: String,
    mut data: Box<dyn ReadAt>,
    dim: u64,
    limits: &Limits,
    mut external: Option<(Box<dyn np_rewrite::Externals>, &'static str, bool)>,
) -> Result<Box<dyn Reader>> {
    let (mut table, lost) = scantable::read_written(&mut data, dim)?;
    if let Some((e, _, cut)) = external.as_mut() {
        table.declared = table.declared.max(table.rows.len());
        *cut |= e.leave_out(&mut *data, &mut table.rows)?;
    }
    limits.ok_entries(table.rows.len() as u64)?;
    let mut index = Vec::with_capacity(table.rows.len());
    for (k, r) in table.rows.iter().enumerate() {
        if r.end <= r.start || r.end > dim {
            return Err(Error::new("err.file.xml").with("detail", "spectrum out of the file"));
        }
        let length = u32::try_from(r.end - r.start).map_err(|_| Error::memory_budget())?;
        index.push(ScanEntry {
            id: if r.native.is_empty() {
                format!("index={k}")
            } else {
                r.native.to_string()
            },
            rt: r.rt,
            livello: r.level,
            polarita: r.polarity,
            tic: r.tic,
            base_peak: None,
            filtro: r.filter.to_string(),
            precursore: r.precursor(),
            position: Some(Position {
                membro: 0,
                offset: r.start,
                length,
            }),
        });
    }
    srm_spectra::name_them(&mut *data, dim, &mut index)?;
    let stem = name
        .rsplit_once('.')
        .map_or(name.as_str(), |(s, _)| s)
        .to_string();
    let cut = cut_mzml(&mut *data, dim)? || external.as_ref().is_some_and(|e| e.2);
    let groups = Mzml::new(Loan(&mut *data), dim)
        .run_head(0)
        .unwrap_or_default();
    Ok(Box::new(NumpressReader {
        data,
        dim,
        campioni: vec![Sample {
            id: 1,
            name: stem,
            scansioni: index.len(),
            size: None,
        }],
        name,
        limits: *limits,
        groups,
        declared: table.declared,
        damaged: lost.damaged(),
        untimed: table.no_times,
        optical: table.optical,
        cut,
        rows: table.rows,
        indice: index,
        by_id: None,
        traces: None,
        sha1: None,
        last: RefCell::new(None),
        format: external.as_ref().map_or("mzml-numpress", |e| e.1),
        external: external.map(|e| e.0),
    }))
}

#[cfg(test)]
#[path = "mzml_numpress_tests.rs"]
mod tests;
