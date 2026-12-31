//! A file of chromatograms (HyStar, Empower, Chromeleon, Clarity, EZChrom, UNICORN) as a `Reader`: each injection is a sample with the traces of its detectors and the
//! matrix of a diode array, without scans unless the file holds the run of a mass spectrometer too (`Run::masses`). A format gives a `Source`; the reader keeps the last injection read, since a sequence can hold hundreds.
#[cfg(any(feature = "thermo", feature = "tutte"))]
pub mod chromeleon;
#[cfg(any(feature = "traces", feature = "tutte"))]
pub mod clarity;
#[cfg(any(feature = "traces", feature = "tutte"))]
pub mod empower;
#[cfg(any(feature = "thermo", feature = "tutte"))]
pub mod ezchrom;
#[cfg(any(feature = "traces", feature = "tutte"))]
pub mod unicorn;

use mzlab_core::error::{Error, Result};
use mzlab_core::method::{self, obj, text, SrcFile, V};
use mzlab_core::method_fields::Field as MethodField;
use mzlab_core::method_wiff::timestamp;
use mzlab_core::mzml::{ChromKind, Chromatogram, Spectrum};
use mzlab_core::mzmlwrite::{Header, SpectrumExtra};
use mzlab_core::pressure_unit::pascal_per;
use mzlab_core::readers::{
    ChromatogramEntry, Field, Format, Listing, Losses, Reader, Sample, ScanEntry, Summary,
};
use mzlab_core::wiff::dad::DadData;

/// The readers of this folder and of the other formats that hold traces alone, for the registry.
#[cfg(any(feature = "traces", feature = "thermo", feature = "tutte"))]
pub fn entries() -> impl Iterator<Item = &'static mzlab_core::readers::ReaderEntry> {
    let all: &'static [&'static mzlab_core::readers::ReaderEntry] = &[
        #[cfg(any(feature = "isodat", feature = "tutte"))]
        &crate::isodat::reader::ENTRY,
        #[cfg(any(feature = "element", feature = "tutte"))]
        &crate::element::reader::ENTRY,
        #[cfg(any(feature = "traces", feature = "tutte"))]
        &empower::ENTRY,
        #[cfg(any(feature = "thermo", feature = "tutte"))]
        &chromeleon::ENTRY,
        #[cfg(any(feature = "traces", feature = "tutte"))]
        &clarity::ENTRY,
        #[cfg(any(feature = "thermo", feature = "tutte"))]
        &ezchrom::ENTRY,
        #[cfg(any(feature = "traces", feature = "tutte"))]
        &unicorn::ENTRY,
    ];
    all.iter().copied()
}

/// What the detectors of an injection measured.
#[derive(Default)]
pub struct Run {
    pub traces: Vec<Chromatogram>,
    pub dad: Option<DadData>,
    /// The run of the mass spectrometer, a file of its maker inside this one: the only sample of its reader.
    pub masses: Option<Box<dyn Reader>>,
    /// Traces and detectors not read whole.
    pub lost: usize,
}

/// What the file says of an injection beside its data.
#[derive(Default, Clone)]
pub struct About {
    pub manufacturer: &'static str,
    /// The PSI-MS term of the instruments of the maker.
    pub term: (&'static str, &'static str),
    pub model: Option<String>,
    pub sample: Option<String>,
    pub operator: Option<String>,
    /// ISO 8601.
    pub acquired: Option<String>,
    /// (origin, name, value, unit).
    pub fields: Vec<(&'static str, String, String, String)>,
}

pub trait Source {
    /// The names of the injections.
    fn names(&self) -> Vec<String>;
    /// Reads injection `c`.
    fn run(&mut self, c: usize) -> Result<Run>;
    fn about(&self, c: usize) -> About;
    /// What is known of each injection before it is read; empty when nothing is.
    fn known(&self) -> Vec<Summary> {
        Vec::new()
    }
    /// What the mzML leaves out of the injections (`Reader::not_carried`).
    fn not_carried(&self) -> &'static [(&'static str, &'static str)] {
        &[]
    }
}

/// The source of a file with one injection, read when the file is opened.
pub struct One {
    pub name: String,
    pub run: Option<Run>,
    pub about: About,
}

impl Source for One {
    fn names(&self) -> Vec<String> {
        vec![self.name.clone()]
    }

    fn run(&mut self, c: usize) -> Result<Run> {
        // the reader asks once: it keeps the run of a file with one
        let run = self.run.take();
        run.ok_or_else(|| Error::new("error.badIndex").with("c", c))
    }

    fn about(&self, _c: usize) -> About {
        self.about.clone()
    }
}

/// The name of the file without its folders and its last ending.
pub fn stem(name: &str) -> String {
    let file = name.rsplit(['/', '\\']).next().unwrap_or("");
    file.rsplit_once('.').map_or(file, |n| n.0).into()
}

/// The kind of a trace in `unit`, the unit mzLab gives it and the factor to it.
pub fn kind_of(unit: &str) -> (ChromKind, String, f64) {
    if let Some(pascal) = pascal_per(unit) {
        return (ChromKind::Pressure, "pascal".into(), pascal);
    }
    match unit {
        "AU" => (ChromKind::Pda, "mAU".into(), 1000.0),
        _ if unit.eq_ignore_ascii_case("mau") => (ChromKind::Pda, "mAU".into(), 1.0),
        _ => (ChromKind::Analog, unit.into(), 1.0),
    }
}

/// A day number of OLE (days from 30 December 1899, local time) in ISO 8601.
pub fn iso_day(day: f64) -> Option<String> {
    // days from 1 January 1970
    let s = ((day - 25569.0) * 86400.0).round();
    (0.0..=4e9).contains(&s).then(|| timestamp(s as i64))
}

pub struct TraceReader {
    id: &'static str,
    source: Box<dyn Source>,
    samples: Vec<Sample>,
    /// The last injection read.
    held: Option<(usize, Run)>,
    files: Vec<SrcFile>,
}

impl TraceReader {
    /// The reader of `source`, the format `id`; `files` are the ones it was read from.
    pub fn new(id: &'static str, source: Box<dyn Source>, files: Vec<SrcFile>) -> TraceReader {
        let sample = |(k, name): (usize, String)| Sample {
            id: k as u32,
            name,
            scansioni: 0,
            size: None,
        };
        TraceReader {
            id,
            samples: source.names().into_iter().enumerate().map(sample).collect(),
            source,
            held: None,
            files,
        }
    }

    fn one(&self, c: usize) -> Result<()> {
        (c < self.samples.len())
            .then_some(())
            .ok_or_else(|| Error::new("error.badIndex").with("c", c))
    }

    fn held(&mut self, c: usize) -> Result<&mut Run> {
        self.one(c)?;
        if self.held.as_ref().is_none_or(|(k, _)| *k != c) {
            self.held = None; // before the next one is read: two would take twice the memory
            let mut run = self.source.run(c)?;
            let first = match &mut run.masses {
                Some(m) => {
                    self.samples[c].scansioni = m.index(0)?.len();
                    m.chromatograms(0)?
                }
                None => Vec::new(),
            };
            named_once(&first, &mut run.traces);
            let total = run.dad.as_ref().map(|d| d.twc_chromatogram(0));
            run.traces.extend(total);
            for (k, t) in run.traces.iter_mut().enumerate() {
                t.index = first.len() + k;
            }
            self.held = Some((c, run));
        }
        let held = self.held.as_mut().map(|(_, r)| r);
        held.ok_or_else(|| Error::new("error.badIndex").with("c", c))
    }

    /// The reader of the mass spectra of injection `c`, asked for scan `k`.
    fn masses(&mut self, c: usize, k: usize) -> Result<&mut dyn Reader> {
        match &mut self.held(c)?.masses {
            Some(m) => Ok(&mut **m),
            None => Err(Error::new("error.badIndex").with("k", k)),
        }
    }

    /// The fields of the document of injection `c` that come from this file.
    fn fields(&self, a: &About) -> Vec<V> {
        let of = |(origin, name, value, unit): &(&'static str, String, String, String)| {
            MethodField::new(origin, name, value).unit(unit).json()
        };
        a.fields.iter().filter_map(of).collect()
    }

    /// The header of the mzML of an injection with mass spectra: the one of their file, with this one among the sources.
    fn header_with(&self, c: usize, mut h: Header) -> Header {
        let a = self.source.about(c);
        h.run = self.samples[c].name.clone();
        h.acquired = h.acquired.or(a.acquired.clone());
        for p in &mut h.run_params {
            if p.0 == method::USERPARAM {
                p.1 = with_fields(std::mem::take(&mut p.1), self.fields(&a));
            }
        }
        // the SHA-1 go with the sources by their place
        if h.source_sha1.len() == h.sources.len() {
            h.source_sha1
                .extend(self.files.iter().filter_map(|f| f.sha1.clone()));
        }
        h.sources.extend(self.files.iter().map(|f| f.name.clone()));
        h
    }

    fn document(&self, c: usize) -> String {
        let a = self.source.about(c);
        let src = method::Source {
            format: self.id,
            files: self.files.clone(),
            sample: None,
        };
        let s = |t: &Option<String>| t.as_deref().and_then(text);
        let doc = obj(vec![
            ("schema", Some(V::s(method::SCHEMA))),
            ("origin", method::origin(&src, a.acquired.as_deref())),
            ("sample", obj(vec![("name", s(&a.sample))])),
            (
                "instrument",
                obj(vec![
                    ("manufacturer", text(a.manufacturer)),
                    ("model", s(&a.model)),
                ]),
            ),
            ("operator", obj(vec![("user", s(&a.operator))])),
            ("fields", Some(V::Arr(self.fields(&a)))),
        ]);
        doc.map_or_else(String::new, |d| d.json())
    }
}

/// Two detectors can give the same name: the second one gets its number. `first` are those of the mass spectrometer.
fn named_once(first: &[ChromatogramEntry], traces: &mut [Chromatogram]) {
    for k in 0..traces.len() {
        let (before, rest) = traces.split_at_mut(k);
        let id = &mut rest[0].id;
        if before.iter().any(|t| t.id == *id) || first.iter().any(|t| t.id == *id) {
            *id = format!("{id} #{}", first.len() + k + 1);
        }
    }
}

/// The `method/1` document `doc` with `more` at the start of its fields.
fn with_fields(mut doc: String, more: Vec<V>) -> String {
    const LIST: &str = ",\"fields\":[";
    let list = V::Arr(more).json();
    let inside = &list[1..list.len() - 1];
    if inside.is_empty() {
        return doc;
    }
    if let Some(at) = doc.find(LIST).map(|k| k + LIST.len()) {
        let comma = if doc[at..].starts_with(']') { "" } else { "," };
        doc.insert_str(at, &format!("{inside}{comma}"));
    } else if doc.ends_with('}') {
        doc.insert_str(doc.len() - 1, &format!("{LIST}{inside}]"));
    }
    doc
}

impl Reader for TraceReader {
    fn format(&self) -> Format {
        Format::Altro(self.id)
    }

    fn samples(&self) -> &[Sample] {
        &self.samples
    }

    fn listing(&mut self) -> Listing {
        Listing {
            samples: self.source.known(),
            ..Listing::default()
        }
    }

    fn not_carried(&self) -> &'static [(&'static str, &'static str)] {
        self.source.not_carried()
    }

    fn losses(&mut self, c: usize) -> Result<Losses> {
        let run = self.held(c)?;
        let of = match &mut run.masses {
            Some(m) => m.losses(0)?,
            None => Losses::complete(0),
        };
        let lost = of.detectors + run.lost;
        Ok(of.with_detectors(lost))
    }

    fn missing(&mut self, c: usize) -> usize {
        let run = self.held(c).ok();
        run.and_then(|r| Some(r.masses.as_mut()?.missing(0)))
            .unwrap_or(0)
    }

    fn index(&mut self, c: usize) -> Result<&[ScanEntry]> {
        match &mut self.held(c)?.masses {
            Some(m) => m.index(0),
            None => Ok(&[]),
        }
    }

    fn scan(&mut self, c: usize, k: usize) -> Result<Spectrum> {
        self.masses(c, k)?.scan(0, k)
    }

    fn scan_data(&mut self, c: usize, k: usize) -> Result<Spectrum> {
        self.masses(c, k)?.scan_data(0, k)
    }

    fn scan_profile(&mut self, c: usize, k: usize) -> Result<Option<Spectrum>> {
        self.masses(c, k)?.scan_profile(0, k)
    }

    fn scan_header(&mut self, c: usize, k: usize) -> Result<Vec<Field>> {
        self.masses(c, k)?.scan_header(0, k)
    }

    fn scan_extra(&mut self, c: usize, k: usize, s: &Spectrum) -> SpectrumExtra {
        let of = self.masses(c, k);
        of.map_or_else(|_| SpectrumExtra::default(), |m| m.scan_extra(0, k, s))
    }

    fn row_extra(&mut self, c: usize, k: usize, s: &Spectrum) -> SpectrumExtra {
        let of = self.masses(c, k);
        of.map_or_else(|_| SpectrumExtra::default(), |m| m.row_extra(0, k, s))
    }

    fn chromatograms(&mut self, c: usize) -> Result<Vec<ChromatogramEntry>> {
        let one = |t: &Chromatogram| ChromatogramEntry {
            id: t.id.clone(),
            tipo: t.kind,
            unita: t.unit.clone(),
            terms: Default::default(),
        };
        let run = self.held(c)?;
        let mut all = match &mut run.masses {
            Some(m) => m.chromatograms(0)?,
            None => Vec::new(),
        };
        all.extend(run.traces.iter().map(one));
        Ok(all)
    }

    fn chromatogram(&mut self, c: usize, id: &str) -> Result<Chromatogram> {
        let run = self.held(c)?;
        if let Some(t) = run.traces.iter().find(|t| t.id == id) {
            return Ok(t.clone());
        }
        match &mut run.masses {
            Some(m) => m.chromatogram(0, id),
            None => Err(Error::new("err.channel.unknown").with("id", id)),
        }
    }

    fn dad_data(&mut self, c: usize) -> Result<Option<DadData>> {
        let run = self.held(c)?;
        match (&run.dad, &mut run.masses) {
            (None, Some(m)) => m.dad_data(0),
            (dad, _) => Ok(dad.clone()),
        }
    }

    fn method(&mut self, c: usize) -> Result<String> {
        let of = match &mut self.held(c)?.masses {
            Some(m) => m.method(0)?,
            None => return Ok(self.document(c)),
        };
        Ok(with_fields(of, self.fields(&self.source.about(c))))
    }

    fn table_header(&mut self, c: usize) -> Result<Option<Header>> {
        match &mut self.held(c)?.masses {
            Some(m) => m.table_header(0),
            None => self.mzml_header(c),
        }
    }

    fn mzml_header(&mut self, c: usize) -> Result<Option<Header>> {
        let of = match &mut self.held(c)?.masses {
            Some(m) => m.mzml_header(0)?,
            None => None,
        };
        if let Some(h) = of {
            return Ok(Some(self.header_with(c, h)));
        }
        let a = self.source.about(c);
        let (term, name) = a.term;
        let mut h = Header {
            run: self.samples[c].name.clone(),
            software: ("mzLab".into(), env!("CARGO_PKG_VERSION").into()),
            instrument: Some((
                term.into(),
                match &a.model {
                    Some(m) => format!("{name}: {m}"),
                    None => name.into(),
                },
            )),
            acquired: a.acquired,
            sources: self.files.iter().map(|f| f.name.clone()).collect(),
            source_sha1: self.files.iter().filter_map(|f| f.sha1.clone()).collect(),
            ..Header::default()
        };
        h.run_params
            .push((method::USERPARAM.to_string(), self.document(c)));
        Ok(Some(h))
    }
}

/// The matrix of the spectra `rows` (time in minutes, mAU at the wavelengths `nm`, at least one).
pub fn matrix(nm: Vec<f64>, mut rows: Vec<(f64, Vec<f32>)>) -> DadData {
    mzlab_core::sortc::slice_by(&mut rows, |a, b| a.0.total_cmp(&b.0));
    rows.dedup();
    let (start, stop) = (nm[0], nm[nm.len() - 1]);
    let time_min: Vec<f64> = rows.iter().map(|r| r.0).collect();
    let sum = |r: &(f64, Vec<f32>)| r.1.iter().map(|&y| f64::from(y)).sum();
    DadData {
        twc_mau: rows.iter().map(sum).collect(),
        wl_start_nm: start,
        wl_stop_nm: stop,
        wl_step_nm: (stop - start) / (nm.len() - 1).max(1) as f64,
        duration_min: time_min.last().copied().unwrap_or(0.0),
        wavelengths_nm: nm,
        time_min,
        matrix_mau: rows.into_iter().flat_map(|r| r.1).collect(),
    }
}
