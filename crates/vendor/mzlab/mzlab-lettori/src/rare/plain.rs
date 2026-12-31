//! The `Reader` of the formats of this folder. A format gives its `Part`s, one for each sample, and the points of a spectrum on demand (`Points`).

pub use super::file::File;
use mzlab_core::error::{Error, Result};
use mzlab_core::method::{self, obj, text, Source, SrcFile, V};
use mzlab_core::method_fields::Field as MethodField;
use mzlab_core::mzml::{ChromKind, Chromatogram, Spectrum};
use mzlab_core::mzmlsrm::ChromTerms;
use mzlab_core::mzmlwrite::{Header, SpectrumExtra};
use mzlab_core::readers::{
    damages_one, ChromatogramEntry, Field, Format, Limits, Losses, Member, Reader, Sample,
    ScanEntry, TRUNCATED,
};

const COUNTS: &str = "number of detector counts";

/// What the run says about itself.
#[derive(Default)]
pub struct About {
    pub maker: &'static str,
    pub model: String,
    pub software: String,
    pub sample: String,
    pub serial: String,
    /// ISO 8601.
    pub acquired: Option<String>,
    /// Kind, accession and name of each part of the instrument.
    pub components: Vec<(&'static str, &'static str, &'static str)>,
    /// Accession and name of what the source file is, when its ending names another format.
    pub source: Vec<(&'static str, &'static str)>,
    pub fields: Vec<MethodField>,
}

/// A mass the instrument was set to: point `n` of every spectrum.
pub struct Channel {
    /// `None`: a detector that gives no mass (electrons), left out.
    pub mz: Option<f64>,
}

/// The counts of one mass over the run.
pub struct Trace {
    pub mz: Option<f64>,
    pub name: String,
    /// Seconds on the mass at each point.
    pub dwell: Option<f64>,
    /// Minutes.
    pub time: Vec<f64>,
    pub y: Vec<f64>,
}

impl Trace {
    /// The words msconvert gives a monitored ion, which every page of the program reads back from the mzML.
    fn id(&self, k: usize) -> String {
        let ion = match self.mz {
            Some(m) => format!("Q1={m}"),
            None => format!("transition={k}"),
        };
        format!("SIM SIC {ion} name={}", self.name)
    }
}

pub struct Part {
    pub name: String,
    pub about: About,
    /// Without their totals: `PlainReader` finds them.
    pub rows: Vec<ScanEntry>,
    /// The spectra the file should have.
    pub declared: usize,
    /// Why some of them are missing.
    pub cause: &'static str,
    /// Column and row of each spectrum, from 1, when the format fixes them.
    pub pixels: Vec<(u32, u32)>,
    pub profile: bool,
    /// The range of m/z each spectrum was measured over.
    pub window: Option<(f64, f64)>,
    pub timed: bool,
    pub channels: Vec<Channel>,
    pub traces: Vec<Trace>,
    /// The traces that are not whole.
    pub lost: usize,
    /// What the header of every spectrum says: choices this program made.
    pub notes: Vec<(&'static str, String)>,
}

impl Part {
    /// `n` spectra of MS level 1 with no time.
    pub fn new(name: String, n: usize, limits: &Limits) -> Result<Part> {
        limits.ok_entries(n as u64)?;
        let row = |k: usize| ScanEntry {
            id: format!("scan={}", k + 1),
            rt: 0.0,
            livello: 1,
            polarita: 0,
            tic: 0.0,
            base_peak: None,
            filtro: String::new(),
            precursore: None,
            position: None,
        };
        Ok(Part {
            name,
            about: About::default(),
            rows: (0..n).map(row).collect(),
            declared: n,
            cause: TRUNCATED,
            pixels: Vec::new(),
            profile: false,
            window: None,
            timed: false,
            channels: Vec::new(),
            traces: Vec::new(),
            lost: 0,
            notes: Vec::new(),
        })
    }

    pub fn times(&mut self, minutes: impl Fn(usize) -> f64) {
        self.timed = true;
        for (k, r) in self.rows.iter_mut().enumerate() {
            r.rt = minutes(k);
        }
    }
}

/// The m/z and the height of the points of one spectrum; with `Part::channels`, the height of each channel in their order.
pub type Peaks = (Vec<f64>, Vec<f64>);

pub trait Points {
    fn points(&mut self, file: &mut File, c: usize, k: usize) -> Result<Peaks>;
    /// Column and row of a spectrum that says them itself, from 1.
    fn pixel(&mut self, _file: &mut File, _c: usize, _k: usize) -> Option<(u32, u32)> {
        None
    }
}

/// A file of the run as the header of the mzML names it, and where it is in `File`.
struct Origin {
    name: String,
    from: u64,
    len: u64,
    sha1: Option<Option<String>>,
}

pub struct PlainReader {
    id: &'static str,
    not_carried: &'static [(&'static str, &'static str)],
    /// The name of the file, or of the folder.
    name: String,
    origins: Vec<Origin>,
    file: File,
    points: Box<dyn Points>,
    parts: Vec<Part>,
    /// The base peak of each spectrum, once the totals are known.
    tops: Vec<Option<Vec<f64>>>,
    samples: Vec<Sample>,
}

fn no_spectrum(k: usize) -> Error {
    Error::new("error.badIndex").with("k", k)
}

pub fn short(name: &str) -> &str {
    name.rsplit(['/', '\\']).next().unwrap_or(name)
}

impl PlainReader {
    /// `find` reads the head of the file and gives its samples and how their points are read.
    pub fn open(
        id: &'static str,
        not_carried: &'static [(&'static str, &'static str)],
        m: Member,
        find: impl FnOnce(&mut File, &str) -> Result<(Vec<Part>, Box<dyn Points>)>,
    ) -> Result<PlainReader> {
        let name = short(&m.name).to_string();
        PlainReader::folder(id, not_carried, name, vec![m], find)
    }

    /// A run made of the files `members` of the folder `name`: `File` has them one after the other.
    pub fn folder(
        id: &'static str,
        not_carried: &'static [(&'static str, &'static str)],
        name: String,
        members: Vec<Member>,
        find: impl FnOnce(&mut File, &str) -> Result<(Vec<Part>, Box<dyn Points>)>,
    ) -> Result<PlainReader> {
        let mut from = 0;
        let origin = |m: &Member| {
            from += m.dim;
            Origin {
                name: m.name.clone(),
                from: from - m.dim,
                len: m.dim,
                sha1: m.sha1.clone().map(Some),
            }
        };
        let origins = members.iter().map(origin).collect();
        let mut file = File::of(members);
        let found = find(&mut file, &name);
        let (parts, points) = found.map_err(|e| crate::exchange::named(e, &name))?;
        let sample = |(i, p): (usize, &Part)| Sample {
            id: i as u32,
            name: p.name.clone(),
            scansioni: p.rows.len(),
            size: None,
        };
        Ok(PlainReader {
            id,
            not_carried,
            samples: parts.iter().enumerate().map(sample).collect(),
            tops: parts.iter().map(|_| None).collect(),
            parts,
            points,
            name,
            origins,
            file,
        })
    }

    fn part(&self, c: usize) -> Result<&Part> {
        let part = self.parts.get(c);
        part.ok_or_else(|| Error::new("error.badIndex").with("c", c))
    }

    fn row(&self, c: usize, k: usize) -> Result<&ScanEntry> {
        self.part(c)?.rows.get(k).ok_or_else(|| no_spectrum(k))
    }

    /// The masses and the heights of spectrum `k`.
    fn peaks(&mut self, c: usize, k: usize) -> Result<Peaks> {
        let (mz, y) = self.points.points(&mut self.file, c, k)?;
        let channels = &self.part(c)?.channels;
        if channels.is_empty() {
            return Ok((mz, y));
        }
        let of = |(c, y): (&Channel, &f64)| Some((c.mz?, *y));
        let mut list: Vec<_> = channels.iter().zip(&y).filter_map(of).collect();
        mzlab_core::sortc::by_first(&mut list);
        Ok(list.into_iter().unzip())
    }

    /// Reads every spectrum once for its total and its base peak.
    fn totals(&mut self, c: usize) -> Result<&[f64]> {
        let n = self.part(c)?.rows.len();
        if self.tops[c].is_none() {
            let mut tops = Vec::with_capacity(n);
            for k in 0..n {
                let y = match self.peaks(c, k) {
                    Ok((_, y)) => y,
                    // the spectrum itself says that it is damaged
                    Err(e) if damages_one(&e) => Vec::new(),
                    Err(e) => return Err(e),
                };
                self.parts[c].rows[k].tic = y.iter().sum();
                tops.push(y.into_iter().fold(0.0, f64::max));
            }
            self.tops[c] = Some(tops);
        }
        Ok(self.tops[c].as_deref().unwrap_or_default())
    }

    fn pixel(&mut self, c: usize, k: usize) -> Option<(u32, u32)> {
        let fixed = self.parts.get(c)?.pixels.get(k).copied();
        fixed.or_else(|| self.points.pixel(&mut self.file, c, k))
    }

    fn files(&mut self) -> Vec<SrcFile> {
        let file = &mut self.file;
        let one = |o: &mut Origin| SrcFile {
            name: o.name.clone(),
            sha1: (o.sha1.get_or_insert_with(|| file.sha1(o.from, o.len))).clone(),
            bytes: o.len,
        };
        self.origins.iter_mut().map(one).collect()
    }

    fn document(&mut self, c: usize) -> Result<String> {
        let src = Source {
            format: self.id,
            files: self.files(),
            sample: None,
        };
        let a = &self.part(c)?.about;
        let software = text(&a.software);
        let doc = obj(vec![
            ("schema", Some(V::s(method::SCHEMA))),
            ("origin", method::origin(&src, a.acquired.as_deref())),
            ("sample", obj(vec![("name", text(&a.sample))])),
            (
                "instrument",
                obj(vec![
                    ("manufacturer", text(a.maker)),
                    ("model", text(&a.model)),
                    (
                        "software",
                        software.and_then(|s| Some(V::Arr(vec![obj(vec![("name", Some(s))])?]))),
                    ),
                ]),
            ),
            (
                "fields",
                Some(V::Arr(
                    a.fields.iter().filter_map(MethodField::json).collect(),
                )),
            ),
        ]);
        Ok(doc.map_or_else(String::new, |d| d.json()))
    }
}

impl Reader for PlainReader {
    fn format(&self) -> Format {
        Format::Altro(self.id)
    }

    fn not_carried(&self) -> &'static [(&'static str, &'static str)] {
        self.not_carried
    }

    fn samples(&self) -> &[Sample] {
        &self.samples
    }

    fn losses(&mut self, c: usize) -> Result<Losses> {
        let p = self.part(c)?;
        let mut lost = Losses::of(p.declared, p.rows.len(), p.cause);
        if p.lost > 0 {
            (lost.traces, lost.cause) = (p.lost, TRUNCATED);
        }
        Ok(lost)
    }

    fn index(&mut self, c: usize) -> Result<&[ScanEntry]> {
        self.totals(c)?;
        self.index_without_tic(c)
    }

    fn index_without_tic(&mut self, c: usize) -> Result<&[ScanEntry]> {
        Ok(&self.part(c)?.rows)
    }

    fn scan(&mut self, c: usize, k: usize) -> Result<Spectrum> {
        self.row(c, k)?;
        let (mz, y) = self.peaks(c, k)?;
        let (e, p) = (self.row(c, k)?, self.part(c)?);
        Ok(Spectrum {
            index: k,
            id: e.id.clone(),
            level: e.livello,
            rt: e.rt,
            polarity: e.polarita,
            profile: p.profile,
            filter: e.filtro.clone(),
            precursor: None,
            mz,
            intensity: y.iter().map(|&v| v as f32).collect(),
            wide: y.iter().any(|&v| f64::from(v as f32) != v).then_some(y),
        })
    }

    fn scan_header(&mut self, c: usize, k: usize) -> Result<Vec<Field>> {
        self.row(c, k)?;
        let place = self
            .pixel(c, k)
            .into_iter()
            .flat_map(|(x, y)| [("position x", x.to_string()), ("position y", y.to_string())]);
        let field = |(name, valore): (&str, String)| Field {
            name: name.into(),
            valore,
            ..Field::default()
        };
        let notes = &self.part(c)?.notes;
        Ok(place.chain(notes.iter().cloned()).map(field).collect())
    }

    fn chromatograms(&mut self, c: usize) -> Result<Vec<ChromatogramEntry>> {
        let p = self.part(c)?;
        let trace = |(k, t): (usize, &Trace)| ChromatogramEntry {
            id: t.id(k),
            tipo: ChromKind::Sic,
            unita: COUNTS.into(),
            terms: ChromTerms {
                dwell: t.dwell,
                ..ChromTerms::default()
            },
        };
        let traces = p.traces.iter().enumerate().map(trace);
        if !p.timed || p.rows.is_empty() {
            return Ok(traces.collect());
        }
        let one = |id: &str, tipo: ChromKind| ChromatogramEntry {
            id: id.into(),
            tipo,
            unita: COUNTS.into(),
            terms: Default::default(),
        };
        let whole = [one("TIC", ChromKind::Tic), one("BPC", ChromKind::Bpc)];
        Ok(traces.chain(whole).collect())
    }

    fn chromatogram(&mut self, c: usize, id: &str) -> Result<Chromatogram> {
        let list = self.chromatograms(c)?;
        let place = list.iter().position(|e| e.id == id);
        let index = place.ok_or_else(|| Error::new("err.channel.unknown").with("id", id))?;
        if let Some(t) = self.part(c)?.traces.get(index) {
            return Ok(Chromatogram {
                index,
                id: id.into(),
                kind: ChromKind::Sic,
                q1: t.mz,
                q3: None,
                unit: COUNTS.into(),
                time: t.time.clone(),
                intensity: t.y.clone(),
            });
        }
        let tops = self.totals(c)?.to_vec();
        let rows = &self.part(c)?.rows;
        Ok(Chromatogram {
            index,
            id: id.into(),
            kind: list[index].tipo,
            q1: None,
            q3: None,
            unit: list[index].unita.clone(),
            time: rows.iter().map(|e| e.rt).collect(),
            intensity: match list[index].tipo {
                ChromKind::Tic => rows.iter().map(|e| e.tic).collect(),
                _ => tops,
            },
        })
    }

    fn method(&mut self, c: usize) -> Result<String> {
        self.document(c)
    }

    fn mzml_header(&mut self, c: usize) -> Result<Option<Header>> {
        let document = self.document(c)?;
        let files = self.files();
        let file = self.name.as_str();
        let run = file.rsplit_once('.').map_or(file, |s| s.0).to_string();
        let a = &self.part(c)?.about;
        let model = format!("instrument model: {} {}", a.maker, a.model);
        let mut h = Header {
            run,
            software: ("mzLab".into(), env!("CARGO_PKG_VERSION").into()),
            instrument: Some(("MS:1000031".into(), model.trim().into())),
            acquired: a.acquired.clone(),
            serial: Some(a.serial.clone()).filter(|s| !s.is_empty()),
            sources: files.iter().map(|f| f.name.clone()).collect(),
            source_sha1: files.into_iter().filter_map(|f| f.sha1).collect(),
            components: (a.components.iter())
                .map(|(k, a, n)| (k.to_string(), a.to_string(), n.to_string()))
                .collect(),
            source_cv: (a.source.iter())
                .map(|(a, n)| (a.to_string(), n.to_string()))
                .collect(),
            no_ms1: self.part(c)?.rows.is_empty(),
            ..Header::default()
        };
        h.run_params.push((method::USERPARAM.to_string(), document));
        Ok(Some(h))
    }

    fn scan_extra(&mut self, c: usize, k: usize, _s: &Spectrum) -> SpectrumExtra {
        let place = self.pixel(c, k).into_iter().flat_map(|(x, y)| {
            [
                ("IMS:1000050 position x".to_string(), x.to_string()),
                ("IMS:1000051 position y".to_string(), y.to_string()),
            ]
        });
        SpectrumExtra {
            untimed: self.parts.get(c).is_some_and(|p| !p.timed),
            params: place.collect(),
            window: self.parts.get(c).and_then(|p| p.window),
            ..SpectrumExtra::default()
        }
    }
}
