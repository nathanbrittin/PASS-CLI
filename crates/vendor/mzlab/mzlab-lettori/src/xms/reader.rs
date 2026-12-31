//! A `.xms` or `.sms` file as a `Reader`: the scans over a range are centroid spectra, the events of one ion or transition are chromatograms.

use super::log::Log;
use super::parts::{Parts, MAGIC};
use super::scans::{Scan, Scans, Window};
use super::{broken, sms, traces};
use mzlab_core::error::{Error, Result};
use mzlab_core::method::{self, obj, text, Source, SrcFile, V};
use mzlab_core::method_fields::Field as MethodField;
use mzlab_core::method_wiff::timestamp;
use mzlab_core::mzml::{Chromatogram, Spectrum};
use mzlab_core::mzmlwrite::{Header, SpectrumExtra};
use mzlab_core::readers::{
    ChromatogramEntry, Fiducia, Field, FileSet, Format, Limits, Losses, Member, Reader,
    ReaderEntry, Sample, ScanEntry, CONTRATTO, SPECTRUM_DAMAGED, TRUNCATED,
};

const EXTENSION: &str = ".xms";
const TRAP_EXTENSION: &str = ".sms";

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "varian-xms",
    contratto: CONTRATTO,
    estensioni: &[EXTENSION],
    riconosci: recognize,
    open,
};

/// The older files of the ion traps.
pub const ENTRY_SMS: ReaderEntry = ReaderEntry {
    id: "varian-sms",
    contratto: CONTRATTO,
    estensioni: &[TRAP_EXTENSION],
    riconosci: recognize_trap,
    open: open_trap,
};

/// A file named `.xms` with the start of one; without it, it is a cut or damaged copy (`ONLY_HERE`).
fn recognize(fs: &mut FileSet) -> Fiducia {
    match fs.find(EXTENSION) {
        Some(i) if fs.testa(i, MAGIC.len()) == MAGIC => Fiducia::Si,
        _ => Fiducia::No,
    }
}

fn recognize_trap(fs: &mut FileSet) -> Fiducia {
    match fs.find(TRAP_EXTENSION) {
        Some(i) if fs.testa(i, sms::MAGIC.len()) == sms::MAGIC => Fiducia::Si,
        _ => Fiducia::No,
    }
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let i = fs.find(EXTENSION).ok_or_else(|| fs.not_accepted())?;
    let mut file = fs.members.remove(i);
    let parts = Parts::read(&mut file, limits)?;
    let run = sms::Run {
        scans: Scans::read(&mut file, &parts, limits)?,
        started: parts.started,
        log: Log::read(&parts.log),
        sample: parts.sample,
    };
    reader(ENTRY.id, file, run, limits)
}

fn open_trap(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let i = fs.find(TRAP_EXTENSION).ok_or_else(|| fs.not_accepted())?;
    let mut file = fs.members.remove(i);
    let run = sms::Run::read(&mut file, limits)?;
    reader(ENTRY_SMS.id, file, run, limits)
}

fn reader(
    id: &'static str,
    file: Member,
    run: sms::Run,
    limits: &Limits,
) -> Result<Box<dyn Reader>> {
    let scans = run.scans;
    if scans.list.is_empty() {
        return Err(broken("no scan is whole"));
    }
    let (singles, spectra): (Vec<Scan>, Vec<Scan>) =
        scans.list.iter().partition(|s| s.single().is_some());
    let name = file.name.rsplit(['/', '\\']).next().unwrap_or(&file.name);
    let samples = vec![Sample {
        id: 0,
        name: name.to_string(),
        scansioni: spectra.len(),
        size: None,
    }];
    Ok(Box::new(XmsReader {
        id,
        samples,
        index: spectra.iter().map(entry).collect(),
        traces: traces::all(&spectra, &singles),
        read: scans.list.len(),
        lost: scans.lost,
        cut: scans.cut,
        log: run.log,
        started: (run.started > 0).then(|| timestamp(i64::from(run.started)) + "Z"),
        sample: run.sample,
        limits: *limits,
        sha1: None,
        spectra,
        file,
    }))
}

fn entry(s: &Scan) -> ScanEntry {
    ScanEntry {
        id: format!("scan={}", s.number),
        rt: s.time,
        livello: s.level(),
        polarita: s.event.polarity,
        tic: s.total,
        base_peak: Some(s.top),
        filtro: s.filter(),
        precursore: s.precursor(),
        position: None,
    }
}

struct XmsReader {
    /// Of `ENTRY` or of `ENTRY_SMS`.
    id: &'static str,
    file: Member,
    limits: Limits,
    spectra: Vec<Scan>,
    index: Vec<ScanEntry>,
    traces: Vec<Chromatogram>,
    samples: Vec<Sample>,
    /// The scans read, spectra or not, and those the file declares and does not hold.
    read: usize,
    lost: usize,
    cut: bool,
    log: Log,
    started: Option<String>,
    sample: String,
    sha1: Option<Option<String>>,
}

impl XmsReader {
    fn trap(&self) -> bool {
        self.id == ENTRY_SMS.id
    }

    fn one(&self, c: usize) -> Result<()> {
        (c == 0)
            .then_some(())
            .ok_or_else(|| Error::new("error.badIndex").with("c", c))
    }

    fn files(&mut self) -> Vec<SrcFile> {
        let m = &mut self.file;
        let sum = self.sha1.get_or_insert_with(|| {
            let known = m.sha1.clone();
            known.or_else(|| method::sha1_dyn(&mut *m.data, m.dim).ok())
        });
        vec![SrcFile {
            name: m.name.clone(),
            sha1: sum.clone(),
            bytes: m.dim,
        }]
    }

    /// The `method/1` document.
    fn document(&mut self) -> String {
        let files = self.files();
        let src = Source {
            format: self.id,
            files,
            sample: None,
        };
        let log = &self.log;
        let word = |w: &Option<String>| w.as_deref().and_then(text);
        let software =
            word(&log.software).and_then(|s| Some(V::Arr(vec![obj(vec![("name", Some(s))])?])));
        let doc = obj(vec![
            ("schema", Some(V::s(method::SCHEMA))),
            ("origin", method::origin(&src, self.started.as_deref())),
            ("sample", obj(vec![("name", text(&self.sample))])),
            (
                "instrument",
                obj(vec![
                    ("model", word(&log.model)),
                    ("series", word(&log.serial)),
                    ("software", software),
                ]),
            ),
            (
                "fields",
                Some(V::Arr(
                    log.fields.iter().filter_map(MethodField::json).collect(),
                )),
            ),
        ]);
        doc.map_or_else(String::new, |d| d.json())
    }
}

impl Reader for XmsReader {
    fn format(&self) -> Format {
        Format::Altro(self.id)
    }

    fn not_carried(&self) -> &'static [(&'static str, &'static str)] {
        if self.trap() {
            crate::not_carried::VARIAN_SMS
        } else {
            crate::not_carried::VARIAN_XMS
        }
    }

    fn samples(&self) -> &[Sample] {
        &self.samples
    }

    fn missing(&mut self, _c: usize) -> usize {
        self.lost
    }

    fn losses(&mut self, c: usize) -> Result<Losses> {
        self.one(c)?;
        let cause = if self.cut {
            TRUNCATED
        } else {
            SPECTRUM_DAMAGED
        };
        Ok(Losses::of(self.read + self.lost, self.read, cause))
    }

    fn index(&mut self, c: usize) -> Result<&[ScanEntry]> {
        self.one(c)?;
        Ok(&self.index)
    }

    fn scan(&mut self, c: usize, k: usize) -> Result<Spectrum> {
        self.one(c)?;
        let (Some(s), Some(e)) = (self.spectra.get(k), self.index.get(k)) else {
            return Err(Error::new("error.badIndex").with("k", k));
        };
        let (mz, intensity) = s.peaks(&mut self.file, &self.limits)?;
        Ok(Spectrum {
            index: k,
            id: e.id.clone(),
            level: e.livello,
            rt: e.rt,
            polarity: e.polarita,
            profile: false,
            filter: e.filtro.clone(),
            precursor: e.precursore,
            mz,
            intensity,
            wide: None,
        })
    }

    fn scan_header(&mut self, c: usize, k: usize) -> Result<Vec<Field>> {
        self.one(c)?;
        let s = self
            .spectra
            .get(k)
            .ok_or_else(|| Error::new("error.badIndex").with("k", k))?;
        let field = |(name, valore): (&str, String)| Field {
            name: name.into(),
            valore,
            unita: None,
            cv: None,
        };
        let place = usize::from(s.place) + 1;
        let mut own = vec![("segment", s.segment.to_string())];
        if s.trap.is_none() {
            own.push(("event", place.to_string()));
        }
        Ok(own.into_iter().map(field).collect())
    }

    fn chromatograms(&mut self, c: usize) -> Result<Vec<ChromatogramEntry>> {
        self.one(c)?;
        let one = |t: &Chromatogram| ChromatogramEntry {
            id: t.id.clone(),
            tipo: t.kind,
            unita: traces::UNITS.into(),
            terms: Default::default(),
        };
        Ok(self.traces.iter().map(one).collect())
    }

    fn chromatogram(&mut self, c: usize, id: &str) -> Result<Chromatogram> {
        self.one(c)?;
        let t = self.traces.iter().find(|t| t.id == id);
        t.cloned()
            .ok_or_else(|| Error::new("err.channel.unknown").with("id", id))
    }

    fn method(&mut self, c: usize) -> Result<String> {
        self.one(c)?;
        Ok(self.document())
    }

    fn mzml_header(&mut self, c: usize) -> Result<Option<Header>> {
        self.one(c)?;
        let files = self.files();
        let part = |(a, b, c): (&str, &str, &str)| (a.to_string(), b.to_string(), c.to_string());
        let source = self.log.source.map(|(a, n)| ("source", a, n));
        let analyzers = if self.trap() {
            vec![("analyzer", "MS:1000264", "ion trap")]
        } else {
            vec![("analyzer", "MS:1000081", "quadrupole"); 3]
        };
        let detector = ("detector", "MS:1000253", "electron multiplier");
        let stem = &self.samples[0].name;
        let cut = stem.len().saturating_sub(EXTENSION.len());
        let mut h = Header {
            run: stem.get(..cut).unwrap_or(stem).to_string(),
            software: ("mzLab".into(), env!("CARGO_PKG_VERSION").into()),
            instrument: self.log.term().map(|(a, n)| (a.into(), n.into())),
            serial: self.log.serial.clone(),
            acquired: self.started.clone(),
            sample: text(&self.sample).map(|_| ("sample".into(), self.sample.clone())),
            sources: files.iter().map(|f| f.name.clone()).collect(),
            source_sha1: files.into_iter().filter_map(|f| f.sha1).collect(),
            components: source
                .into_iter()
                .chain(analyzers)
                .chain([detector])
                .map(part)
                .collect(),
            ..Header::default()
        };
        let document = self.document();
        h.run_params.push((method::USERPARAM.to_string(), document));
        Ok(Some(h))
    }

    fn scan_extra(&mut self, _c: usize, k: usize, _s: &Spectrum) -> SpectrumExtra {
        let Some(s) = self.spectra.get(k) else {
            return SpectrumExtra::default();
        };
        if let Some(t) = s.trap {
            return SpectrumExtra {
                window: (t.high > 0.0).then_some((t.low, t.high)),
                fill_ms: (t.fill_ms > 0.0).then_some(t.fill_ms),
                ..SpectrumExtra::default()
            };
        }
        let window = match (s.q1, s.q3) {
            (_, Window::Range(a, b)) | (Window::Range(a, b), _) => Some((a, b)),
            _ => None,
        };
        let kind = match (s.q1, s.q3) {
            (Window::Range(..), Window::One(_)) => {
                Some(("cv:MS:1000341", "precursor ion spectrum"))
            }
            (Window::Range(..), Window::Range(..)) => {
                Some(("cv:MS:1000326", "constant neutral loss spectrum"))
            }
            _ => None,
        };
        SpectrumExtra {
            window,
            ce: s.event.energy.filter(|_| s.level() == 2),
            product: match (s.q1, s.q3) {
                (Window::Range(..), Window::One(p)) => Some(p),
                _ => None,
            },
            params: kind
                .map(|(a, n)| (a.into(), n.into()))
                .into_iter()
                .collect(),
            ..SpectrumExtra::default()
        }
    }
}
