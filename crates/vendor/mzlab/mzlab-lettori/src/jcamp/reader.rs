//! A labelled text file as a `Reader`: a run with one scan per spectrum, in the order of the file.

use super::header::{minutes, own, polarity, About};
use super::text::{self, Contents};
use crate::exchange::named;
use mzlab_core::error::{Error, Result};
use mzlab_core::method::{self, SrcFile};
use mzlab_core::mzml::{ChromKind, Chromatogram, Spectrum};
use mzlab_core::mzmlwrite::{Header, SpectrumExtra};
use mzlab_core::readers::{
    ChromatogramEntry, Fiducia, Field, FileSet, Format, Limits, Losses, Member, Reader,
    ReaderEntry, Sample, ScanEntry, CONTRATTO, TRUNCATED,
};

const UNITS: &str = "number of detector counts";
/// The `id` of `ENTRY`.
const ID: &str = ENTRY.id;
const EXTENSIONS: [&str; 5] = [".jpf", ".jsp", ".jdx", ".dx", ".jcamp"];
/// The bytes in which the first label must come.
const HEAD: usize = 4096;

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "jcamp",
    contratto: CONTRATTO,
    estensioni: &EXTENSIONS,
    riconosci: recognize,
    open,
};

fn member(fs: &FileSet) -> Option<usize> {
    EXTENSIONS.iter().find_map(|e| fs.find(e))
}

/// The name and the first label: `.dx` is also the ending of other files (OpenLab, OpenDX).
fn recognize(fs: &mut FileSet) -> Fiducia {
    match member(fs) {
        Some(i) if text::starts(&fs.testa(i, HEAD)) => Fiducia::Si,
        _ => Fiducia::No,
    }
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let i = member(&fs).ok_or_else(|| fs.not_accepted())?;
    let mut file = fs.members.remove(i);
    let name = file.name.rsplit(['/', '\\']).next().unwrap_or(&file.name);
    let name = name.to_string();
    let data = text::contents(&mut *file.data, file.dim, limits).map_err(|e| named(e, &name))?;
    if data.spectra.is_empty() {
        let e = match (data.lost, &data.form, &data.other) {
            (0, Some(form), _) => super::broken(format!("points written as {form}")),
            (0, None, Some(kind)) => Error::new("err.file.notMass")
                .with("name", &name)
                .with("kind", kind),
            _ => super::broken("no spectrum with points"),
        };
        return Err(named(e, &name));
    }
    let about = About::new(&data);
    let times: Vec<Option<f64>> = data.spectra.iter().map(|e| minutes(&e.labels)).collect();
    let index = data.spectra.iter().zip(&times).enumerate();
    let index = index.map(|(k, (e, t))| ScanEntry {
        id: format!("scan={}", k + 1),
        rt: t.unwrap_or(0.0),
        livello: 1,
        polarita: polarity(&e.labels),
        tic: e.total,
        base_peak: Some(f64::from(e.highest)),
        filtro: String::new(),
        precursore: None,
        position: None,
    });
    Ok(Box::new(Jcamp {
        index: index.collect(),
        samples: vec![Sample {
            id: 0,
            name,
            scansioni: data.spectra.len(),
            size: None,
        }],
        timed: times.iter().any(Option::is_some),
        sha1: None,
        file,
        data,
        about,
    }))
}

struct Jcamp {
    file: Member,
    data: Contents,
    about: About,
    index: Vec<ScanEntry>,
    samples: Vec<Sample>,
    /// Some spectrum states its time.
    timed: bool,
    sha1: Option<Option<String>>,
}

impl Jcamp {
    fn one(&self, c: usize) -> Result<()> {
        (c == 0)
            .then_some(())
            .ok_or_else(|| Error::new("error.badIndex").with("c", c))
    }

    fn sum(&mut self) -> Option<String> {
        let m = &mut self.file;
        let sum = self.sha1.get_or_insert_with(|| {
            let known = m.sha1.clone();
            known.or_else(|| method::sha1_dyn(&mut *m.data, m.dim).ok())
        });
        sum.clone()
    }

    fn document(&mut self) -> String {
        let file = SrcFile {
            sha1: self.sum(),
            name: self.file.name.clone(),
            bytes: self.file.dim,
        };
        self.about.document(ID, vec![file])
    }

    /// The spectra with points missing, and those left out whole.
    fn short(&self) -> usize {
        self.data.spectra.iter().filter(|e| e.partial).count() + self.data.lost
    }
}

impl Reader for Jcamp {
    fn format(&self) -> Format {
        Format::Altro(ID)
    }

    fn not_carried(&self) -> &'static [(&'static str, &'static str)] {
        crate::not_carried::JCAMP
    }

    fn samples(&self) -> &[Sample] {
        &self.samples
    }

    fn missing(&mut self, _c: usize) -> usize {
        self.short()
    }

    /// A spectrum cut or damaged inside its points keeps those before: it counts as declared and not read.
    fn losses(&mut self, c: usize) -> Result<Losses> {
        self.one(c)?;
        let all = self.data.spectra.len() + self.data.lost;
        Ok(Losses::of(all, all - self.short(), TRUNCATED).with_no_times(!self.timed))
    }

    fn index(&mut self, c: usize) -> Result<&[ScanEntry]> {
        self.one(c)?;
        Ok(&self.index)
    }

    fn scan(&mut self, c: usize, k: usize) -> Result<Spectrum> {
        self.one(c)?;
        let (Some(e), Some(s)) = (self.index.get(k), self.data.spectra.get(k)) else {
            return Err(Error::new("error.badIndex").with("k", k));
        };
        let (mz, intensity) = text::points(&mut *self.file.data, s)?;
        Ok(Spectrum {
            index: k,
            id: e.id.clone(),
            level: e.livello,
            rt: e.rt,
            polarity: e.polarita,
            profile: s.profile,
            filter: String::new(),
            precursor: None,
            mz,
            intensity,
            wide: None,
        })
    }

    /// Every label of the spectrum that is not only the layout of its points.
    fn scan_header(&mut self, c: usize, k: usize) -> Result<Vec<Field>> {
        self.one(c)?;
        let e = self.data.spectra.get(k);
        let e = e.ok_or_else(|| Error::new("error.badIndex").with("k", k))?;
        let field = |l: &text::Label| Field {
            name: l.name.clone(),
            valore: l.value.clone(),
            unita: None,
            cv: None,
        };
        Ok(own(e, &[]).map(field).collect())
    }

    fn chromatograms(&mut self, c: usize) -> Result<Vec<ChromatogramEntry>> {
        self.one(c)?;
        let one = |(id, tipo): (&str, ChromKind)| ChromatogramEntry {
            id: id.into(),
            tipo,
            unita: UNITS.into(),
            terms: Default::default(),
        };
        Ok([("TIC", ChromKind::Tic), ("BPC", ChromKind::Bpc)]
            .map(one)
            .into())
    }

    /// The total and the highest intensity of each spectrum.
    fn chromatogram(&mut self, c: usize, id: &str) -> Result<Chromatogram> {
        self.one(c)?;
        let (index, kind) = match id {
            "TIC" => (0, ChromKind::Tic),
            "BPC" => (1, ChromKind::Bpc),
            _ => return Err(Error::new("err.channel.unknown").with("id", id)),
        };
        let y = |e: &ScanEntry| {
            if index == 0 {
                e.tic
            } else {
                e.base_peak.unwrap_or(0.0)
            }
        };
        Ok(Chromatogram {
            index,
            id: id.into(),
            kind,
            q1: None,
            q3: None,
            unit: UNITS.into(),
            time: self.index.iter().map(|e| e.rt).collect(),
            intensity: self.index.iter().map(y).collect(),
        })
    }

    fn method(&mut self, c: usize) -> Result<String> {
        self.one(c)?;
        Ok(self.document())
    }

    fn mzml_header(&mut self, c: usize) -> Result<Option<Header>> {
        self.one(c)?;
        let (sum, document) = (self.sum(), self.document());
        Ok(Some(self.about.header(
            &self.samples[0].name,
            sum,
            document,
        )))
    }

    fn extra_mzml(&self, s: &Spectrum) -> SpectrumExtra {
        let labels = self.data.spectra.get(s.index);
        SpectrumExtra {
            params: labels.map_or_else(Vec::new, |e| {
                own(e, &self.about.labels)
                    .map(|l| (l.name.clone(), l.value.clone()))
                    .collect()
            }),
            untimed: !self.timed,
            ..SpectrumExtra::default()
        }
    }
}
