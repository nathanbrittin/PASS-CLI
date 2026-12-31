//! An FT-ICR run whose spectra are in the `.mcf` containers of ftmsControl and that has no `analysis.baf` (docs/agenti/bruker-mcf.md): an image of a solariX. The index gives the
//! totals, so nothing of the spectra is read at opening; the points come from the profile, or from the lines of a run that keeps them alone.

use super::broken;
use super::container::{Container, Spectrum as Place};
use super::icr_header::IcrHeader;
use super::index::{self, Names};
use super::params::Params;
use crate::brukerbaf::blocks::without_gaps;
use mzlab_core::error::{Error, Result};
use mzlab_core::method::{sha1_dyn, SrcFile};
use mzlab_core::mzml::{ChromKind, Chromatogram, Spectrum};
use mzlab_core::mzmlwrite::{Header, SpectrumExtra};
use mzlab_core::readers::{
    ChromatogramEntry, Fiducia, Field, FileSet, Format, Limits, Losses, Member, Reader,
    ReaderEntry, Sample, ScanEntry, CONTRATTO, TRUNCATED,
};
use mzlab_core::sortc::SortC as _;

const UNITS: &str = "Arbitrary Intensity Units";
/// The `id` of `ENTRY`.
const ID: &str = ENTRY.id;

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "bruker-mcf",
    contratto: CONTRATTO,
    estensioni: &[".d"],
    riconosci: recognize,
    open,
};

fn recognize(fs: &mut FileSet) -> Fiducia {
    match index::is_icr(fs, &Limits::desktop()) {
        true => Fiducia::Si,
        false => Fiducia::No,
    }
}

fn open(fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    IcrReader::open(fs, limits).map(|r| Box::new(r) as Box<dyn Reader>)
}

struct IcrReader {
    members: Vec<Member>,
    limits: Limits,
    /// In the order of time, as `index`.
    spectra: Vec<Place>,
    index: Vec<ScanEntry>,
    samples: Vec<Sample>,
    names: Names,
    header: IcrHeader,
    /// The members the mzML names.
    sources: Vec<usize>,
    /// Spectra whose data are not in the files.
    missing: usize,
    sha1: Option<Vec<Option<String>>>,
}

/// What the points are: m/z, heights, and whether they are a profile.
type Points = (Vec<f64>, Vec<f64>, bool);

fn points(s: &Place, members: &mut [Member], names: &Names, limits: &Limits) -> Result<Points> {
    let law = s.masses(members, names, limits)?;
    let profile = s.profile(members, limits)?.map(|y| without_gaps(&y));
    let (x, y, whole) = match profile.filter(|(_, y)| !y.is_empty()) {
        Some((x, y)) => (x, y, true),
        None => {
            let (x, y) = s.lines(members, limits)?;
            (x, y, false)
        }
    };
    let mz: Vec<f64> = x.iter().map(|&i| law.mz(i)).collect();
    let real = |v: &[f64]| v.iter().all(|x| x.is_finite());
    // the heights are written as 32-bit numbers
    let fits = y.iter().all(|&v| (v as f32).is_finite());
    if !mz.is_sorted() || !real(&mz) || !fits {
        return Err(broken("the points of a spectrum are not in order"));
    }
    Ok((mz, y, whole))
}

fn entry(s: &Place) -> ScanEntry {
    let f = &s.facts;
    let level = f.level.map_or(1, |l| l.clamp(0, 8) as u8 + 1);
    let ion = f.ion.filter(|m| level > 1 && *m > 0.0);
    ScanEntry {
        id: format!("uuid={}", s.id()),
        rt: f.seconds.unwrap_or(0.0) / 60.0,
        livello: level,
        polarita: match f.polarity {
            Some(0) => 1,
            Some(1) => -1,
            _ => 0,
        },
        tic: f.total.unwrap_or(0.0),
        base_peak: f.top,
        filtro: match (level, ion) {
            (1, _) => "FTICR MS".into(),
            (l, Some(m)) => format!("FTICR MS{l} {m:.4}"),
            (l, None) => format!("FTICR MS{l}"),
        },
        precursore: ion,
        position: None,
    }
}

impl IcrReader {
    fn open(mut fs: FileSet, limits: &Limits) -> Result<IcrReader> {
        let Container {
            names,
            mut spectra,
            members: sources,
            about,
            serial,
        } = Container::open(&mut fs, limits)?;
        let mut members = fs.members;
        let all = spectra.len();
        spectra.retain(|s| s.is_whole(&members));
        if spectra.is_empty() {
            return Err(broken("no spectrum"));
        }
        for s in &mut spectra {
            // the index of every run seen has the totals; without them they are those of the points
            if s.facts.total.is_none() || s.facts.top.is_none() {
                let y = points(s, &mut members, &names, limits).map_or(Vec::new(), |p| p.1);
                s.facts.total = Some(y.iter().sum());
                s.facts.top = Some(y.iter().copied().fold(0.0, f64::max));
            }
        }
        let time = |s: &Place| s.facts.seconds.unwrap_or(0.0);
        spectra.sortc_by(|a, b| time(a).total_cmp(&time(b)));
        let first = spectra[0].params(&mut members, &names, limits);
        let first = first.unwrap_or_else(|_| Params::of(Vec::new()));
        let spots = spectra.iter().any(|s| s.facts.spot.is_some());
        let name = members[sources[0]].name.replace('\\', "/");
        let folder = name.rsplit_once('/').map_or("", |x| x.0).to_string();
        Ok(IcrReader {
            header: IcrHeader::new(&about, serial, &first, spots),
            samples: vec![Sample {
                id: 0,
                name: folder,
                scansioni: spectra.len(),
                size: None,
            }],
            index: spectra.iter().map(entry).collect(),
            missing: all - spectra.len(),
            limits: *limits,
            members,
            spectra,
            names,
            sources,
            sha1: None,
        })
    }

    fn one(&self, c: usize) -> Result<()> {
        (c == 0)
            .then_some(())
            .ok_or_else(|| Error::new("error.badIndex").with("c", c))
    }

    fn spectrum(&self, k: usize) -> Result<Place> {
        let s = self.spectra.get(k).cloned();
        s.ok_or_else(|| Error::new("error.badIndex").with("k", k))
    }

    fn files(&mut self) -> Vec<SrcFile> {
        let (members, sources) = (&mut self.members, &self.sources);
        let sums = self.sha1.get_or_insert_with(|| {
            let one = |i: &usize| {
                let m = &mut members[*i];
                let known = m.sha1.clone();
                known.or_else(|| sha1_dyn(&mut *m.data, m.dim).ok())
            };
            sources.iter().map(one).collect()
        });
        let file = |(i, sha1): (&usize, &Option<String>)| SrcFile {
            name: members[*i].name.clone(),
            sha1: sha1.clone(),
            bytes: members[*i].dim,
        };
        sources.iter().zip(sums.iter()).map(file).collect()
    }

    fn sample(&self) -> String {
        let name = &self.samples[0].name;
        name.rsplit('/').next().unwrap_or(name).to_string()
    }
}

impl Reader for IcrReader {
    fn format(&self) -> Format {
        Format::Altro(ID)
    }

    fn not_carried(&self) -> &'static [(&'static str, &'static str)] {
        crate::not_carried::BRUKER_MCF
    }

    fn samples(&self) -> &[Sample] {
        &self.samples
    }

    fn missing(&mut self, _c: usize) -> usize {
        self.missing
    }

    fn losses(&mut self, c: usize) -> Result<Losses> {
        self.one(c)?;
        let n = self.spectra.len();
        // they are out of the index: the engine of the site takes `SPECTRUM_DAMAGED` as scans that are in it with no points
        Ok(Losses::of(n + self.missing, n, TRUNCATED))
    }

    fn index(&mut self, c: usize) -> Result<&[ScanEntry]> {
        self.one(c)?;
        Ok(&self.index)
    }

    fn scan(&mut self, c: usize, k: usize) -> Result<Spectrum> {
        self.one(c)?;
        let s = self.spectrum(k)?;
        let (mz, y, profile) = points(&s, &mut self.members, &self.names, &self.limits)?;
        let e = &self.index[k];
        Ok(Spectrum {
            index: k,
            id: e.id.clone(),
            level: e.livello,
            rt: e.rt,
            polarity: e.polarita,
            profile,
            filter: e.filtro.clone(),
            precursor: e.precursore,
            mz,
            intensity: y.iter().map(|&v| v as f32).collect(),
            wide: None,
        })
    }

    /// Every parameter of the spectrum with one value.
    fn scan_header(&mut self, c: usize, k: usize) -> Result<Vec<Field>> {
        self.one(c)?;
        let p = self
            .spectrum(k)?
            .params(&mut self.members, &self.names, &self.limits)?;
        let field = |(name, value): (&str, &str)| Field {
            name: name.to_string(),
            valore: value.to_string(),
            unita: None,
            cv: None,
        };
        Ok(p.scalars().map(field).collect())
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

    /// The totals of the MS spectra (of every spectrum in a run with none), as the instrument wrote them.
    fn chromatogram(&mut self, c: usize, id: &str) -> Result<Chromatogram> {
        self.one(c)?;
        let (index, kind) = match id {
            "TIC" => (0, ChromKind::Tic),
            "BPC" => (1, ChromKind::Bpc),
            _ => return Err(Error::new("err.channel.unknown").with("id", id)),
        };
        let ms1 = self.index.iter().any(|e| e.livello == 1);
        let rows = || self.index.iter().filter(|e| !ms1 || e.livello == 1);
        let y = |e: &ScanEntry| match index {
            0 => e.tic,
            _ => e.base_peak.unwrap_or(0.0),
        };
        Ok(Chromatogram {
            index,
            id: id.into(),
            kind,
            q1: None,
            q3: None,
            unit: UNITS.into(),
            time: rows().map(|e| e.rt).collect(),
            intensity: rows().map(y).collect(),
        })
    }

    fn method(&mut self, c: usize) -> Result<String> {
        self.one(c)?;
        let f = self.files();
        Ok(self.header.document(&self.sample(), f))
    }

    fn mzml_header(&mut self, c: usize) -> Result<Option<Header>> {
        self.one(c)?;
        let f = self.files();
        Ok(Some(self.header.mzml(&self.sample(), f)))
    }

    /// The sums are the instrument's own (of its lines, also when the profile is written), as for an `analysis.baf`.
    fn extra_mzml(&self, s: &Spectrum) -> SpectrumExtra {
        let Some(f) = self.spectra.get(s.index).map(|p| &p.facts) else {
            return SpectrumExtra::default();
        };
        let top = (0..s.mz.len())
            .max_by(|&a, &b| s.intensity[a].total_cmp(&s.intensity[b]).then(b.cmp(&a)));
        let spot = f.spot.clone().map(|v| ("spot".to_string(), v));
        let pixel = f.spot.as_deref().and_then(super::listing::pixel);
        SpectrumExtra {
            params: spot
                .into_iter()
                .chain(pixel.into_iter().flatten())
                .collect(),
            tic: f.total.filter(|t| *t > 0.0),
            base_peak: top
                .zip(f.top.filter(|t| *t > 0.0))
                .map(|(i, t)| (s.mz[i], t)),
            ..SpectrumExtra::default()
        }
    }
}
