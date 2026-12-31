//! A `.peg` or `.smp` as a `Reader`: nominal masses (`peg`), or the peaks of the profiles of the newer files (`blob`).

use super::blob::Blob;
use super::peg::{self, Peg};
use super::{broken, u32_at, About, Sum};
use mzlab_core::centroids::{self, Buf, Params};
use mzlab_core::error::{Error, Result};
use mzlab_core::method::{self, obj, text, Source, SrcFile, V};
use mzlab_core::method_fields::Field as MethodField;
use mzlab_core::mzml::{ChromKind, Chromatogram, Spectrum};
use mzlab_core::mzmlwrite::{Header, SpectrumExtra};
use mzlab_core::readers::{
    ChromatogramEntry, Fiducia, Field, FileSet, Format, Limits, Losses, Member, Reader,
    ReaderEntry, Sample, ScanEntry, CONTRATTO, TRUNCATED,
};

/// The `id` of `ENTRY`.
const ID: &str = ENTRY.id;
const PEG: &str = ".peg";
const SMP: &str = ".smp";
/// The start of a `.smp`; the place of the run that ChromaTOF 4 put inside follows two bytes later, zero in the newer files.
const SMP_MAGIC: [u8; 4] = [0xCE, 0xC0, 0xC0, 0x1E];
/// The extension that goes before the run inside a `.smp`.
const INSIDE: u64 = 4;
const UNITS: &str = "number of detector counts";

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "leco",
    contratto: CONTRATTO,
    estensioni: &[PEG, SMP],
    riconosci: recognize,
    open,
};

/// Files that start as one of these; without that start it is a cut or damaged copy, or a `.smp` of another program (`ONLY_HERE`).
fn recognize(fs: &mut FileSet) -> Fiducia {
    let mut starts = |e: &str, magic: &[&[u8]]| {
        let i = fs.find(e)?;
        magic.contains(&&fs.testa(i, 4)[..]).then_some(i)
    };
    match starts(PEG, &peg::MAGIC).or_else(|| starts(SMP, &[&SMP_MAGIC])) {
        Some(_) => Fiducia::Si,
        None => Fiducia::No,
    }
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let i = fs.find(PEG).or_else(|| fs.find(SMP));
    let i = i.ok_or_else(|| fs.not_accepted())?;
    let mut file = fs.members.remove(i);
    let mut start = [0u8; 10];
    if file.dim < start.len() as u64 {
        return Err(broken("the file ends in its header"));
    }
    file.data.read_at(0, &mut start)?;
    let inside = u64::from(u32_at(&start, 6));
    let data = match start.starts_with(&SMP_MAGIC) {
        true if inside == 0 => Data::Profiles(Blob::read(&mut file, limits)?),
        true => {
            let base = inside + INSIDE;
            let mut magic = [0u8; 4];
            if base + 4 <= file.dim {
                file.data.read_at(base, &mut magic)?;
            }
            if !peg::MAGIC.contains(&&magic[..]) {
                return Err(broken("no run inside the .smp"));
            }
            Data::Masses(Peg::read(&mut file, base, limits)?)
        }
        false => Data::Masses(Peg::read(&mut file, 0, limits)?),
    };
    let name = file.name.rsplit(['/', '\\']).next().unwrap_or(&file.name);
    let samples = vec![Sample {
        id: 0,
        name: name.to_string(),
        scansioni: data.spectra(),
        size: None,
    }];
    Ok(Box::new(LecoReader {
        file,
        data,
        index: Vec::new(),
        samples,
        sha1: None,
        pick: None,
        buf: Buf::default(),
    }))
}

enum Data {
    Masses(Peg),
    Profiles(Blob),
}

impl Data {
    fn about(&self) -> &About {
        match self {
            Data::Masses(p) => &p.about,
            Data::Profiles(b) => &b.about,
        }
    }

    fn spectra(&self) -> usize {
        match self {
            Data::Masses(p) => p.spectra(),
            Data::Profiles(b) => b.sums.len(),
        }
    }
}

struct LecoReader {
    file: Member,
    data: Data,
    /// Empty until it is asked for: the sums of a `.peg` need the whole matrix.
    index: Vec<ScanEntry>,
    samples: Vec<Sample>,
    sha1: Option<Option<String>>,
    /// How the profiles become centroids, from `PROBES` of them; empty until a profile is asked for.
    pick: Option<Params>,
    buf: Buf,
}

/// Profiles spread over the run that say how wide its peaks are.
pub(super) const PROBES: usize = 8;
/// Width of a peak (Da) of a run with too few of them to measure it: that of the unit resolution of a Pegasus.
const WIDTH: f64 = 0.7;
/// Least width of a peak, in steps of the grid.
const TAILED: f64 = 4.0;

/// The peaks `found`, in the order of their m/z, with those nearer than a width to the one before joined to it: the instrument does not tell them apart.
fn joined(found: impl Iterator<Item = (f64, f64)>, width: f64) -> (Vec<f64>, Vec<f32>) {
    let mut out: Vec<(f64, f64)> = Vec::new();
    for (mz, area) in found {
        match out.last_mut() {
            Some(last) if mz - last.0 < width && last.1 + area > 0.0 => {
                last.0 = (last.0 * last.1 + mz * area) / (last.1 + area);
                last.1 += area;
            }
            _ => out.push((mz, area)),
        }
    }
    out.into_iter().map(|(mz, area)| (mz, area as f32)).unzip()
}

impl LecoReader {
    fn one(&self, c: usize) -> Result<()> {
        (c == 0)
            .then_some(())
            .ok_or_else(|| Error::new("error.badIndex").with("c", c))
    }

    fn rows(&mut self) -> Result<&[ScanEntry]> {
        if self.index.is_empty() {
            let owned;
            let (sums, about, source) = match &mut self.data {
                Data::Masses(p) => {
                    owned = p.sums(&mut self.file)?;
                    (&owned, &p.about, None)
                }
                Data::Profiles(b) => (&b.sums, &b.about, Some(&b.source)),
            };
            let entry = |(i, &(tic, top)): (usize, &Sum)| {
                let i = source.map_or(i, |numbers| numbers[i]);
                ScanEntry {
                    id: format!("scan={}", i + 1),
                    rt: about.minutes(i),
                    livello: 1,
                    // electron ionization makes positive ions, and the netCDF exports say so
                    polarita: 1,
                    tic,
                    base_peak: Some(top),
                    filtro: "TOF MS".into(),
                    precursore: None,
                    position: None,
                }
            };
            self.index = sums.iter().enumerate().map(entry).collect();
        }
        Ok(&self.index)
    }

    /// The profile of spectrum `k`; `None` in a file of integer masses.
    fn profile(&mut self, k: usize) -> Result<Option<Vec<f64>>> {
        match &mut self.data {
            Data::Masses(_) => Ok(None),
            Data::Profiles(b) => {
                let y = b.points(&mut self.file, k)?;
                Ok(Some(y.into_iter().map(f64::from).collect()))
            }
        }
    }

    fn pick(&mut self) -> Result<Params> {
        if let Some(p) = &self.pick {
            return Ok(p.clone());
        }
        let n = self.data.spectra();
        let probes = n.min(PROBES);
        // a damaged one says nothing of the others
        let seen: Vec<Vec<f64>> = (0..probes)
            .filter_map(|i| {
                self.profile((((2 * i + 1) as u64 * n as u64) / (2 * probes) as u64) as usize)
                    .ok()?
            })
            .collect();
        let mz = match &self.data {
            Data::Masses(_) => &[],
            Data::Profiles(b) => b.mz.as_slice(),
        };
        let scans: Vec<(&[f64], &[f64])> = seen.iter().map(|y| (mz, y.as_slice())).collect();
        let mut p = centroids::estimate(&scans, WIDTH).params;
        // the netCDF exports of ChromaTOF give the areas of the same peaks, and a steadier ratio to them than to the heights
        p.area = true;
        // the sides of these peaks fall slowly: at the width of the top alone each tail is taken for a second peak
        p.w = p.w.max(TAILED * p.step);
        self.pick = Some(p.clone());
        Ok(p)
    }

    /// The m/z and the areas of the peaks of spectrum `k`.
    fn peaks(&mut self, k: usize) -> Result<(Vec<f64>, Vec<f32>)> {
        if let Data::Masses(p) = &mut self.data {
            return p.peaks(&mut self.file, k);
        }
        let how = self.pick()?;
        let y = self.profile(k)?.unwrap_or_default();
        let Data::Profiles(b) = &self.data else {
            return Ok(Default::default());
        };
        let found = centroids::centroids(&b.mz, &y, &how, &mut self.buf);
        Ok(joined(found.iter().map(|c| (c.mz, c.value)), how.w))
    }

    fn spectrum(
        &mut self,
        k: usize,
        profile: bool,
        (mz, intensity): (Vec<f64>, Vec<f32>),
    ) -> Result<Spectrum> {
        let e = self.rows()?.get(k).cloned();
        let e = e.ok_or_else(|| Error::new("error.badIndex").with("k", k))?;
        Ok(Spectrum {
            index: k,
            id: e.id,
            level: e.livello,
            rt: e.rt,
            polarity: e.polarita,
            profile,
            filter: e.filtro,
            precursor: None,
            mz,
            intensity,
            wide: None,
        })
    }

    fn known(&self, c: usize, k: usize) -> Result<()> {
        self.one(c)?;
        (k < self.data.spectra())
            .then_some(())
            .ok_or_else(|| Error::new("error.badIndex").with("k", k))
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

    /// What the file says of the acquisition: a name, a value and its unit.
    fn values(&self) -> Vec<(&'static str, String, &'static str)> {
        let a = self.data.about();
        let mut out = vec![
            ("spectra", a.declared.to_string(), ""),
            ("spectra per second", (1.0 / a.interval).to_string(), "Hz"),
            ("time of the first spectrum", a.start.to_string(), "s"),
            ("first mass", a.masses.0.to_string(), "m/z"),
            ("last mass", a.masses.1.to_string(), "m/z"),
        ];
        if let Data::Masses(p) = &self.data {
            out.push(("masses", p.declared.to_string(), ""));
            if p.masses < p.declared {
                out.push(("masses in the file", p.masses.to_string(), ""));
            }
        }
        if let Data::Profiles(b) = &self.data {
            out.push(("points of a spectrum", b.mz.len().to_string(), ""));
            if b.whole < self.data.spectra() {
                out.push(("spectra with every mass", b.whole.to_string(), ""));
            }
        }
        let more = [
            ("modulation time", a.modulation, "s"),
            ("detector voltage", a.detector_volts, "V"),
        ];
        out.extend(
            more.into_iter()
                .filter_map(|(n, v, u)| Some((n, v?.to_string(), u))),
        );
        out
    }

    /// The `method/1` document.
    fn document(&mut self) -> String {
        let files = self.files();
        let src = Source {
            format: ID,
            files,
            sample: None,
        };
        let about = self.data.about();
        let fields: Vec<MethodField> = self
            .values()
            .iter()
            .map(|(n, v, u)| MethodField::new("leco:header", n, v).unit(u))
            .collect();
        let program = obj(vec![
            ("name", text("ChromaTOF")),
            ("version", about.version.as_deref().and_then(text)),
        ]);
        let doc = obj(vec![
            ("schema", Some(V::s(method::SCHEMA))),
            ("origin", method::origin(&src, about.acquired.as_deref())),
            (
                "instrument",
                obj(vec![
                    ("manufacturer", text("LECO")),
                    ("model", about.pegasus.then(|| text("Pegasus")).flatten()),
                    ("software", program.map(|p| V::Arr(vec![p]))),
                ]),
            ),
            (
                "fields",
                Some(V::Arr(
                    fields.iter().filter_map(MethodField::json).collect(),
                )),
            ),
        ]);
        doc.map_or_else(String::new, |d| d.json())
    }
}

impl Reader for LecoReader {
    fn format(&self) -> Format {
        Format::Altro(ID)
    }

    fn not_carried(&self) -> &'static [(&'static str, &'static str)] {
        crate::not_carried::LECO
    }

    fn samples(&self) -> &[Sample] {
        &self.samples
    }

    fn missing(&mut self, _c: usize) -> usize {
        self.data.about().declared - self.data.spectra()
    }

    /// A cut `.peg` lacks the highest masses of every spectrum: they are all there, and the file ends before its end. A cut profile file lacks the last
    /// spectra, and the ones before them have only part of their masses: `spectra with every mass` counts the others.
    fn losses(&mut self, c: usize) -> Result<Losses> {
        self.one(c)?;
        Ok(match &self.data {
            Data::Masses(p) => Losses::complete(p.spectra()).with_cut_end(p.cut),
            Data::Profiles(b) => {
                let listed = self.data.spectra();
                let cause = if b.damaged {
                    mzlab_core::readers::SPECTRUM_DAMAGED
                } else {
                    TRUNCATED
                };
                Losses::of(b.about.declared, listed, cause).with_cut_end(b.cut || b.whole < listed)
            }
        })
    }

    fn index(&mut self, c: usize) -> Result<&[ScanEntry]> {
        self.one(c)?;
        self.rows()
    }

    /// The peaks. The points of a profile are 100 times as many and take that much more room in the browser: `scan_profile` gives them.
    fn scan(&mut self, c: usize, k: usize) -> Result<Spectrum> {
        self.known(c, k)?;
        let peaks = self.peaks(k)?;
        self.spectrum(k, false, peaks)
    }

    fn scan_profile(&mut self, c: usize, k: usize) -> Result<Option<Spectrum>> {
        self.known(c, k)?;
        let Data::Profiles(b) = &mut self.data else {
            return Ok(None);
        };
        let y = b.points(&mut self.file, k)?;
        let mz = b.mz.clone();
        self.spectrum(k, true, (mz, y)).map(Some)
    }

    fn scan_header(&mut self, c: usize, k: usize) -> Result<Vec<Field>> {
        self.known(c, k)?;
        let field = |(name, valore, unit): (&str, String, &str)| Field {
            name: name.into(),
            valore,
            unita: (!unit.is_empty()).then(|| unit.into()),
            cv: None,
        };
        Ok(self.values().into_iter().map(field).collect())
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

    fn chromatogram(&mut self, c: usize, id: &str) -> Result<Chromatogram> {
        self.one(c)?;
        let (index, kind) = match id {
            "TIC" => (0, ChromKind::Tic),
            "BPC" => (1, ChromKind::Bpc),
            _ => return Err(Error::new("err.channel.unknown").with("id", id)),
        };
        let rows = self.rows()?;
        let value = |e: &ScanEntry| match index {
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
            time: rows.iter().map(|e| e.rt).collect(),
            intensity: rows.iter().map(value).collect(),
        })
    }

    fn method(&mut self, c: usize) -> Result<String> {
        self.one(c)?;
        Ok(self.document())
    }

    fn mzml_header(&mut self, c: usize) -> Result<Option<Header>> {
        self.one(c)?;
        let files = self.files();
        let part = |(a, b, c): (&str, &str, &str)| (a.to_string(), b.to_string(), c.to_string());
        let about = self.data.about();
        let model = match about.pegasus {
            true => ("MS:1001803", "Pegasus"),
            false => ("MS:1001800", "LECO instrument model"),
        };
        let name = &self.samples[0].name;
        let run = name
            .rsplit_once('.')
            .map_or(name.as_str(), |(stem, _)| stem);
        let program = about.version.clone().map(|v| {
            let term = "ChromaTOF software".to_string();
            ("MS:1001799".to_string(), term, v)
        });
        let mut h = Header {
            run: run.to_string(),
            software: ("mzLab".into(), env!("CARGO_PKG_VERSION").into()),
            extra_software: program.into_iter().collect(),
            instrument: Some((model.0.into(), model.1.into())),
            acquired: about.acquired.clone(),
            sources: files.iter().map(|f| f.name.clone()).collect(),
            source_sha1: files.into_iter().filter_map(|f| f.sha1).collect(),
            components: [
                ("source", "MS:1000389", "electron ionization"),
                // not MS:1000084: that term means high resolution to mzLab, and a Pegasus has unit resolution. The peaks say which it is.
                ("analyzer", "MS:1000443", "TOF"),
                ("detector", "MS:1000253", "electron multiplier"),
            ]
            .map(part)
            .into(),
            // the peaks of a profile are worked out here, those of a `.peg` are the ones of the file
            centroided: matches!(self.data, Data::Profiles(_)),
            ..Header::default()
        };
        let modulation = about
            .modulation
            .map(|p| ("modulation time (s)".into(), p.to_string()));
        h.run_params.extend(modulation);
        let document = self.document();
        h.run_params.push((method::USERPARAM.to_string(), document));
        Ok(Some(h))
    }

    fn extra_mzml(&self, _s: &Spectrum) -> SpectrumExtra {
        SpectrumExtra {
            window: Some(self.data.about().masses),
            ..SpectrumExtra::default()
        }
    }
}
