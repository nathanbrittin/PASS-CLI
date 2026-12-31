//! A `.t2d` file as a `Reader`: a run of one profile spectrum, with what its header says as `method/1`.

use super::spectrum::{Calibration, Kind, T2d, MAGIC};
use mzlab_core::error::{Error, Result};
use mzlab_core::method::{self, obj, text, Source, SrcFile, V};
use mzlab_core::method_fields::Field as MethodField;
use mzlab_core::mzml::{ChromKind, Chromatogram, Spectrum};
use mzlab_core::mzmlwrite::{Header, Precursore, SpectrumExtra};
use mzlab_core::readers::{
    ChromatogramEntry, Fiducia, Field, FileSet, Format, Limits, Losses, Member, Reader,
    ReaderEntry, Sample, ScanEntry, CONTRATTO, TRUNCATED,
};

const UNITS: &str = "number of detector counts";
/// The `id` of `ENTRY`.
const ID: &str = ENTRY.id;
const EXTENSION: &str = ".t2d";

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "sciex-t2d",
    contratto: CONTRATTO,
    estensioni: &[EXTENSION],
    riconosci: recognize,
    open,
};

/// A file named `.t2d` with the start of one; without it, it is a cut or damaged copy (`ONLY_HERE`).
fn recognize(fs: &mut FileSet) -> Fiducia {
    match fs.find(EXTENSION) {
        Some(i) if fs.testa(i, MAGIC.len()) == MAGIC => Fiducia::Si,
        _ => Fiducia::No,
    }
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let i = fs.find(EXTENSION).ok_or_else(|| fs.not_accepted())?;
    let mut file = fs.members.remove(i);
    let data = T2d::read(&mut file, limits)?;
    let name = file.name.rsplit(['/', '\\']).next().unwrap_or(&file.name);
    let samples = vec![Sample {
        id: 0,
        name: name.to_string(),
        scansioni: 1,
        size: None,
    }];
    Ok(Box::new(T2dReader {
        index: vec![entry(&data)],
        samples,
        sha1: None,
        file,
        data,
    }))
}

fn entry(d: &T2d) -> ScanEntry {
    let precursor = d.calibration.precursor().filter(|_| d.level() == 2);
    ScanEntry {
        id: "file=SRC1".into(),
        // the file has no time of acquisition
        rt: 0.0,
        livello: d.level(),
        // nor a polarity
        polarita: 0,
        tic: d.intensity.iter().map(|&y| f64::from(y)).sum(),
        base_peak: Some(f64::from(d.intensity.iter().copied().fold(0.0, f32::max))),
        filtro: match (d.kind, precursor) {
            (_, Some(p)) => format!("TOF MS2 {p:.4}"),
            (Kind::Linear, _) => "TOF MS linear".into(),
            (Kind::Reflector, _) => "TOF MS reflector".into(),
            _ => format!("TOF MS{}", if d.level() == 2 { "2" } else { "" }),
        },
        precursore: precursor,
        position: None,
    }
}

struct T2dReader {
    file: Member,
    data: T2d,
    index: Vec<ScanEntry>,
    samples: Vec<Sample>,
    sha1: Option<Option<String>>,
}

impl T2dReader {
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

    /// What the header says of the spectrum, with the names of this program.
    fn values(&self) -> Vec<(&'static str, String)> {
        let d = &self.data;
        let Calibration {
            equation,
            coefficients,
        } = &d.calibration;
        let list: Vec<String> = coefficients.iter().map(f64::to_string).collect();
        vec![
            (
                "mode",
                match d.kind {
                    Kind::Linear => "linear".into(),
                    Kind::Reflector => "reflector".into(),
                    Kind::MsMs => "MS/MS".into(),
                    Kind::Other(n) => format!("{n} (not known)"),
                },
            ),
            ("laser shots", d.shots.to_string()),
            ("sub-spectra", d.sub_spectra.to_string()),
            ("start time (ns)", d.start.to_string()),
            ("bin size (ns)", d.step.to_string()),
            ("calibration equation", equation.to_string()),
            ("calibration coefficients", list.join(", ")),
        ]
    }

    /// The `method/1` document.
    fn document(&mut self) -> String {
        let files = self.files();
        let src = Source {
            format: ID,
            files,
            sample: None,
        };
        let fields: Vec<MethodField> = self
            .values()
            .iter()
            .map(|(n, v)| MethodField::new("t2d:header", n, v))
            .collect();
        let doc = obj(vec![
            ("schema", Some(V::s(method::SCHEMA))),
            ("origin", method::origin(&src, None)),
            (
                "instrument",
                obj(vec![
                    ("manufacturer", text("SCIEX")),
                    ("series", text(&self.data.serial.to_string())),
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

impl Reader for T2dReader {
    fn format(&self) -> Format {
        Format::Altro(ID)
    }

    fn not_carried(&self) -> &'static [(&'static str, &'static str)] {
        crate::not_carried::SCIEX_T2D
    }

    fn samples(&self) -> &[Sample] {
        &self.samples
    }

    fn missing(&mut self, _c: usize) -> usize {
        usize::from(self.data.cut)
    }

    /// A file cut inside its spectrum keeps the points before the cut: the spectrum counts as declared and not read.
    fn losses(&mut self, c: usize) -> Result<Losses> {
        self.one(c)?;
        Ok(Losses::of(1, usize::from(!self.data.cut), TRUNCATED))
    }

    fn index(&mut self, c: usize) -> Result<&[ScanEntry]> {
        self.one(c)?;
        Ok(&self.index)
    }

    fn scan(&mut self, c: usize, k: usize) -> Result<Spectrum> {
        self.one(c)?;
        let e = self
            .index
            .get(k)
            .ok_or_else(|| Error::new("error.badIndex").with("k", k))?;
        Ok(Spectrum {
            index: k,
            id: e.id.clone(),
            level: e.livello,
            rt: e.rt,
            polarity: e.polarita,
            profile: true,
            filter: e.filtro.clone(),
            precursor: e.precursore,
            mz: self.data.mz.clone(),
            intensity: self.data.intensity.clone(),
            wide: None,
        })
    }

    fn scan_header(&mut self, c: usize, k: usize) -> Result<Vec<Field>> {
        self.one(c)?;
        if k > 0 {
            return Err(Error::new("error.badIndex").with("k", k));
        }
        let field = |(name, valore): (&str, String)| Field {
            name: name.into(),
            valore,
            unita: None,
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

    /// One point each: the total and the largest count of the spectrum.
    fn chromatogram(&mut self, c: usize, id: &str) -> Result<Chromatogram> {
        self.one(c)?;
        let e = &self.index[0];
        let (index, kind, y) = match id {
            "TIC" => (0, ChromKind::Tic, e.tic),
            "BPC" => (1, ChromKind::Bpc, e.base_peak.unwrap_or(0.0)),
            _ => return Err(Error::new("err.channel.unknown").with("id", id)),
        };
        Ok(Chromatogram {
            index,
            id: id.into(),
            kind,
            q1: None,
            q3: None,
            unit: UNITS.into(),
            time: vec![e.rt],
            intensity: vec![y],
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
        let mut h = Header {
            run: self.samples[0].name.clone(),
            software: ("mzLab".into(), env!("CARGO_PKG_VERSION").into()),
            instrument: Some(("MS:1000121".into(), "SCIEX instrument model".into())),
            serial: Some(self.data.serial.to_string()),
            sources: files.iter().map(|f| f.name.clone()).collect(),
            source_sha1: files.into_iter().filter_map(|f| f.sha1).collect(),
            components: [
                (
                    "source",
                    "MS:1000075",
                    "matrix-assisted laser desorption ionization",
                ),
                ("analyzer", "MS:1000084", "time-of-flight"),
            ]
            .map(part)
            .into(),
            ..Header::default()
        };
        let document = self.document();
        h.run_params.push((method::USERPARAM.to_string(), document));
        Ok(Some(h))
    }

    fn extra_mzml(&self, s: &Spectrum) -> SpectrumExtra {
        // no activation: the file does not say if there was gas in the cell
        let ion = |mz: f64| Precursore {
            selected_mz: Some(mz),
            iso_target: Some(mz),
            ..Precursore::default()
        };
        SpectrumExtra {
            precursors: s.precursor.map(ion).into_iter().collect(),
            params: vec![("laser shots".into(), self.data.shots.to_string())],
            ..SpectrumExtra::default()
        }
    }
}
