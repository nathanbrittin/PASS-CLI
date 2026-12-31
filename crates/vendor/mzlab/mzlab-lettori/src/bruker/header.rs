//! What a timsTOF run says about itself outside its spectra: `GlobalMetadata`, the properties of the first frame and the calibrations become the `method/1` document and the header of
//! the mzML we write. Every key of `GlobalMetadata` goes into `fields` (nothing is lost); names, serials and paths are marked `identity`.

use super::tables::Data;

use mzlab_core::method::{self, obj, text, Source, SrcFile, V};

use mzlab_core::method_fields::Field;

use mzlab_core::mzmlwrite::Header;

/// The most fields kept from a run.
const FIELDS_MAX: usize = 2000;

impl BrukerHeader {
    pub fn read(d: &Data, tsf: bool) -> BrukerHeader {
        let m = |k: &str| {
            d.meta
                .get(k)
                .map(|v| v.trim().to_string())
                .filter(|v| !v.is_empty())
        };
        let mut t = BrukerHeader {
            pixel_size: d.pixel_size,
            model: m("InstrumentName"),
            series: m("InstrumentSerialNumber"),
            maker: m("InstrumentVendor"),
            software: m("AcquisitionSoftware").map(|s| (s, m("AcquisitionSoftwareVersion"))),
            firmware: m("AcquisitionFirmwareVersion"),
            created: m("AcquisitionDateTime"),
            user: m("OperatorName"),
            sample: m("SampleName"),
            tsf,
            damaged: d.damaged.clone(),
            log: d.log.clone(),
            ..BrukerHeader::default()
        };
        let mut add = |c: Field, id: bool| {
            if t.fields.len() < FIELDS_MAX {
                t.fields.push(if id { c.id() } else { c });
            }
        };
        for (k, v) in d.meta.iter().filter(|(_, v)| !v.trim().is_empty()) {
            let c = Field::new("bruker:global", k, v.trim());
            let c = match k.as_str() {
                "OperatorName" => c.map("operator.user"),
                "SampleName" => c.map("sample.name"),
                "InstrumentName" => c.map("instrument.model"),
                "InstrumentSerialNumber" => c.map("instrument.series"),
                _ => c,
            };
            add(c, identity(k));
        }
        for (k, v, u) in &d.proprieta {
            add(Field::new("bruker:proprieta", k, v).unit(u), identity(k));
        }
        for (k, v) in &d.tims {
            add(Field::new("bruker:TimsCalibration", k, v), false);
        }
        for (k, v) in &d.recalibration {
            add(Field::new("bruker:CalibrationState", k, v), false);
        }
        if let Some(c) = d.frames.first().and_then(|f| d.cal.get(&f.cal)) {
            add(
                Field::new("bruker:MzCalibration", "ModelType", c.model),
                false,
            );
            add(
                Field::new("bruker:MzCalibration", "DigitizerTimebase", c.timebase),
                false,
            );
            add(
                Field::new("bruker:MzCalibration", "DigitizerDelay", c.delay),
                false,
            );
            let model_2 = [
                c.residual.range.0,
                c.residual.range.1,
                c.residual.poly.len() as f64,
            ];
            let more = model_2.iter().chain(&c.residual.poly);
            for (i, x) in c.c.iter().chain(more.filter(|_| c.model == 2)).enumerate() {
                add(
                    Field::new("bruker:MzCalibration", &format!("C{i}"), x),
                    false,
                );
            }
        }
        mzlab_core::sortc::slice_by(&mut t.fields, |a, b| {
            (&a.origine, &a.key).cmp(&(&b.origine, &b.key))
        });
        t
    }

    /// The `method/1` document. `files`: the members read, with the SHA-1 of the database when it was computed.
    pub fn document(&self, files: Vec<SrcFile>) -> String {
        let src = Source {
            format: if self.tsf { "bruker-tsf" } else { "bruker-tdf" },
            files,
            sample: None,
        };
        let s = |t: &Option<String>| t.as_deref().and_then(text);
        let sw = self
            .software
            .as_ref()
            .and_then(|(n, v)| obj(vec![("name", text(n)), ("version", s(v))]));
        let place = format!(
            "TimsCalibration: no usable row for 1/K0 in {} frames (their spectra carry the scan range)",
            self.no_mobility
        );
        let nondec = obj(vec![
            ("key", Some(V::s("meta.notDecoded"))),
            ("place", text(&place)),
        ]);
        let log = self
            .log
            .iter()
            .filter_map(|(t, m)| obj(vec![("t_min", method::num(*t)), ("text", text(m))]));
        let doc = obj(vec![
            ("schema", Some(V::s(method::SCHEMA))),
            ("origin", method::origin(&src, self.created.as_deref())),
            ("sample", obj(vec![("name", s(&self.sample))])),
            (
                "instrument",
                obj(vec![
                    ("manufacturer", s(&self.maker)),
                    ("model", s(&self.model)),
                    ("series", s(&self.series)),
                    ("firmware", s(&self.firmware)),
                    ("software", sw.map(|x| V::Arr(vec![x]))),
                ]),
            ),
            ("operator", obj(vec![("user", s(&self.user))])),
            (
                "lc",
                self.program
                    .as_ref()
                    .and_then(|(at, p)| super::hystar::section(at, p)),
            ),
            (
                "fields",
                Some(V::Arr(self.fields.iter().filter_map(Field::json).collect())),
            ),
            ("log", Some(V::Arr(log.collect()))),
            ("warnings", self.notes(nondec)),
        ]);
        doc.map_or_else(String::new, |d| d.json())
    }

    /// The notes of the method document: the frames without 1/K0 (TDF), then each damaged side table; none for a TSF with nothing damaged.
    fn notes(&self, nondec: Option<V>) -> Option<V> {
        let db = if self.tsf {
            "analysis.tsf"
        } else {
            "analysis.tdf"
        };
        let mut out: Vec<V> = nondec
            .filter(|_| self.no_mobility > 0)
            .into_iter()
            .collect();
        out.extend(self.guesses.iter().filter_map(|g| g.note()));
        let damaged = self.damaged.iter().map(|t| format!("{db}: table {t}"));
        let pages = self.left_out.iter().map(|(t, p, r)| {
            format!("{db}: table {t}, {p} damaged pages and {r} damaged records left out")
        });
        let damaged = damaged.chain(pages);
        let uncal = (self.uncalibrated > 0).then(|| {
            format!(
                "{db}: {} spectra whose frame has no usable MzCalibration",
                self.uncalibrated
            )
        });
        out.extend(damaged.chain(uncal).filter_map(|d| {
            obj(vec![
                ("key", Some(V::s("meta.damaged"))),
                ("place", text(&d)),
            ])
        }));
        (!out.is_empty()).then_some(V::Arr(out))
    }

    pub fn header(&self, name: &str, files: &[(String, Option<String>)], doc: String) -> Header {
        let mut h = Header {
            run: name
                .trim_end_matches('/')
                .trim_end_matches(".d")
                .trim_end_matches(".D")
                .to_string(),
            software: ("mzLab".into(), env!("CARGO_PKG_VERSION").into()),
            // with no model in the file, the maker's model term (the PSI mapping wants one on every configuration)
            instrument: Some(self.model.clone().map_or_else(
                || {
                    (
                        "MS:1000122".to_string(),
                        "Bruker Daltonics instrument model".to_string(),
                    )
                },
                |m| ("MS:1000031".to_string(), m),
            )),
            serial: self.series.clone(),
            acquired: self.created.clone(),
            sources: files.iter().map(|f| f.0.clone()).collect(),
            source_sha1: files.iter().filter_map(|f| f.1.clone()).collect(),
            // every timsTOF is a quadrupole-TOF: the scan table reads the analyzer (high resolution) from these, the file does not name them
            components: [
                ("analyzer", "MS:1000081", "quadrupole"),
                ("analyzer", "MS:1000084", "time-of-flight"),
                ("detector", "MS:1000114", "microchannel plate detector"),
            ]
            .iter()
            .map(|(a, b, c)| (a.to_string(), b.to_string(), c.to_string()))
            .collect(),
            ..Header::default()
        };
        // the generic term `Bruker software`: the writer keeps its CV name and puts the program the file names in a userParam (`header_term`)
        if let Some((n, v)) = &self.software {
            h.extra_software.push((
                "MS:1000692".into(),
                n.clone(),
                v.clone().unwrap_or_default(),
            ));
        }
        h.run_params.push((method::USERPARAM.to_string(), doc));
        h.run_params
            .extend(mzlab_core::scantable::raster::params(self.pixel_size));
        h
    }
}

#[derive(Default)]
pub struct BrukerHeader {
    pub fields: Vec<Field>,
    /// The LC program and the member it was read from (`hystar.rs`).
    pub(super) program: Option<(String, super::hystar::Program)>,
    pub model: Option<String>,
    pub series: Option<String>,
    pub maker: Option<String>,
    pub software: Option<(String, Option<String>)>,
    pub firmware: Option<String>,
    pub created: Option<String>,
    pub user: Option<String>,
    pub sample: Option<String>,
    pub tsf: bool,
    /// Of an imaging run, in micrometres.
    pub pixel_size: Option<[f64; 2]>,
    /// `(minutes, message)` of the error log (`Data::log`).
    pub log: Vec<(Option<f64>, String)>,
    /// Side tables found damaged (`Data::damaged`): named in `warnings` as `meta.damaged`.
    pub damaged: Vec<&'static str>,
    /// Spectra left out because their frame has no usable `MzCalibration`: counted in `warnings` as `meta.damaged`.
    pub uncalibrated: usize,
    /// Frames of a TDF run whose `TimsCalibration` gives no 1/K0 (`mobility.rs`): told as `meta.notDecoded`.
    pub no_mobility: usize,
    /// (table, pages, records) of the database left out because they are damaged (`Sqlite::left_out`): counted in `warnings` as `meta.damaged`.
    pub left_out: Vec<(String, usize, usize)>,
    /// A schema newer than the checked ones and the compression an unknown `TimsCompressionType` was read with (`guess.rs`): told as `meta.versionGuessed`.
    pub guesses: Vec<mzlab_core::version_guess::Guess>,
}

fn identity(name: &str) -> bool {
    let n = name.to_ascii_lowercase();
    [
        "operator",
        "serial",
        "path",
        "directory",
        "computer",
        "user",
    ]
    .iter()
    .any(|k| n.contains(k))
}
