//! What a run says about itself outside its spectra: the texts of the leading blocks and the parameters of the first spectrum become `method/1` and the header of the mzML.
//! Names, serials and paths are marked `identity`.

use super::params::{Dictionary, Values};
use mzlab_core::method::{self, obj, text, Source, SrcFile, V};
use mzlab_core::method_fields::Field;
use mzlab_core::mzmlwrite::Header;

/// The most fields kept from a run.
const FIELDS_MAX: usize = 4000;

/// How the series is written before the serial number, and its PSI-MS term. The amaZon traps call themselves «Rainforest».
const SERIES: [(&str, &str, &str); 3] = [
    ("hctrf", "MS:1001545", "Bruker Daltonics amaZon series"),
    ("hct", "MS:1000697", "Bruker Daltonics HCT Series"),
    ("esquire", "MS:1001533", "Bruker Daltonics esquire series"),
];

/// The number of the ion source in the parameters -> its term.
const SOURCES: [(f64, &str, &str); 8] = [
    (0.0, "MS:1000073", "electrospray ionization"),
    (
        1.0,
        "MS:1000070",
        "atmospheric pressure chemical ionization",
    ),
    (2.0, "MS:1000398", "nanoelectrospray"),
    (5.0, "MS:1000398", "nanoelectrospray"),
    (6.0, "MS:1000382", "atmospheric pressure photoionization"),
    (
        7.0,
        "MS:1000239",
        "atmospheric pressure matrix-assisted laser desorption ionization",
    ),
    (10.0, "MS:1000398", "nanoelectrospray"),
    (12.0, "MS:1000398", "nanoelectrospray"),
];

/// The texts of the leading blocks, each list in the order of its block.
#[derive(Default)]
pub struct Texts {
    pub run: Vec<String>,
    pub started: Option<String>,
    pub writer: Vec<String>,
    pub device: Vec<String>,
    pub instrument: Vec<String>,
    pub sample: Vec<String>,
}

pub struct YepHeader {
    fields: Vec<Field>,
    model: Option<String>,
    serial: Option<String>,
    software: Option<(String, Option<String>)>,
    created: Option<String>,
    user: Option<String>,
    sample: Option<String>,
    source: Option<(&'static str, &'static str)>,
}

impl YepHeader {
    pub fn new(t: Texts, dictionary: &Dictionary, first: &Values) -> YepHeader {
        let some = |l: &[String], k: usize| l.get(k).filter(|s| !s.trim().is_empty()).cloned();
        let mut fields = Vec::new();
        let mut named = |name: &str, v: Option<String>| {
            if let Some(v) = v {
                fields.push(Field::new("bruker:yep", name, v).id());
            }
        };
        named("source path", some(&t.run, 0));
        named("operator", some(&t.writer, 2));
        named("organization", some(&t.writer, 3));
        let values = dictionary.known(first).map(|(d, raw)| {
            Field::new("bruker:yep:first spectrum", &d.name, d.word(raw)).unit(&d.unit)
        });
        fields.extend(values.take(FIELDS_MAX));
        let kind = dictionary.number(first, "iSourceType");
        YepHeader {
            fields,
            model: some(&t.device, 0).or_else(|| some(&t.instrument, 0)),
            // the series and the number of the instrument: `HCTrf_00036`
            serial: some(&t.device, 1),
            software: some(&t.writer, 0).map(|n| (n, some(&t.writer, 1))),
            created: t.started,
            user: some(&t.writer, 2),
            sample: some(&t.sample, 0),
            source: SOURCES
                .iter()
                .find(|s| Some(s.0) == kind)
                .map(|s| (s.1, s.2)),
        }
    }

    /// The `method/1` document.
    pub fn document(&self, files: Vec<SrcFile>) -> String {
        let src = Source {
            format: "bruker-yep",
            files,
            sample: None,
        };
        let s = |t: &Option<String>| t.as_deref().and_then(text);
        let software = self
            .software
            .as_ref()
            .and_then(|(n, v)| obj(vec![("name", text(n)), ("version", s(v))]));
        let doc = obj(vec![
            ("schema", Some(V::s(method::SCHEMA))),
            ("origin", method::origin(&src, self.created.as_deref())),
            ("sample", obj(vec![("name", s(&self.sample))])),
            (
                "instrument",
                obj(vec![
                    ("manufacturer", text("Bruker")),
                    ("model", s(&self.model)),
                    ("series", s(&self.serial)),
                    ("software", software.map(|x| V::Arr(vec![x]))),
                ]),
            ),
            ("operator", obj(vec![("user", s(&self.user))])),
            (
                "fields",
                Some(V::Arr(self.fields.iter().filter_map(Field::json).collect())),
            ),
        ]);
        doc.map_or_else(String::new, |d| d.json())
    }

    pub fn mzml(&self, folder: &str, files: Vec<SrcFile>) -> Header {
        let model = self.model.clone().unwrap_or_default();
        let low = self.serial.as_ref().unwrap_or(&model).to_ascii_lowercase();
        let series = SERIES.iter().find(|s| low.starts_with(s.0));
        let (acc, name) = series.map_or(("MS:1000122", "Bruker Daltonics instrument model"), |s| {
            (s.1, s.2)
        });
        let part = |a: &str, b: &str, c: &str| (a.to_string(), b.to_string(), c.to_string());
        let mut components: Vec<_> = self
            .source
            .map(|s| part("source", s.0, s.1))
            .into_iter()
            .collect();
        components.push(part("analyzer", "MS:1000082", "quadrupole ion trap"));
        components.push(part("detector", "MS:1000253", "electron multiplier"));
        let mut h = Header {
            run: folder
                .trim_end_matches('/')
                .trim_end_matches(".d")
                .trim_end_matches(".D")
                .to_string(),
            software: ("mzLab".into(), env!("CARGO_PKG_VERSION").into()),
            // the series is the term, the model as the file names it stays beside it
            instrument: Some((
                acc.into(),
                if model.is_empty() {
                    name.into()
                } else {
                    format!("{name}: {model}")
                },
            )),
            serial: self.serial.clone(),
            acquired: self.created.clone(),
            sources: files.iter().map(|f| f.name.clone()).collect(),
            source_sha1: files.iter().filter_map(|f| f.sha1.clone()).collect(),
            components,
            ..Header::default()
        };
        if let Some((n, v)) = &self.software {
            h.extra_software.push((
                "MS:1000692".into(),
                n.clone(),
                v.clone().unwrap_or_default(),
            ));
        }
        h.run_params
            .push((method::USERPARAM.to_string(), self.document(files)));
        h
    }
}
