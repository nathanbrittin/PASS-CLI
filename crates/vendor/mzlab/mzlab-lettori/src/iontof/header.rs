//! What the run says about itself: its settings become `method/1` and the header of the mzML.

use super::props::{Prop, Props};
use super::run::Run;
use mzlab_core::method::{self, obj, text, Source, SrcFile, V};
use mzlab_core::method_fields::Field;
use mzlab_core::method_wiff::timestamp;
use mzlab_core::mzmlwrite::Header;

/// The longest value kept.
const VALUE_MAX: usize = 300;
/// The words in the name of a setting that holds a person, a sample or a path of the laboratory.
const IDENTITY: [&str; 7] = [
    "Path",
    "File",
    "User",
    "Operator",
    "Comment",
    "Sample",
    "Measurement.Id",
];
/// The settings of the program itself, of its windows and of its drawings.
const NOT_OF_THE_RUN: [&str; 4] = ["Context.Mediator", "Analysis.", "Storage.", "Interface."];

pub struct IontofHeader {
    fields: Vec<Field>,
    software: Option<String>,
    serial: Option<String>,
    created: Option<String>,
    orbitrap: bool,
    format: &'static str,
}

fn fields<'a>(origin: &'a str, p: &'a Props) -> impl Iterator<Item = Field> + 'a {
    let kept = |p: &&Prop| {
        !p.text.is_empty()
            && p.text.len() <= VALUE_MAX
            && !NOT_OF_THE_RUN.iter().any(|n| p.name.starts_with(n))
    };
    p.0.iter().filter(kept).map(move |p| {
        let f = Field::new(origin, &p.name, &p.text);
        match IDENTITY.iter().any(|w| p.name.contains(w)) {
            true => f.id(),
            false => f,
        }
    })
}

impl IontofHeader {
    pub fn new(run: &Run, format: &'static str) -> IontofHeader {
        let stamp = |p: &Props| p.number("Measurement.Timestamp").filter(|t| *t > 0.0);
        // the settings of the end have the date of the end
        let before = run.end.number("Measurement.TotalTime").unwrap_or(0.0);
        let created = stamp(&run.start).or_else(|| Some(stamp(&run.end)? - before));
        let version = run.text("Software.Version").unwrap_or_default();
        IontofHeader {
            fields: fields("iontof:start", &run.start)
                .chain(fields("iontof:end", &run.end))
                .collect(),
            software: Some(format!("SurfaceLab {version}").trim().to_string()),
            serial: run.text("Instrument.SN").map(str::to_string),
            created: created.map(|t| timestamp(t as i64) + "Z"),
            orbitrap: run.orbitrap,
            format,
        }
    }

    /// The `method/1` document.
    pub fn document(&self, files: Vec<SrcFile>) -> String {
        let src = Source {
            format: self.format,
            files,
            sample: None,
        };
        let software = self.software.as_deref().and_then(text);
        let doc = obj(vec![
            ("schema", Some(V::s(method::SCHEMA))),
            ("origin", method::origin(&src, self.created.as_deref())),
            (
                "instrument",
                obj(vec![
                    ("manufacturer", text("IONTOF")),
                    ("serial", self.serial.as_deref().and_then(text)),
                    (
                        "software",
                        software.and_then(|s| Some(V::Arr(vec![obj(vec![("name", Some(s))])?]))),
                    ),
                ]),
            ),
            (
                "fields",
                Some(V::Arr(self.fields.iter().filter_map(Field::json).collect())),
            ),
        ]);
        doc.map_or_else(String::new, |d| d.json())
    }

    pub fn mzml(&self, run: &str, files: Vec<SrcFile>) -> Header {
        let (term, name) = match self.orbitrap {
            true => ("MS:1000484", "orbitrap"),
            false => ("MS:1000084", "time-of-flight"),
        };
        let part = |kind: &str, term: &str, name: &str| (kind.into(), term.into(), name.into());
        let mut h = Header {
            run: run.to_string(),
            software: ("mzLab".into(), env!("CARGO_PKG_VERSION").into()),
            instrument: Some((
                "MS:1000031".into(),
                match self.orbitrap {
                    true => "instrument model: IONTOF hybrid SIMS (Orbitrap)",
                    false => "instrument model: IONTOF TOF.SIMS",
                }
                .into(),
            )),
            acquired: self.created.clone(),
            sources: files.iter().map(|f| f.name.clone()).collect(),
            source_sha1: files.iter().filter_map(|f| f.sha1.clone()).collect(),
            components: vec![
                part("source", "MS:1000402", "secondary ionization"),
                part("analyzer", term, name),
            ],
            ..Header::default()
        };
        h.run_params
            .push((method::USERPARAM.to_string(), self.document(files)));
        h
    }
}
