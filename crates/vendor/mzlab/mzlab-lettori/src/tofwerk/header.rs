//! What the run says about itself: its attributes become `method/1` and the header of the mzML.

use super::run::{number, word, Run, Values};
use mzlab_core::method::{self, obj, text, Source, SrcFile, V};
use mzlab_core::method_fields::Field;
use mzlab_core::method_wiff::timestamp;
use mzlab_core::mzmlwrite::Header;

/// The longest value kept: the text of the configuration file is an attribute too.
const VALUE_MAX: usize = 300;
/// The computer of the acquisition and its paths.
const IDENTITY: [&str; 3] = ["Computer ID", "Configuration File", "DAQ Serial"];
/// Seconds from the first day of 1601, where the clock of the file starts, to that of 1970.
const EPOCH: i64 = 11_644_473_600;

pub struct TofwerkHeader {
    fields: Vec<Field>,
    software: Option<String>,
    created: Option<String>,
}

fn fields<'a>(origin: &'a str, v: &'a Values) -> impl Iterator<Item = Field> + 'a {
    let short = v.iter().filter(|x| x.1.len() <= VALUE_MAX);
    short.map(move |(name, value)| {
        let f = Field::new(origin, name, value);
        match IDENTITY.contains(&name.as_str()) {
            true => f.id(),
            false => f,
        }
    })
}

impl TofwerkHeader {
    pub fn new(run: &Run) -> TofwerkHeader {
        TofwerkHeader {
            fields: fields("tofdaq:run", &run.root)
                .chain(fields("tofdaq:FullSpectra", &run.spectra))
                .chain(fields("tofdaq:TimingData", &run.timing))
                .collect(),
            software: number(&run.root, "TofDAQ Version").map(|v| format!("TofDaq {v:.3}")),
            created: word(&run.timing, "AcquisitionTimeZero").and_then(date),
        }
    }

    /// The `method/1` document.
    pub fn document(&self, files: Vec<SrcFile>) -> String {
        let src = Source {
            format: "tofwerk-h5",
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
                    ("manufacturer", text("TOFWERK")),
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
        let mut h = Header {
            run: run.to_string(),
            software: ("mzLab".into(), env!("CARGO_PKG_VERSION").into()),
            instrument: Some((
                "MS:1000031".into(),
                "instrument model: TOFWERK time-of-flight".into(),
            )),
            acquired: self.created.clone(),
            sources: files.iter().map(|f| f.name.clone()).collect(),
            source_sha1: files.iter().filter_map(|f| f.sha1.clone()).collect(),
            components: vec![(
                "analyzer".into(),
                "MS:1000084".into(),
                "time-of-flight".into(),
            )],
            ..Header::default()
        };
        h.run_params
            .push((method::USERPARAM.to_string(), self.document(files)));
        h
    }
}

/// `AcquisitionTimeZero` (tenths of a microsecond from 1601, universal time) as a date; `None` before 1970, which no such file is.
fn date(ticks: &str) -> Option<String> {
    let s = ticks.trim().parse::<i64>().ok()? / 10_000_000 - EPOCH;
    (s >= 0).then(|| timestamp(s) + "Z")
}
