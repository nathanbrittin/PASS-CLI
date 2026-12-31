//! What a BAF run says about itself outside its spectra: the strings of the acquisition header and the variables of its segments become `method/1` and the header of the mzML.
//! Names, serials and paths are marked `identity`.

use super::calib::Masses;
use super::records::{Acquisition, Segment, Values};
use mzlab_core::method::{self, obj, text, Source, SrcFile, V};
use mzlab_core::method_fields::Field;
use mzlab_core::mzmlwrite::Header;
use mzlab_core::readers::Field as ScanField;

/// The most fields kept from a run.
const FIELDS_MAX: usize = 4000;

/// How an instrument name starts, the PSI-MS term of its series, and whether it has a quadrupole before the time of flight.
pub(crate) const SERIES: [(&str, &str, &str, bool); 7] = [
    ("maxis", "MS:1001547", "Bruker Daltonics maXis series", true),
    (
        "impact",
        "MS:1001547",
        "Bruker Daltonics maXis series",
        true,
    ),
    (
        "compact",
        "MS:1001547",
        "Bruker Daltonics maXis series",
        true,
    ),
    (
        "microtof-q",
        "MS:1001536",
        "Bruker Daltonics micrOTOF series",
        true,
    ),
    (
        "microtof",
        "MS:1001536",
        "Bruker Daltonics micrOTOF series",
        false,
    ),
    (
        "solarix",
        "MS:1001548",
        "Bruker Daltonics solarix series",
        false,
    ),
    ("apex", "MS:1001556", "Bruker Daltonics apex series", false),
];

type Part = (&'static str, &'static str, &'static str);

#[derive(Default)]
pub struct BafHeader {
    fields: Vec<Field>,
    model: Option<String>,
    serial: Option<String>,
    software: Option<(String, Option<String>)>,
    created: Option<String>,
    user: Option<String>,
    sample: Option<String>,
    source: Option<Part>,
    ft: bool,
    /// The file does not say whether the masses are compensated for the temperature: they are not.
    uncompensated: bool,
}

/// Which calibration gives the m/z.
fn calibration(masses: &Masses) -> Vec<Field> {
    let states = !masses.states.is_empty() || !masses.ft_states.is_empty();
    let used = match (masses.recalibrated(), masses.each.is_empty()) {
        _ if states => "calibration.sqlite, one for each spectrum",
        (true, false) => "Calibrator.ami, one for each spectrum",
        (true, true) => "Calibrator.ami",
        _ => "acquisition",
    };
    let state = masses.about.iter().filter(|_| states);
    let state = state.map(|(k, v)| Field::new("bruker:CalibrationState", k, v));
    let used = Field::new("bruker:baf", "m/z calibration", used);
    [used].into_iter().chain(state).collect()
}

impl BafHeader {
    /// `first`: the variables of the first spectrum; `ids`: the writer of the file and the serial number.
    pub fn new(
        a: &Acquisition,
        segments: &[Segment],
        first: &Values,
        ids: (Option<String>, Option<String>),
        masses: &Masses,
        ft: bool,
    ) -> BafHeader {
        let mut fields = Vec::new();
        let named = [
            "source path",
            "instrument",
            "operator",
            "software",
            "software version",
            "method",
            "",
            "",
            "sample",
        ];
        for (k, name) in named.iter().enumerate().filter(|(_, n)| !n.is_empty()) {
            if let Some(v) = a.string(k) {
                let f = Field::new("bruker:baf", name, v);
                fields.push(match k {
                    0 => f.id(),
                    1 => f.map("instrument.model"),
                    2 => f.map("operator.user").id(),
                    8 => f.map("sample.name"),
                    _ => f,
                });
            }
        }
        if let Some(w) = &ids.0 {
            fields.push(Field::new("bruker:baf", "writer", w));
        }
        let lists = segments
            .iter()
            .flat_map(|s| s.lists.iter().map(move |l| (s.number, l)));
        for (n, (kind, values)) in lists {
            let origin = format!(
                "bruker:baf:segment {n}, scan type {}.{}.{}.{}",
                kind[0], kind[1], kind[2], kind[3]
            );
            push(&mut fields, a, values, &origin);
        }
        push(&mut fields, a, first, "bruker:baf:first spectrum");
        fields.splice(0..0, calibration(masses));
        fields.truncate(FIELDS_MAX);
        // the kind of ion source, where the instrument has a number for it
        let kind = ["Source_Type", "API_SourceType", "SourceType"]
            .iter()
            .find_map(|n| {
                let id = a.id(n);
                let lists = segments.iter().flat_map(|s| s.lists.iter().map(|l| &l.1));
                lists.chain([first]).find_map(|v| a.number(v, id))
            });
        BafHeader {
            fields,
            model: a.string(1),
            serial: ids.1,
            software: a.string(3).map(|s| (s, a.string(4))),
            created: a.started.clone(),
            user: a.string(2),
            sample: a.string(8),
            source: match kind {
                Some(1.0) => Some(("source", "MS:1000073", "electrospray ionization")),
                Some(9.0 | 11.0) => Some(("source", "MS:1000398", "nanoelectrospray")),
                _ => None,
            },
            ft,
            uncompensated: !ft && masses.compensated.is_none(),
        }
    }

    /// The variables of a spectrum, as the instrument labels them.
    pub fn variables(&self, a: &Acquisition, values: &Values) -> Vec<ScanField> {
        let one = |(id, _): (&u16, _)| {
            let d = a.definitions.get(id)?;
            Some(ScanField {
                name: if d.label.is_empty() {
                    d.name.clone()
                } else {
                    d.label.clone()
                },
                valore: d.word(a.number(values, Some(*id))?),
                unita: Some(d.unit.clone()).filter(|u| !u.is_empty()),
                cv: None,
            })
        };
        values.iter().filter_map(one).collect()
    }

    /// The `method/1` document.
    pub fn document(&self, files: Vec<SrcFile>) -> String {
        let src = Source {
            format: "bruker-baf",
            files,
            sample: None,
        };
        let s = |t: &Option<String>| t.as_deref().and_then(text);
        let software = self
            .software
            .as_ref()
            .and_then(|(n, v)| obj(vec![("name", text(n)), ("version", s(v))]));
        let place = "TOF_SwitchTempCompensation (the m/z are not compensated for the temperature)";
        let note = obj(vec![
            ("key", Some(V::s("meta.missing"))),
            ("place", text(place)),
        ]);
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
            (
                "warnings",
                note.filter(|_| self.uncompensated).map(|n| V::Arr(vec![n])),
            ),
        ]);
        doc.map_or_else(String::new, |d| d.json())
    }

    pub fn mzml(&self, folder: &str, files: Vec<SrcFile>) -> Header {
        let model = self.model.clone().unwrap_or_default();
        let low = model.to_ascii_lowercase();
        let series = SERIES.iter().find(|s| low.starts_with(s.0));
        let (acc, name) = series.map_or(("MS:1000122", "Bruker Daltonics instrument model"), |s| {
            (s.1, s.2)
        });
        let analyzers: &[Part] = match (self.ft, series) {
            (true, _) => &[
                (
                    "analyzer",
                    "MS:1000079",
                    "fourier transform ion cyclotron resonance",
                ),
                ("detector", "MS:1000624", "inductive detector"),
            ],
            (false, Some((_, _, _, false))) => &[
                ("analyzer", "MS:1000084", "time-of-flight"),
                ("detector", "MS:1000114", "microchannel plate detector"),
            ],
            _ => &[
                ("analyzer", "MS:1000081", "quadrupole"),
                ("analyzer", "MS:1000084", "time-of-flight"),
                ("detector", "MS:1000114", "microchannel plate detector"),
            ],
        };
        let parts = self.source.iter().chain(analyzers);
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
            components: parts
                .map(|(a, b, c)| (a.to_string(), b.to_string(), c.to_string()))
                .collect(),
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

fn push(fields: &mut Vec<Field>, a: &Acquisition, values: &Values, origin: &str) {
    for id in values.keys() {
        if let Some((d, v)) = a.definitions.get(id).zip(a.number(values, Some(*id))) {
            fields.push(Field::new(origin, &d.name, d.word(v)).unit(&d.unit));
        }
    }
}
