//! What an injection says of itself, its `method/1` document (`docs/agenti/method.md`) and the header of its mzML.

use super::channels::Function;
use super::lock::Origin;
use super::package::{DEPTH, ELEMENTS};
use super::run::Run;
use crate::markup::xml::{Document, Node};
use mzlab_core::lock_mass;
use mzlab_core::method::{self, num, obj, text, Source, SrcFile, V};
use mzlab_core::method_fields::Field;
use mzlab_core::mzmlwrite::Header;

/// The longest value kept: the plates and the processing options are documents of their own.
const LONGEST: usize = 300;

/// The result of an injection as UNIFI writes it.
#[derive(Debug, Default)]
pub(super) struct Facts {
    pub(super) name: String,
    /// ISO 8601, the clock of the instrument: the file names the zone and not its offset.
    pub(super) started: Option<String>,
    /// The values of the acquisition, by the names of the file.
    values: Vec<(String, String)>,
    /// Minutes and mL/min.
    flow: Vec<(f64, f64)>,
}

/// `2024/01/31 10:20:30.1234567 EUROPE/ROME` as `2024-01-31T10:20:30`.
fn iso(s: &str) -> Option<String> {
    let s = s.trim().get(..19)?;
    let shape = |(i, c): (usize, char)| match i {
        4 | 7 => c == '/' || c == '-',
        10 => c == ' ' || c == 'T',
        13 | 16 => c == ':',
        _ => c.is_ascii_digit(),
    };
    s.char_indices().all(shape).then(|| {
        let (day, time) = (s[..10].replace('/', "-"), &s[11..]);
        format!("{day}T{time}")
    })
}

impl Facts {
    pub(super) fn read(xml: Vec<u8>) -> Facts {
        let doc = Document::read(xml, ELEMENTS, DEPTH);
        let Some(root) = doc.root() else {
            return Facts::default();
        };
        let first = |name: &str| root.below(name).next().map(Node::text).unwrap_or_default();
        let mut out = Facts {
            started: iso(&first("acquisitionStartTime")),
            ..Facts::default()
        };
        for group in ["acquisition", "quantitationProperties"] {
            let Some(g) = root.below(group).next() else {
                continue;
            };
            for v in g.children() {
                let value = v.text().trim().to_string();
                if !value.is_empty() && value.len() <= LONGEST {
                    out.values.push((v.name(), value));
                }
            }
        }
        out.flow = flow(first("gradientTable"));
        let common = root.children().find(|c| c.is("common"));
        let own = common.map(|c| c.text_of("name")).unwrap_or_default();
        let named = [first("sampleName"), own];
        out.name = named
            .into_iter()
            .map(|n| n.trim().to_string())
            .find(|n| !n.is_empty())
            .unwrap_or_default();
        out
    }

    pub(super) fn get(&self, name: &str) -> Option<&str> {
        let v = self.values.iter().find(|v| v.0 == name)?;
        Some(&v.1)
    }
}

/// The gradient is an XML of its own, written as a text.
fn flow(table: String) -> Vec<(f64, f64)> {
    let doc = Document::read(table.into_bytes(), ELEMENTS, DEPTH);
    let Some(root) = doc.root() else {
        return Vec::new();
    };
    let row = |r: Node| Some((r.first("time")?.number()?, r.first("flowrate")?.number()?));
    root.all("row").filter_map(row).collect()
}

/// What the document and the header are made from.
pub(super) struct About<'a> {
    pub(super) facts: &'a Facts,
    pub(super) run: &'a Run,
    pub(super) model: Option<&'a str>,
    pub(super) version: Option<&'a str>,
    pub(super) files: Vec<SrcFile>,
    pub(super) sample: u32,
}

pub(super) fn role(f: &Function) -> &'static str {
    if f.is_lock() {
        "lock mass"
    } else if f.energy.is_empty() {
        "MS"
    } else {
        "MSe"
    }
}

/// The ion source, when the vocabulary has a term for it.
fn source(f: &Function) -> Option<(&'static str, &'static str, &'static str)> {
    match f.source.as_str() {
        "ESI" => Some(("source", "MS:1000073", "electrospray ionization")),
        "APCI" => Some((
            "source",
            "MS:1000070",
            "atmospheric pressure chemical ionization",
        )),
        _ => None,
    }
}

impl About<'_> {
    fn experiment(&self, i: usize, f: &Function) -> Option<V> {
        let polarity = match f.polarity {
            1 => Some("positive"),
            -1 => Some("negative"),
            _ => None,
        };
        let range = f.range.map(|(a, b)| V::Arr(vec![V::Num(a), V::Num(b)]));
        let energy = self.run.energies(i).map(|(a, b)| {
            let all = if a == b { vec![a] } else { vec![a, b] };
            V::Arr(all.into_iter().map(V::Num).collect())
        });
        obj(vec![
            ("index", Some(V::Num(f64::from(f.number)))),
            ("type", Some(V::s(role(f)))),
            ("scan_type", Some(V::s(role(f)))),
            (
                "ms_level",
                Some(V::Num(if f.is_high() { 2.0 } else { 1.0 })),
            ),
            ("mz", range),
            ("polarity", polarity.map(V::s)),
            ("ce_eV", energy),
        ])
    }

    fn lock(&self) -> Option<V> {
        let functions = &self.run.channels.functions;
        let reference = functions.iter().find(|f| f.is_lock());
        let mode = match self.run.lock.as_ref().map(|l| (l.origin, l.ratios.measures())) {
            Some(_) if self.run.uncorrected => "turned off by the user".to_string(),
            Some((Origin::Table, n)) => format!(
                "applied to every spectrum except those of the reference, with the {n} measures UNIFI stored"
            ),
            Some((Origin::Scans, n)) => format!(
                "applied to every spectrum except those of the reference, with {n} measures mzLab made on its scans"
            ),
            None if reference.is_some() => {
                "not applied: the reference was not found in its scans".to_string()
            }
            None => return None,
        };
        let masses = reference.map(|f| f.references.iter().map(|m| V::Num(*m)).collect());
        obj(vec![("mode", text(&mode)), ("masses", masses.map(V::Arr))])
    }

    fn ms(&self) -> Option<V> {
        let functions = self.run.channels.functions.iter().enumerate();
        let experiments: Vec<V> = functions
            .filter_map(|(i, f)| self.experiment(i, f))
            .collect();
        let source = self.run.channels.functions.iter().find(|f| !f.is_lock());
        obj(vec![
            (
                "source",
                obj(vec![("type", source.and_then(|f| text(&f.source)))]),
            ),
            (
                "periods",
                obj(vec![("experiments", Some(V::Arr(experiments)))]).map(|p| V::Arr(vec![p])),
            ),
            ("calibration", obj(vec![("lock_mass", self.lock())])),
        ])
    }

    fn lc(&self) -> Option<V> {
        let first = self.facts.flow.first()?;
        let row = |g: &(f64, f64)| {
            obj(vec![
                ("t_min", num(Some(g.0))),
                ("flow_mL_min", num(Some(g.1))),
            ])
        };
        obj(vec![
            (
                "gradient",
                Some(V::Arr(self.facts.flow.iter().filter_map(row).collect())),
            ),
            ("flow_mL_min", num(Some(first.1))),
            (
                "duration_min",
                num(self
                    .facts
                    .get("acquisitionRunTime")
                    .and_then(|v| v.parse().ok())),
            ),
        ])
    }

    fn fields(&self) -> Vec<Field> {
        let one = |(name, value): &(String, String)| {
            let f = Field::new("uep:result", name, value);
            match name.as_str() {
                "submittedBy" => f.id().map("operator.user"),
                "wellPosition" => f.map("sample.vial"),
                "injectionVolume" => f.unit("µL"),
                "acquisitionRunTime" => f.unit("min"),
                _ => f,
            }
        };
        self.facts.values.iter().map(one).collect()
    }

    pub(super) fn document(&self) -> String {
        let src = Source {
            format: super::reader::ENTRY.id,
            files: self.files.clone(),
            sample: Some(self.sample),
        };
        let unread = &self.run.channels.unread;
        let warning = |(name, kind): &(String, String)| {
            let place = format!("{name} ({kind})");
            obj(vec![
                ("key", text("meta.notDecoded")),
                ("place", text(&place)),
            ])
        };
        let program = obj(vec![
            ("name", text("UNIFI")),
            ("version", self.version.and_then(text)),
        ]);
        let facts = self.facts;
        let doc = obj(vec![
            ("schema", Some(V::s(method::SCHEMA))),
            (
                "origin",
                method::origin_of_sample(&src, None, facts.started.as_deref(), None),
            ),
            (
                "sample",
                obj(vec![
                    ("name", text(&facts.name)),
                    ("vial", facts.get("wellPosition").and_then(text)),
                ]),
            ),
            (
                "instrument",
                obj(vec![
                    ("manufacturer", text("Waters")),
                    ("model", self.model.and_then(text)),
                    ("software", program.map(|p| V::Arr(vec![p]))),
                ]),
            ),
            (
                "operator",
                obj(vec![("user", facts.get("submittedBy").and_then(text))]),
            ),
            ("ms", self.ms()),
            ("lc", self.lc()),
            (
                "fields",
                Some(V::Arr(
                    self.fields().iter().filter_map(Field::json).collect(),
                )),
            ),
            (
                "warnings",
                Some(V::Arr(unread.iter().filter_map(warning).collect())),
            ),
        ]);
        doc.map_or_else(String::new, |d| d.json())
    }

    pub(super) fn header(&self) -> Header {
        let part = |(a, b, c): (&str, &str, &str)| (a.to_string(), b.to_string(), c.to_string());
        let vion = |m: &str| m.to_ascii_lowercase().contains("vion");
        let instrument = match self.model {
            Some(m) if vion(m) => ("MS:1002728".to_string(), "Vion IMS QTof".to_string()),
            Some(m) => ("MS:1000031".to_string(), m.to_string()),
            None => (
                "MS:1000126".to_string(),
                "Waters instrument model".to_string(),
            ),
        };
        let flight = |f: &Function| f.analyser.to_ascii_uppercase().contains("TOF");
        let flown = self.run.channels.functions.iter().any(flight);
        let analysers = [
            ("analyzer", "MS:1000081", "quadrupole"),
            ("analyzer", "MS:1000084", "time-of-flight"),
        ];
        let source = self.run.channels.functions.iter().find_map(source);
        let analysers = analysers.into_iter().filter(|_| flown);
        let id = format!("sample{}", self.sample + 1);
        let state = [lock_mass::APPLIED, lock_mass::OFF][usize::from(self.run.uncorrected)];
        let lock = self.run.lock.as_ref();
        let lock = lock.map(|_| (lock_mass::PARAM.to_string(), state.to_string()));
        let program = self.version.map(|v| {
            let name = "UNIFI".to_string();
            ("MS:1000799".to_string(), name, v.to_string())
        });
        Header {
            run: self.facts.name.clone(),
            software: ("mzLab".into(), env!("CARGO_PKG_VERSION").into()),
            extra_software: program.into_iter().collect(),
            instrument: Some(instrument),
            acquired: self.facts.started.clone(),
            sources: self.files.iter().map(|f| f.name.clone()).collect(),
            source_sha1: self.files.iter().filter_map(|f| f.sha1.clone()).collect(),
            sample: Some((id, self.facts.name.clone())),
            components: source.into_iter().chain(analysers).map(part).collect(),
            run_params: lock
                .into_iter()
                .chain([(method::USERPARAM.to_string(), self.document())])
                .collect(),
            ..Header::default()
        }
    }
}
