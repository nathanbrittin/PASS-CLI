//! What an ANDI file says about itself outside its scans: the global attributes and the `instrument_*` variables. They become the `method/1` document and the header of the mzML we write;
//! every global attribute goes into `fields` (nothing is lost), the ones that identify a person, a serial or a path marked `identity`.

use super::netcdf::{Cdf, Val};
use mzlab_core::error::Result;
use mzlab_core::idxread::ReadAt;
use mzlab_core::method::{self, obj, text, Source, SrcFile, V};
use mzlab_core::method_fields::Field;
use mzlab_core::mzmlwrite::Header;
use mzlab_core::readers::Limits;

/// The most fields kept from a file.
const FIELDS_MAX: usize = 2000;
/// What an `instrument_name` says when it is not a name: the kind of machine (MassLynx, ChemStation), or the "LCQ" Xcalibur writes for every instrument.
const NO_NAMES: [&str; 3] = ["Mass spectrometer", "Gas Chromatograph", "LCQ"];

impl AndiHeader {
    /// The attributes and the instrument variables of `cdf`.
    pub(super) fn read(cdf: &Cdf, data: &mut dyn ReadAt, limits: &Limits) -> Result<AndiHeader> {
        let mut t = AndiHeader::default();
        for a in &cdf.att {
            let v = match &a.val {
                Val::Testo(s) => s.trim().to_string(),
                Val::Num(n) => n
                    .iter()
                    .map(|x| x.to_string())
                    .collect::<Vec<_>>()
                    .join(" "),
            };
            if v.is_empty() || t.fields.len() >= FIELDS_MAX {
                continue;
            }
            let c = Field::new("andi:global", &a.name, &v);
            let c = map(&a.name).map_or(c, |m| Field::new("andi:global", &a.name, &v).map(m));
            t.fields.push(if identity(&a.name) { c.id() } else { c });
        }
        // the second name is the one of a chromatography file, which has no experiment
        let either = |a: &str, b: &str| cdf.text(a).or_else(|| cdf.text(b)).map(str::to_string);
        t.title = either("experiment_title", "sample_name");
        t.created = either("experiment_date_time_stamp", "injection_date_time_stamp");
        t.user = cdf.text("operator_name").map(str::to_string);
        t.ionizzazione = cdf.text("test_ionization_mode").map(str::to_string);
        t.detector = cdf.text("test_detector_type").map(str::to_string);
        let mut name = None;
        for v in cdf.var.iter().filter(|v| v.name.starts_with("instrument_")) {
            let s = single(cdf.strings(data, limits, v)?).unwrap_or_default();
            if s.is_empty() || t.fields.len() >= FIELDS_MAX {
                continue;
            }
            let c = Field::new("andi:instrument", &v.name, &s);
            t.fields.push(if identity(&v.name) { c.id() } else { c });
            let ch = Some(s);
            match v.name.as_str() {
                "instrument_name" => name = ch,
                "instrument_mfr" => t.maker = ch,
                "instrument_model" => t.model = ch,
                "instrument_serial_no" => t.series = ch,
                "instrument_sw_version" => t.software = ch,
                "instrument_fw_version" => t.firmware = ch,
                _ => {}
            }
        }
        // Bruker and Shimadzu put the model there
        t.model = t
            .model
            .take()
            .or(name.filter(|n| !NO_NAMES.contains(&n.as_str())));
        mzlab_core::sortc::slice_by(&mut t.fields, |a, b| {
            (&a.origine, &a.key).cmp(&(&b.origine, &b.key))
        });
        Ok(t)
    }

    /// The `method/1` document of the file `name` (`dim` bytes, `sha1` when read).
    pub(super) fn document(&self, name: &str, dim: u64, sha1: Option<String>) -> String {
        let src = Source {
            format: "andi-ms",
            files: vec![SrcFile {
                name: name.to_string(),
                sha1,
                bytes: dim,
            }],
            sample: None,
        };
        let s = |t: &Option<String>| t.as_deref().and_then(text);
        let sw = obj(vec![
            ("name", text("instrument")),
            ("version", s(&self.software)),
        ]);
        // ISO 8601 as for every other format; a text that is no ANDI time stays as the file has it
        let created = self.created.clone().map(|t| iso(&t).unwrap_or(t));
        let doc = obj(vec![
            ("schema", Some(V::s(method::SCHEMA))),
            ("origin", method::origin(&src, created.as_deref())),
            ("sample", obj(vec![("name", s(&self.title))])),
            (
                "instrument",
                obj(vec![
                    ("manufacturer", s(&self.maker)),
                    ("model", s(&self.model)),
                    ("series", s(&self.series)),
                    ("firmware", s(&self.firmware)),
                    (
                        "software",
                        Some(V::Arr(
                            sw.into_iter().filter(|_| self.software.is_some()).collect(),
                        )),
                    ),
                ]),
            ),
            ("operator", obj(vec![("user", s(&self.user))])),
            (
                "ms",
                obj(vec![("source", obj(vec![("type", s(&self.ionizzazione))]))]),
            ),
            (
                "fields",
                Some(V::Arr(self.fields.iter().filter_map(Field::json).collect())),
            ),
        ]);
        doc.map_or_else(String::new, |d| d.json())
    }

    /// The header of the mzML: the instrument, this file as the source, the acquisition time and `doc` in the `<run>`.
    pub(super) fn header(&self, name: &str, sha1: Option<String>, doc: String) -> Header {
        let mut h = Header {
            run: name.rsplit_once('.').map_or(name, |(s, _)| s).to_string(),
            software: ("mzLab".into(), env!("CARGO_PKG_VERSION").into()),
            instrument: self.model.clone().map(|m| ("MS:1000031".to_string(), m)),
            serial: self.series.clone(),
            acquired: self.created.as_deref().and_then(iso),
            sources: vec![name.to_string()],
            source_sha1: sha1.into_iter().collect(),
            ..Header::default()
        };
        for (k, v, acc, cv) in [
            (
                "source",
                &self.ionizzazione,
                "MS:1000008",
                "ionization type",
            ),
            ("detector", &self.detector, "MS:1000026", "detector type"),
        ] {
            if let Some(v) = v {
                h.components
                    .push((k.to_string(), acc.to_string(), format!("{cv}: {v}")));
            }
        }
        h.run_params.push((method::USERPARAM.to_string(), doc));
        h
    }
}

#[derive(Default)]
pub(super) struct AndiHeader {
    pub(super) fields: Vec<Field>,
    pub(super) title: Option<String>,
    pub(super) created: Option<String>,
    pub(super) user: Option<String>,
    pub(super) maker: Option<String>,
    pub(super) model: Option<String>,
    pub(super) series: Option<String>,
    pub(super) software: Option<String>,
    pub(super) firmware: Option<String>,
    pub(super) ionizzazione: Option<String>,
    pub(super) detector: Option<String>,
}

/// The attribute names that identify a person, a computer or a path of the acquisition.
fn identity(name: &str) -> bool {
    matches!(
        name,
        "operator_name" | "instrument_serial_no" | "source_file_reference" | "source_file_name"
    ) || name.starts_with("external_file_ref")
        || name.contains("path")
}

/// Where a global attribute is also in the document.
fn map(name: &str) -> Option<&'static str> {
    match name {
        "experiment_title" | "sample_name" => Some("sample.name"),
        "operator_name" => Some("operator.user"),
        "test_ionization_mode" => Some("ms.source.type"),
        _ => None,
    }
}

fn single(v: Vec<String>) -> Option<String> {
    v.into_iter().find(|s| !s.is_empty())
}

/// `20190312141102+0000` as `2019-03-12T14:11:02+00:00` (None when the text is not that).
fn iso(t: &str) -> Option<String> {
    let (d, z) = t.split_at(t.find(['+', '-']).unwrap_or(t.len()));
    if d.len() != 14 || !d.bytes().all(|c| c.is_ascii_digit()) {
        return None;
    }
    let zone = match z.len() {
        0 => String::new(),
        5 if z[1..].bytes().all(|c| c.is_ascii_digit()) => {
            format!("{}{}:{}", &z[..1], &z[1..3], &z[3..])
        }
        // some write the hours with one digit
        4 if z[1..].bytes().all(|c| c.is_ascii_digit()) => {
            format!("{}0{}:{}", &z[..1], &z[1..2], &z[2..])
        }
        _ => return None,
    };
    Some(format!(
        "{}-{}-{}T{}:{}:{}{zone}",
        &d[..4],
        &d[4..6],
        &d[6..8],
        &d[8..10],
        &d[10..12],
        &d[12..]
    ))
}

#[cfg(test)]
#[path = "header_tests.rs"]
mod tests;
