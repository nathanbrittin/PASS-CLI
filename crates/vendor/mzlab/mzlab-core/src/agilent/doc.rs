//! The `method/1` document (`method.rs`) of an Agilent `.D` run: the sample and the sequence row, the instrument (model, serial number, firmware, acquisition
//! program), the people and the computer, the EI source with its tune values, the scan range or the SIM groups of the method, and in `fields` every name/value of
//! the side files (`AgilentD::metadata`) with the section that carries it. The method report, the run start and the converter log go whole to `raw`. A block of
//! the folder that is not decoded is named in `warnings`.

use super::AgilentD;
use crate::method::{self, num, obj, text, Source, V};
use crate::method_fields::{Field, Ident};

const GRAW_MAX: usize = 256 * 1024;
/// The files whose text goes whole to `raw` (origin, title).
const TEXTS: [(&str, &str); 3] = [
    ("acqmeth.txt", "Method GC/MS"),
    ("runstart.txt", "Run start"),
    ("IndexedDataConverter.log", "Converter log"),
];
const SEQ: &str = "AcqData/sequence.xml";
const SEQ_ROW: &str = "SequenceTableDataSet/Sequence/";

impl AgilentD {
    fn seq(&self, name: &str) -> Option<&str> {
        self.field(SEQ, &format!("{SEQ_ROW}{name}"))
    }

    fn seq_number(&self, name: &str) -> Option<f64> {
        self.seq(name)?.trim().replace(',', ".").parse().ok()
    }

    /// The first computer the audit trail names.
    fn computer(&self) -> Option<&str> {
        self.field(
            "AcqData-CumulativeAuditTrail.xml",
            "AuditTrailDataSet/AuditTrailEntry/ComputerName",
        )
    }

    fn operator(&self) -> Option<&str> {
        self.field(SEQ, "SequenceTableDataSet@SequenceOperator")
            .filter(|v| !v.trim().is_empty())
            .or_else(|| self.field("AcqData/sample_info.xml", "OperatorName"))
    }
}

fn campione(d: &AgilentD) -> Option<V> {
    obj(vec![
        ("name", d.sample_name().and_then(text)),
        ("vial", d.seq("Vial").and_then(text)),
        ("injection_uL", num(d.seq_number("InjectorVolume"))),
        ("method_file", d.seq("AcqMethodFileName").and_then(text)),
        ("dilution", num(d.seq_number("Dilution"))),
    ])
}

fn strumento(d: &AgilentD) -> Option<V> {
    let dev = d.device.as_ref();
    let model = dev.map(|v| format!("{} {}", v.model, v.name));
    let soft = d.acquisition_software().and_then(|(_, name, version)| {
        obj(vec![("name", text(&name)), ("version", text(&version))])
    });
    obj(vec![
        ("manufacturer", Some(V::s("Agilent Technologies"))),
        ("model", model.as_deref().and_then(text)),
        ("series", dev.and_then(|v| text(&v.serial))),
        ("firmware", dev.and_then(|v| text(&v.firmware))),
        ("software", soft.map(|s| V::Arr(vec![s]))),
    ])
}

pub(super) fn param(id: &str, label: &str, value: f64, unit: &str) -> Option<V> {
    obj(vec![
        ("id", text(id)),
        ("label", text(label)),
        ("value", num(Some(value))),
        ("unit", text(unit)),
    ])
}

/// The tune values of the method report that are numbers (`tune EMISSION`, …): the settings of the EI source and of the analyser.
fn tune(d: &AgilentD) -> Vec<V> {
    d.metadata
        .iter()
        .filter(|i| i.origin == "acqmeth.txt")
        .filter_map(|i| {
            let id = i.name.strip_prefix("tune ")?;
            let v: f64 = i.value.split_whitespace().next()?.parse().ok()?;
            param(id, "", v, "")
        })
        .collect()
}

/// One experiment for a scan method (its mass range), one per group for a SIM method (start time, resolution, and each ion with its dwell time).
fn experiments(d: &AgilentD) -> Vec<V> {
    let Some(m) = &d.method else { return vec![] };
    if m.mode == "SIM" {
        return m
            .groups
            .iter()
            .enumerate()
            .filter_map(|(k, g)| {
                let mut p = vec![param("start", "Group start time", g.start_min, "min")];
                p.push(
                    g.resolution
                        .and_then(|r| param("resolution", "Resolution", r, "")),
                );
                for (n, (mz, dwell)) in g.ions.iter().enumerate() {
                    p.push(param(&format!("ion{}", n + 1), "SIM ion", *mz, "m/z"));
                    p.push(param(
                        &format!("dwell{}", n + 1),
                        "Dwell time",
                        *dwell,
                        "ms",
                    ));
                }
                obj(vec![
                    ("index", Some(V::Num((k + 1) as f64))),
                    ("type", Some(V::s("SIM"))),
                    (
                        "parameters",
                        Some(V::Arr(p.into_iter().flatten().collect())),
                    ),
                ])
            })
            .collect();
    }
    let range = m.low_mass.zip(m.high_mass);
    let mut p = vec![
        m.solvent_delay_min
            .and_then(|v| param("solvent_delay", "Solvent delay", v, "min")),
        m.threshold
            .and_then(|v| param("threshold", "Threshold", v, "")),
    ];
    p.retain(Option::is_some);
    obj(vec![
        ("index", Some(V::Num(1.0))),
        ("mz", range.map(|(a, b)| V::Arr(vec![V::Num(a), V::Num(b)]))),
        (
            "parameters",
            Some(V::Arr(p.into_iter().flatten().collect())),
        ),
    ])
    .into_iter()
    .collect()
}

fn ms(d: &AgilentD) -> Option<V> {
    obj(vec![
        (
            "source",
            obj(vec![
                ("type", d.is_gc().then(|| V::s("EI"))),
                ("parameters", Some(V::Arr(tune(d)))),
            ]),
        ),
        (
            "periods",
            obj(vec![("experiments", Some(V::Arr(experiments(d))))]).map(|p| V::Arr(vec![p])),
        ),
    ])
}

/// Where a field is carried by a section of the document (`mapped`), by origin and name.
fn mapped(origin: &str, name: &str) -> Option<&'static str> {
    match (origin, name) {
        ("AcqData/Devices.xml", n) if n.ends_with("/SerialNumber") => Some("instrument.series"),
        ("AcqData/Devices.xml", n) if n.ends_with("/FirmwareVersion") => {
            Some("instrument.firmware")
        }
        ("AcqData/Devices.xml", n) if n.ends_with("/ModelNumber") || n.ends_with("/Name") => {
            Some("instrument.model")
        }
        ("AcqData/Contents.xml", "Contents/AcqSoftwareVersion") => Some("instrument.software"),
        ("AcqData/Contents.xml", "Contents/AcquiredTime") => Some("origin.file_created"),
        (SEQ, "SequenceTableDataSet@SequenceOperator") => Some("operator.user"),
        ("AcqData/sample_info.xml", "OperatorName") => Some("operator.user"),
        (SEQ, n) if n.ends_with("/SampleName") => Some("sample.name"),
        (SEQ, n) if n.ends_with("/Vial") => Some("sample.vial"),
        (SEQ, n) if n.ends_with("/InjectorVolume") => Some("sample.injection_uL"),
        (SEQ, n) if n.ends_with("/AcqMethodFileName") => Some("sample.method_file"),
        (SEQ, n) if n.ends_with("/Dilution") => Some("sample.dilution"),
        ("AcqData-CumulativeAuditTrail.xml", n) if n.ends_with("/ComputerName") => {
            Some("operator.computer")
        }
        ("acqmeth.txt", n) if n.starts_with("tune ") => Some("ms.source.parameters"),
        _ => None,
    }
}

/// A value that is a Windows path (`D:\MassHunter\…`).
fn is_path(v: &str) -> bool {
    let b = v.as_bytes();
    (b.len() > 3 && b[0].is_ascii_alphabetic() && &b[1..3] == b":\\") || v.starts_with("\\\\")
}

/// Fields that name a person or a place by their kind, whatever the value.
fn is_identity(origin: &str, name: &str) -> bool {
    name.ends_with("/SerialNumber")
        || name.ends_with("/ComputerName")
        || name.ends_with("/User")
        || name.ends_with("OperatorName")
        || (origin == SEQ && name == "SequenceTableDataSet@SequenceOperator")
}

fn ident(d: &AgilentD) -> Ident {
    Ident {
        computer: d.computer().unwrap_or("").to_string(),
        paths: d
            .metadata
            .iter()
            .filter(|i| is_path(&i.value))
            .map(|i| i.value.clone())
            .collect(),
        names: d
            .device
            .iter()
            .map(|v| v.serial.clone())
            .filter(|s| !s.is_empty())
            .collect(),
    }
}

fn fields(d: &AgilentD, ident: &Ident) -> Vec<V> {
    let mut all: Vec<Field> = d
        .metadata
        .iter()
        .filter(|i| !(i.name == "text" && TEXTS.iter().any(|(o, _)| *o == i.origin)))
        .map(|i| {
            let mut c = Field::new(&i.origin, &i.name, &i.value);
            c.mappato = mapped(&i.origin, &i.name);
            if c.mappato.is_none() {
                c.mappato = super::lcdoc::mapped(&i.origin, &i.name, &i.value);
            }
            c.identita = is_identity(&i.origin, &i.name) || ident.names(&i.value);
            c
        })
        .collect();
    all.retain(|c| !c.valore.is_empty());
    crate::sortc::slice_by(&mut all, |a, b| {
        (&a.origine, &a.key).cmp(&(&b.origine, &b.key))
    });
    all.iter().filter_map(Field::json).collect()
}

/// The texts the folder holds whole (method report, run start, converter log), cut to `GRAW_MAX` in all.
fn raw_texts(d: &AgilentD) -> Vec<V> {
    let mut left = GRAW_MAX;
    let mut out = Vec::new();
    for (origin, title) in TEXTS {
        let Some(t) = d
            .metadata
            .iter()
            .find(|i| i.origin == origin && i.name == "text")
        else {
            continue;
        };
        let t = &t.value;
        let mut end = t.len().min(left);
        while !t.is_char_boundary(end) {
            end -= 1;
        }
        let part = t.get(..end).unwrap_or("");
        left = left.saturating_sub(part.len());
        out.extend(obj(vec![
            ("section", Some(V::s(title))),
            ("text", text(part)),
        ]));
    }
    out
}

/// The blocks the reader keeps only as bytes and SHA-1 (`undecoded bytes` in the metadata), then what was left out (`AgilentD::notes`).
fn warnings(d: &AgilentD) -> Vec<V> {
    let mut seen: Vec<&str> = Vec::new();
    for i in d.metadata.iter().filter(|i| i.name == "undecoded bytes") {
        if !seen.contains(&i.origin.as_str()) {
            seen.push(&i.origin);
        }
    }
    let note = |k: &str, o: &str| obj(vec![("key", Some(V::s(k))), ("place", text(o))]);
    let undecoded = seen.into_iter().map(|o| note("meta.notDecoded", o));
    // a field of an unknown type skipped by its size, or a spectrum of a kind not read, is not damage: the program does not decode it
    let left_out = d.notes.iter().map(|o| {
        note(
            if [
                "MSScan.xsd:",
                "MSScan.bin: each record holds",
                "IMSFrameMeth.xml:",
            ]
            .iter()
            .any(|f| o.starts_with(f))
            {
                "meta.notDecoded"
            } else {
                "meta.damaged"
            },
            o,
        )
    });
    undecoded.chain(left_out).flatten().collect()
}

impl AgilentD {
    /// The `method/1` document of the run. Never an error: what is missing is absent.
    pub fn method(&self, src: &Source) -> String {
        let ident = ident(self);
        let created = self
            .acquired()
            .map(|t| t.chars().take(19).collect::<String>());
        let (sample, instrument, acquisition) = (campione(self), strumento(self), ms(self));
        let (sample, instrument, acquisition) =
            super::lcdoc::extend(self, sample, instrument, acquisition);
        // the data folder as the instrument PC named it: the first drive path of the sample file that ends in `.d`
        let path = self
            .metadata
            .iter()
            .filter(|i| i.origin == "AcqData/sample_info.xml" && is_path(&i.value))
            .find(|i| {
                i.value
                    .trim_end_matches(['\\', '/'])
                    .to_ascii_lowercase()
                    .ends_with(".d")
            })
            .map(|i| i.value.trim().to_string());
        let mut parts = vec![
            ("schema", Some(V::s(method::SCHEMA))),
            (
                "origin",
                method::origin_at(src, created.as_deref(), path.as_deref()),
            ),
            ("sample", sample),
            ("instrument", instrument),
            (
                "operator",
                obj(vec![
                    ("user", self.operator().and_then(text)),
                    ("computer", self.computer().and_then(text)),
                ]),
            ),
            ("ms", acquisition),
        ];
        parts.extend(super::lcdoc::sections(self));
        parts.extend([
            ("fields", Some(V::Arr(fields(self, &ident)))),
            ("log", Some(V::Arr(super::audit::entries(&self.metadata)))),
            ("raw", Some(V::Arr(raw_texts(self)))),
            ("warnings", Some(V::Arr(warnings(self)))),
        ]);
        let doc = obj(parts);
        doc.map_or_else(String::new, |d| d.json())
    }
}
