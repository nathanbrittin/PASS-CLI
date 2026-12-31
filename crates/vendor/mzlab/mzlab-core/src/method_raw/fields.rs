//! `method/1.fields` of a Thermo `.raw`: every field the file holds that the sections of the document do not carry, as `{origin, key, value, unit?, mapped?, identity?}`
//! (spec: `docs/agenti/method.md`). Fixed places of the container (header, sequence row, InstID, run header), the 62 fields of the scan trailer
//! (the value when it is the same in every scan, else the range), the lines of the LC script and the items of the XML method.

use crate::agilent::meta::Item;
use crate::method::V;
pub use crate::method_fields::{Field, Ident};
use opentfraw::generic_data::GenericValue;
use opentfraw::RawFileReader;

fn shown(v: &GenericValue) -> String {
    match v {
        GenericValue::Gap => String::new(),
        GenericValue::Int8(x) => x.to_string(),
        GenericValue::Bool(x) => x.to_string(),
        GenericValue::UInt8(x) => x.to_string(),
        GenericValue::Int16(x) => x.to_string(),
        GenericValue::UInt16(x) => x.to_string(),
        GenericValue::Int32(x) => x.to_string(),
        GenericValue::UInt32(x) => x.to_string(),
        GenericValue::Float32(x) => x.to_string(),
        GenericValue::Float64(x) => x.to_string(),
        GenericValue::String(x) => x.trim().to_string(),
    }
}

/// What one pass over the trailer keeps of a field.
struct Col {
    first: Option<String>,
    all_empty: bool,
    same: bool,
    /// Every value is a number (the type of the field says so): the range is kept, not the distinct values.
    numeric: bool,
    lo: f64,
    hi: f64,
    distinct: std::collections::HashSet<String>,
    /// The bits of the first value of a numeric field: while the values repeat them, their text is the one in `first` and nothing is formatted.
    first_bits: u64,
}

/// One value of a numeric field: the range, and whether it is the same as the first. The text of a number is only built for the first value and for the first one
/// that differs in its bits (it can still print the same, as two NaN do); after the field has changed nothing else is needed but the range.
fn numeric_step(c: &mut Col, v: &GenericValue) {
    let x = v.as_f64();
    if let Some(x) = x {
        c.lo = c.lo.min(x);
        c.hi = c.hi.max(x);
    }
    // a number is never an empty text
    c.all_empty = false;
    let bits = x.map_or(0, f64::to_bits);
    match &c.first {
        None => {
            c.first = Some(shown(v));
            c.first_bits = bits;
        }
        Some(f) if c.same && bits != c.first_bits || c.same && x.is_none() => {
            c.same &= *f == shown(v)
        }
        Some(_) => {}
    }
}

/// The 62 fields of the scan trailer: the value when it is the same in every scan, else `min..max` (numbers) or the number of distinct values. Fed one record
/// at a time by the single pass over the trailer of `metodo_raw` (the trailer is not kept in memory), which also feeds the series.
pub(super) struct Trailer(Vec<Col>);

impl Trailer {
    pub(super) fn new(raw: &RawFileReader) -> Trailer {
        use opentfraw::GenericType as T;
        let fields = &raw.scan_parameters_header.fields;
        Trailer(
            fields
                .iter()
                .map(|d| Col {
                    first: None,
                    all_empty: true,
                    same: true,
                    numeric: matches!(
                        d.field_type,
                        T::Int8
                            | T::UInt8
                            | T::Int16
                            | T::UInt16
                            | T::Int32
                            | T::UInt32
                            | T::Float32
                            | T::Float64
                    ),
                    lo: f64::INFINITY,
                    hi: f64::NEG_INFINITY,
                    distinct: Default::default(),
                    first_bits: 0,
                })
                .collect(),
        )
    }

    /// One record: `vals[i]` is field `i` decoded (`None` when it cannot be).
    pub(super) fn step(&mut self, vals: &[Option<GenericValue>]) {
        for (c, v) in self.0.iter_mut().zip(vals) {
            let Some(v) = v else { continue };
            if c.numeric {
                numeric_step(c, v);
                continue;
            }
            let t = shown(v);
            c.all_empty &= t.is_empty();
            match &c.first {
                None => c.first = Some(t.clone()),
                Some(f) => c.same &= *f == t,
            }
            c.distinct.insert(t);
        }
    }

    pub(super) fn finish(self, raw: &RawFileReader) -> Vec<Field> {
        const FROM: &str = "thermo-raw:ScanParameters";
        let mut out = Vec::new();
        for (d, c) in raw.scan_parameters_header.fields.iter().zip(self.0) {
            let label = d.label.trim().trim_end_matches(':').trim();
            let Some(first) = c.first else { continue };
            if label.is_empty() || c.all_empty {
                continue;
            }
            let (value, key) = if c.same {
                (first, label.to_string())
            } else if c.numeric {
                (format!("{}..{}", c.lo, c.hi), format!("{label} (min..max)"))
            } else {
                (
                    c.distinct.len().to_string(),
                    format!("{label} (distinct values)"),
                )
            };
            out.push(Field::new(FROM, &key, value));
        }
        out
    }
}

/// Seconds since the epoch of a clock reading without zone → `YYYY-MM-DDTHH:MM:SS`.
pub fn clock(secs: f64) -> Option<String> {
    if !secs.is_finite() || secs < 0.0 {
        return None;
    }
    let s = secs.floor() as i64;
    let (days, rem) = (s.div_euclid(86_400), s.rem_euclid(86_400));
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z.rem_euclid(146_097);
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let day = doy - (153 * mp + 2) / 5 + 1;
    let month = if mp < 10 { mp + 3 } else { mp - 9 };
    let year = yoe + era * 400 + i64::from(month <= 2);
    Some(format!(
        "{year:04}-{month:02}-{day:02}T{:02}:{:02}:{:02}",
        rem / 3600,
        rem % 3600 / 60,
        rem % 60
    ))
}

/// The version the file writes, and the layout it was read with when no real file verified that number.
fn version_fields(h: &opentfraw::header::FileHeader) -> Vec<Field> {
    let mut v = vec![Field::new(
        "thermo-raw:FileHeader",
        "Version",
        h.found_version,
    )];
    if h.found_version != h.version {
        v.push(Field::new(
            "thermo-raw:FileHeader",
            "Version read as",
            h.version,
        ));
    }
    v
}

/// The fixed places of the container.
fn container(raw: &RawFileReader) -> Vec<Field> {
    let (h, s, i) = (&raw.header, &raw.seq_row, &raw.seq_row.injection);
    let mut v = version_fields(&raw.header);
    for (tag, a) in [("AuditStart", &h.audit_start), ("AuditEnd", &h.audit_end)] {
        let from = format!("thermo-raw:FileHeader/{tag}");
        let when = clock(a.time).unwrap_or_default();
        v.push(if tag == "AuditStart" {
            Field::new(&from, "time", when).map("origin.file_created")
        } else {
            Field::new(&from, "time", when)
        });
        v.push(Field::new(&from, "tag1", &a.tag1).id());
        v.push(if tag == "AuditStart" {
            Field::new(&from, "tag2", &a.tag2).map("operator.user").id()
        } else {
            Field::new(&from, "tag2", &a.tag2).id()
        });
    }
    let q = "thermo-raw:SeqRow";
    v.push(Field::new(q, "RowNumber", i.row_number));
    v.push(Field::new(q, "InjectionVial", &i.vial));
    v.push(
        Field::new(q, "InjectionVolume", i.injection_volume)
            .unit("µL")
            .map("sample.injection_uL"),
    );
    v.push(Field::new(q, "SampleWeight", i.sample_weight));
    v.push(Field::new(q, "SampleVolume", i.sample_volume));
    v.push(Field::new(q, "IstdAmount", i.istd_amount));
    v.push(Field::new(q, "DilutionFactor", i.dilution_factor));
    v.push(Field::new(q, "Id", &s.id).map("sample.id"));
    v.push(Field::new(q, "Comment", &s.comment).map("sample.comment"));
    v.push(Field::new(q, "Vial", &s.vial).map("sample.vial"));
    v.push(
        Field::new(q, "InstMethod", &s.inst_method)
            .map("sample.method_file")
            .id(),
    );
    v.push(Field::new(q, "ProcMethod", &s.proc_method).id());
    v.push(Field::new(q, "FileName", &s.file_name).id());
    v.push(Field::new(q, "Path", &s.path).id());
    for (n, value) in s.user_labels.iter().enumerate() {
        let name = raw
            .raw_file_info
            .label_headings
            .get(n)
            .filter(|h| !h.is_empty())
            .cloned()
            .unwrap_or_else(|| format!("UserLabel{n}"));
        v.push(Field::new("thermo-raw:SeqRow/UserLabels", &name, value).id());
    }
    if !raw.as_info.text.trim().is_empty() {
        v.push(Field::new(
            "thermo-raw:ASInfo",
            "Text",
            raw.as_info.text.trim(),
        ));
    }
    let r = "thermo-raw:RawFileInfo";
    v.push(
        Field::new(r, "ComputerName", &raw.raw_file_info.computer_name)
            .map("operator.computer")
            .id(),
    );
    v.push(Field::new(
        r,
        "MethodFilePresent",
        raw.raw_file_info.preamble.method_file_present,
    ));
    v
}

/// InstID strings by position (measured on v66: model twice, serial number, software, hardware).
fn instid(raw: &RawFileReader) -> Vec<Field> {
    const NAMES: [(&str, Option<&str>); 5] = [
        ("Model", None),
        ("Model (2)", None),
        ("SerialNumber", Some("instrument.series")),
        ("SoftwareVersion", Some("instrument.software")),
        ("HardwareVersion", Some("instrument.hardware")),
    ];
    raw.inst_id_strings
        .iter()
        .enumerate()
        .filter(|(_, t)| !t.trim().is_empty())
        .map(|(n, t)| {
            let from = format!("thermo-raw:InstID#{n}");
            match NAMES.get(n) {
                Some((k, m)) => {
                    let c = Field::new(&from, k, t).map_opt(*m);
                    if n == 2 {
                        c.id()
                    } else {
                        c
                    }
                }
                None => Field::new(&from, &format!("String{n}"), t),
            }
        })
        .collect()
}

/// The analog controllers (pump pressure ...): the channel, its unit and the device it comes from.
fn analog(traces: &[opentfraw::AnalogTrace]) -> Vec<Field> {
    let mut v = Vec::new();
    for t in traces {
        let from = format!("thermo-raw:Controller{}", t.controller);
        v.push(Field::new(&from, "ChannelName", &t.name));
        v.push(Field::new(&from, "Unit", &t.unit));
        v.push(Field::new(&from, "Samples", t.values.len()));
        v.push(Field::new(&from, "DeviceDriver", &t.driver));
        v.push(Field::new(&from, "DeviceModel", &t.model));
        v.push(Field::new(&from, "DeviceSerialNumber", &t.serial).id());
    }
    v
}

fn run_header(raw: &RawFileReader) -> Vec<Field> {
    let i = &raw.run_header.sample_info;
    let q = "thermo-raw:RunHeader/SampleInfo";
    vec![
        Field::new(q, "FirstScan", i.first_scan_number),
        Field::new(q, "LastScan", i.last_scan_number),
        Field::new(q, "LowMz", i.low_mz).unit("m/z"),
        Field::new(q, "HighMz", i.high_mz).unit("m/z"),
        Field::new(q, "StartTime", i.start_time).unit("min"),
        Field::new(q, "EndTime", i.end_time).unit("min"),
        Field::new(q, "MaxIonCurrent", i.max_ion_current),
    ]
}

/// Where a key of the LC script ends up in the sections.
fn script_map(key: &str) -> Option<&'static str> {
    match key {
        "ColumnComp.CC.Temperature.Nominal" => Some("lc.oven_C"),
        "PumpModule.Pump.Pressure.UpperLimit" => Some("lc.pressure_max"),
        "PumpModule.Pump.Flow.Nominal" | "PumpModule.Pump.%B.Value" => Some("lc.gradient"),
        k if k.starts_with("SamplerModule.") => Some("autosampler.parameters"),
        _ => None,
    }
}

/// All the fields of the file, in a stable order (origin, key); the ones that name a person or a computer carry `identity`.
pub fn fields(
    raw: &RawFileReader,
    trailer: Vec<Field>,
    tune: &[opentfraw::generic_data::GenericRecord],
    (traces, devices): (&[opentfraw::AnalogTrace], &[opentfraw::DeviceLog]),
    pairs: &[super::script::Pair],
    xml: &[Item],
    ident: &Ident,
) -> Vec<V> {
    let mut all = container(raw);
    all.extend(instid(raw));
    all.extend(run_header(raw));
    all.extend(analog(traces));
    all.extend(trailer);
    all.extend(tune::fields(tune));
    if let Some(log) = &raw.status_log {
        all.extend(status::fields(log, status::MS));
    }
    for d in devices {
        let from = format!("thermo-raw:DeviceLog/{}", d.controller);
        all.extend(status::fields(&d.log, &from));
    }
    for (t, k, v, u) in pairs {
        let from = t.map_or("thermo-raw:InstrumentMethod/Script".to_string(), |t| {
            format!("thermo-raw:InstrumentMethod/Script@{t}min")
        });
        all.push(
            Field::new(&from, k, v)
                .unit(u.as_deref().unwrap_or(""))
                .map_opt(script_map(k)),
        );
    }
    // an XML item is a field only when a section carries it: an Orbitrap method has some 17 000 items, all kept as text in `raw`
    for it in xml.iter().filter(|it| it.name.contains("/ScanEvent/")) {
        all.push(
            Field::new("thermo-raw:InstrumentMethod/XML", &it.name, &it.value).map("ms.periods"),
        );
    }
    for c in &mut all {
        c.identita |= ident.names(&c.valore);
    }
    all.retain(|c| !c.valore.is_empty());
    crate::sortc::slice_by(&mut all, |a, b| {
        (&a.origine, &a.key).cmp(&(&b.origine, &b.key))
    });
    all.iter().filter_map(Field::json).collect()
}

mod status;
#[cfg(test)]
mod tests;
mod tune;
