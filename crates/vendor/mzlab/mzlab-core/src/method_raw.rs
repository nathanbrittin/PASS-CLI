//! The Thermo `.raw` adapter of `method/1` (`method.rs`): the sequence row (vial, volume, id, comment, method), the instrument (model, serial number, versions of
//! the InstID block), the people and the computer, the LC and the mass spectrometer methods embedded in the file (`method_raw/script.rs`) and, in `fields`,
//! every other field of the container, of the scan trailer and of the method (`method_raw/fields.rs`). What is only guessed from position is marked in `docs/agenti/method.md`.
//! The status log is in `fields` (`fields/status.rs`); when its schema is not found `warnings` says so.

mod detectors;
pub(crate) mod fields;
mod inclusion;
mod lock;
pub mod meth;
mod ole_raw;
mod registry;
mod script;
pub(crate) mod series;
mod settings;
mod summary;
#[cfg(test)]
mod tests;
pub(crate) mod tsq;
mod warnings;
#[cfg(test)]
use warnings::scan_warnings;
use warnings::{block_warnings, device_log_warning, file_warnings, guessed_head, skipped_warnings};

use crate::agilent;
use crate::method::{self, lc_sections, num, obj, text, Source, V};
use fields::Ident;
use opentfraw::RawFileReader;
use script::Block;
use std::io::{Read, Seek};

// the whole method of an Orbitrap (an XML of about 400 KB) fits; `method_fit` keeps the document within what the readers read
const GRAW_MAX: usize = 512 * 1024;

/// The last element of a Windows or Unix path.
fn leaf(p: &str) -> &str {
    p.rsplit(['\\', '/']).next().unwrap_or(p)
}

/// The source of the ionisation of the first scan, as its filter says (`FTMS + p ESI Full ms …`).
pub(crate) fn source_type<R: Read + Seek>(
    raw: &RawFileReader,
    source: &mut R,
) -> Option<&'static str> {
    // a run without scan events names its source in the method: the one full scan of a GC instrument, the transitions of a recent TSQ
    let f = raw
        .scan_filter(source, raw.run_header.sample_info.first_scan_number)
        .or_else(|| raw.method_scan.as_ref()?.ionization.clone())?;
    ["ESI", "NSI", "APCI", "APPI", "MALDI", "EI", "CI"]
        .into_iter()
        .find(|t| f.split_whitespace().any(|w| w == *t))
}

fn positive(x: f64) -> Option<f64> {
    (x > 0.0).then_some(x)
}

fn sample(raw: &RawFileReader) -> Option<V> {
    let (s, i) = (&raw.seq_row, &raw.seq_row.injection);
    let vial = if s.vial.trim().is_empty() {
        &i.vial
    } else {
        &s.vial
    };
    obj(vec![
        ("vial", text(vial)),
        ("injection_uL", num(positive(i.injection_volume))),
        ("method_file", text(leaf(&s.inst_method))),
        ("id", text(&s.id)),
        ("comment", text(&s.comment)),
        ("dilution", num(positive(i.dilution_factor))),
        ("weight", num(positive(i.sample_weight))),
        ("volume", num(positive(i.sample_volume))),
        ("istd", num(positive(i.istd_amount))),
    ])
}

fn strumento(raw: &RawFileReader) -> Option<V> {
    let id = |n: usize| {
        raw.inst_id_strings
            .get(n)
            .map(String::as_str)
            .and_then(text)
    };
    let model = raw
        .instrument_model
        .map(V::s)
        .or_else(|| id(1))
        .or_else(|| id(0));
    obj(vec![
        ("manufacturer", Some(V::s("Thermo Fisher Scientific"))),
        ("model", model),
        ("series", id(2)),
        ("hardware", id(4)),
        (
            "software",
            obj(vec![("name", Some(V::s("Xcalibur"))), ("version", id(3))])
                .map(|s| V::Arr(vec![s])),
        ),
    ])
}

/// The `ms` section: the source, and the scan events of the XML method.
fn ms<R: Read + Seek>(
    raw: &RawFileReader,
    source: &mut R,
    exps: Vec<V>,
    lock: Option<V>,
    settings: Option<V>,
) -> Option<V> {
    ms_of(source_type(raw, source), exps, lock, settings)
}

/// The `ms` section from its parts (a `.raw` knows the source from its scans, a standalone method has none).
fn ms_of(
    source: Option<&'static str>,
    exps: Vec<V>,
    lock: Option<V>,
    settings: Option<V>,
) -> Option<V> {
    obj(vec![
        ("source", obj(vec![("type", source.map(V::s))])),
        ("calibration", obj(vec![("lock_mass", lock)])),
        ("settings", settings),
        (
            "periods",
            obj(vec![("experiments", Some(V::Arr(exps)))]).map(|p| V::Arr(vec![p])),
        ),
    ])
}

fn pressure(pairs: &[script::Pair]) -> Option<V> {
    let (v, u) = script::setting(pairs, "PumpModule.Pump.Pressure.UpperLimit")?;
    obj(vec![
        ("value", num(Some(v))),
        ("unit", u.as_deref().and_then(text)),
    ])
}

/// The sampler settings of the script that are numbers.
fn sampler(pairs: &[script::Pair]) -> Option<V> {
    let params: Vec<V> = pairs
        .iter()
        .filter(|(t, k, _, _)| t.is_none() && k.starts_with("SamplerModule."))
        .filter_map(|(_, k, v, u)| {
            let n = v.replace(',', ".").parse::<f64>().ok()?;
            obj(vec![
                ("id", text(k)),
                ("value", num(Some(n))),
                ("unit", u.as_deref().and_then(text)),
            ])
        })
        .collect();
    obj(vec![("parameters", Some(V::Arr(params)))])
}

/// The texts of the method as they are (`raw`), cut to `GRAW_MAX` in all, the shortest given their room first (the LC script and the MS text are
/// never pushed out by a long XML), without the characters outside the XML `Char` production.
fn raw_texts(blocks: &[String]) -> Vec<V> {
    let mut order: Vec<usize> = (0..blocks.len()).collect();
    crate::sortc::slice_by(&mut order, |&a, &b| {
        blocks[a].len().cmp(&blocks[b].len()).then(a.cmp(&b))
    });
    let mut room = vec![0; blocks.len()];
    let mut left = GRAW_MAX;
    for i in order {
        room[i] = blocks[i].len().min(left);
        left -= room[i];
    }
    let mut out = Vec::new();
    for (b, &room) in blocks.iter().zip(&room) {
        let t = b;
        let mut end = room;
        while !t.is_char_boundary(end) {
            end -= 1;
        }
        let part = t.get(..end).unwrap_or("");
        // a block decoded from binary holds characters (U+FFFF, controls) no XML or JSON reader of the method accepts as text
        let part: String = part
            .chars()
            .filter(|&c| crate::mzmlwrite::xml_char(c))
            .collect();
        let part = part.as_str();
        let name = match script::classify(b) {
            Block::Script => "Method LC",
            Block::Xml => "Method XML",
            Block::Text => "Method MS",
        };
        out.extend(obj(vec![
            ("section", Some(V::s(name))),
            ("text", text(part)),
        ]));
    }
    out
}

/// The experiment of the transition table of a TSQ method, appended to `exps`; what the table or the file does not give is a warning.
fn tsq_experiment(blocks: &[String], exps: &mut Vec<V>, warn: &mut Vec<Option<V>>) {
    let not_decoded = |at: &str| {
        obj(vec![
            ("key", Some(V::s("meta.notDecoded"))),
            ("place", Some(V::s(at))),
        ])
    };
    match blocks.iter().find_map(|b| tsq::parse(b)) {
        Some(t) => {
            if t.cut {
                warn.push(not_decoded("Method MS: transitions cut by the file"));
            }
            exps.extend(tsq::experiment(&t, exps.len() + 1));
        }
        // a method that announces SRM transitions and gives no table that parses: the transitions stay in `raw`
        None if blocks.iter().any(|b| tsq::announces_transitions(b)) => {
            warn.push(not_decoded("Method MS: transitions"));
        }
        None => {}
    }
}

/// The inclusion list of the readable text goes to the last experiment (the data dependent one follows the survey scan), or to an experiment of its own.
fn inclusion_list(texts: &[&str], exps: &mut Vec<V>) {
    let Some(list) = texts.iter().find_map(|t| inclusion::parse(t)) else {
        return;
    };
    let section = inclusion::section(&list);
    match exps.last_mut() {
        Some(V::Obj(f)) => f.push(("inclusion", section)),
        _ => exps.extend(obj(vec![
            ("index", num(Some(1.0))),
            ("inclusion", Some(section)),
        ])),
    }
}

/// The texts of the embedded method: those of its OLE container and the ones the scan adds; a method read only by the scan carries a warning.
fn method_blocks<R: Read + Seek>(
    raw: &RawFileReader,
    source: &mut R,
) -> (Vec<String>, Vec<Option<V>>) {
    let container = ole_raw::streams(raw, source);
    let scanned = raw.instrument_method_blocks(source);
    let Some(c) = container else {
        let lost = raw.raw_file_info.preamble.method_file_present && !scanned.is_empty();
        let w = lost.then(|| {
            obj(vec![
                ("key", Some(V::s("meta.notDecoded"))),
                (
                    "place",
                    Some(V::s(
                        "Method: OLE container not found (texts found by scanning)",
                    )),
                ),
            ])
        });
        return (scanned, w.into_iter().collect());
    };
    (ole_raw::merge(&c, scanned), Vec::new())
}

/// The experiments of `ms`: the scan events of the XML completed by the settings of the text, the TSQ table and the inclusion list; and those settings.
fn experiments_of(
    blocks: &[String],
    items: &[agilent::meta::Item],
    warn: &mut Vec<Option<V>>,
) -> (Vec<V>, Vec<settings::Setting>) {
    let texts: Vec<&str> = blocks
        .iter()
        .filter(|b| script::classify(b) == Block::Text)
        .map(String::as_str)
        .collect();
    let mut settings = settings::parse(&texts);
    let mut exps = settings::refine(script::experiments(items), &settings);
    if exps.is_empty() {
        exps = summary::experiments(&texts);
    }
    let (global, cut) = summary::global_settings(&texts, &settings);
    settings.extend(global);
    if cut {
        warn.push(obj(vec![
            ("key", Some(V::s("meta.notDecoded"))),
            (
                "place",
                Some(V::s("Method MS: global settings cut (text stays in raw)")),
            ),
        ]));
    }
    tsq_experiment(blocks, &mut exps, warn);
    inclusion_list(&texts, &mut exps);
    (exps, settings)
}

/// The scan trailer read once, each record decoded once: its fields for `fields` and its series for `log_series`.
fn trailer_pass<R: Read + Seek>(
    raw: &RawFileReader,
    source: &mut R,
) -> (Vec<fields::Field>, Vec<series::Entry>) {
    let mut t = fields::Trailer::new(raw);
    let n = raw.scan_parameters_header.fields.len();
    let mut vals = Vec::with_capacity(n);
    let entries = series::index(raw, &mut |row| {
        raw.scan_parameters.for_each(source, &mut |k, rec| {
            vals.clear();
            vals.extend((0..n).map(|i| rec.value(i)));
            t.step(&vals);
            row(k, &|i| vals.get(i)?.as_ref().and_then(series::number_of));
        });
    });
    (t.finish(raw), entries)
}

/// The `method/1` document of a `.raw` already opened as `raw` (`source` is the same file, read again for the texts of the method). Never an error: what is missing is absent.
/// The LC section of a Thermo method with what only its script gives: the pump pressure limit and, when the script names them, the eluents (with the lines they were read from).
fn lc_with_script_values(mut v: V, pairs: &[script::Pair]) -> V {
    if let V::Obj(f) = &mut v {
        f.extend(pressure(pairs).map(|p| ("pressure_max", p)));
        if let Some(s) = settings::solvents(pairs) {
            f.push(("solvents", s));
            let at = "LC script: the %A_Equate and %B_Equate lines of the pump module";
            if let Some((_, V::Obj(src))) = f.iter_mut().find(|(k, _)| *k == "sources") {
                src.extend(
                    obj(vec![("kind", text("read")), ("at", text(at))]).map(|v| ("solvents", v)),
                );
            }
        }
    }
    v
}

/// The names of the computer and the paths of the file, which mark a field as `identity`.
fn ident_of(raw: &RawFileReader) -> Ident {
    let s = &raw.seq_row;
    Ident {
        computer: raw.raw_file_info.computer_name.clone(),
        paths: [&s.path, &s.file_name, &s.inst_method, &s.proc_method]
            .iter()
            .map(|p| (*p).clone())
            .collect(),
        ..Default::default()
    }
}

pub fn from_raw<R: Read + Seek>(
    raw: &RawFileReader,
    source: &mut R,
    src: &Source,
    notes: &crate::raw::ScanNotes,
) -> String {
    let s = &raw.seq_row;
    let path = crate::method_origin::join_path(&s.path, &s.file_name);
    let path = Some(path).filter(|p| !p.is_empty());
    let (trailer, mut voci) = trailer_pass(raw, source);
    let devices = raw.device_logs(source);
    voci.extend(series::device_index(&devices.status));
    let ident = ident_of(raw);
    let (blocks, mut warn) = method_blocks(raw, source);
    let (traces, unread) = raw.analog_traces_counted(source);
    let by = |b: Block| blocks.iter().find(|t| script::classify(t) == b);
    let script_text = by(Block::Script).map(String::as_str).unwrap_or("");
    let pairs = script::script_pairs(script_text);
    let items = by(Block::Xml)
        .map(|x| script::xml_items(script::xml_of(x)))
        .unwrap_or_default();
    let (lc, _) = script::lc_of(script_text).map_or((None, None), |l| lc_sections(&l));
    let lc = lc.map(|v| lc_with_script_values(v, &pairs));
    warn.extend(file_warnings(raw, notes, &guessed_head(raw, source)));
    warn.extend(skipped_warnings(&unread, ""));
    warn.extend(device_log_warning(devices.unread));
    let (exps, settings) = experiments_of(&blocks, &items, &mut warn);
    warn.extend(block_warnings(
        &blocks,
        raw.pda_field(source).ok().map(|f| f.is_some()),
    ));
    let lock = lock::section(raw, source, &blocks);
    let tune = raw.tune_data(source);
    let doc = obj(vec![
        ("schema", Some(V::s(method::SCHEMA))),
        (
            "origin",
            method::origin_at(
                src,
                fields::clock(raw.header.audit_start.time).as_deref(),
                path.as_deref(),
            ),
        ),
        ("sample", sample(raw)),
        ("instrument", strumento(raw)),
        (
            "operator",
            obj(vec![
                ("user", text(&raw.header.audit_start.tag2)),
                ("computer", text(&raw.raw_file_info.computer_name)),
            ]),
        ),
        (
            "ms",
            ms(raw, source, exps, lock, settings::section(&settings)),
        ),
        ("lc", lc),
        ("detectors", detectors::section(&blocks)),
        ("autosampler", sampler(&pairs)),
        (
            "fields",
            Some(V::Arr(fields::fields(
                raw,
                trailer,
                &tune,
                (&traces, &devices.status),
                &pairs,
                &items,
                &ident,
            ))),
        ),
        ("log", registry::section(&raw.error_log, &devices.errors)),
        ("log_series", Some(V::Arr(series::sezione(&voci)))),
        ("raw", Some(V::Arr(raw_texts(&blocks)))),
        (
            "warnings",
            Some(V::Arr(warn.into_iter().flatten().collect())),
        ),
    ]);
    doc.map_or_else(String::new, |d| d.json())
}
