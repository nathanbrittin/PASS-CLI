//! The `method/1` document (`docs/agenti/method.md`) and the header of the mzML of a MassLynx folder: the sample and the instrument of `_HEADER.TXT`, the functions of the method (range,
//! collision energy, channels Q1/Q3/dwell/CE), the LC of `_INLET.INF`, the lock mass (declared, never applied). The user and the paths of the acquisition computer are marked `identity`.
//! Every line of the text files goes to `fields` with the section it comes from; what the reader does not decode is named in `warnings`.

use super::folder::{base, read_error};
use super::inf::{Entry, Mode};
use super::load::Fun;
use super::lockmass::State;
use super::reader::WatersReader;
use mzlab_core::error::Result;
use mzlab_core::lock_mass;
use mzlab_core::method::{self, num, obj, sha1_hex, text, Source, SrcFile, V};
use mzlab_core::method_fields::Field;
use mzlab_core::mzmlwrite::Header;

/// The most files named in `origin` and the most fields kept.
const FILE_MAX: usize = 200;
const FIELDS_MAX: usize = 4000;
const FORMAT: &str = "waters-raw";

/// The SHA-1 of every member: the one the caller took while it copied the file, else computed once (the members are read through, none is held).
fn prints(l: &mut WatersReader) -> &[Option<String>] {
    if l.sha1.is_none() {
        let v =
            l.c.fs
                .members
                .iter_mut()
                .map(|m| {
                    let known = m.sha1.clone();
                    known.or_else(|| sha1_hex(&mut m.data, m.dim).ok())
                })
                .collect();
        l.sha1 = Some(v);
    }
    l.sha1.as_deref().unwrap_or_default()
}

/// `30-Apr-2022` and `00:26:58` as `2022-04-30T00:26:58` (the clock of the acquisition PC, no zone).
fn iso(data: &str, now: &str) -> Option<String> {
    let mut p = data.trim().split('-');
    let (g, m, a) = (p.next()?, p.next()?, p.next()?);
    let month = [
        "jan", "feb", "mar", "apr", "may", "jun", "jul", "aug", "sep", "oct", "nov", "dec",
    ]
    .iter()
    .position(|x| m.to_ascii_lowercase().starts_with(x))?
        + 1;
    let (g, a): (u32, u32) = (g.parse().ok()?, a.parse().ok()?);
    let now = now.trim();
    (now.len() == 8 && (1..=31).contains(&g)).then(|| format!("{a:04}-{month:02}-{g:02}T{now}"))
}

fn acquisito(l: &WatersReader) -> Option<String> {
    iso(
        l.testata.get("Acquired Date")?,
        l.testata.get("Acquired Time")?,
    )
}

/// «XEVO-TQXS#WBA0927» → (model, serial); «NotSet» is no serial.
fn instrument_of(l: &WatersReader) -> (Option<String>, Option<String>) {
    let Some(i) = l.testata.get("Instrument") else {
        return (None, None);
    };
    let (m, s) = i.split_once('#').unwrap_or((i, ""));
    let s = s.trim();
    let series = (!s.is_empty() && !s.eq_ignore_ascii_case("NotSet")).then(|| s.to_string());
    (Some(m.trim().to_string()).filter(|m| !m.is_empty()), series)
}

fn kind(f: &Fun) -> &'static str {
    if f.f.mirato() {
        "MRM"
    } else if f.f.optical() {
        "DAD"
    } else if f.f.riferimento() {
        "lock mass"
    } else if f.livello == 2 && f.ext.rampa.is_some() && f.ext.mode != Mode::Msms {
        "MSe"
    } else if f.livello == 2 {
        "MS2"
    } else {
        "MS"
    }
}

fn polarity_v(p: i8) -> Option<V> {
    match p {
        1 => Some(V::s("positive")),
        -1 => Some(V::s("negative")),
        _ => None,
    }
}

fn param(id: &str, label: &str, value: f64, units: &str) -> Option<V> {
    obj(vec![
        ("id", text(id)),
        ("label", text(label)),
        (
            "value",
            num(Some(value)).filter(|_| value.is_finite() && value != 0.0),
        ),
        ("unit", text(units)),
    ])
}

fn experiment(f: &Fun) -> Option<V> {
    // the channel records of a scanning function hold its range, not transitions
    let mirato = f.f.mirato();
    let transitions: Vec<V> =
        f.f.channels()
            .iter()
            .filter(|_| mirato)
            .enumerate()
            .filter_map(|(j, &(q1, q3, dw))| {
                obj(vec![
                    ("q1", num(Some(f64::from(q1)))),
                    ("q3", num(Some(f64::from(q3)))),
                    ("dwell_ms", num(Some(f64::from(dw) * 1000.0))),
                    ("ce_eV", num(f.ee.as_ref().and_then(|t| t.energy(j)))),
                    ("name", f.names.get(j).and_then(|n| text(n))),
                    ("polarity", polarity_v(f.polarita)),
                ])
            })
            .collect();
    let mz =
        f.f.interval()
            .filter(|_| !mirato && !f.f.optical())
            .map(|(a, b)| V::Arr(vec![V::Num(a), V::Num(b)]));
    let ce = match (f.ext.rampa, f.ext.ce) {
        (Some((a, b)), _) => Some(V::Arr(vec![V::Num(a), V::Num(b)])),
        (None, Some(c)) => Some(V::Arr(vec![V::Num(c)])),
        _ => None,
    };
    obj(vec![
        ("index", Some(V::Num(f64::from(f.f.indice)))),
        ("type", Some(V::s(kind(f)))),
        ("scan_type", (!mirato).then(|| V::s(kind(f)))),
        (
            "ms_level",
            (!mirato && !f.f.optical()).then(|| V::Num(f64::from(f.livello))),
        ),
        ("mz", mz),
        ("ce_eV", ce.filter(|_| !mirato)),
        (
            "parameters",
            Some(V::Arr(
                [
                    param("cycle_time", "Cycle time", f64::from(f.f.cycle_s), "s"),
                    param(
                        "tof_depth",
                        "TOF bins per push",
                        f64::from(f.f.tof_depth),
                        "",
                    ),
                ]
                .into_iter()
                .flatten()
                .collect(),
            )),
        ),
        ("transitions", Some(V::Arr(transitions))),
    ])
}

fn ms(l: &WatersReader) -> Option<V> {
    let experiments: Vec<V> = l.funs.iter().filter_map(experiment).collect();
    let reference = l.funs.iter().find(|f| f.f.riferimento());
    let lock = reference.and_then(|f| {
        let applied = match &l.lock {
            State::Applies(x) if !l.uncorrected => Some(format!(
                "applied to the scans stored as measured, median {:+.1} ppm, from {:.4} m/z in function {}; scans marked 0x4C or 0x5C are already corrected by the acquisition",
                x.median_ppm(),
                x.reference,
                x.function
            )),
            State::Applies(_) => Some("left out on request: the m/z as measured".to_string()),
            State::Left(why) => Some(why.clone()),
            State::None => None,
        };
        obj(vec![
            (
                "mode",
                Some(V::s(applied.as_deref().unwrap_or(
                    "reference function; scans marked 0x4C or 0x5C in the index are as the acquisition stored them (already calibrated, with any lock mass correction of the acquisition); mzLab applies no correction of its own",
                ))),
            ),
            ("number_in_trailer", Some(V::Num(f64::from(f.f.indice)))),
        ])
    });
    obj(vec![
        (
            "source",
            obj(vec![("type", source(l).as_deref().and_then(text))]),
        ),
        (
            "periods",
            obj(vec![("experiments", Some(V::Arr(experiments)))]).map(|p| V::Arr(vec![p])),
        ),
        ("calibration", obj(vec![("lock_mass", lock)])),
    ])
}

/// «Type - ESI» of the section «Source Information».
fn source(l: &WatersReader) -> Option<String> {
    l.ext
        .voci
        .iter()
        .find(|v| v.section == "Source Information" && v.key == "Type")
        .map(|v| v.valore.clone())
}

fn lc(l: &WatersReader) -> Option<V> {
    let i = l.inlet.as_ref()?;
    // %A is what the others leave: it is written, with %C and %D, only for a pump that mixes more than two solvents.
    let more = i
        .gradiente
        .iter()
        .any(|g| g.pct[2..].iter().flatten().any(|v| *v > 0.0));
    let rows = i.gradiente.iter().filter_map(|g| {
        let of = |k: usize| num(g.pct[k]).filter(|_| more);
        obj(vec![
            ("t_min", num(Some(g.t))),
            ("A_pct", of(0)),
            ("B_pct", num(g.pct[1])),
            ("C_pct", of(2)),
            ("D_pct", of(3)),
            ("flow_mL_min", num(g.flow)),
        ])
    });
    let first = i.gradiente.first();
    obj(vec![
        ("gradient", Some(V::Arr(rows.collect()))),
        ("flow_mL_min", num(first.and_then(|g| g.flow))),
        ("B_start_pct", num(first.and_then(|g| g.pct[1]))),
        (
            "solvents",
            Some(V::Arr(
                i.solvents
                    .iter()
                    .filter_map(|(c, n)| obj(vec![("channel", text(c)), ("name", text(n))]))
                    .collect(),
            )),
        ),
        ("oven_C", num(i.oven_c)),
        ("duration_min", num(i.duration_min)),
        (
            "sources",
            obj(vec![
                (
                    "gradient",
                    read(first.is_some(), "_INLET.INF (Gradient Table)"),
                ),
                (
                    "flow",
                    read(
                        first.is_some_and(|g| g.flow.is_some()),
                        "_INLET.INF (Gradient Table, first row)",
                    ),
                ),
                (
                    "solvents",
                    read(!i.solvents.is_empty(), "_INLET.INF (Solvent Name)"),
                ),
                (
                    "oven",
                    read(i.oven_c.is_some(), "_INLET.INF (Target Column Temperature)"),
                ),
                (
                    "run_time",
                    read(i.duration_min.is_some(), "_INLET.INF (Run Time)"),
                ),
            ]),
        ),
    ])
}

/// Where a value of the LC program was read, for the view of the method.
fn read(there: bool, at: &str) -> Option<V> {
    there.then(|| obj(vec![("kind", text("read")), ("at", text(at))]))?
}

/// A value that names the acquisition computer or one of its folders.
fn identifier(key: &str, value: &str) -> bool {
    value.contains(":\\")
        || value.starts_with("\\\\")
        || matches!(
            key,
            "User Name" | "Submitter" | "Laboratory Name" | "Computer Name"
        )
}

fn fields_of(origin: &str, entries: &[Entry], dest: &mut Vec<Field>) {
    for v in entries {
        if dest.len() >= FIELDS_MAX {
            return;
        }
        let o = if v.section.is_empty() {
            origin.to_string()
        } else {
            format!("{origin}#{}", v.section)
        };
        let c = Field::new(&o, &v.key, &v.valore);
        dest.push(if identifier(&v.key, &v.valore) {
            c.id()
        } else {
            c
        });
    }
}

fn fields(l: &WatersReader) -> Vec<Field> {
    let mut out = Vec::new();
    for (k, v) in &l.testata.entries {
        if out.len() >= FIELDS_MAX {
            break;
        }
        let map = match k.as_str() {
            "Sample Description" => Some("sample.name"),
            "Bottle Number" => Some("sample.vial"),
            "SampleID" => Some("sample.id"),
            "User Name" => Some("operator.user"),
            "Instrument" => Some("instrument.model"),
            _ => None,
        };
        let c = Field::new("waters:_HEADER.TXT", k, v);
        let c = if identifier(k, v) { c.id() } else { c };
        out.push(match map {
            Some(m) => c.map(m),
            None => c,
        });
    }
    fields_of("waters:_extern.inf", &l.ext.voci, &mut out);
    if let Some(i) = &l.inlet {
        fields_of("waters:_INLET.INF", &i.entries, &mut out);
    }
    for a in &l.analogiche {
        out.push(Field::new("waters:_CHROMS.INF", &a.name, &a.raw_value).unit(&a.units));
    }
    out
}

fn origin(l: &mut WatersReader) -> Source {
    let sha = prints(l).to_vec();
    let mut files: Vec<SrcFile> =
        l.c.fs
            .members
            .iter()
            .zip(sha)
            .map(|(m, s)| SrcFile {
                name: base(&m.name).to_string(),
                sha1: s,
                bytes: m.dim,
            })
            .collect();
    mzlab_core::sortc::slice_by(&mut files, |a, b| a.name.cmp(&b.name));
    files.truncate(FILE_MAX);
    Source {
        format: FORMAT,
        files,
        sample: None,
    }
}

pub(super) fn document(l: &mut WatersReader) -> Result<String> {
    let src = origin(l);
    let (model, series) = instrument_of(l);
    let h = |k: &str| l.testata.get(k).and_then(text);
    let method_file = l.testata.get("MS Method").map(|p| base(p).to_string());
    let doc = obj(vec![
        ("schema", Some(V::s(method::SCHEMA))),
        ("origin", method::origin(&src, acquisito(l).as_deref())),
        (
            "sample",
            obj(vec![
                ("name", h("Sample Description")),
                ("vial", h("Bottle Number")),
                ("id", h("SampleID")),
                ("comment", h("Conditions")),
                ("method_file", method_file.as_deref().and_then(text)),
            ]),
        ),
        (
            "instrument",
            obj(vec![
                ("manufacturer", Some(V::s("Waters"))),
                ("model", model.as_deref().and_then(text)),
                ("series", series.as_deref().and_then(text)),
            ]),
        ),
        ("operator", obj(vec![("user", h("User Name"))])),
        ("ms", ms(l)),
        ("lc", lc(l)),
        (
            "fields",
            Some(V::Arr(fields(l).iter().filter_map(Field::json).collect())),
        ),
        (
            "warnings",
            Some(V::Arr(
                l.warnings
                    .iter()
                    .filter_map(|(k, d)| obj(vec![("key", text(k)), ("place", text(d))]))
                    .collect(),
            )),
        ),
    ]);
    doc.map(|d| d.json())
        .ok_or_else(|| read_error("empty method"))
}

/// Whether the model is an LCT, which has no quadrupole before its flight tube.
pub(super) fn flight_alone(model: &str) -> bool {
    model.trim_start().to_ascii_uppercase().starts_with("LCT")
}

/// Whether the spectra come from a time of flight: the label of a function of `_extern.inf`, the model or, in a run where neither does (an LCT, a UNIFI
/// export), the type of a function says so. A tandem quadrupole (`TQ` in the model) is never one.
fn tof(l: &WatersReader, model: Option<&str>) -> bool {
    let model = model.unwrap_or_default().to_ascii_uppercase();
    l.funs.iter().any(|f| f.cod.is_some())
        && (l.funs.iter().any(|f| f.ext.label.contains("TOF"))
            || model.contains("TOF")
            || model.contains("SYNAPT")
            || (!model.contains("TQ") && l.funs.iter().any(|f| f.f.flight())))
}

/// The header of the mzML: the instrument, the data files with their SHA-1 and the document.
pub(super) fn file_header(l: &mut WatersReader) -> Result<Header> {
    let doc = document(l)?;
    let sha = prints(l).to_vec();
    let (model, series) = instrument_of(l);
    let name = l.testata.get("Acquired Name").map_or_else(
        || l.c.name.trim_end_matches(".raw").to_string(),
        str::to_string,
    );
    let mut h = Header {
        run: name,
        software: ("mzLab".into(), env!("CARGO_PKG_VERSION").into()),
        instrument: model.clone().map(|m| ("MS:1000031".to_string(), m)),
        acquired: acquisito(l),
        serial: series,
        source_cv: vec![
            ("MS:1000769".into(), "Waters nativeID format".into()),
            ("MS:1000526".into(), "Waters raw format".into()),
        ],
        ..Header::default()
    };
    if tof(l, model.as_deref()) {
        // the folder names no analyzer, but its functions or its instrument are of a quadrupole-TOF: the scan table reads the resolution from these
        let lone = model.as_deref().is_some_and(flight_alone);
        let both = [
            ("MS:1000081", "quadrupole"),
            ("MS:1000084", "time-of-flight"),
        ];
        for &(a, n) in &both[usize::from(lone)..] {
            h.components.push(("analyzer".into(), a.into(), n.into()));
        }
    }
    // by name: the order in which the page received the folder must not reach the written mzML
    let mut sources: Vec<_> =
        l.c.fs
            .members
            .iter()
            .map(|m| base(&m.name))
            .zip(sha)
            .collect();
    mzlab_core::sortc::slice_by(&mut sources, |a, b| a.0.cmp(b.0));
    for (n, s) in sources {
        if n.len() == 12
            && n.to_ascii_uppercase().starts_with("_FUNC")
            && n.to_ascii_uppercase().ends_with(".DAT")
        {
            h.sources.push(n.to_string());
            h.source_sha1.push(s.unwrap_or_default());
        }
    }
    if let State::Applies(_) = l.lock {
        let word = [lock_mass::APPLIED, lock_mass::OFF][usize::from(l.uncorrected)];
        h.run_params
            .push((lock_mass::PARAM.to_string(), word.to_string()));
    }
    h.run_params.push((method::USERPARAM.to_string(), doc));
    Ok(h)
}

#[cfg(test)]
#[path = "doc_tests.rs"]
mod tests;
