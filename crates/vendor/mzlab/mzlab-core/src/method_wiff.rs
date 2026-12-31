//! The `.wiff` adapter of `method/1` (`method.rs`): the method of the sample (`methodinfo.rs`) plus what the container says about the sample and the run:
//! `SampleN/Log` (instrument, run status, LC modules in text), `SampleN/SampleDABE/DATA` (sample name, method file, vial), `CFR_INFO` (Analyst version, user, computer)
//! and the OLE property set `SummaryInformation`. Layouts measured on the 3200 QTRAP files; what is only guessed from position is marked in `docs/agenti/method.md`.

use crate::method::{lc_sections, ms_section, num, obj, text, Source, V};
use crate::methodinfo::method_of_sample;
use crate::ole::Ole;

const GRAW_MAX: usize = 256 * 1024;

fn u16s(b: &[u8]) -> impl Iterator<Item = u16> + '_ {
    b.chunks_exact(2).map(|c| u16::from_le_bytes([c[0], c[1]]))
}

/// Strings stored as `u16 byte length` + UTF-16LE (the `SampleDABE` streams, `CFR_INFO`): every well-formed one, in order.
pub fn counted_strings(b: &[u8]) -> Vec<String> {
    let (mut out, mut p) = (vec![], 0);
    while p + 4 <= b.len() {
        let l = u16::from_le_bytes([b[p], b[p + 1]]) as usize;
        if l >= 2 && l.is_multiple_of(2) && l <= 2000 && p + 2 + l <= b.len() {
            let s = String::from_utf16(&u16s(&b[p + 2..p + 2 + l]).collect::<Vec<_>>()).ok();
            if let Some(s) = s.filter(|s| s.chars().all(|c| !c.is_control() || c == '\n')) {
                out.push(s);
                p += 2 + l;
                continue;
            }
        }
        p += 1;
    }
    out
}

/// The records of `SampleN/Log`: runs of Latin text between the binary headers, a record cut in blocks of 1024 characters joined again.
pub fn log_records(b: &[u8]) -> Vec<String> {
    let (mut runs, mut cur) = (Vec::<String>::new(), String::new());
    for c in u16s(b).chain(std::iter::once(0)) {
        // 0x2122: the trade mark sign in the name of a Triple Quad 7500
        let latin = (0x20..0x7f).contains(&c) || (0xa0..0x100).contains(&c);
        if latin || c == 9 || c == 10 || c == 0x2122 {
            cur.push(char::from_u32(c as u32).unwrap_or(' '));
        } else {
            if cur.chars().count() >= 4 {
                runs.push(std::mem::take(&mut cur));
            }
            cur.clear();
        }
    }
    let mut recs: Vec<String> = vec![];
    let mut glue = false;
    for r in runs {
        if glue {
            if let Some(l) = recs.last_mut() {
                l.push_str(&r);
            }
        } else {
            // a length byte in front of the text reads as one stray character
            let mut cs = r.chars();
            let r = match (cs.next(), cs.next()) {
                (Some(a), Some(b)) if !a.is_alphabetic() && b.is_uppercase() => {
                    r.chars().skip(1).collect()
                }
                _ => r,
            };
            recs.push(r);
        }
        glue = recs.last().is_some_and(|l| l.chars().count() == 1024);
    }
    recs
}

/// `"0.25 mL/min"` -> (0.25, "mL/min"); a text without a number leading it -> None.
#[inline(never)]
fn value_unit(s: &str) -> Option<(f64, String)> {
    let s = s.trim();
    let n = s.find(|c: char| c.is_whitespace()).unwrap_or(s.len());
    let x: f64 = s[..n].parse().ok()?;
    Some((x, s[n..].trim().to_string()))
}

/// The `Section (model)` / `key:value` entries of the LC driver record: (section, key, value); the part before any section has the section "".
fn driver_entries(rec: &str) -> Vec<(String, String, String)> {
    let mut sec = String::new();
    let mut out = vec![];
    for e in rec.split(',') {
        if e.trim().is_empty() {
            continue;
        }
        let indent = e.len() - e.trim_start().len();
        let t = e.trim();
        match t.split_once(':') {
            Some((k, v)) if indent > 0 => {
                out.push((sec.clone(), k.trim().to_string(), v.trim().to_string()))
            }
            _ if indent == 0 => sec = t.split(':').next().unwrap_or(t).trim().to_string(),
            _ => {}
        }
    }
    out
}

fn kv(k: &str, v: &str) -> Option<V> {
    let (value, unita) = match value_unit(v) {
        Some((x, u)) => (Some(V::Num(x)), text(&u)),
        None => (None, None),
    };
    obj(vec![
        ("id", text(k)),
        ("label", text(k)),
        ("value", value.clone()),
        ("text", if value.is_none() { text(v) } else { None }),
        ("unit", unita),
    ])
}

/// OLE property set (MS-OLEPS): (property id, text) of the string properties and the creation time (id 12) as `YYYY-MM-DDTHH:MM:SSZ` (UTC).
fn properties(b: &[u8]) -> Vec<(u32, String)> {
    // every offset is a sum of numbers read from the file: checked, so that on a 32-bit target (the site) a sum past 4 GB never wraps onto other bytes
    let rd = |at: Option<usize>| {
        b.get(at?..at?.checked_add(4)?)
            .map(|x| u32::from_le_bytes([x[0], x[1], x[2], x[3]]))
    };
    let add = |a: usize, k: u64| usize::try_from(k).ok().and_then(|k| a.checked_add(k));
    let slice = |at: usize, len: u64| b.get(add(at, 8)?..add(at, 8 + len)?);
    let Some(off) = rd(Some(0x2c)).map(|o| o as usize) else {
        return vec![];
    };
    let n = rd(add(off, 4)).unwrap_or(0).min(64) as usize;
    let mut out = vec![];
    for i in 0..n {
        let (Some(pid), Some(po)) = (
            rd(add(off, 8 + 8 * i as u64)),
            rd(add(off, 12 + 8 * i as u64)),
        ) else {
            break;
        };
        let Some(at) = add(off, u64::from(po)) else {
            continue;
        };
        let s = match rd(Some(at)) {
            Some(30) => rd(add(at, 4))
                .and_then(|l| slice(at, u64::from(l)))
                .map(|x| {
                    String::from_utf8_lossy(x)
                        .trim_end_matches('\0')
                        .to_string()
                }),
            Some(31) => rd(add(at, 4))
                .and_then(|l| slice(at, 2 * u64::from(l)))
                .map(|x| {
                    String::from_utf16_lossy(&u16s(x).collect::<Vec<_>>())
                        .trim_end_matches('\0')
                        .to_string()
                }),
            Some(64) => add(at, 4)
                .zip(add(at, 12))
                .and_then(|(a, e)| b.get(a..e))
                .map(|x| filetime(u64::from_le_bytes(x.try_into().unwrap_or([0; 8])))),
            _ => None,
        };
        if let Some(s) = s {
            out.push((pid, s));
        }
    }
    out
}

/// The instrument facts (model, start time, serial, source type) of sample `n`; the creation time of the file where it states no start time.
pub fn run_facts_full(
    ole: &Ole,
    n: u32,
) -> (
    Option<String>,
    Option<String>,
    Option<String>,
    Option<String>,
) {
    let (log, _, _, props) = read_parts(ole, &format!("SampleSubtree/Sample{n}/"));
    let cfg = instrument_record(&log);
    let model = cfg.and_then(|r| model_of(r)).map(str::to_string);
    let serial = cfg
        .and_then(|r| field(r, "Serial Number:").or_else(|| field(r, "S/N:")))
        .map(str::to_string);
    let st = source_type(&log);
    let created = sample_time::acquired(ole, n)
        .or_else(|| props.into_iter().find(|(i, _)| *i == 12).map(|p| p.1));
    (model, created, serial, st)
}

fn user_and_computer<'a>(
    driver: Option<&'a str>,
    cfr: &'a [String],
) -> (Option<&'a str>, Option<&'a str>) {
    let comp = driver.and_then(|r| field(r, "Computer="));
    let u = driver
        .and_then(|r| r.split("User=").nth(1))
        .and_then(|r| r.split(":Computer=").next())
        .map(|u| u.trim_matches('\\').trim())
        .filter(|u| !u.is_empty());
    let dom = cfr
        .iter()
        .find(|s| s.contains('\\') && !s.contains(':'))
        .and_then(|s| s.rsplit('\\').next());
    (u.or(dom), comp)
}

fn ms_sec(method: Option<&crate::methodinfo::Method>, st: Option<&str>) -> Option<V> {
    method
        .and_then(|m| ms_section(m, st))
        .or_else(|| st.and_then(|s| obj(vec![("source", obj(vec![("type", text(s))]))])))
}

/// The document of sample `n` of the `.wiff` in `ole`; never an error: what is missing is absent, what cannot be read is in `warnings`.
pub fn from_wiff(ole: &Ole, n: u32, src: &Source) -> String {
    from_wiff_noted(ole, n, src, 0)
}

/// The full path of the `.wiff` sits in the file as UTF-16 text, in a property or a log record.
fn wiff_path(props: &[(u32, String)], log: &[String]) -> Option<String> {
    let texts = props
        .iter()
        .map(|(_, s)| s.as_str())
        .chain(log.iter().map(String::as_str));
    texts
        .into_iter()
        .find_map(|t| crate::method_origin::path_ending(t, ".wiff"))
}

/// The note of a scan block version no real file verified; `guessed` is 0 when every version is known.
fn scan_block_note(guessed: usize) -> Option<Option<V>> {
    (guessed > 0).then(|| {
        crate::version_guess::Guess {
            format: "sciex-wiff",
            mark: "scan block version",
            found: guessed.to_string(),
            read_as: crate::wiff::scan::VERIFIED_MAX.to_string(),
            place: format!("scan block version {guessed}, read with the layout of versions 1 to 3 (one range of four values per version); ranges and point counts checked against the bytes of every block"),
            head: String::new(),
        }
        .note()
    })
}

/// As `from_wiff`, with `guessed` the scan block version (0: none) read with the nearest known layout, told as `meta.versionGuessed`.
pub fn from_wiff_noted(ole: &Ole, n: u32, src: &Source, guessed: usize) -> String {
    let method = method_of_sample(ole, crate::wiff::method_no(ole, n))
        .or_else(|| or_fallback(method_of_sample(ole, n), ole, n));
    let sample = format!("SampleSubtree/Sample{n}/");
    let (log, data, cfr, props) = read_parts(ole, &sample);
    let prop = |id| {
        props
            .iter()
            .find(|(i, _)| *i == id)
            .map(|(_, s)| s.as_str())
    };

    let cfg = instrument_record(&log);
    let driver = log.iter().find(|r| r.contains("driver:User="));
    let entries = driver.map(|r| driver_entries(r)).unwrap_or_default();
    let get = |sec: &str, k: &str| {
        entries
            .iter()
            .find(|(s, key, _)| s.starts_with(sec) && key == k)
            .map(|(_, _, v)| v.as_str())
    };
    let (user, computer) = user_and_computer(driver.map(|s| s.as_str()), &cfr);
    let version = cfr.iter().find(|s| {
        !s.is_empty() && s.chars().all(|c| c.is_ascii_digit() || c == '.') && s.contains('.')
    });

    // SCIEX OS names itself in the log of the sample; Analyst never does
    let os = log
        .iter()
        .any(|s| find_ci(s.as_bytes(), b"SCIEX OS").is_some());
    let software = if os { "SCIEX OS" } else { "Analyst" };
    let source_type = source_type(&log);
    let (lc, det) = lc_with_pressure(method.as_ref(), get("Pumps", "P.Max 1"));
    let autosampler = autosampler(&entries);

    let stream = ole.read(&format!("{sample}Log")).unwrap_or_default();
    let registry = log::entries(&stream, &log);
    let raw = raw_log(&log);
    let mut warn = warnings(ole, &sample, log.is_empty());
    warn.extend(scan_block_note(guessed));

    let path = wiff_path(&props, &log);
    let doc = obj(vec![
        ("schema", Some(V::s(crate::method::SCHEMA))),
        (
            "origin",
            crate::method::origin_of_sample(
                src,
                prop(12),
                sample_time::acquired(ole, n).as_deref().or(prop(12)),
                path.as_deref(),
            ),
        ),
        ("sample", campione(&data, get("", "Injection Volume"))),
        ("instrument", strumento(cfg, software, version)),
        ("operator", operator(user, computer)),
        ("ms", ms_sec(method.as_ref(), source_type.as_deref())),
        ("lc", lc),
        (
            "autosampler",
            obj(vec![("parameters", Some(V::Arr(autosampler)))]),
        ),
        ("detectors", det),
        ("log", Some(V::Arr(registry))),
        (
            "raw",
            obj(vec![("section", Some(V::s("Log"))), ("text", text(&raw))])
                .map(|g| V::Arr(vec![g])),
        ),
        (
            "warnings",
            Some(V::Arr(warn.into_iter().flatten().collect())),
        ),
    ]);
    let doc = extended(doc, ole, n, &sample);
    doc.map_or_else(String::new, |d| d.json())
}

/// The strings of the log, of `DATA` and of `CFR_INFO` of the sample, and the properties of the summary information.
#[allow(clippy::type_complexity)]
fn read_parts(
    ole: &Ole,
    sample: &str,
) -> (Vec<String>, Vec<String>, Vec<String>, Vec<(u32, String)>) {
    let log = ole
        .read(&format!("{sample}Log"))
        .map(|b| log_records(&b))
        .unwrap_or_default();
    let data = ole
        .read(&format!("{sample}SampleDABE/DATA"))
        .map(|b| counted_strings(&b))
        .unwrap_or_default();
    let cfr = ole
        .read(&format!("{sample}SampleDABE/CFR_INFO"))
        .map(|b| counted_strings(&b))
        .unwrap_or_default();
    let props = ole
        .paths_list()
        .find(|p| p.ends_with("SummaryInformation") && !p.contains("Document"))
        .and_then(|p| ole.read(p))
        .map(|b| properties(&b))
        .unwrap_or_default();
    (log, data, cfr, props)
}

/// The `lc` section with the maximum pressure of the pumps (`P.Max 1` of the log, a value with its unit) and the detectors.
fn lc_with_pressure(
    method: Option<&crate::methodinfo::Method>,
    pmax: Option<&str>,
) -> (Option<V>, Option<V>) {
    let (mut lc, det) = method
        .and_then(|m| m.lc.as_ref())
        .map_or((None, None), lc_sections);
    if let (Some(pmax), Some(V::Obj(f))) = (pmax.and_then(value_unit), lc.as_mut()) {
        f.extend(
            obj(vec![("value", num(Some(pmax.0))), ("unit", text(&pmax.1))])
                .map(|p| ("pressure_max", p)),
        );
    }
    (lc, det)
}

/// The `sample` section: name and vial from the `DATA` strings (four or more), the method file, the injection volume.
fn campione(data: &[String], injection: Option<&str>) -> Option<V> {
    let named = data.len() >= 4;
    obj(vec![
        ("name", data.first().filter(|_| named).and_then(|s| text(s))),
        ("vial", data.last().filter(|_| named).and_then(|s| text(s))),
        (
            "injection_uL",
            injection.and_then(value_unit).and_then(|v| num(Some(v.0))),
        ),
        (
            "method_file",
            data.iter()
                .find(|s| s.to_lowercase().ends_with(".dam"))
                .and_then(|s| text(s)),
        ),
    ])
}

/// The autosampler parameters of the driver entries.
fn autosampler(entries: &[(String, String, String)]) -> Vec<V> {
    entries
        .iter()
        .filter(|(s, ..)| s.starts_with("Autosampler"))
        .filter_map(|(_, k, v)| kv(k, v))
        .collect()
}

/// The kind of ion source as the instrument reported it («Source Type» of the log, e.g. «Turbo Spray»).
fn source_type(log: &[String]) -> Option<String> {
    log.iter()
        .find_map(|r| field(r, "Source Type:"))
        .map(String::from)
}

/// The log record that names the instrument: `Config Table Version` in Analyst; SCIEX OS writes it with no such words, only the component. The first Analyst QS
/// can leave words of memory after the name of the device, which cut the record in two: its second part still opens with the table.
fn instrument_record(log: &[String]) -> Option<&String> {
    let find = |tag: &str| {
        log.iter()
            .find(|r| model::after_kind(r).is_some() && field(r, tag).is_some())
    };
    log.iter()
        .find(|r| model::after_kind(r).is_some() && r.contains("Config Table"))
        .or_else(|| find("Component ID:"))
        .or_else(|| {
            log.iter().find(|r| {
                r.trim_start_matches([',', ' ']).starts_with("Config Table")
                    && field(r, "Component ID:").is_some()
            })
        })
}

/// The `instrument` section from the record of the instrument in the log, the acquisition software and its version (`CFR_INFO`).
fn strumento(cfg: Option<&String>, software: &str, version: Option<&String>) -> Option<V> {
    let f = |k| cfg.and_then(|r| field(r, k)).and_then(text);
    let sw = obj(vec![
        ("name", Some(V::s(software))),
        ("version", version.and_then(|v| text(v))),
    ])
    .map(|s| V::Arr(vec![s]));
    obj(vec![
        ("manufacturer", f("Manufacturer:")),
        ("model", cfg.and_then(|r| model_of(r)).and_then(text)),
        ("series", f("Serial Number:")),
        ("firmware", f("Firmware Version:")),
        ("software", sw),
    ])
}

/// The `operator` section.
fn operator(user: Option<&str>, computer: Option<&str>) -> Option<V> {
    obj(vec![
        ("user", user.and_then(text)),
        ("computer", computer.and_then(text)),
    ])
}

/// The raw log joined and cut to `GRAW_MAX`.
fn raw_log(log: &[String]) -> String {
    let mut raw = log.join("\n");
    raw.truncate(
        raw.char_indices()
            .map(|(i, _)| i)
            .take_while(|&i| i <= GRAW_MAX)
            .last()
            .unwrap_or(0),
    );
    raw
}

/// What is missing or not decoded, for `warnings`.
fn warnings(_ole: &Ole, _sample: &str, no_log: bool) -> Vec<Option<V>> {
    let mut warn = vec![];
    if no_log {
        warn.push(obj(vec![
            ("key", Some(V::s("meta.missing"))),
            ("place", Some(V::s("Log"))),
        ]));
    }
    warn
}

mod filetime;
mod log;
mod model;
mod sample_time;
use filetime::filetime;
pub use filetime::timestamp;
use model::{field, find_ci, model_of};

#[cfg(test)]
mod tests;

#[cfg(feature = "estesi")]
mod extended;
#[cfg(feature = "estesi")]
pub(crate) use extended::scheduled;

/// The method of the sample, or (readers module) the nearest method below it when the file shares its methods between samples.
#[cfg(feature = "estesi")]
fn or_fallback(
    m: Option<crate::methodinfo::Method>,
    ole: &Ole,
    n: u32,
) -> Option<crate::methodinfo::Method> {
    m.or_else(|| crate::wiff::extended::fallback_method(ole, n))
}

#[cfg(not(feature = "estesi"))]
fn or_fallback(
    m: Option<crate::methodinfo::Method>,
    _: &Ole,
    _: u32,
) -> Option<crate::methodinfo::Method> {
    m
}

/// The document with what only the readers module adds (`method_wiff/extended.rs`).
#[cfg(feature = "estesi")]
fn extended(doc: Option<V>, ole: &Ole, n: u32, sample: &str) -> Option<V> {
    extended::extend(doc, ole, n, sample)
}

#[cfg(not(feature = "estesi"))]
fn extended(doc: Option<V>, _: &Ole, _: u32, _: &str) -> Option<V> {
    doc
}
