//! The facts of one file for the plan compiler, from its `file info` document. The CLI (`flow auto`, `flow batch`) and the page (`flowplan` module) call this one
//! function, so a file gets the same facts everywhere.
use super::auto::Facts;
use crate::error::Result;
use crate::json::{self, Value};

/// The facts of one file (`name`, `kind` and `bytes` come from the caller: the document has no file system). The first sample stands for the file; its polarities are the
/// union over all its items, so a file with scans of both is planned once for each (`auto::by_polarity`) instead of passing as the polarity of its first item.
pub fn facts_of_info(
    name: &str,
    kind: &str,
    bytes: Option<u64>,
    info_json: &[u8],
) -> Result<Facts> {
    let doc = json::parse(info_json)?;
    let samples = doc
        .get("files")
        .and_then(|f| f.arr().first())
        .and_then(|f| f.get("samples"));
    let count = samples.map_or(1, |s| s.arr().len() as u32);
    let sample = samples.and_then(|s| s.arr().first());
    Ok(facts_of_sample((name, kind, bytes, count), sample))
}

/// The facts of every sample the document describes in full (`file info --sample LIST`), each under the name a plan gives it, `NAME@ID`.
pub fn facts_of_samples(name: &str, bytes: Option<u64>, info_json: &[u8]) -> Result<Vec<Facts>> {
    let doc = json::parse(info_json)?;
    let samples = doc
        .get("files")
        .and_then(|f| f.arr().first())
        .and_then(|f| f.get("samples"))
        .map_or(&[][..], |s| s.arr());
    let read = samples.iter().filter(|s| s.get("items").is_some());
    Ok(read
        .map(|s| {
            let id = s.get("id").and_then(Value::f64).unwrap_or(0.0) as u32;
            let label = format!("{name}@{id}");
            let sample = s.get("name").and_then(Value::str).unwrap_or("").to_string();
            let of = (label.as_str(), "raw", bytes, samples.len() as u32);
            Facts {
                sample,
                ..facts_of_sample(of, Some(s))
            }
        })
        .collect())
}

/// The facts of one sample of a `file info` document: `of` is the name, the kind and the bytes of its file and how many samples that holds.
fn facts_of_sample(
    (name, kind, bytes, count): (&str, &str, Option<u64>, u32),
    sample: Option<&Value>,
) -> Facts {
    let items = sample
        .and_then(|s| s.get("items"))
        .and_then(|i| i.get("items"))
        .map_or(&[][..], |i| i.arr());
    let info = items.first();
    let at = |k: &str| info.and_then(|i| i.get("info")).and_then(|i| i.get(k));
    let text = |k: &str| at(k).and_then(|v| v.str()).unwrap_or("").to_string();
    let acquisition = match text("mode").as_str() {
        "ms2" | "scan" => "epi".to_string(),
        // a list of precursors beside the survey scans: the feature table of the survey, with the MS2 scans linked to their rows
        "prm" if at("ms1").and_then(Value::f64).is_some_and(|n| n > 0.0) => "ms2-targeted".into(),
        other => other.to_string(),
    };
    let (mut polarity, mixed) = polarities(items);
    // electron ionisation makes positive ions: a GC-MS file often does not write it
    let ei = |it: &Value| it.get("info").and_then(|i| i.get("ei")).is_some();
    let deduced = polarity.is_empty() && items.iter().any(ei);
    if deduced {
        polarity.push(1);
    }
    let hr = matches!(info.and_then(|i| i.get("hr")), Some(Value::Bool(true)));
    Facts {
        name: name.into(),
        sha256: text("sha256"),
        bytes,
        kind: kind.into(),
        acquisition,
        resolution: if hr { "hr" } else { "lr" }.into(),
        polarity,
        mixed,
        polarity_from: if deduced { "ei" } else { "" }.into(),
        lc: text("instrument"),
        // a DIA file is recognised from windows that cycle, so a DIA file here has them
        windows_ok: text("mode") == "dia",
        samples: count,
        sample: String::new(),
        container: String::new(),
        functions: text("functions"),
        lock_mass: text("lock_mass"),
        acquired: sample
            .and_then(|s| s.get("acquired"))
            .and_then(Value::str)
            .unwrap_or("")
            .to_string(),
        role: String::new(),
        time_min: None,
    }
}

/// A polarity with fewer than one scan in this many of the other one is a stray (a check at the start of the run), not a method of its own.
const STRAY: f64 = 20.0;

/// The polarities of a file (-1 before 1) from the scans of its items, and whether it holds both; a stray one is left out where the document counts the scans.
fn polarities(items: &[Value]) -> (Vec<i8>, bool) {
    let (mut pos, mut neg) = (0.0, 0.0);
    for info in items.iter().filter_map(|i| i.get("info")) {
        let count = |v: Option<&Value>| v.and_then(Value::f64).map_or(1.0, |n| n.max(1.0));
        let sides = info.get("polarity_scans");
        match info.get("polarity").and_then(Value::str) {
            Some("positive") => pos += count(info.get("scans")),
            Some("negative") => neg += count(info.get("scans")),
            Some("unknown" | "") | None => {}
            Some(_) => {
                pos += count(sides.and_then(|s| s.get("positive")));
                neg += count(sides.and_then(|s| s.get("negative")));
            }
        }
    }
    let kept = |a: f64, b: f64| a > 0.0 && a * STRAY >= b;
    let mut out = Vec::new();
    if kept(neg, pos) {
        out.push(-1);
    }
    if kept(pos, neg) {
        out.push(1);
    }
    (out, pos > 0.0 && neg > 0.0)
}
