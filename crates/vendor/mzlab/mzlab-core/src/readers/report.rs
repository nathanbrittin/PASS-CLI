//! The read report (`read-report/1`): one account of what a read understood and what it did not, built from the counts of the read (`Losses`), the notes
//! the reader keeps (`meta.notDecoded`, `meta.truncated`) and the version it found. The CLI, the site and the app show this one object.

use super::Losses;
use crate::json::Value;

/// The format version a reader found in the file, the one it read the file as, and whether that one is a version it was checked against.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Version<'a> {
    /// The format and the mark of the version, as `known-formats.json` names them.
    pub format: &'a str,
    pub mark: &'a str,
    pub found: &'a str,
    pub read_as: &'a str,
    pub verified: bool,
    /// How the file is built (`version_guess::head`); empty when the reader gives none, and then left out of the report.
    pub head: &'a str,
}

/// The version of the first entry of `method/1.warnings` that has one (`version_guess::Guess::note`): not verified. `None`: every version is a known one.
pub fn version_in(warnings: &[Value]) -> Option<Version<'_>> {
    let v = warnings.iter().find_map(|w| w.get("version"))?;
    let t = |k: &str| v.get(k).and_then(|x| x.str()).unwrap_or_default();
    Some(Version {
        format: t("format"),
        mark: t("mark"),
        found: t("found"),
        read_as: t("read_as"),
        verified: false,
        head: t("head"),
    })
}

/// The state of a part in the report.
pub const READ: &str = "read";
pub const SKIPPED: &str = "skipped";
pub const NOT_DECODED: &str = "not_decoded";
pub const ASSUMED: &str = "assumed";

fn s(x: &str) -> Value {
    Value::Str(x.into())
}

fn part(name: &str, state: &str, detail: &str, key: &str) -> Value {
    Value::Obj(vec![
        ("part".into(), s(name)),
        ("state".into(), s(state)),
        ("detail".into(), s(detail)),
        ("key".into(), s(key)),
    ])
}

/// The state a note key stands for: a cut file skips, an undecoded structure is not decoded, anything else was assumed.
fn state_of(key: &str) -> &'static str {
    match key {
        "meta.truncated" => SKIPPED,
        "meta.notDecoded" => NOT_DECODED,
        "meta.textCopy" => READ,
        _ => ASSUMED,
    }
}

/// Items read of items declared, in percent with one decimal; a file that declares none is whole.
pub fn read_percent(l: &Losses) -> f64 {
    if l.declared == 0 {
        100.0
    } else {
        (l.read as f64 * 1000.0 / l.declared as f64).round() / 10.0
    }
}

/// The part of the scans whose header is damaged, or whose m/z are not those of the recalibration of the run.
fn headers(l: &Losses) -> Option<Value> {
    if l.cause == super::BRUKER_RECALIBRATION {
        let used = "acquisition calibration: the recalibration (Calibrator.ami, calibration.sqlite) cannot be used";
        return Some(part("m/z calibration", ASSUMED, used, l.cause));
    }
    if l.cause == super::AGILENT_MASS_CAL {
        let used = "mean of the calibration records left in MSMassCal.bin: the others are lost";
        return Some(part("m/z calibration", ASSUMED, used, l.cause));
    }
    if l.cause == super::SETTINGS_CUT {
        let left = "the method or the list of the scans is cut short: level, polarity, times or totals may be missing";
        return Some(part("settings", SKIPPED, left, l.cause));
    }
    if l.cause == super::START_DAMAGED {
        let left = "the start of the data file is damaged: run dates, instrument names or parameter names may be missing";
        return Some(part("settings", SKIPPED, left, l.cause));
    }
    if l.cause == super::TRAILER_LOST {
        let left = "the scan trailer is lost: no selected ion, charge or injection time; MS2 show the isolation target or no precursor";
        return Some(part("scan trailer", SKIPPED, left, l.cause));
    }
    let detail = l.headers_text(" scans");
    (l.headers > 0).then(|| part("headers", NOT_DECODED, &detail, l.cause))
}

/// The part of the detectors the file declares and that cannot be read.
fn detectors(l: &Losses) -> Option<Value> {
    let detail = format!("detectors not read: {}", l.detectors);
    (l.detectors > 0).then(|| part("detectors", SKIPPED, &detail, l.cause))
}

/// The part of the archive members (mzPeak) that are missing or damaged.
fn members(l: &Losses) -> Option<Value> {
    let detail = format!("parts of the archive missing or damaged: {}", l.members);
    (l.members > 0).then(|| part("archive", NOT_DECODED, &detail, l.cause))
}

/// The version as the report writes it.
fn version_value(v: Version) -> Value {
    let mut o = vec![
        ("format".into(), s(v.format)),
        ("mark".into(), s(v.mark)),
        ("found".into(), s(v.found)),
        ("read_as".into(), s(v.read_as)),
        ("verified".into(), Value::Bool(v.verified)),
    ];
    if !v.head.is_empty() {
        o.push(("head".into(), s(v.head)));
    }
    Value::Obj(o)
}

/// The report of one read. `notes` are the `{key, place}` entries of the method document's `warnings`; entries without a text are ignored.
pub fn build(losses: &Losses, notes: &[Value], version: Option<Version>) -> Value {
    let unit = losses.unit_word();
    let mut parts = vec![if losses.read < losses.declared || losses.traces > 0 {
        part(
            unit,
            SKIPPED,
            &format!("{} of {} {} read", losses.read, losses.declared, unit),
            losses.cause,
        )
    } else {
        part(
            unit,
            READ,
            &format!("{} of {} {} read", losses.read, losses.declared, unit),
            "",
        )
    }];
    if losses.traces > 0 {
        parts.push(part(
            "chromatograms",
            SKIPPED,
            &format!(
                "{} damaged, the points that do not decode are left out",
                losses.traces
            ),
            losses.cause,
        ));
    }
    parts.extend(headers(losses));
    parts.extend(detectors(losses));
    parts.extend(members(losses));
    if losses.no_times {
        let (text, key) = (super::outcome::NO_TIMES_TEXT, super::NO_TIMES);
        parts.push(part("retention time", READ, text, key));
    }
    if losses.is_reduced() {
        let (text, key) = (super::reduced::PROFILE_REDUCED_TEXT, super::PROFILE_REDUCED);
        parts.push(part("profile scans", READ, text, key));
    }
    if let Some(v) = version.filter(|v| !v.verified) {
        parts.push(part(
            "version",
            ASSUMED,
            &format!("found {}, read as {}", v.found, v.read_as),
            "",
        ));
    }
    for n in notes {
        let (Some(key), Some(text)) = (
            n.get("key").and_then(|k| k.str()),
            n.get("place").and_then(|p| p.str()),
        ) else {
            continue;
        };
        // the version has its own part above
        if version.is_some() && key == crate::version_guess::KEY {
            continue;
        }
        parts.push(part(text, state_of(key), text, key));
    }
    let mut o = vec![
        ("schema".to_string(), s("read-report/1")),
        ("read_percent".into(), Value::Num(read_percent(losses))),
        (
            "complete".into(),
            Value::Bool(
                !losses.partial()
                    && parts
                        .iter()
                        .all(|p| p.get("state").and_then(|x| x.str()) == Some(READ)),
            ),
        ),
    ];
    o.push(("version".into(), version.map_or(Value::Null, version_value)));
    o.push(("parts".into(), Value::Arr(parts)));
    o.push(("losses".into(), losses.note()));
    Value::Obj(o)
}

/// The report of sample `c` of an open reader, as text: its `losses`, and the version its method document says was guessed.
pub fn of_reader(l: &mut dyn super::Reader, c: usize, losses: &Losses) -> String {
    // the document can hold 2 MB: read as JSON only when it names a guess
    let doc = l
        .method(c)
        .ok()
        .filter(|d| d.contains(crate::version_guess::KEY))
        .and_then(|d| crate::json::parse(d.as_bytes()).ok());
    let warnings = doc.as_ref().and_then(|d| d.get("warnings"));
    let version = warnings.and_then(|w| version_in(w.arr()));
    let mut o = crate::json::Out::default();
    crate::json::write_value(&mut o, &build(losses, &[], version));
    o.0
}

#[cfg(test)]
#[path = "report_tests.rs"]
mod tests;
