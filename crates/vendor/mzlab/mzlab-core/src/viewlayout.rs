//! `layout/1`: the arrangement of the Data panels (which panels, traces, m/z and tolerances, ranges, display options, side-by-side rows) as a small file a user saves and
//! applies to another file. This module only reads and checks the document (`layout_check/1`); it stores no data and no path. Every m/z, tolerance and range stays the text
//! the user typed (never parsed or re-printed). An unknown key is reported in `unknown[]` and is never fatal; a known key of the wrong type is a `problems[]` row.
//! Schema `docs/schemi/layout-1.json`; area guide `docs/agenti/layout.md`.

use crate::error::{Error, Result};
use crate::json::{self, Value};
use crate::jsonb::{int, text, write, Obj};

/// The kinds of panel a layout can hold.
const PANEL_TYPES: [&str; 5] = ["chrom", "spec", "xic", "mrm", "map"];
const TOP: [&str; 6] = [
    "schema",
    "name",
    "made_on",
    "panels",
    "display",
    "side_by_side",
];
const PANEL: [&str; 10] = [
    "type", "trace", "level", "mz", "tol", "rt_range", "mz_range", "row", "title", "display",
];
/// A panel member that is typed text (m/z, tolerance, trace, title).
const TEXT: [&str; 4] = ["trace", "mz", "tol", "title"];

#[derive(Default)]
struct Notes {
    unknown: Vec<String>,
    problems: Vec<(&'static str, String)>,
}

impl Notes {
    fn unknown(&mut self, place: String) {
        self.unknown.push(place);
    }
    fn problem(&mut self, key: &'static str, place: String) {
        self.problems.push((key, place));
    }
}

fn members(v: &Value, known: &[&str], at: &str, n: &mut Notes) {
    for (k, _) in v.entries() {
        if !known.contains(&k.as_str()) {
            n.unknown(format!("{at}/{k}"));
        }
    }
}

/// A member that must be text typed by the user (a number written as a JSON number is a problem: the text would be re-printed).
fn typed(v: &Value, key: &str, at: &str, n: &mut Notes) {
    if let Some(x) = v.get(key)
        && x.str().is_none()
    {
        n.problem("layout.notText", format!("{at}/{key}"));
    }
}

fn pair(v: &Value, key: &str, at: &str, n: &mut Notes) {
    if let Some(x) = v.get(key)
        && (!matches!(x, Value::Arr(a) if a.len() == 2 && a.iter().all(|e| e.str().is_some())))
    {
        n.problem("layout.notPair", format!("{at}/{key}"));
    }
}

fn panel(v: &Value, at: &str, n: &mut Notes) {
    if !matches!(v, Value::Obj(_)) {
        n.problem("layout.notObject", at.to_string());
        return;
    }
    members(v, &PANEL, at, n);
    match v.get("type").and_then(Value::str) {
        Some(t) if PANEL_TYPES.contains(&t) => {}
        Some(_) => n.problem("layout.badType", format!("{at}/type")),
        None => n.problem("layout.missing", format!("{at}/type")),
    }
    for k in TEXT {
        typed(v, k, at, n);
    }
    pair(v, "rt_range", at, n);
    pair(v, "mz_range", at, n);
    for k in ["level", "row"] {
        if let Some(x) = v.get(k)
            && !x.f64().is_some_and(|f| f >= 0.0 && f.fract() == 0.0)
        {
            n.problem("layout.notCount", format!("{at}/{k}"));
        }
    }
    if let Some(d) = v.get("display")
        && !matches!(d, Value::Obj(_))
    {
        n.problem("layout.notObject", format!("{at}/display"));
    }
}

/// Why a panel cannot be shown on a file, as a stable code (`layout_check/1` `files[].panels[].reason`).
fn lacks(panel: &Value, channels: &[Value]) -> Option<&'static str> {
    fn fam(c: &Value) -> &str {
        c.get("family").and_then(Value::str).unwrap_or("")
    }
    // UV and detector channels open spectra too, but a mass spectrum or an XIC needs the mass spectrometer's scans
    let spectra = |c: &Value| {
        c.get("has_spectra").and_then(Value::bool) == Some(true) && !matches!(fam(c), "uv" | "an")
    };
    let trace = panel
        .get("trace")
        .and_then(Value::str)
        .filter(|t| !t.is_empty());
    if let Some(t) = trace
        && !channels
            .iter()
            .any(|c| c.get("id").and_then(Value::str) == Some(t))
    {
        return Some("no_trace");
    }
    match panel.get("type").and_then(Value::str) {
        Some("chrom") if channels.is_empty() => Some("no_trace"),
        Some("mrm") if !channels.iter().any(|c| matches!(fam(c), "srm" | "sim")) => Some("no_mrm"),
        Some("spec" | "xic") if !channels.iter().any(spectra) => Some("no_spectra"),
        Some("map")
            if !channels.iter().any(|c| {
                spectra(c) && c.get("ms_level").and_then(Value::f64).unwrap_or(0.0) <= 1.0
            }) =>
        {
            Some("no_full_scan")
        }
        _ => None,
    }
}

/// `files[]` of the check: for each file given with `--data` (its name and its `channels/1` text), which panels of the layout it can show. A panel it cannot show
/// is `skipped` with a reason, never an error.
fn applies(panels: &[Value], files: &[(String, String)]) -> Value {
    let rows = files.iter().map(|(name, ch)| {
        let ch = json::parse(ch.as_bytes()).ok();
        let list = ch
            .as_ref()
            .map_or(&[][..], |c| c.get("channels").map_or(&[][..], Value::arr));
        let rows = panels.iter().enumerate().map(|(i, p)| {
            let why = lacks(p, list);
            let o = Obj::new()
                .put("panel", int(i64::try_from(i).unwrap_or(0)))
                .put(
                    "type",
                    text(p.get("type").and_then(Value::str).unwrap_or("")),
                )
                .put("skipped", Value::Bool(why.is_some()));
            o.put("reason", text(why.unwrap_or(""))).done()
        });
        Obj::new()
            .put("file", text(name))
            .put("panels", Value::Arr(rows.collect()))
            .done()
    });
    Value::Arr(rows.collect())
}

/// The `layout_check/1` document of the bytes of a layout file. `err.layout.notLayout` when they are not JSON or do not say `layout/1`.
pub fn check(bytes: &[u8]) -> Result<(String, bool)> {
    check_files(bytes, &[])
}

/// `check` plus, for each `(file name, channels/1 text)` given, which panels apply to that file (`files[]`, absent when no file is given).
pub fn check_files(bytes: &[u8], files: &[(String, String)]) -> Result<(String, bool)> {
    let v = json::parse(bytes)
        .map_err(|_| Error::new("err.layout.notLayout").with("detail", "not JSON"))?;
    if v.get("schema").and_then(Value::str) != Some("layout/1") {
        return Err(Error::new("err.layout.notLayout").with("detail", "schema is not layout/1"));
    }
    let mut n = Notes::default();
    members(&v, &TOP, "", &mut n);
    typed(&v, "name", "", &mut n);
    if let Some(m) = v.get("made_on")
        && !matches!(m, Value::Arr(a) if a.iter().all(|e| e.str().is_some()))
    {
        n.problem("layout.notText", "/made_on".into());
    }
    if let Some(s) = v.get("side_by_side")
        && s.bool().is_none()
    {
        n.problem("layout.notBool", "/side_by_side".into());
    }
    if let Some(d) = v.get("display")
        && !matches!(d, Value::Obj(_))
    {
        n.problem("layout.notObject", "/display".into());
    }
    let panels = v.get("panels").map_or(&[][..], Value::arr);
    match v.get("panels") {
        None => n.problem("layout.missing", "/panels".into()),
        Some(p) if !matches!(p, Value::Arr(_)) => n.problem("layout.notList", "/panels".into()),
        _ => {}
    }
    for (i, p) in panels.iter().enumerate() {
        panel(p, &format!("/panels/{i}"), &mut n);
    }
    let ok = n.problems.is_empty();
    let problems = n
        .problems
        .iter()
        .map(|(k, p)| Obj::new().put("key", text(k)).put("place", text(p)).done());
    let mut doc = Obj::new()
        .put("schema", text("layout_check/1"))
        .put("ok", Value::Bool(ok))
        .put(
            "name",
            text(v.get("name").and_then(Value::str).unwrap_or("")),
        )
        .put("panels", int(i64::try_from(panels.len()).unwrap_or(0)))
        .put(
            "made_on",
            Value::Arr(
                v.get("made_on")
                    .map_or(&[][..], Value::arr)
                    .iter()
                    .filter_map(|e| e.str())
                    .map(text)
                    .collect(),
            ),
        )
        .put(
            "unknown",
            Value::Arr(n.unknown.iter().map(|u| text(u)).collect()),
        )
        .put("problems", Value::Arr(problems.collect()));
    if !files.is_empty() {
        doc = doc.put("files", applies(panels, files));
    }
    Ok((write(&doc.done()), ok))
}

/// The site's and the app's route `layout_check` (`lr_layout_check`): `{"layout": TEXT, "files": [{"name": N, "channels": TEXT}]}` in (`files` is optional), the same
/// `layout_check/1` text as `mzlab-cli layout check [--data FILE...]` out. Whether the layout has problems is in the text (`ok`), not an error.
pub fn route(body: &str) -> Result<String> {
    let v = json::parse(body.as_bytes())
        .map_err(|_| Error::new("err.layout.notLayout").with("detail", "request is not JSON"))?;
    let layout = v.get("layout").and_then(Value::str).unwrap_or("");
    let files: Vec<(String, String)> = v
        .get("files")
        .map_or(&[][..], Value::arr)
        .iter()
        .map(|f| {
            let at = |k| f.get(k).and_then(Value::str).unwrap_or("").to_string();
            (at("name"), at("channels"))
        })
        .collect();
    check_files(layout.as_bytes(), &files).map(|(t, _)| t)
}

#[cfg(test)]
#[path = "viewlayout_tests.rs"]
mod tests;
