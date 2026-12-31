//! The request of the Flow page as JSON: the facts it kept of each file (`flow_facts`), the options of the button and the TP option. The page's modules
//! (`mzlab-flowplan-wasm`) and the desktop app (`flow/batch/start`) read the same request with this code.
use super::auto::{Facts, Library, Options, Skipped};
use crate::error::{Error, Result};
use crate::json::{self, Value};
use crate::samples;

/// The facts the page kept (`[flow_facts, ...]`); a file whose role or time the user chose also has `role` or `time_min` (null: no time).
pub fn facts_list(facts_json: &str) -> Result<Vec<Facts>> {
    let doc = json::parse(facts_json.as_bytes())?;
    let one = |v: &Value| {
        let s = |k: &str| v.get(k).and_then(Value::str).unwrap_or("").to_string();
        let n = |k: &str| v.get(k).and_then(Value::f64).filter(|b| *b >= 0.0);
        let polarity = v.get("polarity").map_or(&[][..], Value::arr);
        let role = match s("role").as_str() {
            "" => String::new(),
            r => samples::known_role(r)?.to_string(),
        };
        Ok(Facts {
            name: s("name"),
            sha256: s("sha256"),
            bytes: n("bytes").map(|b| b as u64),
            kind: s("kind"),
            acquisition: s("acquisition"),
            resolution: s("resolution"),
            polarity: polarity
                .iter()
                .filter_map(Value::f64)
                .map(|x| x as i8)
                .collect(),
            mixed: v.get("mixed").and_then(Value::bool).unwrap_or(false),
            polarity_from: s("polarity_from"),
            lc: s("lc"),
            windows_ok: v.get("windows_ok").and_then(Value::bool).unwrap_or(false),
            samples: n("samples").map_or(1, |n| n as u32),
            sample: s("sample"),
            container: s("container"),
            functions: s("functions"),
            lock_mass: s("lock_mass"),
            acquired: s("acquired"),
            role,
            time_min: v.get("time_min").map(|t| t.f64().filter(|t| *t >= 0.0)),
        })
    };
    doc.arr().iter().map(one).collect()
}

/// The options of the Flow button: the preset (empty = `auto`), the libraries (`[{"name","sha256","bytes","kind"}]`, `kind` `suspects` for a
/// suspect list and `lists` for a regulatory list) and the edits, one `INSTANCE.NAME=VALUE` per line.
pub fn options(preset: &str, libraries: &str, sets: &str) -> Result<Options> {
    let (mut libs, mut suspects, mut lists) = (Vec::new(), Vec::new(), Vec::new());
    for l in json::parse(libraries.as_bytes())?.arr() {
        let s = |k: &str| l.get(k).and_then(|v| v.str()).unwrap_or("").to_string();
        if s("name").is_empty() {
            return Err(Error::new("err.flow.auto.preset").with("preset", "libraries"));
        }
        let to = match s("kind").as_str() {
            "suspects" => &mut suspects,
            "lists" => &mut lists,
            _ => &mut libs,
        };
        to.push(Library {
            name: s("name"),
            sha256: s("sha256"),
            bytes: l.get("bytes").and_then(|v| v.f64()).map(|b| b as u64),
        });
    }
    let edits = sets.lines().filter(|l| !l.is_empty());
    Ok(Options {
        preset: if preset.is_empty() { "auto" } else { preset }.into(),
        libraries: libs,
        suspects,
        lists,
        sets: edits.map(String::from).collect(),
        ..Options::default()
    })
}

/// The TP option of the dialog (`flow_auto_tp`).
pub fn tp_request(tp_json: &str) -> Result<super::auto_tp::TpRequest> {
    use super::auto_tp::{Candidate, PolymerReq, TpRequest};
    let doc = json::parse(tp_json.as_bytes())?;
    let text = |v: &Value, k: &str| v.get(k).and_then(Value::str).unwrap_or("").to_string();
    let candidates = doc
        .get("candidates")
        .map_or(&[][..], Value::arr)
        .iter()
        .map(|c| Candidate {
            id: text(c, "id"),
            name: text(c, "name"),
            formula: text(c, "formula"),
            smiles: text(c, "smiles"),
            synonyms: c
                .get("synonyms")
                .map_or(&[][..], Value::arr)
                .iter()
                .filter_map(|s| s.str().map(String::from))
                .collect(),
        })
        .collect();
    let polymer = doc.get("polymer").map(|p| PolymerReq {
        name: text(p, "name"),
        smiles: text(p, "smiles"),
        unit: text(p, "unit"),
        n: text(p, "n"),
        ends: text(p, "ends"),
        loss: text(p, "loss"),
    });
    if polymer.is_none() && text(&doc, "query").trim().is_empty() {
        return Err(Error::new("err.cli.usage").with(
            "message",
            "the TP option needs the molecule: name, synonym, formula or SMILES",
        ));
    }
    let max = doc.get("max").and_then(Value::f64).unwrap_or(0.0);
    if !(0.0..=1000.0).contains(&max) {
        return Err(
            Error::new("err.cli.usage").with("message", "max needs a whole number from 1 to 1000")
        );
    }
    Ok(TpRequest {
        query: text(&doc, "query"),
        candidates,
        adduct: text(&doc, "adduct"),
        max_per_generation: max as u32,
        roles_confirmed: doc.get("confirmed").and_then(Value::bool).unwrap_or(false),
        profile: profile_of(&doc)?,
        polymer,
    })
}

/// The `profile` of the TP option: the name of a set of reactions, several joined with `+`, or nothing. Only the shape is checked here: the rule file says which names it has, and
/// `tp.generate` refuses the others (`error.hypo.profile`).
fn profile_of(doc: &Value) -> Result<String> {
    let name = doc.get("profile").and_then(Value::str).unwrap_or("");
    if name
        .chars()
        .all(|c| c.is_ascii_alphanumeric() || c == '_' || c == '+')
        && name.len() <= 160
    {
        return Ok(name.to_string());
    }
    Err(Error::new("err.cli.usage").with(
        "message",
        "profile is the name of a set of reactions: letters, digits and _, several joined with +",
    ))
}

/// The files whose facts could not be read (`[{"file","detail"}]`).
pub fn unread(text: &str) -> Result<Vec<Skipped>> {
    let one = |v: &Value| {
        let text = |k: &str| v.get(k).and_then(Value::str).unwrap_or("").to_string();
        Skipped {
            file: text("file"),
            reason: "unreadable",
            detail: text("detail"),
        }
    };
    Ok(json::parse(text.as_bytes())?
        .arr()
        .iter()
        .map(one)
        .collect())
}
