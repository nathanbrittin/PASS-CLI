//! Reader of `mzflow/2` (and of the keys of `mzflow/1`): JSON text to a `Plan`. It only checks the shape of the file (what the steps mean is `check`)
//! and migrates each instance to the current version of its step (`migrate.rs`).

use super::{FileInput, Instance, Observed, Plan, Program, Ref};
use crate::error::{Error, Result};
use crate::json::{self, Value};

fn text(v: &Value, key: &str) -> Option<String> {
    v.get(key).and_then(Value::str).map(str::to_string)
}

/// `file:NAME` or `STEP.OUTPUT`.
fn reference(s: &str, instance: &str, port: &str) -> Result<Ref> {
    let bad = || {
        Error::new("err.flow.ref")
            .with("instance", instance)
            .with("ref", s)
            .with("port", port)
    };
    if let Some(name) = s.strip_prefix("file:") {
        return if name.is_empty() {
            Err(bad())
        } else {
            Ok(Ref::File(name.into()))
        };
    }
    match s.split_once('.') {
        Some((i, p)) if !i.is_empty() && !p.is_empty() && !p.contains('.') => Ok(Ref::Out {
            instance: i.into(),
            port: p.into(),
        }),
        _ => Err(bad()),
    }
}

/// An instance id becomes a file name in the run folder (`<id>.json`, `.csv`, ...), so it must stay a
/// plain name: `[A-Za-z0-9_.-]`, no leading dot (no `..`, no hidden file), at most 128 bytes.
pub fn instance_id_ok(id: &str) -> bool {
    !id.is_empty()
        && id.len() <= 128
        && !id.starts_with('.')
        && id
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b == b'_' || b == b'.' || b == b'-')
}

/// `id@version` to (id, version).
fn step_ref(s: &str, instance: &str) -> Result<(String, u32)> {
    let bad = || {
        Error::new("err.flow.step")
            .with("instance", instance)
            .with("step", s)
    };
    let (id, v) = s.rsplit_once('@').ok_or_else(bad)?;
    let v: u32 = v.parse().map_err(|_| bad())?;
    if id.is_empty() {
        return Err(bad());
    }
    Ok((id.into(), v))
}

/// The texts of the array `key`.
fn strs(v: &Value, key: &str) -> Vec<String> {
    v.get(key)
        .map(Value::arr)
        .unwrap_or_default()
        .iter()
        .filter_map(|x| x.str().map(str::to_string))
        .collect()
}

fn instance(v: &Value) -> Result<Instance> {
    let id = text(v, "id").ok_or_else(|| Error::new("err.flow.instance").with("field", "id"))?;
    if !instance_id_ok(&id) {
        return Err(Error::new("err.flow.instance.id").with("instance", &id));
    }
    let step = text(v, "step").ok_or_else(|| {
        Error::new("err.flow.instance")
            .with("instance", &id)
            .with("field", "step")
    })?;
    let (step, version) = step_ref(&step, &id)?;
    let mut ins = Vec::new();
    if let Some(Value::Obj(kv)) = v.get("in") {
        for (port, val) in kv {
            let refs: Result<Vec<Ref>> = match val {
                Value::Str(s) => Ok(vec![reference(s, &id, port)?]),
                Value::Arr(a) => a
                    .iter()
                    .map(|x| reference(x.str().unwrap_or_default(), &id, port))
                    .collect(),
                _ => Err(Error::new("err.flow.ref")
                    .with("instance", &id)
                    .with("ref", super::value_text(val))
                    .with("port", port)),
            };
            ins.push((port.clone(), refs?));
        }
    }
    let mut params = match v.get("params") {
        Some(Value::Obj(kv)) => kv.clone(),
        _ => Vec::new(),
    };
    // an older version of the step (or its old parameter names) is read as the current one
    let mut version = version;
    let mut user: Vec<String> = strs(v, "user");
    if let Some((new, p, _)) = super::migrate::migrate_params(&step, version, &params) {
        for u in &mut user {
            if let Some(name) = super::migrate::migrate_name(&step, version, u) {
                *u = name;
            }
        }
        (version, params) = (new, p);
    }
    user.retain(|u| params.iter().any(|p| p.0 == *u));
    Ok(Instance {
        id,
        step,
        version,
        algorithm: text(v, "algorithm"),
        preset: text(v, "preset"),
        label: text(v, "label"),
        ins,
        params,
        user,
    })
}

fn observed(v: &Value) -> Observed {
    let nums = |k: &str| -> Vec<f64> {
        v.get(k)
            .map(Value::arr)
            .unwrap_or_default()
            .iter()
            .filter_map(Value::f64)
            .collect()
    };
    Observed {
        resolution: strs(v, "resolution"),
        polarity: nums("polarity").iter().map(|x| *x as i8).collect(),
        ms_levels: nums("ms_levels").iter().map(|x| *x as u32).collect(),
    }
}

fn file_input(v: &Value) -> Result<FileInput> {
    let name = text(v, "name").ok_or_else(|| Error::new("err.flow.input").with("field", "name"))?;
    Ok(FileInput {
        sha256: text(v, "sha256").unwrap_or_default(),
        bytes: v.get("bytes").and_then(Value::f64).map(|b| b as u64),
        ty: text(v, "type"),
        observed: v.get("facets").map(observed).unwrap_or_default(),
        name,
    })
}

fn program(v: Option<&Value>) -> Program {
    let Some(p) = v else {
        return Program::default();
    };
    Program {
        name: text(p, "name").unwrap_or_default(),
        version: text(p, "version").unwrap_or_default(),
        commit: text(p, "commit"),
    }
}

/// Reads a workflow file. A file without `format` is taken as `mzflow/2` (the fragments of the study have only `steps`); any other format is refused.
pub fn parse(bytes: &[u8]) -> Result<Plan> {
    let v = json::parse(bytes).map_err(|_| Error::new("err.flow.json"))?;
    if !matches!(v, Value::Obj(_)) {
        return Err(Error::new("err.flow.json"));
    }
    let format = text(&v, "format");
    let legacy = format.as_deref() == Some("mzflow/1");
    // an unknown format is named before the shape is checked
    if let Some(f) = &format
        && f != "mzflow/2"
        && !legacy
    {
        return Err(Error::new("err.flow.format").with("format", f));
    }
    super::parse_shape::check_shape(&v, legacy)?;
    let list = |k: &str| v.get(k).map(Value::arr).unwrap_or_default();
    let mut plan = Plan {
        format: format.unwrap_or_else(|| "mzflow/2".into()),
        program: program(v.get("program")),
        operations: v.get("operations").cloned(),
        final_table: text(&v, "final_table"),
        ..Plan::default()
    };
    for f in list("inputs") {
        plan.inputs.push(file_input(f)?);
    }
    for s in list("steps") {
        plan.steps.push(instance(s)?);
    }
    Ok(plan)
}

#[cfg(test)]
#[path = "parse_tests.rs"]
mod tests;
