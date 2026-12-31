//! `decisions`: the `decisions` of an `mzrun/2` record from a session log. A line is a decision (`kind`, `target`, `before`, `after`, optional
//! `note_sha256`, `input_sha256`, `actor`) or an `oplog/2` entry whose `op` is `decision_<kind>` with the same keys beside `actor`, `op`, `t`;
//! any other log line is not a decision and is counted, not read. `seq` is the order of the decisions.

use crate::error::{Error, Result};
use crate::json::{parse, Value};

const KINDS: [&str; 4] = ["tpdec", "feature", "role", "param"];

fn bad(item: usize, detail: &str) -> Error {
    Error::new("err.mzrun.decision")
        .with("item", item.to_string())
        .with("detail", detail)
}

fn hex64(v: &Value) -> bool {
    v.str().is_some_and(|s| {
        s.len() == 64
            && s.bytes()
                .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
    })
}

/// One decision from a line, or `None` when the line is another operation of the log.
fn one(item: usize, v: &Value, seq: usize) -> Result<Option<Value>> {
    if !matches!(v, Value::Obj(_)) {
        return Err(bad(item, "not an object"));
    }
    let kind = match (v.get("kind"), v.get("op").and_then(Value::str)) {
        (Some(k), _) => k.str().ok_or_else(|| bad(item, "kind"))?,
        (None, Some(op)) => match op.strip_prefix("decision_") {
            Some(k) => k,
            None => return Ok(None),
        },
        _ => return Err(bad(item, "kind")),
    };
    if !KINDS.contains(&kind) {
        return Err(bad(item, "kind"));
    }
    if v.get("seq").is_some_and(|n| n.f64() != Some(seq as f64)) {
        return Err(bad(item, "seq"));
    }
    if v.get("target").and_then(Value::str).is_none() {
        return Err(bad(item, "target"));
    }
    for k in ["before", "after"] {
        v.get(k).ok_or_else(|| bad(item, k))?;
    }
    let mut kv: Vec<(String, Value)> = vec![
        ("seq".into(), Value::Num(seq as f64)),
        ("kind".into(), Value::Str(kind.into())),
    ];
    for k in ["target", "before", "after", "note_sha256", "input_sha256"] {
        if let Some(x) = v.get(k) {
            if k.ends_with("sha256") && !hex64(x) {
                return Err(bad(item, k));
            }
            kv.push((k.into(), x.clone()));
        }
    }
    if let Some(a) = crate::actor::of(v)? {
        kv.push(("actor".into(), Value::Str(a.as_str().into())));
    }
    Ok(Some(Value::Obj(kv)))
}

/// The decisions of `text` (a JSON array, or one JSON object per line) in order, and the number of log lines that were not decisions.
pub fn decisions(text: &str) -> Result<(Vec<Value>, usize)> {
    let items: Vec<Value> = if text.trim_start().starts_with('[') {
        let v = parse(text.as_bytes()).map_err(|_| bad(0, "not JSON"))?;
        v.arr().to_vec()
    } else {
        let mut v = Vec::new();
        for (i, line) in text
            .lines()
            .enumerate()
            .filter(|(_, l)| !l.trim().is_empty())
        {
            v.push(parse(line.as_bytes()).map_err(|_| bad(i + 1, "not JSON"))?);
        }
        v
    };
    let (mut out, mut skipped) = (Vec::new(), 0);
    for (i, v) in items.iter().enumerate() {
        match one(i + 1, v, out.len() + 1)? {
            Some(d) => out.push(d),
            None => skipped += 1,
        }
    }
    Ok((out, skipped))
}
