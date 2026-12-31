//! Who made a choice in a log (`docs/agenti/actor.md`): `user` (a click or an edit of the chemist), `auto` (a default or a rule the program
//! applied by itself), `agent` (the assistant or an AI agent). `entry` builds one line of the operation log (`oplog/2`, route `api/oplog`), the same
//! bytes in the site (`.wasm` engine), the app and the tests; the `decisions` of `mzrun/2` carry the same word (`mzrun::build`).

use crate::error::{Error, Result};
use crate::json::Value;

/// The three actors, in the words saved in the files.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Actor {
    User,
    Auto,
    Agent,
}

impl Actor {
    pub fn parse(s: &str) -> Option<Actor> {
        match s {
            "user" => Some(Actor::User),
            "auto" => Some(Actor::Auto),
            "agent" => Some(Actor::Agent),
            _ => None,
        }
    }
    pub fn as_str(self) -> &'static str {
        match self {
            Actor::User => "user",
            Actor::Auto => "auto",
            Actor::Agent => "agent",
        }
    }
}

/// The actor of a saved entry: `Ok(None)` for an old entry without the key (`oplog/1`, an `mzrun/2` decision of `min_reader` 1), an error for a word
/// outside the three.
pub fn of(entry: &Value) -> Result<Option<Actor>> {
    match entry.get("actor") {
        None => Ok(None),
        Some(v) => v
            .str()
            .and_then(Actor::parse)
            .map(Some)
            .ok_or_else(|| bad_actor(v)),
    }
}

fn bad_actor(v: &Value) -> Error {
    Error::new("err.oplog.actor").with("actor", v.str().unwrap_or("?"))
}

/// `api/oplog`: `{"op", "t", "actor", "details"}` to the canonical entry `{"actor", "op", "t", ...details}` (keys sorted, one line). `op` and `t`
/// are non-empty strings, `actor` one of the three words, `details` an object (optional) that may not repeat `op`, `t` or `actor`.
pub fn entry(body: &str) -> Result<String> {
    let v = crate::json::parse(body.as_bytes()).map_err(|_| Error::new("err.oplog.read"))?;
    let text = |k: &'static str| match v.get(k).and_then(Value::str) {
        Some(s) if !s.is_empty() => Ok(s.to_string()),
        _ => Err(Error::new("err.oplog.field").with("field", k)),
    };
    let (op, t) = (text("op")?, text("t")?);
    let actor = match v.get("actor") {
        Some(a) => a.str().and_then(Actor::parse).ok_or_else(|| bad_actor(a))?,
        None => return Err(Error::new("err.oplog.field").with("field", "actor")),
    };
    let mut kv: Vec<(String, Value)> = vec![
        ("actor".into(), Value::Str(actor.as_str().into())),
        ("op".into(), Value::Str(op)),
        ("t".into(), Value::Str(t)),
    ];
    match v.get("details") {
        None | Some(Value::Null) => {}
        Some(Value::Obj(d)) => {
            for (k, x) in d {
                if matches!(k.as_str(), "op" | "t" | "actor") {
                    return Err(Error::new("err.oplog.field").with("field", k));
                }
                kv.push((k.clone(), x.clone()));
            }
        }
        Some(_) => return Err(Error::new("err.oplog.field").with("field", "details")),
    }
    Ok(crate::flow::value_text(&Value::Obj(kv)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn entry_is_canonical_and_carries_the_actor() {
        let e = entry(r#"{"op":"stat_pca","t":"2026-12-05T08:00:00.000Z","actor":"user","details":{"n":3,"b":[1.50,"x"]}}"#).unwrap();
        assert_eq!(
            e,
            r#"{"actor":"user","b":[1.5,"x"],"n":3,"op":"stat_pca","t":"2026-12-05T08:00:00.000Z"}"#
        );
        let e = entry(r#"{"op":"flow_edit","t":"T","actor":"agent"}"#).unwrap();
        assert_eq!(e, r#"{"actor":"agent","op":"flow_edit","t":"T"}"#);
    }

    #[test]
    fn entry_refuses_what_it_cannot_write() {
        let key = |b: &str| entry(b).unwrap_err().key;
        assert_eq!(key("{"), "err.oplog.read");
        assert_eq!(
            key(r#"{"op":"a","t":"T","actor":"robot"}"#),
            "err.oplog.actor"
        );
        assert_eq!(key(r#"{"op":"a","t":"T"}"#), "err.oplog.field");
        assert_eq!(
            key(r#"{"op":"","t":"T","actor":"user"}"#),
            "err.oplog.field"
        );
        assert_eq!(
            key(r#"{"op":"a","t":"T","actor":"user","details":{"actor":"agent"}}"#),
            "err.oplog.field"
        );
        assert_eq!(
            key(r#"{"op":"a","t":"T","actor":"user","details":[1]}"#),
            "err.oplog.field"
        );
    }

    #[test]
    fn old_entries_have_no_actor_and_stay_readable() {
        let old = crate::json::parse(br#"{"op":"stat_pca","t":"T"}"#).unwrap();
        assert_eq!(of(&old).unwrap(), None);
        let new = crate::json::parse(br#"{"op":"stat_pca","t":"T","actor":"auto"}"#).unwrap();
        assert_eq!(of(&new).unwrap(), Some(Actor::Auto));
        let bad = crate::json::parse(br#"{"actor":"x"}"#).unwrap();
        assert_eq!(of(&bad).unwrap_err().key, "err.oplog.actor");
    }
}
