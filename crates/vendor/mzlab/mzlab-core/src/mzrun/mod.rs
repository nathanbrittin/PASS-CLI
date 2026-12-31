//! The `mzrun/2` record (`docs/agenti/mzrun.md`, schema `docs/schemi/mzrun-2.json`): `build` writes one from a plan, its `prov/1` and the roles of the
//! files, `verify` checks the fingerprints of a written one, `migrate` brings a file of older step versions to the current ones. Used by `mzlab-cli flow record|verify`; text is the canonical JSON of `flow::value_text`.

mod build;
mod decisions;
mod migrate;
mod verify;
mod who;

pub use build::{build, is_scan, Parts};
pub use decisions::decisions;
pub use migrate::migrate;
pub use verify::{verify, Verdict};
pub use who::ScanName;

use crate::budget::sha256_hex;
use crate::error::{Error, Result};
use crate::json::Value;

/// The reader version of this engine: 2 reads the `actor` of the decisions (`docs/agenti/actor.md`); a file of `min_reader` 1 has none and is read the
/// same way. A record that holds an actor is written with `min_reader` 2, so an older reader opens it read-only instead of dropping the key.
pub const READER: u32 = 2;

/// `error.newerFormat` for a file whose `min_reader` is missing or above `READER`.
pub(crate) fn readable(v: &Value) -> Result<()> {
    let min_reader = v.get("min_reader").and_then(Value::f64);
    if min_reader.is_none_or(|n| n > f64::from(READER)) {
        let version = min_reader.map_or_else(|| "?".to_string(), |n| n.to_string());
        return Err(Error::new("error.newerFormat").with("version", version));
    }
    Ok(())
}

/// SHA-256 of the lines `name<TAB>sha256\n` sorted by name: the only thing two records are compared by (`ms`, `heap_peak_bytes`, `cached` and the agent
/// are not in it).
pub fn results_digest(entities: &[(String, String)]) -> String {
    let mut v: Vec<&(String, String)> = entities.iter().collect();
    crate::sortc::slice_by(&mut v, |a, b| a.0.cmp(&b.0));
    let mut text = String::new();
    for (name, sha) in v {
        text.push_str(name);
        text.push('\t');
        text.push_str(sha);
        text.push('\n');
    }
    sha256_hex(text.as_bytes())
}

/// The fingerprint of a record: SHA-256 of the canonical text of the object without `self_sha256`.
pub(crate) fn self_sha256(entries: &[(String, Value)]) -> String {
    let rest: Vec<(String, Value)> = entries
        .iter()
        .filter(|(k, _)| k != "self_sha256")
        .cloned()
        .collect();
    sha256_hex(crate::flow::value_text(&Value::Obj(rest)).as_bytes())
}

#[cfg(test)]
mod decisions_tests;
#[cfg(test)]
mod tests;
#[cfg(test)]
mod who_tests;
