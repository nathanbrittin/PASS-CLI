//! The small formats of instruments that image a surface, count ions one by one or watch a gas (docs/agenti/rare.md): each file of this folder finds the runs of one format and decodes
//! their spectra, `plain` is the `Reader` of all of them. The layouts were worked out from public files and from the free programs the guide names; no code of theirs is used.
pub mod advion;
mod advion_scan;
pub mod atomprobe;
pub mod cameca;
mod file;
pub mod hyperion;
pub mod icpchem;
pub mod mibi;
pub mod nu;
mod plain;
pub mod quadstar;
mod rhit;
mod root;
pub mod shrimp;
pub mod trift;

use mzlab_core::error::Error;
use mzlab_core::json::Value;
use mzlab_core::method_fields::Field;
use mzlab_core::readers::ReaderEntry;

pub static ENTRIES: [ReaderEntry; 11] = [
    atomprobe::ENTRY,
    rhit::ENTRY,
    mibi::ENTRY,
    hyperion::ENTRY,
    nu::ENTRY,
    cameca::ENTRY,
    quadstar::ENTRY,
    shrimp::ENTRY,
    advion::ENTRY,
    icpchem::ENTRY,
    trift::ENTRY,
];

/// A part of a file of `format` that is damaged or in a layout this program does not know; `detail` is for the CLI.
fn broken(format: &'static str, detail: impl std::fmt::Display) -> Error {
    crate::exchange::broken(format!("{format}: {detail}"))
}

/// The text of a field of fixed width, up to its first zero.
fn latin1(b: &[u8]) -> String {
    let end = b.iter().position(|&c| c == 0).unwrap_or(b.len());
    let text: String = b[..end].iter().map(|&c| char::from(c)).collect();
    text.trim().to_string()
}

/// Settings kept in `method/1`, and the words in the keys of those that are of the laboratory.
const FIELDS_MAX: usize = 2000;
const IDENTITY: [&str; 9] = [
    "name",
    "path",
    "Name",
    "Path",
    "id",
    "Id",
    "lot",
    "User",
    "MethodFile",
];

/// Every setting of `v` as `a.b.c`, with its value.
fn flatten(v: &Value, origin: &str, key: &str, out: &mut Vec<Field>) {
    let inner = |k: &str| match key {
        "" => k.to_string(),
        _ => format!("{key}.{k}"),
    };
    let text = match v {
        Value::Obj(m) => {
            return m
                .iter()
                .for_each(|(k, v)| flatten(v, origin, &inner(k), out))
        }
        Value::Arr(a) => {
            let each = a.iter().enumerate();
            return each.for_each(|(i, v)| flatten(v, origin, &inner(&i.to_string()), out));
        }
        Value::Str(s) => s.clone(),
        Value::Num(n) => n.to_string(),
        Value::Bool(b) => b.to_string(),
        Value::Null => return,
    };
    if out.len() < FIELDS_MAX && !text.is_empty() {
        let f = Field::new(origin, key, text);
        let last = key.rsplit('.').next().unwrap_or(key);
        out.push(match IDENTITY.iter().any(|w| last.contains(w)) {
            true => f.id(),
            false => f,
        });
    }
}
