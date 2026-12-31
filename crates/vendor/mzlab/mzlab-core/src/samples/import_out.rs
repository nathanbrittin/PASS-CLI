//! The entries of the lists of the `sample-import/1` report, written as JSON.

use crate::json::Out;

/// A JSON object of text fields, in the order given (one entry of a report list).
pub(super) fn obj(fields: &[(&str, String)]) -> String {
    let mut o = Out::default();
    o.raw("{");
    for (i, (k, v)) in fields.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" }).str(k).raw(":");
        // numbers, lists and flags are written as they are; every other value is text, even one that looks like a number (a sample called `12`)
        if matches!(
            *k,
            "row" | "kept" | "rows" | "candidates" | "files" | "conflict"
        ) {
            o.raw(v);
        } else {
            o.str(v);
        }
    }
    o.raw("}");
    o.0
}

pub(super) fn list<S: AsRef<str>>(items: &[S]) -> String {
    format!(
        "[{}]",
        items
            .iter()
            .map(|s| s.as_ref())
            .collect::<Vec<_>>()
            .join(",")
    )
}

pub(super) fn quoted(items: &[String]) -> String {
    let mut o = Out::default();
    o.raw("[");
    for (i, s) in items.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" }).str(s);
    }
    o.raw("]");
    o.0
}
