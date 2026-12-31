//! The checks `samples/1` adds to `validate`: free columns (`missingValue`, `typeMismatch`), the key of a file (`duplicateKey`) and the two
//! polarities of a physical sample (`pairMissing`, `pairMismatch`). Stable codes; the pages put the words.

use super::{sample_id, validate, Sample, Table, Warning};

fn push(
    out: &mut Vec<Warning>,
    code: &'static str,
    severity: &'static str,
    i: usize,
    c: &Sample,
    column: &str,
) {
    out.push(Warning {
        code,
        severity,
        file: Some(i),
        series: c.series.clone(),
        column: column.to_string(),
        experiment: c.experiment_id.clone(),
        reactor: c.reactor_id.clone(),
    });
}

/// `typeMismatch` on `time` (error) when the ID has a time part that is not a number, `unknownCondition` (warning, column `series`) when
/// the ID has the shape `MAT-COND-Ttt` with a condition the series does not use.
fn ids(out: &mut Vec<Warning>, cs: &[Sample]) {
    for (i, c) in cs.iter().enumerate() {
        let info = sample_id::read(&c.sample_id);
        if info.bad_time {
            push(out, "typeMismatch", "error", i, c, "time");
        }
        if info.unknown_cond {
            push(out, "unknownCondition", "warning", i, c, "series");
        }
    }
}

/// `duplicateKey` (error) on every file after the first with the same SHA-256 (when known) or the same name, and the same sample inside it.
fn duplicates(out: &mut Vec<Warning>, cs: &[Sample]) {
    for (i, c) in cs.iter().enumerate() {
        let same = |o: &Sample| {
            o.sub == c.sub
                && if c.sha256.is_empty() || o.sha256.is_empty() {
                    o.file == c.file && !c.file.is_empty()
                } else {
                    o.sha256 == c.sha256
                }
        };
        if cs[..i].iter().any(same) {
            push(out, "duplicateKey", "error", i, c, "");
        }
    }
}

fn columns(out: &mut Vec<Warning>, t: &Table) {
    for col in &t.columns {
        for (i, c) in t.samples.iter().enumerate() {
            match c.extra_of(&col.name) {
                None if col.required => push(out, "missingValue", "error", i, c, &col.name),
                Some(v) if !col.accepts(v) => push(out, "typeMismatch", "error", i, c, &col.name),
                _ => {}
            }
        }
    }
}

/// The files of one `sample_id` with a polarity: `pairMissing` (warning, on the first) when only one polarity is there, `pairMismatch`
/// (warning, on the first file of the other polarity) when positive and negative differ in time, role or condition.
fn pairs(out: &mut Vec<Warning>, cs: &[Sample]) {
    let mut ids: Vec<&str> = Vec::new();
    for c in cs
        .iter()
        .filter(|c| !c.sample_id.is_empty() && c.polarity.is_some())
    {
        if !ids.contains(&c.sample_id.as_str()) {
            ids.push(&c.sample_id);
        }
    }
    for id in ids {
        let of = |p: i8| {
            cs.iter()
                .position(|c| c.sample_id == id && c.polarity == Some(p))
        };
        match (of(1), of(-1)) {
            (Some(a), Some(b)) => {
                let (x, y) = (&cs[a], &cs[b]);
                if x.time_min != y.time_min || x.role() != y.role() || x.series != y.series {
                    let i = a.max(b);
                    push(out, "pairMismatch", "warning", i, &cs[i], "");
                }
            }
            (Some(i), None) | (None, Some(i)) => push(out, "pairMissing", "warning", i, &cs[i], ""),
            (None, None) => {}
        }
    }
}

/// The findings of `validate` plus the ones of `samples/1`, in that order.
pub fn validate3(t: &Table) -> Vec<Warning> {
    let mut out = validate(&t.samples);
    duplicates(&mut out, &t.samples);
    columns(&mut out, t);
    ids(&mut out, &t.samples);
    pairs(&mut out, &t.samples);
    out
}
