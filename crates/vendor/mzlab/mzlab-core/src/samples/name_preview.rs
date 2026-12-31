//! `name_preview`: per name, the fields the existing parsers read (role, time, concentration and unit, series, replicate) with the span of the name
//! that decided each, the rule and a status. No second parser: it re-reads `propose_explained` and the role lexicon. A proposal only; nothing is written.

use super::labelled_ids;
use super::names::propose_explained;
use super::positions::Proposal;
use super::role_lexicon::suggest;
use crate::error::{Error, Result};
use crate::json::{parse, Out, Value};

/// A field of the preview: the name of the field, its value as text, the unit, the span (characters of the whole name) and the rule that read it.
struct Field {
    field: &'static str,
    value: String,
    unit: Option<String>,
    span: Option<(usize, usize)>,
    rule: &'static str,
    status: &'static str,
}

fn num(v: f64) -> String {
    if v.fract() == 0.0 && v.abs() < 1e15 {
        format!("{}", v as i64)
    } else {
        format!("{v}")
    }
}

/// The identifiers a word labels in the name (`batch_3`, `Plate02_A01`, `Run_5`): read from the name, the table has no field for them.
fn labelled(name: &str) -> Vec<Field> {
    labelled_ids::of_name(name)
        .into_iter()
        .map(|l| Field {
            field: l.field,
            value: l.value,
            unit: None,
            span: Some(l.span),
            rule: "names/labelled_id",
            status: "proposed",
        })
        .collect()
}

/// The fields of one proposal; `name` is its file name. The proposals come from ONE call for the whole list, so the series of a batch are known.
fn fields(name: &str, p: &Proposal) -> Vec<Field> {
    let span = |f: &str| {
        p.positions
            .iter()
            .find(|x| x.field == f)
            .map(|x| (x.start, x.end))
    };
    let s = &p.sample;
    let mut out = Vec::new();
    if s.kind != "sample" || span("kind").is_some() {
        out.push(Field {
            field: "role",
            value: s.kind.clone(),
            unit: None,
            span: span("kind"),
            rule: "names/role",
            status: "proposed",
        });
    }
    if let Some(t) = s.time {
        out.push(Field {
            field: "time",
            value: num(t),
            unit: Some(s.time_unit.clone()),
            span: span("time"),
            rule: "time_token/time_of",
            status: "proposed",
        });
    }
    if let Some(c) = s.conc {
        out.push(Field {
            field: "concentration",
            value: num(c),
            unit: s.unit.clone(),
            span: span("concentration"),
            rule: "names/concentration",
            status: "proposed",
        });
    }
    if !s.series.is_empty() {
        out.push(Field {
            field: "series",
            value: s.series.clone(),
            unit: None,
            span: span("series"),
            rule: "names/series",
            status: "proposed",
        });
    }
    if let Some(r) = span("replicate") {
        out.push(Field {
            field: "replicate",
            value: s.replicate.to_string(),
            unit: None,
            span: Some(r),
            rule: "names/replicate",
            status: "proposed",
        });
    }
    out.extend(labelled(name));
    // a word the lexicon knows but the table does not read: only a note, the role stays the one of the table
    if !out.iter().any(|f| f.field == "role") {
        let r = suggest(name, false);
        // a conflict (`rinse_LQC`: wash and QC) has no single role: it is kept as a `review` with its span
        if r.phrase.is_some() && r.decision != "none" {
            out.push(Field {
                field: "role",
                value: r.role.clone().unwrap_or_default(),
                unit: None,
                span: Some((r.start, r.end)),
                rule: "role_lexicon",
                status: if r.decision == "suggest" {
                    "suggested"
                } else {
                    "review"
                },
            });
        }
    }
    out
}

/// `{"names":[...]}` → `{"previews":[{"fields":[{field,rule,span,status,unit,value}],"file"}]}` (keys in alphabetical order).
pub fn route(input: &str) -> Result<String> {
    let v = parse(input.as_bytes())?;
    let names: Vec<&str> = v
        .get("names")
        .ok_or_else(|| Error::new("error.badSamples"))?
        .arr()
        .iter()
        .filter_map(Value::str)
        .collect();
    let files: Vec<(String, String, String)> = names
        .iter()
        .map(|n| (n.to_string(), String::new(), String::new()))
        .collect();
    let proposals = propose_explained(&files);
    let mut o = Out::default();
    o.raw("{\"previews\":[");
    for (i, n) in names.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" });
        o.raw("{\"fields\":[");
        for (j, f) in fields(n, &proposals[i]).iter().enumerate() {
            o.raw(if j > 0 { "," } else { "" });
            o.raw("{\"field\":").str(f.field);
            o.raw(",\"rule\":").str(f.rule);
            match f.span {
                Some((a, b)) => o
                    .raw(",\"span\":[")
                    .int(a as i64)
                    .raw(",")
                    .int(b as i64)
                    .raw("]"),
                None => o.raw(",\"span\":null"),
            };
            o.raw(",\"status\":").str(f.status);
            o.raw(",\"unit\":");
            match &f.unit {
                Some(u) => o.str(u),
                None => o.raw("null"),
            };
            o.raw(",\"value\":").str(&f.value);
            o.raw("}");
        }
        o.raw("],\"file\":").str(n).raw("}");
    }
    o.raw("]}");
    Ok(o.0)
}
