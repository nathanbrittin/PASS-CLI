//! Where one run sits in a sequence (`run_order/1`): its row, the nearest blank and standard before and after it, and what the row plans differently from what the
//! run recorded. Rows are matched by the run name; roles and concentrations come from the row names (`samples::names`), since the `.sld` has no decoded sample type.

use super::{Row, Sequence};
use crate::json::Value;
use crate::jsonb::{int, num, text, write, Obj};
use crate::samples::propose;

/// The last element of a path without the extension of a run.
fn stem(p: &str) -> String {
    let leaf = p
        .rsplit(['\\', '/'])
        .next()
        .unwrap_or(p)
        .trim()
        .to_lowercase();
    match leaf.rsplit_once('.') {
        Some((s, "raw" | "mzml" | "mzxml" | "wiff" | "meth")) => s.to_string(),
        _ => leaf,
    }
}

fn differences(row: &Row, injection_ul: Option<f64>, method: Option<&str>) -> Vec<Value> {
    let mut out = Vec::new();
    let mut add = |key: &str, planned: Value, ran: Value| {
        out.push(
            Obj::new()
                .put("key", text(key))
                .put("sequence", planned)
                .put("run", ran)
                .done(),
        );
    };
    if let Some(v) = injection_ul {
        // the two hold the same number at different precisions; a row without a volume says nothing
        if row.injection_volume > 0.0 && (row.injection_volume - v).abs() > 0.005 {
            add("injection_uL", num(row.injection_volume), num(v));
        }
    }
    let planned = stem(&row.instrument_method);
    let other = |m: String| !planned.is_empty() && !m.is_empty() && planned != m;
    if method.map(stem).is_some_and(other) {
        let leaf = |p: &str| p.rsplit(['\\', '/']).next().unwrap_or(p).to_string();
        add(
            "method_file",
            text(&leaf(&row.instrument_method)),
            text(&leaf(method.unwrap_or(""))),
        );
    }
    out
}

/// The `run_order/1` document of the run named `run` in the sequence of the file `file`. `injection_ul` and `method` are what the run itself recorded.
pub fn run_order(
    seq: &Sequence,
    file: &str,
    run: &str,
    injection_ul: Option<f64>,
    method: Option<&str>,
) -> String {
    let wanted = stem(run);
    let hits: Vec<usize> = (0..seq.rows.len())
        .filter(|&i| stem(&seq.rows[i].raw_file) == wanted)
        .collect();
    let mut o = Obj::new()
        .put("schema", text("run_order/1"))
        .put("sequence", text(file))
        .put("run", text(run))
        .put("found", Value::Bool(!hits.is_empty()))
        .put("rows", int(i64::try_from(seq.rows.len()).unwrap_or(0)));
    let Some(&at) = hits.first() else {
        return write(&o.done());
    };
    let names: Vec<_> = seq
        .rows
        .iter()
        .map(|r| (r.raw_file.clone(), String::new(), String::new()))
        .collect();
    let samples = propose(&names);
    // a concentration written in the runs of a time series too (`x_25ppm_t10`, `x_25ppm_ads`) is not a standard level
    let of_series = |i: usize| {
        let (Some(c), Some(u)) = (samples[i].conc, samples[i].unit.as_deref()) else {
            return false;
        };
        let level = format!("{c}{u}").to_lowercase();
        (0..seq.rows.len())
            .filter(|&j| matches!(samples[j].kind.as_str(), "sample" | "t0"))
            .any(|j| {
                let name = seq.rows[j].raw_file.to_lowercase();
                name.match_indices(&level)
                    .any(|(at, _)| !name[..at].ends_with(|c: char| c.is_ascii_digit() || c == '.'))
            })
    };
    let position = |i: usize| int(i64::try_from(i + 1).unwrap_or(0));
    let mut around = Vec::new();
    for (side, order) in [
        ("before", (0..at).rev().collect::<Vec<_>>()),
        ("after", (at + 1..seq.rows.len()).collect()),
    ] {
        for (role, kind) in [("blank", "blank"), ("standard", "std")] {
            let Some(&i) = order
                .iter()
                .find(|&&i| samples[i].kind == kind && (kind != "std" || !of_series(i)))
            else {
                continue;
            };
            let mut n = Obj::new()
                .put("where", text(side))
                .put("role", text(role))
                .put("position", position(i))
                .put("name", text(&seq.rows[i].raw_file));
            if let (Some(c), Some(u)) = (samples[i].conc, samples[i].unit.as_deref()) {
                n = n.put("conc", num(c)).put("unit", text(u));
            }
            around.push(n.done());
        }
    }
    o = o
        .put("position", position(at))
        .put("matches", int(i64::try_from(hits.len()).unwrap_or(0)))
        .put("around", Value::Arr(around))
        .put(
            "differences",
            Value::Arr(differences(&seq.rows[at], injection_ul, method)),
        );
    write(&o.done())
}

#[cfg(test)]
#[path = "sequence_run_tests.rs"]
mod tests;
