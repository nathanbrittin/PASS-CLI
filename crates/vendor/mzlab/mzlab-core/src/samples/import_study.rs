//! The study fields a metadata table may give (`sample import`), as the web export writes them: `sample_type`, `time` with `time_unit` (or `time_min`),
//! `concentration` with `concentration_unit`, `replicate` and `time_confirmed`. An empty cell keeps what the sample had.

use crate::error::Result;
use crate::samples::csv::{bad, flag, num};
use crate::samples::csv_fields::Cells;
use crate::samples::{number_replicates, Sample, TIME_UNITS};

/// The fields a header can name, each with the columns that name it.
const HEADERS: [(&str, &[&str]); 6] = [
    ("time", &["time", "time_min"]),
    ("time_unit", &["time_unit"]),
    ("concentration", &["concentration"]),
    ("concentration_unit", &["concentration_unit"]),
    ("replicate", &["replicate"]),
    ("time_confirmed", &["time_confirmed"]),
];

/// Which column of the table holds each field of `HEADERS`, and whether the time is in minutes by its name.
#[derive(Default)]
pub(super) struct Columns {
    at: [Option<usize>; 6],
    minutes: bool,
}

impl Columns {
    /// Takes column `i` if its header names a field, and says which; two columns for one field are refused.
    pub(super) fn take(&mut self, i: usize, header: &str) -> Result<Option<&'static str>> {
        let word = header.trim().to_lowercase();
        let Some(k) = HEADERS
            .iter()
            .position(|(_, names)| names.contains(&word.as_str()))
        else {
            return Ok(None);
        };
        if self.at[k].replace(i).is_some() {
            return Err(bad(1, header));
        }
        self.minutes |= word == "time_min";
        Ok(Some(HEADERS[k].0))
    }
}

/// What one row says; a field left empty is None.
#[derive(Debug, Default, PartialEq)]
pub(super) struct Given {
    time: Option<(f64, String)>,
    concentration: Option<f64>,
    unit: Option<String>,
    replicate: Option<u32>,
    confirmed: Option<bool>,
}

fn text<'a>(row: &'a Cells, at: Option<usize>) -> &'a str {
    at.and_then(|i| row.get(i))
        .map_or("", |c| crate::csv_safe::strip_guard(c.0.trim()))
}

/// The time in its unit: minutes when none is written. A negative time is a dark's alone, which the validation of the table checks.
fn time(row: &Cells, columns: &Columns, n: usize) -> Result<Option<(f64, String)>> {
    let value = text(row, columns.at[0]);
    let unit = text(row, columns.at[1]).to_lowercase();
    if value.is_empty() {
        return Ok(None);
    }
    let value = num(value).ok_or_else(|| bad(n, "time"))?;
    let unit = match unit.as_str() {
        "" => "min".to_string(),
        u if TIME_UNITS.contains(&u) && (!columns.minutes || u == "min") => unit.clone(),
        _ => return Err(bad(n, "time_unit")),
    };
    Ok(Some((value, unit)))
}

pub(super) fn read(row: &Cells, columns: &Columns, n: usize) -> Result<Given> {
    let filled = |k: usize| Some(text(row, columns.at[k])).filter(|s| !s.is_empty());
    let concentration = filled(2)
        .map(|v| num(v).ok_or_else(|| bad(n, "concentration")))
        .transpose()?;
    let replicate = filled(4)
        .map(|v| {
            v.parse::<u32>()
                .ok()
                .filter(|&r| r >= 1)
                .ok_or_else(|| bad(n, "replicate"))
        })
        .transpose()?;
    let confirmed = filled(5)
        .map(|v| flag(v).ok_or_else(|| bad(n, "time_confirmed")))
        .transpose()?;
    Ok(Given {
        time: time(row, columns, n)?,
        concentration,
        unit: filled(3).map(String::from),
        replicate,
        confirmed,
    })
}

/// Lays the row over the sample; `change` is told each value before and after. A time written in the table is confirmed unless the row says `no`.
pub(super) fn apply(s: &mut Sample, g: &Given, change: &mut dyn FnMut(&str, &str, &str)) {
    let show = |v: Option<f64>| v.map_or_else(String::new, |v| v.to_string());
    if let Some((t, unit)) = &g.time {
        let before = s
            .time
            .map_or_else(String::new, |t| format!("{t} {}", s.time_unit));
        change("time", &before, &format!("{t} {unit}"));
        s.set_time(Some(*t), unit);
    }
    if let Some(c) = g.concentration {
        change("concentration", &show(s.conc), &show(Some(c)));
        s.conc = Some(c);
    }
    if let Some(unit) = &g.unit {
        change("concentration_unit", s.unit.as_deref().unwrap_or(""), unit);
        s.unit = Some(unit.clone());
    }
    if let Some(r) = g.replicate {
        change("replicate", &s.replicate.to_string(), &r.to_string());
        s.replicate = r;
    }
    if let Some(ok) = g.confirmed.or(g.time.is_some().then_some(true)) {
        change(
            "time_confirmed",
            &s.time_confirmed.to_string(),
            &ok.to_string(),
        );
        s.time_confirmed = ok;
    }
}

/// Numbers the replicates of the files whose row moved them to another time or concentration without saying a replicate.
pub(super) fn renumber(samples: &mut [Sample], rows: &[(usize, &Given)]) {
    let mut numbered = samples.to_vec();
    number_replicates(&mut numbered);
    for &(i, g) in rows {
        if g.replicate.is_none() && (g.time.is_some() || g.concentration.is_some()) {
            samples[i].replicate = numbered[i].replicate;
        }
    }
}

#[cfg(test)]
#[path = "import_study_tests.rs"]
mod tests;
