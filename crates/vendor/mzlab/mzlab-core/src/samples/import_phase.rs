//! The phase and the two clocks a metadata table may give (`sample import`): `phase`, `reactor`, `adsorption_time`, `irradiation_time` with their units, or
//! `adsorption_min` and `irradiation_min`. Writing a phase in the table confirms it; an empty cell keeps what the sample had.

use crate::error::Result;
use crate::samples::csv::{bad, num};
use crate::samples::csv_fields::Cells;
use crate::samples::{Sample, TIME_UNITS};

const PHASES: [&str; 6] = [
    "initial",
    "adsorption",
    "adsorbed",
    "light",
    "parallel_dark",
    "blank",
];

/// The fields a header can name, each with the columns that name it.
const HEADERS: [(&str, &[&str]); 6] = [
    ("phase", &["phase"]),
    ("reactor_id", &["reactor", "reactor_id"]),
    ("adsorption_time", &["adsorption_time", "adsorption_min"]),
    ("adsorption_time_unit", &["adsorption_time_unit"]),
    ("irradiation_time", &["irradiation_time", "irradiation_min"]),
    ("irradiation_time_unit", &["irradiation_time_unit"]),
];

/// Which column of the table holds each field of `HEADERS`, and whether a clock column is in minutes by its name.
#[derive(Default)]
pub(super) struct Columns {
    at: [Option<usize>; 6],
    minutes: [bool; 6],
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
        self.minutes[k] = word.ends_with("_min");
        Ok(Some(HEADERS[k].0))
    }
}

/// What one row says; a field left empty is None.
#[derive(Debug, Default, PartialEq)]
pub(super) struct Given {
    phase: Option<String>,
    reactor: Option<String>,
    adsorption: Option<(f64, String)>,
    irradiation: Option<(f64, String)>,
}

fn text<'a>(row: &'a Cells, at: Option<usize>) -> &'a str {
    at.and_then(|i| row.get(i))
        .map_or("", |c| crate::csv_safe::strip_guard(c.0.trim()))
}

/// A time needs its unit: from the unit column, or minutes when the header says so.
fn clock(row: &Cells, columns: &Columns, k: usize, n: usize) -> Result<Option<(f64, String)>> {
    let value = text(row, columns.at[k]);
    let unit = text(row, columns.at[k + 1]).to_lowercase();
    if value.is_empty() {
        return match unit.is_empty() {
            true => Ok(None),
            false => Err(bad(n, HEADERS[k].0)),
        };
    }
    let time = num(value)
        .filter(|&t| t >= 0.0)
        .ok_or_else(|| bad(n, HEADERS[k].0))?;
    let unit = match (unit.as_str(), columns.minutes[k]) {
        ("", true) => "min".to_string(),
        (u, minutes) if TIME_UNITS.contains(&u) && (!minutes || u == "min") => unit.clone(),
        _ => return Err(bad(n, HEADERS[k + 1].0)),
    };
    Ok(Some((time, unit)))
}

pub(super) fn read(row: &Cells, columns: &Columns, n: usize) -> Result<Given> {
    let phase = text(row, columns.at[0]).to_lowercase();
    if !phase.is_empty() && !PHASES.contains(&phase.as_str()) {
        return Err(bad(n, "phase"));
    }
    let filled = |s: &str| (!s.is_empty()).then(|| s.to_string());
    Ok(Given {
        phase: filled(&phase),
        reactor: filled(text(row, columns.at[1])),
        adsorption: clock(row, columns, 2, n)?,
        irradiation: clock(row, columns, 4, n)?,
    })
}

/// Lays the row over the sample; `change` is told each value before and after.
pub(super) fn apply(s: &mut Sample, g: &Given, change: &mut dyn FnMut(&str, &str, &str)) {
    if let Some(reactor) = &g.reactor {
        change("reactor_id", &s.reactor_id, reactor);
        s.reactor_id = reactor.clone();
    }
    if let Some(phase) = &g.phase {
        change("phase", &s.phase, phase);
        s.phase = phase.clone();
        s.phase_confirmed = true;
    }
    let show = |t: Option<f64>, u: &str| t.map_or_else(String::new, |t| format!("{t} {u}"));
    for (name, given, time, unit) in [
        (
            "adsorption_time",
            &g.adsorption,
            &mut s.adsorption_time,
            &mut s.adsorption_time_unit,
        ),
        (
            "irradiation_time",
            &g.irradiation,
            &mut s.irradiation_time,
            &mut s.irradiation_time_unit,
        ),
    ] {
        if let Some((t, u)) = given {
            change(name, &show(*time, unit), &show(Some(*t), u));
            *time = Some(*t);
            *unit = u.clone();
        }
    }
}

#[cfg(test)]
#[path = "import_phase_tests.rs"]
mod tests;
