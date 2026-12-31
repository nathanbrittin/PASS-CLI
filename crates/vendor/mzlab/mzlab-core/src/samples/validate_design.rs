//! The design checks of `validate` that read more than the roles and times: a file that switches polarity (`mixedPolarity`), and the dilution
//! and the injected volume typed as free columns (`dilutionInvalid`, `volumeInvalid`, `dilutionMixed`, `volumeMixed`). Stable codes; the pages
//! put the words. A value that is absent stays absent: nothing is assumed.

use super::csv::num;
use super::validate::Scope;
use super::{Cell, Sample, Warning};

/// The free columns that hold one design quantity (compared without regard to case).
const DILUTION: [&str; 3] = ["dilution", "dilution_factor", "dilution factor"];
const VOLUME: [&str; 4] = [
    "volume",
    "injection_volume",
    "injection volume",
    "volume_ul",
];

/// What a file says of a quantity: `None` when it has no such column, `Some(None)` when the value is not a finite positive number.
fn quantity(c: &Sample, names: &[&str]) -> Option<(String, Option<f64>)> {
    let (name, cell) = c
        .extra
        .iter()
        .find(|(k, _)| names.iter().any(|n| k.trim().eq_ignore_ascii_case(n)))?;
    let value = match cell {
        Cell::Number(x) => Some(*x),
        Cell::Text(t) if t.trim().is_empty() => return None,
        Cell::Text(t) => num(t),
    };
    Some((name.clone(), value.filter(|x| x.is_finite() && *x > 0.0)))
}

fn finding(
    code: &'static str,
    severity: &'static str,
    file: Option<usize>,
    series: &str,
    column: &str,
) -> Warning {
    Warning {
        code,
        severity,
        file,
        series: series.to_string(),
        column: column.to_string(),
        experiment: String::new(),
        reactor: String::new(),
    }
}

/// `mixedPolarity` (warning) for a file whose scans have both polarities; `dilutionInvalid` and `volumeInvalid` (error) for a value that is
/// no positive number.
pub(super) fn file_checks(out: &mut Vec<Warning>, i: usize, c: &Sample) {
    if c.file_data.as_ref().is_some_and(|d| d.polarity_mixed) {
        out.push(finding("mixedPolarity", "warning", Some(i), &c.series, ""));
    }
    for (code, names) in [
        ("dilutionInvalid", &DILUTION[..]),
        ("volumeInvalid", &VOLUME[..]),
    ] {
        if let Some((column, None)) = quantity(c, names) {
            out.push(finding(code, "error", Some(i), &c.series, &column));
        }
    }
}

/// `dilutionMixed` and `volumeMixed` (warning): some files of the group have the quantity and others do not, so their areas are not on one
/// footing. Only the samples and the time zeros count; a blank or a standard has its own preparation.
pub(super) fn group_checks(out: &mut Vec<Warning>, cs: &[Sample], g: &Scope, alone: bool) {
    let files: Vec<&Sample> = cs
        .iter()
        .filter(|c| g.takes(c, alone) && matches!(c.role(), "sample" | "t0"))
        .collect();
    for (code, names) in [
        ("dilutionMixed", &DILUTION[..]),
        ("volumeMixed", &VOLUME[..]),
    ] {
        let given = files
            .iter()
            .filter(|c| quantity(c, names).is_some())
            .count();
        if given > 0 && given < files.len() {
            let mut w = finding(code, "warning", None, &g.series, "");
            w.experiment = g.experiment.clone();
            w.reactor = g.reactor.clone();
            out.push(w);
        }
    }
}
