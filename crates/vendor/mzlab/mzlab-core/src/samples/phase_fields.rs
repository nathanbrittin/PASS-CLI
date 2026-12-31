//! Original phase clocks are independent of the legacy sampling time.
use super::json::{bad, number, opt_text};
use super::{Sample, TIME_UNITS};
use crate::error::Result;
use crate::json::{Out, Value};

fn clock(v: &Value, key: &str, unit: &str) -> Result<(Option<f64>, String)> {
    let time = number(v, key)?;
    let label = opt_text(v, unit, &[])?.unwrap_or_default();
    if time.is_some_and(|t| t < 0.)
        || ((time.is_some() || !label.is_empty()) && !TIME_UNITS.contains(&label.as_str()))
    {
        return Err(bad());
    }
    Ok((time, label))
}

pub(super) fn read(v: &Value, c: &mut Sample) -> Result<()> {
    if let Some(alias) = opt_text(v, "reactor", &[])? {
        if !c.reactor_id.is_empty() && c.reactor_id != alias {
            return Err(bad());
        }
        c.reactor_id = alias;
    }
    c.phase = opt_text(
        v,
        "phase",
        &[
            "",
            "initial",
            "adsorption",
            "adsorbed",
            "light",
            "parallel_dark",
            "blank",
        ],
    )?
    .unwrap_or_default();
    c.phase_confirmed = match v.get("phase_confirmed") {
        None => false,
        Some(value) => value.bool().ok_or_else(bad)?,
    };
    if c.phase_confirmed && c.phase.is_empty() {
        return Err(bad());
    }
    (c.adsorption_time, c.adsorption_time_unit) =
        clock(v, "adsorption_time", "adsorption_time_unit")?;
    (c.irradiation_time, c.irradiation_time_unit) =
        clock(v, "irradiation_time", "irradiation_time_unit")?;
    Ok(())
}

pub(super) fn write_clock(j: &mut Out, key: &str, unit: &str, time: Option<f64>, label: &str) {
    if time.is_some() || !label.is_empty() {
        j.raw(",").str(key).raw(":").opt(time);
        j.raw(",").str(unit).raw(":").str(label);
    }
}
