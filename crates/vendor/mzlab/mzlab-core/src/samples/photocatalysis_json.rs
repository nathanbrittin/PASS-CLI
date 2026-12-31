//! A single analyte, explicitly classified observations and two independent clocks.
use super::{reports, Basis, Observation, Phase, Removal};
use crate::error::Result;
use crate::json::{parse, write_value, Out, Value};
use crate::samples::json::bad;
use std::collections::BTreeMap;

fn read(v: &Value) -> Result<Observation<'_>> {
    let text = |k: &str| {
        v.get(k)
            .and_then(Value::str)
            .filter(|s| !s.trim().is_empty())
            .ok_or_else(bad)
    };
    let number = |k: &str| match v.get(k) {
        None | Some(Value::Null) => Ok(None),
        Some(Value::Num(n)) if n.is_finite() && *n >= 0.0 => Ok(Some(*n)),
        _ => Err(bad()),
    };
    let flag = |k: &str| v.get(k).map_or(Ok(false), |x| x.bool().ok_or_else(bad));
    if v.get("phase_confirmed")
        .is_some_and(|f| f.bool() != Some(true))
    {
        return Err(bad());
    }
    let phase = match text("phase")? {
        "initial" => Phase::Initial,
        "adsorption" => Phase::Adsorption,
        "adsorbed" => Phase::Adsorbed,
        "light" => Phase::Light,
        "parallel_dark" => Phase::ParallelDark,
        "blank" => Phase::Blank,
        _ => return Err(bad()),
    };
    let basis = match v.get("basis") {
        Some(Value::Str(s)) if s == "relative_signal" => Basis::RelativeSignal,
        None => Basis::Concentration(text("unit")?),
        Some(Value::Str(s)) if s == "concentration" => Basis::Concentration(text("unit")?),
        _ => return Err(bad()),
    };
    Ok(Observation {
        id: text("id")?,
        reactor: text("reactor")?,
        phase,
        basis,
        adsorption_min: number("adsorption_min")?,
        irradiation_min: number("irradiation_min")?,
        measured: number("measured")?,
        reconstructed: flag("reconstructed")?,
        reinjection: flag("reinjection")?,
    })
}

fn ratio(out: &mut Out, value: Option<Removal<'_>>, amounts: &BTreeMap<&str, Option<f64>>) {
    let Some(r) = value else {
        out.raw("null");
        return;
    };
    out.raw(r#"{"baseline":"#)
        .str(r.baseline)
        .raw(r#","endpoint":"#)
        .str(r.endpoint)
        .raw(r#","denominator":"#)
        .opt(amounts[r.baseline])
        .raw(r#","percent":"#)
        .num(r.percent);
    match r.basis {
        Basis::RelativeSignal => out.raw(r#","basis":"relative_signal""#),
        Basis::Concentration(unit) => out.raw(r#","basis":"concentration","unit":"#).str(unit),
    };
    out.raw("}");
}

/// Only measured concentration series with a unique irradiation baseline
/// support a physical fit. Keep the exact contributing IDs in clock order.
fn write_fits(out: &mut Out, rows: &[Observation<'_>]) {
    let mut groups = BTreeMap::new();
    for &row in rows {
        groups.entry(row.reactor).or_insert_with(Vec::new).push(row);
    }
    out.raw(r#","irradiation_fits":["#);
    let mut first = true;
    for (reactor, group) in groups {
        let Some(points) = super::irradiation_series(&group, reactor) else {
            continue;
        };
        let times: Vec<_> = points.iter().map(|p| p.minutes).collect();
        // The series starts at zero. Two distinct positive times are
        // needed to leave a residual after fitting amplitude and rate.
        if times[1] == times[times.len() - 1] {
            continue;
        }
        let values: Vec<_> = points.iter().map(|p| p.concentration).collect();
        let decay = crate::kinetics::fit_decay(&times, &values, 120, 0);
        if !first {
            out.raw(",");
        }
        first = false;
        out.raw(r#"{"reactor":"#)
            .str(reactor)
            .raw(r#","baseline":"#)
            .str(points[0].id)
            .raw(r#","unit":"#)
            .str(points[0].unit)
            .raw(r#","time_unit":"min","ids":["#);
        for (i, point) in points.iter().enumerate() {
            if i > 0 {
                out.raw(",");
            }
            out.str(point.id);
        }
        out.raw(r#"],"decay":"#);
        write_value(out, &decay);
        out.raw("}");
    }
    out.raw("]");
}

/// Report removal for one analyte. Preserve the input order and source observations
/// so exported percentages can be traced to the original clocks and measurements.
pub fn report_json(input: &str) -> Result<String> {
    let doc = parse(input.as_bytes())?;
    let Some(Value::Arr(values)) = doc.get("observations") else {
        return Err(bad());
    };
    let rows = values.iter().map(read).collect::<Result<Vec<_>>>()?;
    let mut amounts = BTreeMap::new();
    for r in &rows {
        if amounts.insert(r.id, r.measured).is_some() {
            return Err(bad());
        }
    }
    let mut out = Out::default();
    out.raw(r#"{"schema":"photocatalysis/1","rows":["#);
    for (i, (v, r)) in values.iter().zip(reports(&rows)).enumerate() {
        if i != 0 {
            out.raw(",");
        }
        out.raw(r#"{"observation":"#);
        write_value(&mut out, v);
        out.raw(r#","apparent_adsorption":"#);
        ratio(&mut out, r.apparent_adsorption, &amounts);
        out.raw(r#","light_removal":"#);
        ratio(&mut out, r.light_removal, &amounts);
        out.raw(r#","total_removal":"#);
        ratio(&mut out, r.total_removal, &amounts);
        out.raw("}");
    }
    out.raw("]");
    match doc.get("fit_irradiation") {
        Some(Value::Bool(true)) => write_fits(&mut out, &rows),
        None | Some(Value::Bool(false)) => {}
        _ => return Err(bad()),
    }
    out.raw("}");
    Ok(out.0)
}
