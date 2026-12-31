//! One `params` entry of `estimate/1`: the plan parameter a measure sets, with its value, unit, rule and evidence. `estimates.rs` walks `TARGETS` and
//! calls `proposal` for each instance; a band (peak width) and a points count (`min_points`) are made here from the median measure.

use super::{rounded, Found, Target, Via};
use crate::flow::value_text;
use crate::json::Value;
use crate::jsonb::{int, num, text, Obj};

/// The fewest points a peak is asked to have.
const MIN_POINTS: f64 = 3.0;

/// Half the points a peak of `fwhm` minutes has at an MS1 cycle of `cycle` minutes, whole, at least `MIN_POINTS`.
fn points_of(fwhm: f64, cycle: f64) -> f64 {
    libm::floor(fwhm / cycle / 2.0).max(MIN_POINTS)
}

/// The proposed value, its unit and how it was made, from the median `med` of the measure over `n` files and the median `cycle` (minutes).
fn shaped(t: &Target, f: &Found, cycle: f64) -> (Value, &'static str, String) {
    let (m, med, sorted, _) = f;
    let n = sorted.len();
    match t.via {
        // a band is in seconds (the measure is in minutes)
        Via::Band => {
            let s = rounded(*med * 60.0);
            let v = Value::Arr(vec![num(rounded(0.5 * s)), num(rounded(2.0 * s))]);
            let how = format!("from half to twice the median FWHM, in seconds, of the {n} file(s)");
            (v, "s", how)
        }
        Via::Points => {
            let how = format!(
                "half the points of a peak (median FWHM over median MS1 cycle, {} min), at least {MIN_POINTS}, of the {n} file(s)",
                rounded(cycle)
            );
            (num(points_of(*med, cycle)), "points", how)
        }
        Via::Same => (
            num(rounded(*med)),
            m.unit,
            format!("median over the {n} file(s)"),
        ),
    }
}

/// An end of the evidence in the unit of the value (points: the extreme FWHM at the median cycle).
fn end(t: &Target, x: f64, cycle: f64) -> f64 {
    match t.via {
        Via::Band => rounded(x * 60.0),
        Via::Points => points_of(x, cycle),
        Via::Same => x,
    }
}

/// One `params` entry: the plan parameter `id.param` the measure sets, with its evidence. `cycle` is the `cycle` measure (for `Via::Points`).
pub(super) fn proposal(
    t: &Target,
    f: &Found,
    cycle: Option<&Found>,
    id: &str,
    current: Option<(Value, &str)>,
    group: (f64, &str),
) -> Value {
    let (m, _, sorted, points) = f;
    let cyc = cycle.map_or(0.0, |c| c.1);
    let (value, unit, how) = shaped(t, f, cyc);
    // a pair is `A,B` on a `--set` line
    let word = match &value {
        Value::Arr(a) => a.iter().map(value_text).collect::<Vec<_>>().join(","),
        v => value_text(v),
    };
    let only = if t.algorithm.is_empty() {
        String::new()
    } else {
        format!(
            " {} only (needs {}.algorithm={})",
            t.algorithm, id, t.algorithm
        )
    };
    let rule = format!(
        "{how} of polarity {} and axis {} (the group most files share; the others are in left_out), to 4 significant figures;{only} the evidence is under values",
        value_text(&num(group.0)),
        group.1
    );
    Obj::new()
        .put("set", text(&format!("{id}.{}={word}", t.param)))
        .put("instance", text(id))
        .put("step", text(t.step))
        .put("param", text(t.param))
        .put("value", value)
        .put("unit", text(unit))
        .put(
            "current",
            current.as_ref().map_or(Value::Null, |c| c.0.clone()),
        )
        .put("current_from", current.map_or(Value::Null, |c| text(c.1)))
        .put("from", text(m.name))
        .put("rule", text(&rule))
        .i("files", sorted.len() as i64)
        .n("min", end(t, sorted[0], cyc))
        .n("max", end(t, sorted[sorted.len() - 1], cyc))
        .put(
            "points",
            if m.points.is_some() {
                int(*points)
            } else {
                Value::Null
            },
        )
        .done()
}
