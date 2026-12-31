//! What the clamp of each baseline end of `peakq_lrauto` did, and its result as the JSON that the page (mzlab-wasm) and `mzlab-cli peak auto-lr`
//! both print, the same bytes. A child module of `peakq_lrauto`, split off to keep that file under the size limit.

use super::{End, LrAuto, Split};
use crate::shape_gates::{checks_json, Check, ShapeGates};

/// What the clamp of a baseline end changed. The line runs only between the two ends of a peak, and an end is never below the floor of the trace
/// (`baseline::floor`: zero, or the lowest point of a trace that goes under it): a background under it is raised to it, and an end above the raw trace is lowered onto it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Clamp {
    /// The end is the engine's level as found.
    None,
    /// The level was above the raw trace and was lowered onto it.
    Trace,
    /// The level was below the floor and was raised to it.
    Zero,
}

/// A baseline level `v` at a point of raw value `y`: never below the `floor` of the trace, never above `y`.
pub(super) fn clamp(v: f64, y: f64, floor: f64) -> (f64, Clamp) {
    if v < floor {
        (floor, Clamp::Zero)
    } else if v > y {
        (y.max(floor), Clamp::Trace)
    } else {
        (v, Clamp::None)
    }
}

fn clamp_name(c: Clamp) -> &'static str {
    match c {
        Clamp::None => "none",
        Clamp::Trace => "trace",
        Clamp::Zero => "zero",
    }
}

fn end_name(e: End) -> &'static str {
    match e {
        End::Background => "background",
        End::Valley => "valley",
        End::Cap => "cap",
    }
}

/// Which quantity each key is (the same names `peak table` uses: its `area` is `area_signed`, its `area_pos` is `area`, its `sn_engine` is `sn`).
const DEFINITIONS: &str = "{\"area\":\"counts x s above the straight line b0-b1 of the window, the part under it left out (peak table: area_pos)\",\"below\":\"the part of the trace under that line\",\"area_signed\":\"area minus below (peak table: area)\",\"area_zero\":\"counts x s above zero\",\"sn\":\"height over the noise of the whole trace (params.noise; peak table: sn_engine, not its snr)\"}";

/// The result as the JSON the page (`lr_auto_integrate` of mzlab-wasm) and `mzlab-cli peak auto-lr` both print, the same bytes: the parameters used
/// (`half_auto` true when the half window was chosen here, `baseline` always "engine": this route never reads the page's baseline setting) and every
/// peak (`state` the value-state word: every peak listed was found and checked, so `detected`; the whole trace has its own `state`, `na` under 7 points,
/// `absent` with no peak; times in min, baseline in counts with what its clamp did, areas in counts x min, never negative, `below` the part cut off under the line).
pub fn lr_auto_json(rt: &[f64], r: &LrAuto) -> String {
    lr_auto_json_gated(rt, r, None)
}

/// `lr_auto_json` with the shape gates (`shape_gates`) and the checks of each peak (`ShapeGates::lr_checks`): while a gate is on, `params` names the
/// three limits, every peak carries `shape_checks` and a peak that misses one is `forced` (its numbers kept); the trace is `forced` when every peak
/// is. With the gates off (or `None`) the bytes are those of `lr_auto_json`.
pub fn lr_auto_json_gated(
    rt: &[f64],
    r: &LrAuto,
    gated: Option<(&ShapeGates, &[Vec<Check>])>,
) -> String {
    let p = &r.params;
    let gated = gated.filter(|(g, cs)| g.on() && cs.len() == r.peaks.len());
    let gates = gated.map_or(String::new(), |(g, _)| g.params_json());
    let head = format!(
        "{{\"params\":{{\"half\":{},\"half_auto\":{},\"valley\":{},\"sn\":{},\"min_pts\":{},\"despike\":{},\"split\":\"{}\",\"baseline\":\"engine\",\"noise\":{}{gates}}}",
        r.half, r.half_auto, p.valley, p.snr, p.min_pts, p.despike, if p.split == Split::Drop { "drop" } else { "valley" }, r.noise
    );
    let mut forced = 0;
    let rows: Vec<String> = r
        .peaks
        .iter()
        .enumerate()
        .map(|(i, k)| {
            let cs = gated.map(|(_, cs)| &cs[i]);
            let miss = cs.is_some_and(|cs| cs.iter().any(|c| !c.pass));
            forced += usize::from(miss);
            let state = if miss { crate::value_word::FORCED } else { crate::value_word::DETECTED };
            let checks = cs.map_or(String::new(), |cs| format!(",\"shape_checks\":{}", checks_json(cs)));
            format!(
                "{{\"lo\":{},\"hi\":{},\"t0\":{},\"t1\":{},\"rt\":{},\"b0\":{},\"b1\":{},\"area\":{},\"below\":{},\"area_zero\":{},\"height\":{},\"sn\":{},\"state\":\"{}\",\"end0\":\"{}\",\"end1\":\"{}\",\"clamp0\":\"{}\",\"clamp1\":\"{}\",\"area_signed\":{}{checks}}}",
                k.lo, k.hi, rt[k.lo], rt[k.hi], rt[k.apex], k.base_lo, k.base_hi, k.area, k.below, k.area_zero, k.height, k.sn, state, end_name(k.end_lo), end_name(k.end_hi),
                clamp_name(k.clamp_lo), clamp_name(k.clamp_hi), k.area - k.below
            )
        })
        .collect();
    let trace = if forced > 0 && forced == r.peaks.len() {
        crate::value_word::FORCED
    } else {
        crate::value_word::trace_state(rt.len(), r.peaks.len())
    };
    format!(
        "{head},\"state\":\"{trace}\",\"peaks\":[{}],\"definitions\":{DEFINITIONS}}}",
        rows.join(",")
    )
}
