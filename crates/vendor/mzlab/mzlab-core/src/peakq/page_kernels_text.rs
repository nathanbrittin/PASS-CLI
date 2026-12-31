//! The peak measures of `page_kernels` that answer a JSON text (the bytes of a `mzlab-cli peak` command): the area against zero or a line, where a dragged
//! end of the window goes, every low-resolution peak, the noise with a floor of one ion, one click (APP-ENGINE-WASM-GAP). The site calls them through the
//! exports of `mzlab-wasm` (`peak_area.rs`), the app through `rpc` op `peaks`.

use crate::area_unit::{lr_auto_json_gated_in, AreaUnit};
use crate::baseline::{peak_area_json, Baseline};
use crate::blank_ratio::{blank_ratio_json, Named};
use crate::intwin::move_end_json;
use crate::ionstat::{FloorAsk, FloorParams};
use crate::ionstat_ions::{floor_json_ions, measure_ions, IonsAsk};
use crate::manint::edges_json;
use crate::peakq_click::{lr_click as click, ClickGuard};
use crate::peakq_lr::LrParams;
use crate::peakq_lrauto::{lr_auto_integrate as lr_auto, LrAutoParams};
use crate::shape_gates::ShapeGates;

/// The area of the Data view between the times `a` and `b` against zero (`mode` 1), the line `line` = `[t0, y0, t1, y1]` (`mode` 2) or the line between
/// the edges of the window (`mode` 3, `manint::edges_json`): the JSON of `baseline::peak_area_json`, the bytes `mzlab-cli peak area` prints; empty for
/// any other mode or an empty trace.
pub fn peak_area(rt: &[f64], y: &[f64], a: f64, b: f64, mode: u32, line: &[f64]) -> String {
    let base = match (mode, line) {
        (3, _) => return edges_json(rt, y, a, b).unwrap_or_default(),
        (1, _) => Baseline::Zero,
        (2, &[t0, y0, t1, y1]) => Baseline::Line { t0, y0, t1, y1 },
        _ => return String::new(),
    };
    peak_area_json(rt, y, a, b, base).unwrap_or_default()
}

/// The sample against procedural blanks (`blank_ratio::blank_ratio_json`, the bytes of `mzlab-cli peak area --blank`): the sample is `rt`/`y`, the blanks
/// are laid end to end in `brt`/`by`, `lens` = the number of points of each, `names` = the names joined by the unit separator U+001F, the sample's first. `ask` = `[a, b, 1]` (zero),
/// `[a, b, 2, t0, y0, t1, y1]` (a line), `[a, b, 3]` (each trace between its own edges) or `[a, b, 3, t0, y0, t1, y1]` (the same, the sample from that line). Empty for another mode, a bad bound or a `lens` that does not add up.
pub fn blank_ratio(
    rt: &[f64],
    y: &[f64],
    ask: &[f64],
    brt: &[f64],
    by: &[f64],
    lens: &[f64],
    names: &str,
) -> String {
    let (a, b, base, own) = match *ask {
        [a, b, 1.0] => (a, b, Baseline::Zero, None),
        [a, b, 2.0, t0, y0, t1, y1] => (a, b, Baseline::Line { t0, y0, t1, y1 }, None),
        [a, b, 3.0] => (a, b, Baseline::Edges, None),
        [a, b, 3.0, t0, y0, t1, y1] => {
            let line = Baseline::Line { t0, y0, t1, y1 };
            (a, b, Baseline::Edges, Some(line))
        }
        _ => return String::new(),
    };
    let names: Vec<&str> = names.split('\u{1f}').collect();
    let ok = |v: &f64| v.is_finite() && *v >= 0.0 && v.fract() == 0.0;
    let total: f64 = lens.iter().sum();
    if names.len() != lens.len() + 1
        || !lens.iter().all(ok)
        || total != brt.len() as f64
        || brt.len() != by.len()
    {
        return String::new();
    }
    let mut at = 0;
    let blanks: Vec<Named> = lens
        .iter()
        .zip(&names[1..])
        .map(|(n, name)| {
            let (from, to) = (at, at + *n as usize);
            at = to;
            Named {
                name,
                rt: &brt[from..to],
                y: &by[from..to],
            }
        })
        .collect();
    let sample = Named {
        name: names[0],
        rt,
        y,
    };
    blank_ratio_json(&sample, &blanks, a, b, base, own).unwrap_or_default()
}

/// The point one end of the window goes to (`intwin::move_end_json`): `cur` that end, `other` the other one, `at` the pointer (NaN: move `step`
/// points, the keyboard), `lo`/`hi` the borders of the neighbouring integrations (NaN: none). Empty when no point is free.
pub fn window_end(
    rt: &[f64],
    cur: f64,
    other: f64,
    at: f64,
    step: i32,
    lo: f64,
    hi: f64,
) -> String {
    let opt = |v: f64| (!v.is_nan()).then_some(v);
    move_end_json(rt, cur, other, opt(at), step as i64, opt(lo), opt(hi)).unwrap_or_default()
}

/// Every peak of a low-resolution trace with its apex between `x0` and `x1` (min): the JSON of `peakq_lrauto::lr_auto_json`, the bytes
/// `mzlab-cli peak auto-lr` prints; `params` = the numbers of the dialog (`LrAutoParams::from_slice`), [6] the area unit, then the shape gates
/// [7] `min_half`, [8] `max_fwhm`, [9] `max_asym` (missing or NaN = off); "E" + `{"error_key","params"}` for a gate out of range (`err.peak.shapeGate`).
pub fn lr_auto_integrate(rt: &[f64], y: &[f64], x0: f64, x1: f64, params: &[f64]) -> String {
    let n = rt.len().min(y.len());
    let mut gates = ShapeGates::default();
    for (i, k) in ["min_half", "max_fwhm", "max_asym"].into_iter().enumerate() {
        match params.get(7 + i).filter(|v| !v.is_nan()) {
            Some(v) if gates.set(k, &v.to_string()) != Some(true) => {
                let e = crate::error::Error::new("err.peak.shapeGate")
                    .with("name", k)
                    .with("value", v);
                return format!("E{}", e.to_json());
            }
            _ => {}
        }
    }
    let (rt, y) = (&rt[..n], &y[..n]);
    let r = lr_auto(rt, y, x0, x1, LrAutoParams::from_slice(params));
    let checks = gates.lr_checks(rt, y, &r);
    let unit = AreaUnit::from_number(params.get(6).copied());
    lr_auto_json_gated_in(rt, &r, unit, Some((&gates, &checks)))
}

/// The noise of the trace with a floor of one ion and the S/N of a peak (`ionstat::floor_json`, the bytes `mzlab-cli peak noise` prints):
/// `ask` = [from, to, peak start, peak end] (min, NaN = not given), `params` = [one_ion (NaN or < 0 auto, 0 off, cps), sd_weight, min_sn] and, for
/// the opt-in ion scale, [ions (> 0 on), scan type (1 ems, 2 epi, 3 q1, 4 sim, 5 other), fill_ms, dwell_ms, scan_s, step_da, mass_lo, mass_hi]
/// (`IonsAsk::from_slice`; a shorter slice is the cps scale alone); "E" + `{"key"}` when no background point is left.
pub fn noise_floor(rt: &[f64], y: &[f64], ask: &[f64], params: &[f64]) -> String {
    let n = rt.len().min(y.len());
    match measure_ions(
        &rt[..n],
        &y[..n],
        FloorAsk::from_slice(ask),
        FloorParams::from_slice(params),
        IonsAsk::from_slice(params),
    ) {
        Ok((r, ions)) => floor_json_ions(&r, ions.as_ref()),
        Err(key) => format!("E{{\"key\":\"{key}\"}}"),
    }
}

/// The click at `at` (min) on a low-resolution trace: the JSON of `peakq_click::Click::to_json`, the bytes `mzlab-cli peak edges --set click=1`
/// prints. `params` = the 5 numbers of the page dialog (`LrParams::from_dialog`), `guard` = [min_points, min_sn, reach, force 0|1]; empty when
/// either slice is short.
pub fn lr_click(
    rt: &[f64],
    y: &[f64],
    at: f64,
    mrm: bool,
    params: &[f64],
    guard: &[f64],
) -> String {
    let (Some(pk), Some(g)) = (LrParams::from_dialog(params), ClickGuard::from_slice(guard)) else {
        return String::new();
    };
    let n = rt.len().min(y.len());
    click(&rt[..n], &y[..n], at, mrm, &pk, &g).to_json()
}

/// The click on the stretch [x0, x1] (min) of a high-resolution trace: the JSON of `peakq_auto_click::HrClick::to_json`, the bytes
/// `mzlab-cli peak auto --set click=1` prints. `params` = [hr_smooth, hr_sn] of the page dialog (`AutoParams::from_dialog`), `guard` = the four
/// numbers of `lr_click` (reach unused); empty when either slice is short.
pub fn hr_click(rt: &[f64], y: &[f64], x0: f64, x1: f64, params: &[f64], guard: &[f64]) -> String {
    let (Some(&[smooth, snr]), Some(g)) = (params.get(..2), ClickGuard::from_slice(guard)) else {
        return String::new();
    };
    let p = crate::peakq_auto::AutoParams::from_dialog(smooth.max(0.0) as usize, snr);
    crate::peakq_auto_click::hr_click(rt, y, x0, x1, p, &g).to_json()
}

/// The chromatographic candidates of a small XIC (`candidates::candidates`, the bytes `mzlab-cli peak candidates` prints): `params` =
/// [min_sn, min_points, max_gap] (NaN or missing = default), the JSON `trace-candidates/1`.
pub fn trace_candidates(rt: &[f64], y: &[f64], params: &[f64]) -> String {
    let n = rt.len().min(y.len());
    let c = super::candidates::candidates(
        &rt[..n],
        &y[..n],
        super::candidates::CandParams::from_slice(params),
    );
    c.to_json(&rt[..n])
}
