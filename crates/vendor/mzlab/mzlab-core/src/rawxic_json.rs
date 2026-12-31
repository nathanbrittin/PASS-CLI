//! One row of `raw xic` as JSON (`rawxic`): the mass, its windows, the verdict with its rule and every number behind it.

use crate::ionscale::Factor;
use crate::json::{round, Out};
use crate::mzcal::Offset;
use crate::rawxic::{z_of, Ask, Judged, SMOOTH_HALF, SN_ESTIMATOR, VALLEY_PCT};

fn opt3(o: &mut Out, v: Option<f64>) {
    o.opt(v.map(|x| round(x, 3)));
}

/// The upper limit says how much could hide under a verdict of nothing.
fn upper_limit(
    o: &mut Out,
    j: &Judged,
    c: Option<&crate::rawxic_judge::Counts>,
    q: Option<f64>,
    dt_s: f64,
) {
    let ul = c.filter(|_| j.verdict == "nothing").map(|c| c.ul);
    o.raw(",\"ul_alpha\":");
    o.opt(c.filter(|_| ul.is_some()).map(|c| c.alpha));
    o.raw(",\"ul_counts\":");
    opt3(o, ul);
    o.raw(",\"ul_area\":");
    let area = ul.zip(q).zip(c);
    let area = area.map(|((u, q), c)| u * q * dt_s / c.exposure);
    o.opt(area.map(|v| crate::smallint::rounded_or(v, 3)));
}

/// The window a question with no `da` took from a high-resolution analyzer (`tolerance`, as `raw ms2`); nothing in any other case.
pub(crate) fn window_json(o: &mut Out, ask: &Ask) {
    if let Some(a) = &ask.analyzer {
        o.raw(",\"tolerance\":{\"value\":")
            .num(crate::rawms2::TOL_PPM)
            .raw(",\"unit\":\"ppm\",\"source\":\"analyzer\",\"analyzer\":")
            .str(a)
            .raw("}");
    }
}

/// One row (JSON): the mass, its windows, the verdict with its rule and every number behind it.
pub(crate) fn row_json(
    mz: f64,
    da: f64,
    rt: (f64, f64),
    j: &Judged,
    // the scan time (s) and the ion quantum
    (dt_s, q): (f64, Option<f64>),
    offset: bool,
    gates: &crate::shape_gates::ShapeGates,
) -> String {
    let mut o = Out::default();
    o.raw("{\"mz\":")
        .num(mz)
        .raw(",\"window\":")
        .rounded(&[mz - da, mz + da], 4);
    o.raw(",\"rt_window\":").floats(&[rt.0, rt.1]);
    o.raw(",\"verdict\":")
        .str(j.verdict)
        .raw(",\"state\":")
        .str(crate::value_word::verdict_state(j.verdict))
        .raw(",\"rule\":")
        .str(&j.rule);
    let h = j.hit.as_ref();
    for (k, v) in [
        ("apex_rt", h.map(|h| h.rt)),
        ("height", h.map(|h| h.height)),
        ("area", h.map(|h| h.area)),
        ("sn", h.map(|h| h.sn)),
    ] {
        o.raw(",\"").raw(k).raw("\":").opt(v);
    }
    o.raw(",\"sn_estimator\":").str(SN_ESTIMATOR);
    let c = j.counts.as_ref();
    o.raw(",\"sn_floor\":");
    opt3(&mut o, c.and_then(|c| c.sn_floor));
    for (k, v) in [
        ("start_rt", h.map(|h| h.start_rt)),
        ("end_rt", h.map(|h| h.end_rt)),
    ] {
        o.raw(",\"").raw(k).raw("\":").opt(v);
    }
    o.raw(",\"points\":")
        .opt(h.map(|h| h.points as f64))
        .raw(",\"shape\":")
        .opt(h.map(|h| h.shape));
    for (k, v) in [
        ("counts_gross", c.map(|c| c.gross)),
        ("counts_net", c.map(|c| c.net)),
        ("counts_sigma", c.map(|c| c.sigma)),
        ("l_c", c.map(|c| c.l_c)),
        ("l_d", c.map(|c| c.l_d)),
        ("z_counts", c.map(|c| c.z)),
        ("background_per_scan", c.map(|c| c.background)),
    ] {
        o.raw(",\"").raw(k).raw("\":");
        opt3(&mut o, v);
    }
    upper_limit(&mut o, j, c, q, dt_s);
    if let Some(h) = h.filter(|_| gates.on()) {
        o.raw(",\"shape_checks\":")
            .raw(&crate::shape_gates::checks_json(&gates.checks(h)));
    }
    o.raw(",\"flags\":[");
    let mut flags: Vec<&str> = j.flags.clone();
    if offset {
        flags.push("offset_applied");
    }
    for (i, f) in flags.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" }).str(f);
    }
    o.raw("]}");
    o.0
}

/// The members of one sample: the level and its scans, the ion quantum, the m/z offset with its evidence and the thresholds in force.
pub(crate) fn members_json(
    ask: &Ask,
    n: usize,
    dt_s: f64,
    // `ion_quantum` (`ionfill::Counting`)
    quantum: &str,
    off: Option<&Offset>,
    // opt-in (`ions=1`): the factor (None: no method time and no quantum), the scan type and whether the caller named it
    scale: Option<(Option<&Factor>, crate::ionscale::ScanKind, bool)>,
    // the FAIMS voltages each point adds up (`idxcycle::voltages`), empty when it adds none
    voltages: &str,
) -> String {
    let mut o = Out::default();
    o.raw("\"ms_level\":")
        .int(i64::from(ask.level))
        .raw(",\"n_scans\":")
        .int(n as i64)
        .raw(voltages);
    o.raw(",\"scan_time_s\":").num(round(dt_s, 4));
    o.raw(",\"ion_quantum\":").raw(quantum);
    o.raw(",\"mz_offset\":");
    match (&ask.offset, off) {
        (Some(s), Some(of)) => o
            .raw("{\"spec\":")
            .str(&s.to_string())
            .raw(",\"da\":")
            .num(of.da)
            .raw(",\"evidence\":")
            .raw(&of.evidence_json())
            .raw("}"),
        _ => o.raw("null"),
    };
    window_json(&mut o, ask);
    let t = &ask.t;
    o.raw(",\"thresholds\":{\"min_sn\":")
        .num(t.min_sn)
        .raw(",\"min_points\":")
        .int(t.min_points as i64);
    o.raw(",\"alpha\":")
        .num(t.alpha)
        .raw(",\"z_alpha\":")
        .num(round(z_of(t.alpha), 4));
    o.raw(",\"side_min\":")
        .num(t.side_min)
        .raw(",\"gap_min\":")
        .num(t.gap_min);
    o.raw(&t.gates.params_json());
    o.raw(",\"smooth_half\":")
        .int(SMOOTH_HALF as i64)
        .raw(",\"valley_pct\":")
        .num(VALLEY_PCT)
        .raw("}");
    if let Some((f, kind, named)) = scale {
        o.raw(",\"ion_scale\":");
        match f {
            Some(f) => o.raw(&f.json()),
            None => o.raw("null"),
        };
        o.raw(",\"ion_scale_choice\":")
            .raw(&crate::ionscale::choice_json(
                f,
                kind,
                if named {
                    "scan_type given"
                } else {
                    "the scans of the level"
                },
                "the ions_* keys are absent",
            ));
    }
    o.0
}

/// The ion-scale keys appended to a row (`ions=1`): the counts of the same judge at q = 1 / (ions per cps), both scales side by side.
pub(crate) fn ions_row_json(j: &Judged, seconds: f64) -> String {
    let mut o = Out::default();
    let c = j.counts.as_ref();
    for (k, v) in [
        ("ions_gross", c.map(|c| c.gross)),
        ("ions_net", c.map(|c| c.net)),
        ("ions_sigma", c.map(|c| c.sigma)),
        ("ions_background_per_scan", c.map(|c| c.background)),
        ("ions_l_c", c.map(|c| c.l_c)),
        ("ions_l_d", c.map(|c| c.l_d)),
        ("ions_z", c.map(|c| c.z)),
        ("sn_ions", c.and_then(|c| c.sn_floor)),
        ("cps_net", c.map(|c| c.net / seconds / c.exposure)),
        ("cps_l_d", c.map(|c| c.l_d / seconds / c.exposure)),
    ] {
        o.raw(",\"").raw(k).raw("\":");
        opt3(&mut o, v);
    }
    o.raw(",\"verdict_ions\":").str(j.verdict);
    o.raw("}");
    o.0
}
