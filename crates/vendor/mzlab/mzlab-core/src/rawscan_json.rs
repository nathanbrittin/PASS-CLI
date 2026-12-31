//! The JSON of `raw scan` (`rawscan`): the members of one sample (level, bin, ion quantum, offset, thresholds) and its `summary` object. Every key is
//! always present (a value that does not apply is null), so a reader never meets a missing key.

use crate::ionfill::Counting;
use crate::json::{round, Out};
use crate::mzcal::Offset;
use crate::rawscan::Ask;
use crate::rawxic::z_of;

pub(crate) fn summary_json(n: [usize; 3], tic: [Option<f64>; 2], bins: [usize; 3]) -> String {
    let mut o = Out::default();
    o.raw("{\"n_scans\":")
        .int(n[0] as i64)
        .raw(",\"n_side_scans\":")
        .int((n[1] + n[2]) as i64);
    o.raw(",\"n_left_scans\":")
        .int(n[1] as i64)
        .raw(",\"n_right_scans\":")
        .int(n[2] as i64);
    o.raw(",\"tic_mean\":")
        .opt(tic[0])
        .raw(",\"tic_side\":")
        .opt(tic[1]);
    o.raw(",\"n_bins\":")
        .int(bins[0] as i64)
        .raw(",\"bins_with_peak\":")
        .int(bins[1] as i64)
        .raw(",\"bins_with_trace\":")
        .int(bins[2] as i64)
        .raw("}");
    o.0
}

/// The members of one sample: the level and its scans, the ion quantum, the m/z offset with its evidence and the thresholds in force.
pub(crate) fn members_json(
    ask: &Ask,
    level: u8,
    n: usize,
    counting: &Counting,
    off: Option<&Offset>,
) -> String {
    let mut o = Out::default();
    o.raw("\"ms_level\":")
        .int(i64::from(level))
        .raw(",\"n_level_scans\":")
        .int(n as i64);
    o.raw(",\"channel\":");
    match &ask.channel {
        Some(c) => o.str(c),
        None => o.raw("null"),
    };
    o.raw(",\"bin\":").str(ask.bin.name());
    o.raw(",\"mz_range\":");
    match ask.range {
        Some((lo, hi)) => o.floats(&[lo, hi]),
        None => o.raw("null"),
    };
    o.raw(",\"ion_quantum\":")
        .raw(&counting.json)
        .raw(",\"counts\":")
        .raw(if counting.q.is_some() {
            "true"
        } else {
            "false"
        });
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
    let t = &ask.t;
    o.raw(",\"thresholds\":{\"min_z\":")
        .num(t.min_z)
        .raw(",\"min_net\":")
        .num(t.min_net)
        .raw(",\"alpha\":")
        .num(t.alpha)
        .raw(",\"z_alpha\":")
        .num(round(z_of(t.alpha), 4));
    o.raw(",\"side_min\":")
        .num(t.side_min)
        .raw(",\"gap_min\":")
        .num(t.gap_min)
        .raw(",\"top\":")
        .int(ask.top as i64)
        .raw("}");
    o.0
}
