//! The JSON of `compose` (`composition/1`).

use super::score::Res;
use super::{Opts, RULES};
use crate::isoscore::{Frag, IsoScore};
use crate::json::{round, Out};

/// The start of the document, up to the number of candidates.
pub(super) fn head(out: &mut Out, mz: f64, z: i32, o: &Opts, n_candidates: usize) {
    out.raw("{\"schema\":\"composition/1\",\"mz\":")
        .num(mz)
        .raw(",\"charge\":")
        .int(z as i64)
        .raw(",\"tol\":")
        .num(o.tol)
        .raw(",\"unit\":")
        .str(o.unit)
        .raw(",\"ion\":")
        .str(o.ion);
    out.raw(",\"n_candidates\":").int(n_candidates as i64);
}

pub(super) fn result(out: &mut Out, r: &Res, scored: bool) {
    out.raw("{\"formula\":")
        .str(&r.formula)
        .raw(",\"neutral\":");
    match &r.neutral {
        Some(n) => out.str(n),
        None => out.raw("null"),
    };
    out.raw(",\"mz_calc\":")
        .num(r.mz_calc)
        .raw(",\"delta_mda\":")
        .num(r.delta_mda)
        .raw(",\"delta_ppm\":")
        .num(r.delta_ppm);
    out.raw(",\"rdb\":").num(r.rdb).raw(",\"rules_failed\":[");
    for (j, b) in r.bad.iter().enumerate() {
        out.raw(if j > 0 { "," } else { "" }).str(b);
    }
    out.raw("],\"rules_ok\":")
        .int((RULES.len() - r.bad.len()) as i64);
    out.raw(",\"iso\":{\"m1\":")
        .num(round(r.t1, 4))
        .raw(",\"m2\":")
        .num(round(r.t2, 4));
    if let Some((e1, e2, ok)) = r.errs {
        out.raw(",\"err1\":")
            .opt(e1)
            .raw(",\"err2\":")
            .opt(e2)
            .raw(",\"ok\":")
            .raw(if ok { "true" } else { "false" });
    }
    if let Some(s) = &r.iso {
        isotopes(out, s);
    }
    out.raw("}");
    if scored {
        out.raw(",\"score\":{\"mass\":")
            .num(r.mass_t)
            .raw(",\"iso\":")
            .opt(r.iso_t)
            .raw(",\"frag\":")
            .opt(r.frag_t)
            .raw(",\"total\":")
            .num(r.total)
            .raw("}");
    }
    if let Some(f) = &r.frag {
        fragments(out, f);
    }
    out.raw("}");
}

/// The isotope fit: every theoretical peak with the observed one it takes, then the observed peaks nothing explains.
fn isotopes(out: &mut Out, s: &IsoScore) {
    out.raw(",\"score\":")
        .num(round(s.score, 4))
        .raw(",\"peaks\":[");
    for (j, p) in s.peaks.iter().enumerate() {
        out.raw(if j > 0 { "," } else { "" })
            .raw("{\"mz\":")
            .num(p.mz)
            .raw(",\"rel\":")
            .num(p.rel)
            .raw(",\"obs_mz\":")
            .opt(p.obs_mz)
            .raw(",\"obs_rel\":")
            .opt(p.obs_rel);
        out.raw(",\"d_ppm\":")
            .opt(p.d_ppm)
            .raw(",\"t_mass\":")
            .num(p.t_mass)
            .raw(",\"t_int\":")
            .num(p.t_int)
            .raw(",\"t\":")
            .num(p.t)
            .raw(",\"w\":")
            .num(p.w)
            .raw("}");
    }
    out.raw("],\"extra\":[");
    for (j, e) in s.extra.iter().enumerate() {
        out.raw(if j > 0 { "," } else { "" })
            .raw("{\"mz\":")
            .num(e.mz)
            .raw(",\"rel\":")
            .num(e.rel)
            .raw(",\"w\":")
            .num(e.w)
            .raw("}");
    }
    out.raw("],\"n_missing\":")
        .int(s.n_missing as i64)
        .raw(",\"n_extra\":")
        .int(s.extra.len() as i64);
}

fn fragments(out: &mut Out, f: &Frag) {
    out.raw(",\"frag\":{\"explained\":")
        .opt(f.explained)
        .raw(",\"n_explained\":");
    match f.n_explained {
        Some(n) => out.int(n as i64),
        None => out.raw("null"),
    };
    out.raw(",\"n_peaks\":");
    match f.n_peaks {
        Some(n) => out.int(n as i64),
        None => out.raw("null"),
    };
    out.raw("}");
}
