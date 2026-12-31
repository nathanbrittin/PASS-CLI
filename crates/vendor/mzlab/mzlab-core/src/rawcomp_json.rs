//! The JSON of `raw companions` (`rawcomp`): the members of one sample (level, ion quantum, offset, thresholds, the relations in force) and its `result`;
//! `across_json` writes the cross-file table of the CLI. Every key is always present (null when it does not apply), except
//! `relations.ionization`, written for an EI file only.

use crate::json::{round, Out};
use crate::massdiff::{Ions, Rel};
use crate::rawcomp::Ask;
use crate::rawcomp_found::{Across, Found, Row};

pub(crate) fn members_json(
    ask: &Ask,
    n: usize,
    counting: &crate::ionfill::Counting,
    off: Option<&crate::mzcal::Offset>,
    ions: Ions,
    rels: &[(Rel, &'static str)],
) -> String {
    let mut o = Out::default();
    o.raw("\"ms_level\":")
        .int(i64::from(ask.level))
        .raw(",\"n_level_scans\":")
        .int(n as i64);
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
    let p = &ask.p;
    o.raw(",\"thresholds\":{");
    for (i, (k, v)) in [
        ("min_r", p.min_r),
        ("weak_r", p.weak_r),
        ("max_shift_scans", p.max_shift as f64),
        ("iso_min_corr", p.iso_min_corr),
        ("min_sn", p.x.min_sn),
        ("min_points", p.x.min_points as f64),
        ("alpha", p.x.alpha),
        ("side_min", p.x.side_min),
        ("gap_min", p.x.gap_min),
    ]
    .iter()
    .enumerate()
    {
        o.raw(if i > 0 { "," } else { "" }).str(k).raw(":").num(*v);
    }
    o.raw("},\"relations\":{\"polarity\":")
        .str(if ions == Ions::Neg { "-" } else { "+" })
        .raw(if ions == Ions::Ei {
            ",\"ionization\":\"EI\""
        } else {
            ""
        })
        .raw(",\"table\":[");
    for (i, (r, src)) in rels.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" })
            .raw("{\"name\":")
            .str(&r.name)
            .raw(",\"k\":")
            .int(r.k)
            .raw(",\"c\":")
            .int(r.c)
            .raw(",\"source\":")
            .str(src)
            .raw("}");
    }
    o.raw("]}");
    o.0
}

/// `d`: the decimals of the intensities.
fn row_json(o: &mut Out, m: i64, r: &Row, d: usize) {
    let r3 = |v: f64| round(v, d);
    o.raw("{\"mz\":")
        .int(r.bin)
        .raw(",\"delta_da\":")
        .int(r.bin - m)
        .raw(",\"window\":")
        .floats(&[r.bin as f64 - 0.5, r.bin as f64 + 0.5]);
    o.raw(",\"r\":")
        .num(round(r.r, 4))
        .raw(",\"apex_shift_scans\":")
        .int(r.shift)
        .raw(",\"net\":")
        .num(r3(r.net));
    o.raw(",\"sigma\":")
        .opt(r.sigma.map(r3))
        .raw(",\"l_d\":")
        .opt(r.l_d.map(r3))
        .raw(",\"z_counts\":")
        .opt(r.z.map(|z| round(z, 2)));
    o.raw(",\"ratio_to_m\":")
        .opt(r.ratio.map(|x| round(x, 4)))
        .raw(",\"verdict\":")
        .str(r.verdict);
    // one name when one relation fits, `ambiguous` when several (the set holds them all), `unknown` when none
    let rel = match r.set.len() {
        0 => "unknown",
        1 => r.set[0].as_str(),
        _ => "ambiguous",
    };
    o.raw(",\"relation\":").str(rel).raw(",\"relation_set\":[");
    for (i, s) in r.set.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" }).str(s);
    }
    o.raw("]}");
}

/// The `result` of one sample: M with its verdict, the region, the range, the counts and the kept rows (companions first, then weak; by mass inside each), cut to `limit`.
pub(crate) fn result_json(ask: &Ask, f: &Found) -> String {
    // ions with a quantum, else intensity units
    let d = if f.flags.contains(&"no_quantum") {
        crate::smallint::table_decimals(f.m_net.unwrap_or(0.0))
    } else {
        3
    };
    let mut o = Out::default();
    o.raw("{\"m\":{\"mz\":")
        .num(ask.mz)
        .raw(",\"bin\":")
        .int(f.m_bin)
        .raw(",\"verdict\":")
        .str(f.m_verdict)
        .raw(",\"rule\":")
        .str(&f.m_rule)
        .raw(",\"net\":")
        .opt(f.m_net.map(|x| round(x, d)))
        .raw("},\"region\":");
    match &f.region {
        Some(r) => o
            .raw("{\"source\":")
            .str(r.source)
            .raw(",\"start_rt\":")
            .num(round(r.lo, 4))
            .raw(",\"end_rt\":")
            .num(round(r.hi, 4))
            .raw(",\"apex_rt\":")
            .opt(r.apex.map(|x| round(x, 4)))
            .raw(",\"scans\":")
            .int(r.n as i64)
            .raw(",\"side_scans\":")
            .int(r.n_side as i64)
            .raw("}"),
        None => o.raw("null"),
    };
    o.raw(",\"mz_range\":[")
        .int(ask.lo)
        .raw(",")
        .int(ask.hi)
        .raw("]");
    let n_comp = f.rows.iter().filter(|r| r.verdict == "companion").count();
    o.raw(",\"summary\":{\"bins_tested\":")
        .int(f.n_tested as i64)
        .raw(",\"companion\":")
        .int(n_comp as i64)
        .raw(",\"weak\":")
        .int((f.rows.len() - n_comp) as i64)
        .raw(",\"dropped\":")
        .int(f.n_dropped as i64)
        .raw("},\"rows\":[");
    let cap = if ask.limit == 0 {
        usize::MAX
    } else {
        ask.limit
    };
    let ordered = ["companion", "weak"]
        .iter()
        .flat_map(|v| f.rows.iter().filter(move |r| r.verdict == *v));
    for (i, r) in ordered.take(cap).enumerate() {
        o.raw(if i > 0 { "," } else { "" });
        row_json(&mut o, f.m_bin, r, d);
    }
    o.raw("],\"n_rows\":")
        .int(f.rows.len() as i64)
        .raw(",\"truncated\":")
        .raw(if f.rows.len() > cap { "true" } else { "false" });
    o.raw(",\"flags\":[");
    for (i, fl) in f.flags.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" }).str(fl);
    }
    o.raw("]}");
    o.0
}

/// `[{"mz","n_files","r_across_files"}]`: one entry per bin kept in any file, `r_across_files` null under 3 files.
pub fn across_json(a: &[Across]) -> String {
    let mut o = Out::default();
    o.raw("[");
    for (i, x) in a.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" })
            .raw("{\"mz\":")
            .int(x.bin)
            .raw(",\"n_files\":")
            .int(x.n_files as i64)
            .raw(",\"r_across_files\":")
            .opt(x.r.filter(|_| x.n_files >= 3).map(|r| round(r, 4)))
            .raw("}");
    }
    o.raw("]");
    o.0
}
