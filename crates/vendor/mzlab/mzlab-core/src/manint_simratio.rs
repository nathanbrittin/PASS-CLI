//! The `ionratio` columns for the ions of a SIM method. Two SIM ions share no precursor, so nothing in the file says that they are of one compound: the
//! user does, with the name of the windows (or the method, with the name of the channel). Never paired from m/z and time alone. The judgement is the one
//! of the transitions (`ion_judge.rs`).

use super::{compound::unsaid, Channel, Row, Sample};
use crate::ion_judge::{Judged, APEX_TOL};
use crate::signal::median_opt as median;
use std::collections::BTreeMap;

/// One window of a named SIM ion: its row, the ion (Q1 at 0.01) with its polarity and whether its name says that it is the quantifier.
struct Member {
    row: usize,
    ion: (i64, i8),
    quant: bool,
}

/// The compound a name says, in lower case without the words that say which ion it is (`quant`, `qual`, `confirm`, `q`, `q1`, the m/z of the ion), and
/// whether one of them says the quantifier. Any other number stays: `Congener 28` and `Congener 52` are two compounds.
fn compound(name: &str, mz: f64) -> Option<(String, bool)> {
    let mut s = name.trim().to_lowercase();
    let mut quant = false;
    let blank = |c: char| c.is_whitespace() || "_-/@#:()[]".contains(c);
    loop {
        let t = s.trim_end_matches(blank);
        let (head, w) = t.rsplit_once(blank).unwrap_or(("", t));
        let ion = w.parse::<f64>().is_ok_and(|v| (v - mz).abs() < 0.75);
        let q = w == "q" || w.strip_prefix('q').is_some_and(|n| n.parse::<u8>().is_ok());
        let says = ["quant", "qual", "conf"].iter().any(|m| w.starts_with(m));
        if head.is_empty() || !(ion || q || says || ["m", "z", "m/z", "ion"].contains(&w)) {
            s = t.split_whitespace().collect();
            break;
        }
        quant |= w.starts_with("quant");
        s.truncate(head.len());
    }
    (!unsaid(&s)).then_some((s, quant))
}

/// The windows of the SIM ions by compound.
fn compounds(
    rows: &[(usize, Row)],
    labels: &[String],
    samples: &[Sample],
    keys: &[Channel],
) -> BTreeMap<String, Vec<Member>> {
    let mut out: BTreeMap<String, Vec<Member>> = BTreeMap::new();
    for (row, (ch, r)) in rows.iter().enumerate() {
        let tr = &samples[r.file].1[r.tr];
        let (Some(mz), None, None) = (tr.q1, tr.q3, &tr.label) else {
            continue;
        };
        let given = Some(&labels[r.label]).filter(|l| !l.is_empty());
        let Some((name, quant)) = compound(given.unwrap_or(&tr.name), mz) else {
            continue;
        };
        let ion = (keys[*ch].0 .0, tr.pol);
        out.entry(name)
            .or_default()
            .push(Member { row, ion, quant });
    }
    out
}

/// Fills `ion` of the rows of named SIM ions: the area over that of the quantifier of the same compound and file. The quantifier is the ion whose name
/// says `quant`, else the most intense one (median area in the standards, or in all the samples when there is no standard), the lowest m/z on a tie.
pub(super) fn fill(
    rows: &mut [(usize, Row)],
    labels: &[String],
    samples: &[Sample],
    keys: &[Channel],
) {
    let is_std = |f: usize| matches!(samples[f].4.as_str(), "std" | "calibration" | "standard");
    for members in compounds(rows, labels, samples, keys).values() {
        let mut ions: Vec<(i64, i8)> = members.iter().map(|m| m.ion).collect();
        crate::sortc::slice_ord(&mut ions);
        ions.dedup();
        if ions.len() < 2 {
            continue;
        }
        let of = |ion: (i64, i8)| members.iter().filter(move |m| m.ion == ion);
        let any_std = members.iter().any(|m| is_std(rows[m.row].1.file));
        let size = |ion| {
            let used = of(ion).map(|m| &rows[m.row].1);
            let mut v: Vec<f64> = (used.filter(|r| r.has_peak() && (!any_std || is_std(r.file))))
                .map(|r| r.area)
                .collect();
            median(&mut v).unwrap_or(0.0)
        };
        let named = members.iter().find(|m| m.quant).map(|m| m.ion);
        let q = named.unwrap_or_else(|| {
            (ions.iter()).fold(ions[0], |b, &i| if size(i) > size(b) { i } else { b })
        });
        // the nearest peak of the quantifier in the same file; ions of opposite polarity are no pair
        let ratio = |m: &Member| -> Option<f64> {
            let r = &rows[m.row].1;
            if m.ion == q || m.ion.1 * q.1 < 0 || !r.has_peak() {
                return None;
            }
            of(q)
                .map(|o| &rows[o.row].1)
                .filter(|o| o.file == r.file && o.has_peak() && (o.apex - r.apex).abs() <= APEX_TOL)
                .min_by(|a, b| {
                    let d = |o: &Row| (o.apex - r.apex).abs();
                    d(a).total_cmp(&d(b))
                })
                .map(|o| r.area / o.area)
        };
        let ratios: Vec<Option<f64>> = members.iter().map(ratio).collect();
        let refs: Vec<Option<f64>> = (ions.iter())
            .map(|&ion| {
                let std = (members.iter().zip(&ratios))
                    .filter(|(m, _)| m.ion == ion && is_std(rows[m.row].1.file));
                let mut v: Vec<f64> = std.filter_map(|(_, r)| *r).collect();
                median(&mut v).filter(|&m| m > 0.0)
            })
            .collect();
        let top = refs.iter().flatten().fold(1.0f64, |a, &b| a.max(b));
        for (m, v) in members.iter().zip(&ratios) {
            let reference = ions.iter().position(|&i| i == m.ion).and_then(|i| refs[i]);
            if let Some(v) = *v {
                rows[m.row].1.ion = Judged::of(v, reference, top);
            }
        }
    }
}

#[cfg(test)]
#[path = "manint_simratio_tests.rs"]
mod tests;
