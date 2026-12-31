//! The `ionratio` columns of `manint::table_text`: for each qualifier window, its area over the area of the quantifier window of the same file and
//! precursor, the median of that ratio in the standards, the historic band of Commission Decision 2002/657/EC (not the +-40 % of Regulation (EU) 2021/808) and the verdict. The quantifier of a
//! precursor is the channel whose name says `quant`, else the one with the lowest Q3 (those named `qual` or `confirm` last), among the channels of the same compound (`compound.rs`). A pass over the whole table, since the reference needs the standards.

use super::{key_of, Channel, Row, Sample};
pub use crate::ion_judge::{eu_tol, IONRATIO_HEAD, TOL_2021_808};
use crate::ion_judge::{Judged, APEX_TOL};
use crate::signal::median_opt as median;

/// The group of a row.
pub(super) type Ion = Judged;

/// Whether two channels are transitions of one compound: the same Q1 (0.01), names that do not say two compounds and no opposite polarity.
fn together(keys: &[Channel], pol: &[i8], a: usize, b: usize) -> bool {
    keys[a].0 .0 == keys[b].0 .0
        && pol[a] * pol[b] >= 0
        && super::same_compound(&keys[a].2, &keys[b].2)
}

/// The channel (index in `keys`) that is the quantifier of each channel: by name (`role_rank`), then the lowest Q3, among the channels `together` with it.
/// Channels the page supplied itself (`key.0` = `i64::MIN`) have no precursor and no quantifier.
fn quantifiers(keys: &[Channel], pol: &[i8]) -> Vec<Option<usize>> {
    (0..keys.len())
        .map(|c| {
            if keys[c].0 .0 == i64::MIN {
                return None;
            }
            let mine = (0..keys.len()).filter(|&o| together(keys, pol, o, c));
            mine.min_by_key(|&o| (super::role_rank(&keys[o].2), keys[o].0 .1))
        })
        .collect()
}

/// Fills `ion` of every row. `rows` are the measured windows by channel (`.0` is the index in `keys`).
pub(super) fn fill(rows: &mut [(usize, Row)], samples: &[Sample], keys: &[Channel]) {
    let pol: Vec<i8> = (keys.iter())
        .map(|k| {
            (samples.iter().flat_map(|s| &s.1))
                .find(|t| key_of(t) == k.0)
                .map_or(0, |t| t.pol)
        })
        .collect();
    let quant = quantifiers(keys, &pol);
    // two channels of one pair of masses (the same transition in two time windows) are the same ion
    let same_ions =
        |a: usize, b: usize| (keys[a].0 .0, keys[a].0 .1) == (keys[b].0 .0, keys[b].0 .1);
    // the ratio of each qualifier row to the nearest quantifier peak of its own file
    let mut ratio: Vec<Option<f64>> = vec![None; rows.len()];
    for (i, (ch, r)) in rows.iter().enumerate() {
        let Some(q) = quant[*ch].filter(|&q| !same_ions(q, *ch)) else {
            continue;
        };
        let best = rows
            .iter()
            .filter(|(c, o)| {
                same_ions(*c, q)
                    && together(keys, &pol, *c, *ch)
                    && o.file == r.file
                    && o.has_peak()
            })
            .map(|(_, o)| o)
            .filter(|o| (o.apex - r.apex).abs() <= APEX_TOL)
            .min_by(|a, b| (a.apex - r.apex).abs().total_cmp(&(b.apex - r.apex).abs()));
        ratio[i] = best.filter(|_| r.has_peak()).map(|o| r.area / o.area);
    }
    let is_std = |f: usize| matches!(samples[f].4.as_str(), "std" | "calibration" | "standard");
    // the reference of a qualifier channel: the median of its ratios in the standards
    let reference = |ch: usize| {
        let mut v: Vec<f64> = rows
            .iter()
            .enumerate()
            .filter(|(i, (c, r))| *c == ch && is_std(r.file) && ratio[*i].is_some())
            .filter_map(|(i, _)| ratio[i])
            .collect();
        median(&mut v).filter(|&m| m > 0.0)
    };
    let refs: Vec<Option<f64>> = (0..keys.len()).map(reference).collect();
    for (i, (ch, r)) in rows.iter_mut().enumerate() {
        let Some(v) = ratio[i] else { continue };
        // relative to the most intense ion of the precursor: a qualifier above the quantifier counts as the top
        let top = (0..keys.len())
            .filter(|&o| quant[o] == quant[*ch])
            .filter_map(|o| refs[o])
            .fold(1.0f64, f64::max);
        r.ion = Judged::of(v, refs[*ch], top);
    }
}
