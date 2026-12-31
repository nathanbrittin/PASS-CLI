//! The `ms2_exps` list of the item JSON (`iteminfo.rs`): precursor, CE, and for a stepped CE its centre and half width (`35 ± 15` for 20/35/50),
//! so the page, the app and the CLI show the same numbers read from the file.

use crate::idxread::Scan;
use crate::iteminfo::{ms2_exps, shift_of};
use crate::json::Out;

/// The cell of 0.01 eV of a collision energy. An instrument that ramps it with the m/z writes 30.12340 in one scan and 30.12342 in the next: one energy.
pub(crate) fn cell(ce: f64) -> f64 {
    (ce * 100.0).round_ties_even()
}

/// The distinct energies of some scans, ascending: the lowest of each cell.
pub(crate) fn energies(v: impl Iterator<Item = f64>) -> Vec<f64> {
    let mut v: Vec<f64> = v.collect();
    crate::sortc::by(&mut v, f64::total_cmp);
    v.dedup_by_key(|ce| cell(*ce));
    v
}

/// Least distance between two steps of a stepped energy (eV): a ramp over one group of precursors stays under it.
const STEP: f64 = 0.1;

/// Whether two precursors of one group were broken with one energy: closer than a step, or none written for either.
pub(crate) fn one_energy(a: Option<f64>, b: Option<f64>) -> bool {
    match (a, b) {
        (Some(a), Some(b)) => (a - b).abs() < STEP,
        (a, b) => a.is_none() && b.is_none(),
    }
}

/// Stepped collision energy of one precursor: the centre and half width (`35 ± 15` for 20/35/50) of the distinct CEs its experiments carry;
/// `(None, None)` with fewer than two of them, or closer than `STEP` (the page then shows the plain CE).
pub(crate) fn ce_spread(
    exps: &[(Option<f64>, Option<f64>, usize)],
    prec: Option<f64>,
) -> (Option<f64>, Option<f64>) {
    let ces = exps
        .iter()
        .filter(|e| e.0 == prec)
        .filter_map(|e| e.1)
        .filter(|c| c.is_finite());
    let (lo, hi) = ces.fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), c| {
        (l.min(c), h.max(c))
    });
    if hi - lo >= STEP {
        (Some((lo + hi) / 2.0), Some((hi - lo) / 2.0))
    } else {
        (None, None)
    }
}

/// The `ms2_exps` list of the item JSON: precursor, CE, centre and half width of a stepped CE, scan count; then the neutral-loss and gain
/// experiments, one group per loss, with the loss in `shift`.
#[inline(never)]
pub(crate) fn write_ms2_exps(o: &mut Out, ms2: &[&Scan]) {
    let mut by_loss: Vec<(i64, Vec<&Scan>)> = Vec::new();
    for s in ms2 {
        let tenths = shift_of(s).map_or(0, |l| (l * 10.0).round() as i64);
        match by_loss.iter_mut().find(|g| g.0 == tenths) {
            Some(g) => g.1.push(s),
            None => by_loss.push((tenths, vec![s])),
        }
    }
    crate::sortc::slice_by_key(&mut by_loss, |g| g.0);
    let mut sep = "";
    for (tenths, scans) in &by_loss {
        let exps = ms2_exps(scans);
        for (p, ce, n) in &exps {
            let (mid, spread) = ce_spread(&exps, *p);
            o.raw(sep).raw("{\"prec\":").opt(*p);
            if *tenths > 0 {
                o.raw(",\"shift\":").num(*tenths as f64 / 10.0);
            }
            o.raw(",\"ce\":")
                .opt(*ce)
                .raw(",\"ce_mid\":")
                .opt(mid)
                .raw(",\"ce_spread\":")
                .opt(spread)
                .raw(",\"n\":")
                .int(*n as i64)
                .raw("}");
            sep = ",";
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_stepped_collision_energy_gives_centre_and_half_width() {
        let e = [
            (Some(253.1), Some(20.0), 3),
            (Some(253.1), Some(35.0), 3),
            (Some(253.1), Some(50.0), 3),
            (Some(300.0), Some(30.0), 2),
            (Some(310.0), None, 1),
        ];
        assert_eq!(ce_spread(&e, Some(253.1)), (Some(35.0), Some(15.0)));
        assert_eq!(
            ce_spread(&e, Some(300.0)),
            (None, None),
            "one CE: no spread"
        );
        assert_eq!(ce_spread(&e, Some(310.0)), (None, None), "no CE at all");
    }

    #[test]
    fn a_ramped_collision_energy_is_one_energy() {
        let ramp = [31.20471, 31.2048, 31.20466, 28.0];
        assert_eq!(energies(ramp.into_iter()), [28.0, 31.20466]);
        let e = [
            (Some(253.1), Some(31.20466), 3),
            (Some(253.1), Some(31.26), 1),
        ];
        assert_eq!(ce_spread(&e, Some(253.1)), (None, None), "a ramp, no step");
        assert!(one_energy(Some(31.2049), Some(31.2051)) && one_energy(None, None));
        assert!(!one_energy(Some(31.0), Some(32.0)) && !one_energy(Some(31.0), None));
    }
}
