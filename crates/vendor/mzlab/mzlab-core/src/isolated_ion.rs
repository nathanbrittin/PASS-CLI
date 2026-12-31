//! The ion an MS2 scan really fragments, the precursor of a library search and of a feature link. A file can hold two values that disagree: the selected ion (on
//! Thermo files the monoisotopic m/z the instrument guessed) and the isolation window. Searching a wrong guess gives another compound.
//! The selected ion counts when it lies in the window or when the window holds its isotope peak; otherwise the isolated m/z does.

use crate::idxread::Scan;

/// Spacing of the 13C peaks, and of the 37Cl/81Br and 34S peaks (they differ by less than the window below).
const C13: f64 = crate::elements::C13_STEP;
const PLUS2: f64 = 1.9972;
/// Isotope peaks looked for above the monoisotopic one, in units of one neutron.
const MAX_STEPS: u8 = 4;
/// Both values are the same ion within this share of the m/z.
const SAME: f64 = 1e-5;

/// Whether `isolated` is an isotope peak of the ion `mono`: up to `MAX_STEPS` neutrons, at the stated charge, else at 1 to 3. The window is 3 mDa (8 ppm for a
/// heavier ion, at most 5 mDa): two hydrogens (2.0157) or a close neighbour are not an isotope.
pub fn is_isotope(mono: f64, isolated: f64, charge: Option<i64>) -> bool {
    let tol = (isolated * 8e-6).clamp(3e-3, 5e-3);
    let one = charge.map(i64::abs).filter(|z| *z > 0);
    let charges = one.map_or(1..=3, |z| z..=z);
    charges.into_iter().any(|z| {
        (0..=MAX_STEPS / 2).any(|two| {
            (0..=MAX_STEPS - 2 * two).any(|one| {
                let step = f64::from(one) * C13 + f64::from(two) * PLUS2;
                step > 0.0 && (isolated - mono - step / z as f64).abs() <= tol
            })
        })
    })
}

/// Isotope peaks above M that a window is asked for.
pub const MAX_REACH: u8 = 3;

/// The highest isotope peak (13C) of the monoisotopic ion `mono` in the isolation window; `None` when the window holds none above M.
pub fn isotope_reach(mono: f64, charge: Option<i64>, (lo, hi): (f64, f64)) -> Option<u8> {
    let step = step(charge);
    (1..=MAX_REACH)
        .rev()
        .find(|k| (lo..=hi).contains(&(mono + f64::from(*k) * step)))
}

/// The isotope peak of `mono` nearest to the middle of the window: 0 is M, 1 is M+1.
pub fn isotope_isolated(mono: f64, charge: Option<i64>, (lo, hi): (f64, f64)) -> u8 {
    let k = ((lo + hi) / 2.0 - mono) / step(charge);
    k.round().clamp(0.0, f64::from(MAX_REACH)) as u8
}

fn step(charge: Option<i64>) -> f64 {
    C13 / charge.map_or(1, i64::abs).max(1) as f64
}

/// A target typed in a method («524.21») is less exact than the ion measured in its window; a picked peak has all its decimals.
fn typed(mz: f64) -> bool {
    (mz * 100.0 - (mz * 100.0).round()).abs() < 1e-3
}

/// The precursor to search: `selected` is the selected ion, `window` the isolation window, `picked` the m/z the scan filter names (Thermo: the peak the
/// instrument chose in the survey scan). Without a window or with values that agree it is the selected ion.
pub fn isolated_ion(
    selected: Option<f64>,
    window: Option<(f64, f64)>,
    picked: Option<f64>,
    charge: Option<i64>,
) -> Option<f64> {
    let selected = selected.filter(|p| *p > 0.0);
    let Some((lo, hi)) = window else {
        return selected;
    };
    let inside = |m: f64| lo <= m && m <= hi;
    let picked = picked.filter(|m| inside(*m));
    let isolated = picked.unwrap_or((lo + hi) / 2.0);
    let Some(s) = selected else {
        return Some(isolated);
    };
    let agree = (s - isolated).abs() <= SAME * isolated;
    // no filter: the centre of the window is only where the quadrupole stood (Bruker), so an ion inside it is the better value
    let measured = inside(s) && picked.is_none_or(typed);
    Some(if agree || measured || is_isotope(s, isolated, charge) {
        s
    } else {
        isolated
    })
}

/// `isolated_ion` from the values of an mzML header, as the index keeps them (`scantable/rows.rs`): the window is the target (else the selected ion) with its
/// offsets `(lower, upper)`, 0.5 Da where the file states none; the picked peak is the last m/z of the scan filter.
pub fn isolated_ion_of(
    selected: Option<f64>,
    target: Option<f64>,
    offsets: (Option<f64>, Option<f64>),
    filter: &str,
    charge: Option<i64>,
) -> Option<f64> {
    let half = |o: Option<f64>| o.filter(|_| target.is_some()).unwrap_or(0.5);
    let window = target
        .or(selected)
        .map(|t| (t - half(offsets.0), t + half(offsets.1)));
    let picked = crate::scantable::filter_path(filter).and_then(|p| p.last().map(|p| p.0));
    isolated_ion(selected, window, picked, charge)
}

/// How far outside its window a selected ion still counts as isolated (typed targets have two decimals).
const WINDOW_SLACK: f64 = 0.01;

impl Scan {
    /// The m/z an MS2 is named by (title, list, grouping): the selected ion, unless it lies outside the isolation window of an MS2 (the instrument
    /// isolated another peak, often an isotope); then the isolated one. `isolated_ion` differs: it answers which compound to search.
    pub fn named_ion(&self) -> Option<f64> {
        let selected = self.precursor.filter(|p| *p > 0.0);
        let Some((lo, hi)) = self.iso else {
            return selected;
        };
        let inside = |m: f64| lo - WINDOW_SLACK <= m && m <= hi + WINDOW_SLACK;
        if self.level != 2 || selected.is_some_and(inside) {
            return selected.or(Some((lo + hi) / 2.0));
        }
        let picked = self.path.as_ref().and_then(|p| p.last()).map(|p| p.0);
        Some(picked.filter(|m| inside(*m)).unwrap_or((lo + hi) / 2.0))
    }

    /// The precursor of a library search (`isolated_ion`), `None` when the scan states none. A neutral-loss scan keeps the centre of its window (`prec`).
    pub fn isolated_ion(&self) -> Option<f64> {
        if self.kind_name() == Some("NL") {
            return Some(self.prec(0.0)).filter(|p| *p > 0.0);
        }
        let picked = self.path.as_ref().and_then(|p| p.last()).map(|p| p.0);
        isolated_ion(self.precursor, self.iso, picked, self.charge)
    }
}

#[cfg(test)]
mod tests {
    use super::{isolated_ion, isotope_isolated, isotope_reach};

    #[test]
    fn a_window_tells_which_isotope_it_holds() {
        let at = |from: f64, to: f64, z| {
            let w = (300.1 + from, 300.1 + to);
            (isotope_reach(300.1, z, w), isotope_isolated(300.1, z, w))
        };
        assert_eq!(at(-0.75, 0.75, None), (None, 0));
        assert_eq!(at(0.25, 1.75, None), (Some(1), 1));
        assert_eq!(at(1.25, 2.75, Some(1)), (Some(2), 2));
        assert_eq!(at(-1.5, 1.5, Some(-1)), (Some(1), 0));
        assert_eq!(at(0.25, 0.75, Some(2)), (Some(1), 1));
    }

    fn ion(selected: f64, target: f64, half: f64, filter: bool) -> f64 {
        isolated_ion(
            Some(selected),
            Some((target - half, target + half)),
            filter.then_some(target),
            None,
        )
        .unwrap()
    }

    #[test]
    fn an_isolated_isotope_peak_is_searched_as_its_monoisotopic_ion() {
        for (step, z) in [
            (1.0034, 1),
            (2.0067, 1),
            (1.9971, 1),
            (1.9958, 1),
            (0.5017, 2),
            (3.0005, 1),
        ] {
            let t = 300.1234 + step;
            let got = isolated_ion(Some(300.1234), Some((t - 0.7, t + 0.7)), Some(t), Some(z));
            assert_eq!(got, Some(300.1234), "{step}");
        }
    }

    #[test]
    fn a_wrong_guess_of_the_instrument_gives_way_to_the_isolated_peak() {
        for step in [2.0157, 1.9793, 2.0331, 1.0178, 0.984, -1.0034] {
            assert_eq!(
                ion(300.1234, 300.1234 + step, 0.7, true),
                300.1234 + step,
                "{step}"
            );
        }
        // also when the window is wide enough to hold both
        assert_eq!(ion(300.1234, 301.0755, 1.5, true), 301.0755);
    }

    #[test]
    fn an_ion_inside_a_window_that_names_no_peak_is_kept() {
        assert_eq!(ion(300.1234, 300.7311, 1.5, false), 300.1234);
        assert_eq!(
            ion(300.1234, 300.12, 0.5, true),
            300.1234,
            "a target typed with two decimals"
        );
        let shifted = isolated_ion(Some(300.1234), Some((299.6234, 301.6234)), None, None);
        assert_eq!(
            shifted,
            Some(300.1234),
            "a window that is not centred on the ion"
        );
    }

    #[test]
    fn an_ms2_is_named_by_what_was_isolated() {
        let named = |level, selected, window| {
            crate::idxread::Scan {
                level,
                precursor: selected,
                iso: window,
                ..Default::default()
            }
            .named_ion()
        };
        let w = Some((301.3, 302.9));
        assert_eq!(named(2, Some(300.1), w), Some((301.3 + 302.9) / 2.0));
        assert_eq!(named(2, Some(301.5), w), Some(301.5));
        assert_eq!(named(2, None, w), Some((301.3 + 302.9) / 2.0));
        assert_eq!(named(3, Some(300.1), w), Some(300.1));
        assert_eq!(named(2, Some(300.1), None), Some(300.1));
    }

    #[test]
    fn one_value_alone_is_used() {
        assert_eq!(
            isolated_ion(Some(300.1234), None, None, None),
            Some(300.1234)
        );
        assert_eq!(
            isolated_ion(None, Some((300.0, 301.0)), None, None),
            Some(300.5)
        );
        assert_eq!(isolated_ion(Some(0.0), None, None, None), None);
    }
}
