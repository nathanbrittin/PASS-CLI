//! The resolution a SCIEX method sets on Q1, one per experiment: `low`, `unit`, `high` or `open`, for the scans where Q1 selects ions. `wiff/experiments.rs`
//! takes the isolation window from the same field. Proof: `docs/agenti/wiff-tof-check.md`, point 12.

use crate::ole::Ole;
use crate::wiff::modes;

/// Offset of the setting (u16) in `ExperimentHeader`.
pub(crate) const OFFSET: usize = 58;

/// The setting as the header writes it: 0, 1, 2, 3.
const NAMES: [&str; 4] = ["low", "unit", "high", "open"];

/// Scans where Q1 lets every ion through (Q3, trap and TOF surveys): their header has the field too, and it says nothing.
const Q1_IDLE: [u32; 5] = [
    2,
    modes::CODE_Q3MI,
    modes::CODE_TOF_MS,
    modes::CODE_FULL,
    16,
];

/// The name of the setting `set` of a scan of type `code`; `None` when Q1 selects nothing, or when the scan type or the setting is not a known one.
fn name(code: Option<u32>, set: u16) -> Option<&'static str> {
    if modes::tag(code).is_none_or(|t| t == "?") || code.is_some_and(|c| Q1_IDLE.contains(&c)) {
        return None;
    }
    NAMES.get(usize::from(set)).copied()
}

/// The Q1 resolution of experiment `i` of the method at `base`, whose scan-type code is `code` (`name`); `None` also when the header is cut.
pub(super) fn read(ole: &Ole, base: &str, i: usize, code: Option<u32>) -> Option<&'static str> {
    let d = super::header(ole, base, i)?;
    name(
        code,
        u16::from_le_bytes(d.get(OFFSET..OFFSET + 2)?.try_into().ok()?),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_scan_where_q1_selects_ions_names_its_setting_and_the_others_have_none() {
        let of = |code| [0, 1, 2, 3, 4].map(|set| name(code, set));
        let known = [Some("low"), Some("unit"), Some("high"), Some("open"), None];
        for code in [0, 1, 4, 5, 6, 7, 9, 11, 12, 13, 14] {
            assert_eq!(of(Some(code)), known, "scan type {code}");
        }
        for code in [
            Some(2),
            Some(3),
            Some(8),
            Some(10),
            Some(15),
            Some(16),
            Some(99),
            None,
        ] {
            assert_eq!(of(code), [None; 5], "scan type {code:?}");
        }
    }
}
