//! How the linear ion trap of a SCIEX QTRAP is filled: `ExperimentHeaderQTrapEX` of an EMS or EPI experiment, and the fill time of one scan from the
//! head of its block (`docs/agenti/wiff.md`). The method of a quadrupole scan has the stream too, with values nobody uses: it is not read there.

use crate::ole::Ole;
use crate::wiff::modes::{CODE_FULL, CODE_PRODUCT};

/// Offsets in `ExperimentHeaderQTrapEX`: scan rate (f64, Da/s), 1 for a fixed fill time and 0 for a dynamic one (u32), the fixed time (f64, ms).
const RATE: usize = 36;
const FIXED: usize = 44;
const TIME: usize = 48;

/// Relative gap below which two fill times are the same (the scale of a block is rounded).
const SAME: f64 = 1e-6;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Fill {
    /// The fixed fill time (ms); with a dynamic fill time, the reference the scale of a scan is worked out from.
    pub ms: f64,
    /// The instrument chooses the time of each scan from the ion current.
    pub dynamic: bool,
    /// Scan rate of the trap, Da/s.
    pub rate: f64,
}

/// The fill settings of experiment `i` of the method at `base`; `None` for a scan of a quadrupole, a stream that is missing or short, or a value that is no
/// time, no rate or no known switch.
pub(super) fn read(ole: &Ole, base: &str, i: usize, code: Option<u32>) -> Option<Fill> {
    if !matches!(code, Some(CODE_FULL | CODE_PRODUCT)) {
        return None;
    }
    let at = super::periods::folder(ole, base, i);
    let d = ole.read(&format!("{at}ExperimentHeaderQTrapEX"))?;
    let number = |at: usize| {
        let v = f64::from_le_bytes(d.get(at..at + 8)?.try_into().ok()?);
        (v.is_finite() && v > 0.0).then_some(v)
    };
    let dynamic = match u32::from_le_bytes(d.get(FIXED..FIXED + 4)?.try_into().ok()?) {
        0 => true,
        1 => false,
        _ => return None,
    };
    Some(Fill {
        ms: number(TIME)?,
        dynamic,
        rate: number(RATE)?,
    })
}

impl Fill {
    /// The fill time (ms) of a scan from the ranges `[start, end, step, scale]` of its block: one count is worth `scale`, which is `1000 / step time (ms)` for a
    /// scan filled for the reference time and falls as the time grows. Every range is filled on its own: `None` when their times differ.
    pub fn of_scan(&self, ranges: &[[f64; 4]]) -> Option<f64> {
        let one = |r: &[f64; 4]| {
            let step_ms = r[2] / self.rate * 1000.0;
            let t = self.ms * 1000.0 / (r[3] * step_ms);
            (t.is_finite() && t > 0.0).then_some(t)
        };
        let first = one(ranges.first()?)?;
        ranges
            .iter()
            .all(|r| one(r).is_some_and(|t| (t - first).abs() <= SAME * first))
            .then(|| crate::json::round(first, 4))
    }
}

#[cfg(test)]
#[path = "fill_tests.rs"]
mod tests;
