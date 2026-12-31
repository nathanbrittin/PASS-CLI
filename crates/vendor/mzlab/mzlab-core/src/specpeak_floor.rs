//! The net-intensity floor of `/api/specpeak`: at a profile or high-resolution level a noise line of the window has no line in the sides to cancel against,
//! so its whole sum would stay. Lines whose net is under `min_net` x the scans of the window are dropped; the default is 3 x the median line of the sides
//! (what the sides' own noise lines reach), at a unit-resolution level there is none unless `--set min_net=` says so. Split from `specpeak.rs` for size.

use super::Cells;
use crate::json::round;
use crate::smallint::{rounded_one, shown_decimals};

/// Multiple of the sides' median line that the default floor takes.
const NOISE_K: f64 = 3.0;

/// The floor in force and what it dropped, for the `net_floor` member.
pub(super) struct Floor {
    /// Counts (summed over the scans of the window) a line must exceed.
    pub(super) counts: f64,
    pub(super) n_scans: usize,
    /// Median line of the sides in counts, when the default was made from it.
    pub(super) noise_median: Option<f64>,
    pub(super) dropped: usize,
}

/// The floor of a request: `set` is `--set min_net=` (counts per scan of the window); else, at a profile or high-resolution level, `NOISE_K` x the median
/// of the side lines (0 when the sides have none); else none (`None`).
pub(super) fn floor_of(
    set: Option<f64>,
    cells: Cells,
    sides: &[Vec<(f64, f64)>],
    n_scans: usize,
) -> Option<Floor> {
    let mk = |counts, noise_median| Floor {
        counts,
        n_scans,
        noise_median,
        dropped: 0,
    };
    if let Some(v) = set {
        return Some(mk(v * n_scans as f64, None));
    }
    if matches!(cells, Cells::Nominal) {
        return None;
    }
    let mut y: Vec<f64> = sides.iter().flatten().map(|p| p.1).collect();
    crate::sortc::slice_by(&mut y, |a, b| a.total_cmp(b));
    let med = y.get(y.len() / 2).copied().unwrap_or(0.0);
    Some(mk(NOISE_K * med, Some(med)))
}

impl Floor {
    /// The `net_floor` member: the floor per scan, where it came from, the lines it dropped and the rule.
    pub(super) fn json(&self) -> String {
        let per = self.counts / self.n_scans.max(1) as f64;
        let (by, why) = match self.noise_median {
            Some(m) => (
                "default",
                format!(
                    "{NOISE_K} x the median side line ({} counts)",
                    rounded_one(m)
                ),
            ),
            None => ("set", "min_net x the scans of the window".to_string()),
        };
        format!(
            "{{\"min_net\":{},\"by\":\"{by}\",\"floor_counts\":{},\"dropped\":{},\"rule\":\"lines with a net of {} counts or less are dropped: {why}\"}}",
            round(per, shown_decimals(&[per]).max(4)),
            rounded_one(self.counts),
            self.dropped,
            rounded_one(self.counts)
        )
    }
}
