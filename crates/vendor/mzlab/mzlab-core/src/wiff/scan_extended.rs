//! The blocks of a `.wiff.scan` for the readers module (feature `estesi`): everything of `scan.rs` plus the sparse (scheduled) MRM blocks.

#[allow(dead_code)]
#[path = "scan.rs"]
mod base;
pub use base::*;

use super::chromatograms::{nonzero, Mrm};
use crate::error::Result;
use crate::idxread::ReadAt;

/// A count read from the file as a float: saturates, the callers compare it with their limits.
#[allow(clippy::cast_possible_truncation)]
fn count(x: f64) -> usize {
    x as usize
}

/// The transitions of an MRM block: `width` transitions in the experiment, and the nonzero `(transition, cps)` of the block; the others measured zero.
pub struct Cols {
    pub width: usize,
    pub points: Vec<(usize, f64)>,
}

/// Most transitions one experiment may have (a count read from the file).
const WIDTH_MAX: usize = 100_000;

/// The MRM block of `bytes` bytes starting at `at`. A dense block is one f32 (cps) per transition, negative noise included. A sparse block starts with `-(N + 0.01)` or `-(N + 0.02)` (`sparse_head`), N being the
/// transitions of the experiment, and goes on with the cps of consecutive transitions and `-(k + 0.01)` for a run of k transitions that measured zero, in
/// order (`chromatograms::Experiment` puts the zeros back); after `-(N + 0.02)` a run is of transitions out of their windows, and a measured zero is a point. A block that is neither (a negative or non-finite count, a
/// sparse block that does not add up to N, a NaN or infinite cps) is `Mrm::Damaged`: the reader leaves that cycle out and counts it, the others are read.
pub(crate) fn mrm_cols<R: ReadAt>(
    scan: &mut R,
    scan_len: u64,
    at: u64,
    bytes: usize,
) -> Result<Mrm<Cols>> {
    let Some(v) = base::read_mrm(scan, scan_len, at, bytes / 4)? else {
        return Ok(Mrm::Absent);
    };
    Ok(cols_of(v).map_or(Mrm::Damaged, Mrm::Read))
}

fn cols_of(v: Vec<f64>) -> Option<Cols> {
    if v.iter().any(|x| !x.is_finite()) {
        return None;
    }
    let Some(&first) = v.first().filter(|x| base::sparse_head(**x)) else {
        return Some(Cols {
            width: v.len(),
            points: nonzero(v).collect(),
        });
    };
    let width = (-first).floor();
    if !(width >= 1.0 && count(width) <= WIDTH_MAX) {
        return None;
    }
    // `-(N + 0.02)`: a run is a transition out of its window, a zero is measured and tells how long the window was
    let zero_measured = (-first).fract() > 0.015;
    let (mut pos, mut points) = (0usize, Vec::new());
    for &x in v.iter().skip(1) {
        if x < 0.0 {
            let run = count((-x).floor());
            if pos.saturating_add(run) > count(width) {
                return None;
            }
            pos += run;
        } else {
            if zero_measured || x.to_bits() != 0 {
                points.push((pos, x));
            }
            pos = pos.saturating_add(1);
        }
    }
    (pos == count(width)).then_some(Cols { width: pos, points })
}

#[cfg(test)]
#[path = "scan_extended_tests.rs"]
mod tests;
