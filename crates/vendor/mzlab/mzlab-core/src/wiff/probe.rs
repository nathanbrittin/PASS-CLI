//! What the page asks of a SCIEX pair before it opens it (`probe` of the readers module): is sample 0 a variant? `reader::blocks` asks here before each block, so
//! that points are decoded only until one block is known to be readable, and to confirm a head of another version.

use super::{scan, Wiff};
use crate::error::Result;
use crate::idxread::ReadAt;

/// What the probe does with a block.
#[derive(PartialEq)]
pub(super) enum Step {
    Read,
    /// Its head says all there is to know: the points stay unread.
    Skip,
    /// The sample is known.
    Stop,
}

/// The step for the block of `r`; `other`: a block read before is of a variant, `mrm_seen`: the experiments whose first MRM block was read.
pub(super) fn step(
    w: &Wiff,
    (scan, scan_len): (&mut dyn ReadAt, u64),
    r: &super::Record,
    (tally, other): (&scan::Tally, bool),
    mrm_seen: &[bool],
) -> Result<Step> {
    // a sample with nothing readable is refused: the first readable block is always looked for (the tally only counts the damaged TOF blocks: they refuse no sample)
    let by_method = w.variant();
    if !tally.usable() {
        let tof = by_method && w.records.iter().all(|r| r.tof.is_some());
        return Ok(if tof { Step::Stop } else { Step::Read });
    }
    if other || by_method {
        return Ok(Step::Stop);
    }
    let first_mrm =
        !w.scan_experiment(r.experiment) && mrm_seen.get(r.experiment).is_some_and(|s| !s);
    if first_mrm || r.tof.is_some() {
        return Ok(Step::Read);
    }
    let plain = matches!(scan::stated_version(scan, scan_len, r)?, None | Some(2));
    Ok(if plain { Step::Skip } else { Step::Read })
}
