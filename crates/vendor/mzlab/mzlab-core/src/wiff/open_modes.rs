//! The ways to open a SCIEX pair: whole, for one sample (by position or by id) and for a listing; all go through `reader::open_with`.

use super::reader::open_with;
use crate::error::Result;
use crate::readers::{FileSet, Limits, Reader};

/// Opens the pair; with `solo = Some(c)` only injection `c` reads the heads of its blocks in the `.wiff.scan` (the index of one sample in its own worker: the other injections
/// of a container with many would read the whole `.wiff.scan` each), and the others are listed with 0 scans until they are used.
pub fn open_only(fs: FileSet, limits: &Limits, only: Option<usize>) -> Result<Box<dyn Reader>> {
    open_with(fs, limits, Pick::Pos(only), false)
}

/// Opens the pair for a listing (`readers::open_listing`): the container and the `Idx` rows give the samples, no block head is read and the sections the index lacks
/// are not looked for (`listing::counts`). An index or a chromatogram asked later reads the heads of that sample then, as after `open_only`.
pub fn open_listing(fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    open_with(fs, limits, Pick::Pos(None), true)
}

/// `open_only` for the sample whose id is `id` (`None`: the first): a route knows the id its user named, not its position. An id the index does not list builds
/// every sample, so the refusal that follows is the one of the full open.
pub fn open_only_id(fs: FileSet, limits: &Limits, id: Option<u32>) -> Result<Box<dyn Reader>> {
    open_with(fs, limits, Pick::Id(id), false)
}

/// Opens the pair to ask `variant` only (`probe.rs`): sample 0 from the heads of its blocks, the others from their method. The scan counts and the index of sample 0 are not whole.
#[cfg(feature = "sciex")]
pub fn open_probe(fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    open_with(fs, limits, Pick::Probe, false)
}

pub(super) enum Pick {
    #[cfg_attr(not(feature = "sciex"), allow(dead_code))]
    Probe,
    Pos(Option<usize>),
    Id(Option<u32>),
}
