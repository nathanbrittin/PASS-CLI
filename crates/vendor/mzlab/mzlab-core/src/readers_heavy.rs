//! A profile sample whose index would be too large for a common disk: its scans are read as centroids before the index is written
//! (`readers_centroids`), and the room an index takes is told before a scan is decoded for it.
//!
//! A SWATH run of a TripleTOF packs a profile point in one or two bytes; the index and its scratch file take 36. The choice looks only at the
//! file, never at the free disk, so the site, the app and the CLI read one file one way. Guide: `docs/agenti/wiff-index-size.md`.

use std::sync::atomic::{AtomicU64, Ordering};

use crate::centroids::Over;
use crate::error::Result;
use crate::readers::{damages_one, Format, Reader};
use crate::readers_centroids::Centroidato;

/// Bytes of one point in the index: m/z in 64 bits, a count in 32 (`mzidx-narrow.md`), the number of its scan.
pub const IN_INDEX: u64 = 16;
/// Bytes of one point in the scratch file of the build (`mzidx_spill`).
pub const IN_SCRATCH: u64 = 20;
/// An index of profile points larger than this is made of centroids.
pub const MOST: u64 = 4 << 30;
/// Threshold of the peak picking, in sigma, in place of the usual 3: a TOF counts few ions for a fragment, and no profile is left to look at again.
/// Against the centroids of the maker, 3 lost a third of the peaks just under the tallest hundredth of an MS2 scan (`docs/agenti/wiff-index-size.md`).
/// The search of peptides in a profile index takes the same value (`pepdia::peaks`).
const THRESHOLD: f64 = 1.2;
static LIMIT: AtomicU64 = AtomicU64::new(MOST);

/// Another limit in place of `MOST`, for the tests: a synthetic run is far below it.
pub fn set_most(bytes: u64) {
    LIMIT.store(bytes, Ordering::Relaxed);
}

fn most() -> u64 {
    LIMIT.load(Ordering::Relaxed)
}

/// Below this many bytes of scan blocks no scan is looked at: a point takes at least half a byte in the file.
fn small() -> u64 {
    most() / IN_INDEX / 2
}
/// Scans looked at, equally spaced.
const LOOK: usize = 64;

/// The points of sample `c` as `l` gives them, from the points per byte of `LOOK` spaced scans and the bytes of all the blocks; `None` when the
/// reader does not say how long its blocks are, or none can be read.
pub fn points(l: &mut dyn Reader, c: usize) -> Result<Option<u64>> {
    let long = |e: &crate::readers::ScanEntry| e.position.map_or(0, |p| u64::from(p.length));
    let lengths: Vec<u64> = l.index_without_tic(c)?.iter().map(long).collect();
    let all: u64 = lengths.iter().sum();
    let n = lengths.len().min(LOOK);
    let (mut seen, mut bytes) = (0u64, 0u64);
    for k in (0..n).map(|i| i * lengths.len() / n) {
        match l.scan(c, k) {
            Ok(s) => {
                seen += s.mz.len() as u64;
                bytes += lengths[k];
            }
            Err(e) if damages_one(&e) => {}
            Err(e) => return Err(e),
        }
    }
    Ok((bytes > 0).then(|| (u128::from(seen) * u128::from(all) / u128::from(bytes)) as u64))
}

/// Would the profile points of sample `c` of a SCIEX file make an index above `MOST`? Other formats keep what their files hold.
pub(crate) fn too_heavy(l: &mut dyn Reader, c: usize) -> Result<bool> {
    if l.format() != Format::SciexWiff || blocks(l, c)? < small() {
        return Ok(false);
    }
    Ok(points(l, c)?.is_some_and(|n| n.saturating_mul(IN_INDEX) > most()))
}

/// The bytes of the scan blocks of sample `c`.
fn blocks(l: &mut dyn Reader, c: usize) -> Result<u64> {
    let v = l.index_without_tic(c)?;
    Ok(v.iter()
        .filter_map(|e| e.position)
        .map(|p| u64::from(p.length))
        .sum())
}

/// Bytes of disk of the index of sample `c` and of the scratch file of its build, when they are worth asking for: `None` for a small file or one
/// whose blocks have no length. `l` is the reader the index is made from, so centroids count as centroids. `budget`: the peaks kept in memory.
pub fn disk_bytes(l: &mut dyn Reader, c: usize, budget: usize) -> Result<Option<(u64, u64)>> {
    if l.format() != Format::SciexWiff || blocks(l, c)? < small() {
        return Ok(None);
    }
    Ok(points(l, c)?.map(|n| {
        // the peaks of the first pass stay in memory up to a quarter of the budget (`mzidx::First`)
        let scratch = n.saturating_mul(24) > budget as u64 / 4;
        let on_disk = if scratch { IN_SCRATCH } else { 0 };
        (n.saturating_mul(IN_INDEX), n.saturating_mul(on_disk))
    }))
}

/// What the peak picking of a too heavy run takes in place of its estimate.
pub fn picking() -> Over {
    Over {
        threshold: Some(THRESHOLD),
        ..Over::default()
    }
}

/// `l` with the profile scans of its too heavy samples as centroids; the other samples, and every other format, are the reader's.
pub fn fitted(l: Box<dyn Reader>) -> Box<dyn Reader> {
    if l.format() == Format::SciexWiff {
        Box::new(Centroidato::only_heavy(l))
    } else {
        l
    }
}
