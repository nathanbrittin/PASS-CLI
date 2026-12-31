//! Opening the container of a `.wiff`: a pair is read by sector (its size is mostly detector traces and the streams of samples nobody asked for); a copy cut short is refused whole (`err.file.wiffTruncated`).

use super::Ole;
use crate::error::{Error, Result};

/// The container of a `.wiff`; one cut short (sectors its header or its FAT use lie past the end) is refused whole: its streams would read empty or short,
/// so the samples, the index or the method would be missing unsaid.
pub fn container(wiff: Vec<u8>, name: &str) -> Result<Ole> {
    container_within(wiff, name, &crate::readers::Limits::held())
}

/// `container` bounded by `limits`: a file past the memory budget is told as such, not as a file that is not a `.wiff`.
pub fn container_within(wiff: Vec<u8>, name: &str, limits: &crate::readers::Limits) -> Result<Ole> {
    let size = wiff.len() as u64;
    let cut = Ole::header_cut(&wiff);
    finish(Ole::open(wiff, name, limits), cut, name, size, false)
}

/// `container_within` over a file read by sector (`Ole::open_at`): a `.wiff` bigger than the memory budget opens, and only the streams asked for are read.
pub fn container_at(
    mut src: Box<dyn crate::idxread::ReadAt>,
    len: u64,
    name: &str,
    limits: &crate::readers::Limits,
) -> Result<Ole> {
    let cut = Ole::header_cut_at(&mut src, len);
    finish(Ole::open_at(src, len, name, limits), cut, name, len, false)
}

/// `container_at` for the reader of a pair: a copy cut short whose header, directory and FAT are whole opens, and the streams past the cut read short
/// (`Ole::lost_streams`, told as `warn.file.truncated` by the reader); so does one whose end was never written (`Ole::open_written`). One whose header, directory or FAT is cut is still refused (`err.file.wiffTruncated`).
pub fn container_partial(
    mut src: Box<dyn crate::idxread::ReadAt>,
    len: u64,
    name: &str,
    limits: &crate::readers::Limits,
) -> Result<Ole> {
    // a copy of the right length whose end is zeros needs all of its length (a file of another format is not one: it has no OLE2 magic)
    let ole = Ole::header_cut_at(&mut src, 8).is_some();
    let held = if ole {
        crate::ole::written(&mut *src, len)
    } else {
        len
    };
    let cut = Ole::header_cut_at(&mut src, len).or((held < len).then_some(len));
    finish(
        Ole::open_written(src, len, name, limits, always_written),
        cut,
        name,
        held,
        true,
    )
}

/// The streams an instrument fills to their last row, and where that row starts: the scan index of each sample, the table of the samples, the matrix of a DAD.
fn always_written(ole: &Ole) -> Vec<(String, usize)> {
    let rows = |p: &str| {
        let row = match p.rsplit('/').next()? {
            "Idx" => 54,
            "SampleIdxTable" => 16,
            _ => return None,
        };
        let size = usize::try_from(ole.size_of(p)?).ok()?;
        // a header of 32 bytes comes before the rows
        (size >= 32 + row).then(|| (p.to_string(), size - row))
    };
    let tables = ole.paths_list().filter_map(rows);
    tables.chain(dad_rows(ole)).collect()
}

/// The last row of each DAD matrix: a row for every time its header gives, then some zeros.
fn dad_rows(ole: &Ole) -> impl Iterator<Item = (String, usize)> + '_ {
    let u32_at = |h: &[u8], at: usize| -> Option<usize> {
        let b = h.get(at..at + 4)?.try_into().ok()?;
        usize::try_from(u32::from_le_bytes(b)).ok()
    };
    let headers = ole
        .paths_list()
        .filter(|p| p.ends_with("/DAD/DADSampleHeader"));
    headers.filter_map(move |p| {
        let h = ole.read(p)?;
        let (times, wavelengths) = (u32_at(&h, 34)?, u32_at(&h, 38)?);
        let rows = times.checked_sub(1)?.checked_mul(wavelengths)?;
        let at = rows.checked_mul(4)?.checked_add(32)?;
        Some((p.replace("DADSampleHeader", "DADRealTimeData"), at))
    })
}

#[inline(never)]
fn finish(ole: Result<Ole>, cut: Option<u64>, name: &str, size: u64, partial: bool) -> Result<Ole> {
    let ole = ole.map_err(|e| match cut {
        _ if e.key == Error::memory_budget().key || e.key == "error.fixedLimit" => e,
        Some(needed) => truncated(name, size, needed),
        None => Error::new("err.file.notWiff").with("name", name),
    })?;
    match ole.cut_short() {
        Some(needed) if !partial => Err(truncated(name, size, needed)),
        _ => Ok(ole),
    }
}

/// `size` is what the copy holds, up to the end that was never written.
pub(super) fn truncated(name: &str, size: u64, needed: u64) -> Error {
    Error::new("err.file.wiffTruncated")
        .with("name", name)
        .with("size", size)
        .with("needed", needed)
}

/// The container of member `m` of a pair, read by sector: whatever its size, only the streams asked for are read. A SHA-1 the member already carries (taken
/// during the copy) saves reading the whole file for it.
pub(super) fn open_member(
    m: &mut crate::readers::Member,
    name: &str,
    limits: &crate::readers::Limits,
) -> Result<Ole> {
    let known = m.sha1.take().filter(|h| !h.is_empty());
    let (len, src) = (
        m.dim,
        std::mem::replace(&mut m.data, Box::new(Vec::<u8>::new())),
    );
    Ok(container_partial(src, len, name, limits)?.with_sha1(known))
}

#[cfg(test)]
#[path = "container_partial_tests.rs"]
mod partial_tests;
