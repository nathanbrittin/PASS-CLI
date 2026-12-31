//! `Mzml::chromatograms` read in windows: the chromatograms of an MRM file are the whole file, so the list is searched window by window
//! instead of in one buffer as large as the file (which also capped such files at `MAX_REGION`).

use super::tags::find_tag;
use super::{chrom_of, find, part, text, Chrom, Mzml};
use crate::error::Result;
use crate::idxread::ReadAt;

/// Bytes read at a time; a window grows (doubling) only while one chromatogram does not fit in it.
pub(super) const WINDOW: u64 = 4 << 20;

/// The header of every `<chromatogram>` from `scans_end` on, as the search over `scans_end..size` in one buffer finds them; of a file that lists its
/// chromatograms before its spectra (another order than the schema's), the ones of that list.
pub(super) fn chromatograms<R: ReadAt>(m: &mut Mzml<R>, scans_end: u64) -> Result<Vec<Chrom>> {
    let out = search(m, scans_end, false)?;
    if scans_end > 0
        && out.is_empty()
        && let Some(at) = list_before_spectra(m)?
    {
        return search(m, at, true);
    }
    Ok(out)
}

/// Where a `<chromatogramList` that comes before the spectra starts: right after the `<run` tag.
fn list_before_spectra<R: ReadAt>(m: &mut Mzml<R>) -> Result<Option<u64>> {
    let head = m.until_run(3000)?;
    let Some(run) = find_tag(&head, b"<run", 0) else {
        return Ok(None);
    };
    let list = find_tag(&head, b"<chromatogramList", run);
    let spectra = find_tag(&head, b"<spectrumList", run);
    Ok(list
        .filter(|&c| spectra.is_none_or(|s| c < s))
        .map(|c| c as u64))
}

/// The chromatograms from `at` on, up to the end of the file or, when `one`, of their list.
fn search<R: ReadAt>(m: &mut Mzml<R>, at: u64, one: bool) -> Result<Vec<Chrom>> {
    let mut out: Vec<Chrom> = vec![];
    let (mut at, mut len) = (at, WINDOW);
    while at < m.size {
        let end = at.saturating_add(len).min(m.size);
        let region = m.read(at, end)?;
        let mut pos = 0usize;
        let mut cut = None;
        while let Some(a) = find_tag(&region, b"<chromatogram", pos) {
            let Some(b) = find(&region, b"</chromatogram>", a) else {
                cut = Some(a);
                break;
            };
            let c = find(part(&region, 0, b), b"<binaryDataArrayList", a);
            let h = text(part(&region, a, c.unwrap_or(b)));
            let groups = m.groups_of(part(&region, a, c.unwrap_or(b)))?;
            out.push(chrom_of(
                &h,
                out.len(),
                at + a as u64,
                at + (b + 15) as u64,
                &groups,
            ));
            pos = b + 1;
        }
        if end >= m.size
            || (one && cut.is_none() && find(&region, b"</chromatogramList>", pos).is_some())
        {
            break;
        }
        match cut {
            // one chromatogram longer than the window: the same start, a window twice as long
            Some(0) => len = len.saturating_mul(2),
            Some(a) => (at, len) = (at + a as u64, WINDOW),
            // far enough back that an opening tag cut by the end of this window is seen whole in the next
            None => (at, len) = ((at + pos as u64).max(end - 13), WINDOW),
        }
    }
    Ok(out)
}

#[cfg(test)]
#[path = "windows_tests.rs"]
mod tests;
