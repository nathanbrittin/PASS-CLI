//! An mzML that holds an MRM run as spectra (`MS:1000583`, what `msconvert --srmAsSpectra` writes). `srm::SrmFromScans` builds the transitions from
//! scans whose filter says SRM: such a file is sent to the reader it wraps, and a scan with no filter text is named here.

use mzlab_core::error::Result;
use mzlab_core::idxread::ReadAt;
use mzlab_core::readers::{FileSet, ScanEntry};
use mzlab_core::window::Windowed;

const TERM: &str = "accession=\"MS:1000583\"";
/// An element of the drafts before mzML 1.0, which the engine reads by itself (their arrays are big-endian).
const DRAFT: &str = "<spectrumDescription";
/// The bytes of the end of the file that name its chromatograms (the index, or the last of them).
const TAIL: u64 = 64 << 10;
/// A header longer than this is not looked at past here: the term is among its first ones.
const HEAD: usize = 2 << 10;

/// Whether member `i`, whose first bytes are `head`, has SRM spectra and no SRM chromatogram. One with both (the mzML of a TSQ written by mzLab) needs no help, a draft neither.
pub(super) fn alone(fs: &mut FileSet, i: usize, head: &str) -> bool {
    let Some(first) = head
        .find("<spectrum ")
        .filter(|a| head[*a..].contains(TERM) && !head.contains(DRAFT))
    else {
        return false;
    };
    let Some(m) = fs.members.get_mut(i) else {
        return false;
    };
    // the head of the file lists what it holds, with the same terms
    let from = m.dim.saturating_sub(TAIL).max(first as u64).min(m.dim);
    let mut tail = vec![0u8; (m.dim - from) as usize];
    if m.data.read_at(from, &mut tail).is_err() {
        return false;
    }
    let tail = String::from_utf8_lossy(&tail);
    !tail.contains("SRM SIC ") && !tail.contains("accession=\"MS:1001473\"")
}

/// Puts `SRM` in front of the filter of the SRM spectra whose filter does not say it (Shimadzu, Agilent, SCIEX), as the mzXML reader does.
pub(super) fn name_them(data: &mut dyn ReadAt, dim: u64, index: &mut [ScanEntry]) -> Result<()> {
    let mut data = data;
    let mut r = Windowed::new(&mut data, dim);
    let mut head = [0u8; HEAD];
    let mut srm = |e: &ScanEntry| -> Result<bool> {
        let Some(p) = e.position else {
            return Ok(false);
        };
        let b = &mut head[..HEAD.min(p.length as usize)];
        r.read_at(p.offset, b)?;
        Ok(b.windows(TERM.len()).any(|w| w == TERM.as_bytes()))
    };
    // most files have none: the first MS2 scan tells
    let Some(first) = index.iter().position(|e| e.livello == 2) else {
        return Ok(());
    };
    if !srm(&index[first])? {
        return Ok(());
    }
    for e in &mut index[first..] {
        if e.livello == 2 && !crate::srm::srm_filter(&e.filtro) && srm(e)? {
            e.filtro = format!("SRM {}", e.filtro).trim_end().to_string();
        }
    }
    Ok(())
}

#[cfg(test)]
#[path = "srm_spectra_tests.rs"]
mod tests;
