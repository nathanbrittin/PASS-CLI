//! A run whose start is overwritten: the records after the damage are found by their markers, and of the acquisition header what survived is kept.
//! The pointers, the strings (instrument, software, sample) and the start time are in the lost part; each spectrum has its own calibration.

use super::listing::Leading;
use super::records::{self as rec, Acquisition, Source};
use super::{broken, u32_at};
use mzlab_core::error::Result;
use mzlab_core::readers::Limits;

/// The acquisition header is tens of kB; the first segment is searched this far.
const SEARCH: u64 = 4 << 20;

/// What `Leading::read` would give, from the first segment (else the first spectrum) that another record follows.
pub fn leading(src: &mut Source, limits: &Limits) -> Result<Leading> {
    let mut b = vec![0u8; SEARCH.min(src.dim) as usize];
    src.data.read_at(0, &mut b)?;
    let end = first(src, &b, rec::SEGMENT, limits)
        .or_else(|| first(src, &b, rec::SPECTRUM, limits))
        .ok_or_else(|| broken("no record after the start"))?;
    Ok(Leading {
        writer: None,
        serial: None,
        acquisition: survived(&b[..end]),
        end: end as u64,
    })
}

/// Where the first record `tag` of `b` starts that leads to another record.
fn first(src: &mut Source, b: &[u8], tag: u32, limits: &Limits) -> Option<usize> {
    let mark = tag.to_le_bytes();
    (0..b.len().saturating_sub(7)).find(|&i| {
        b[i + 4..i + 8] == mark
            && src
                .head(i as u64, limits)
                .and_then(|(len, _)| src.head(i as u64 + len, limits))
                .is_ok()
    })
}

/// The reference calibrations and the variables at the end of the header `b`: both are chains that must end exactly where the next part starts.
fn survived(b: &[u8]) -> Acquisition {
    let mark = rec::CALIBRATION.to_le_bytes();
    let mut a = Acquisition::default();
    let mut end = b.len();
    // the references, the last first
    while let Some((at, len)) = (0..end.saturating_sub(12))
        .rev()
        .take(1 << 10)
        .find(|&i| b[i + 4..i + 8] == mark)
        .and_then(|i| Some((i, u32_at(b, i)? as usize)))
        .filter(|&(i, len)| len > 12 && i + len == end)
    {
        a.references.insert(0, b[at + 12..at + len].to_vec());
        end = at;
    }
    a.definitions = rec::definitions_filling(&b[..end]).unwrap_or_default();
    a
}
