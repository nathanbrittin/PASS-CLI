//! Whether the list of offsets of an mzML names every spectrum: a list that skips one (a file cut or edited by hand with its index left as it was) would
//! give a table with fewer rows than the spectra the engine reads, and the file would be refused. Such a list is set aside and the file is walked.

use super::source::{closing, find_spectrum, Source};
use crate::error::Result;
use crate::idxread::ReadAt;

/// The `index` attribute of the `<spectrum` tag at the start of `h`, when it has one.
#[cfg_attr(target_arch = "wasm32", inline(never))]
pub(super) fn index_attr(h: &[u8]) -> Option<usize> {
    let mut tag = h.strip_prefix(b"<spectrum")?;
    while tag.first()?.is_ascii_whitespace() {
        tag = tag.trim_ascii_start();
        let end = tag
            .iter()
            .position(|c| c.is_ascii_whitespace() || matches!(c, b'=' | b'>'))?;
        let name = &tag[..end];
        let value = tag[end..]
            .trim_ascii_start()
            .strip_prefix(b"=")?
            .trim_ascii_start();
        let (&quote, rest) = value.split_first()?;
        if !matches!(quote, b'\'' | b'"') {
            return None;
        }
        let close = rest.iter().position(|&b| b == quote)?;
        if name == b"index" {
            return std::str::from_utf8(rest[..close].trim_ascii())
                .ok()?
                .parse()
                .ok();
        }
        tag = &rest[close + 1..];
    }
    None
}

/// Whether the `index` of the `i`-th listed spectrum says that the list skipped one: the attributes must follow the list (from whatever the first is).
pub(super) fn skipped(first: &mut Option<usize>, i: usize, h: &[u8]) -> bool {
    let Some(k) = index_attr(h) else {
        // A missing or encoded index cannot prove continuity. Walk the file.
        return true;
    };
    let base = *first.get_or_insert(k);
    k.checked_sub(base) != Some(i)
}

/// Whether a spectrum starts after `from` (the end of the last listed one) before the spectrum list closes.
pub(super) fn more_after<R: ReadAt>(src: &mut Source<'_, R>, from: u64) -> Result<bool> {
    let chunk = src.read(from, from + (64 << 10))?;
    let stop = closing(&chunk, b"</spectrumList").unwrap_or(chunk.len());
    // No closing tag in the window means the index has not established completeness.
    let more = stop == chunk.len() || find_spectrum(&chunk[..stop]).is_some();
    src.give(chunk);
    Ok(more)
}

/// Trust the first offset only when the list opener directly precedes it.
/// Ambiguous gaps (long whitespace, comments or missing tags) use the full walk.
pub(super) fn one_before<R: ReadAt>(src: &mut Source<'_, R>, first: u64) -> Result<bool> {
    let chunk = src.read(first.saturating_sub(4096), first)?;
    let start = chunk.iter().rposition(|&b| b == b'<');
    let first_ok = start.is_some_and(|at| {
        let tag = &chunk[at..];
        tag.starts_with(b"<spectrumList")
            && tag
                .get(13)
                .is_some_and(|b| b.is_ascii_whitespace() || *b == b'>')
            && tag
                .iter()
                .position(|&b| b == b'>')
                .is_some_and(|end| tag[end + 1..].iter().all(u8::is_ascii_whitespace))
    });
    src.give(chunk);
    Ok(!first_ok)
}

/// The tail can start inside a comment, PI or CDATA. Work back from the
/// next listed opener. Any gap other than whitespace needs a full XML walk.
pub(super) fn tail_end(tail: &[u8]) -> Option<usize> {
    let end = tail.trim_ascii_end();
    end.strip_suffix(b">")?
        .trim_ascii_end()
        .strip_suffix(b"</spectrum")?;
    Some(end.len())
}

/// Byte after the first spectrum end tag following the last listed offset.
pub(super) fn end_tag<R: ReadAt>(src: &mut Source<'_, R>, from: u64) -> Result<Option<u64>> {
    Ok(src
        .close_span(from + 1, super::source::SPECTRUM_END)?
        .map(|(_, end)| end))
}

#[test]
fn uncertain_offsets_need_a_walk() {
    let mut bytes =
        br#"<spectrumList count="2"><spectrum index="0"></spectrum><!-- gap -->"#.to_vec();
    let first = bytes.len() as u64;
    bytes.extend_from_slice(&[b' '; 65537]);
    bytes.extend_from_slice(br#"<spectrum index="1"></spectrum></spectrumList>"#);
    let mut src = Source {
        size: bytes.len() as u64,
        r: &mut bytes,
        spare: Vec::new(),
    };
    assert!(one_before(&mut src, first).unwrap());
    assert!(more_after(&mut src, first).unwrap());
}
