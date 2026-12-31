//! Reads of the scan table: blocks of the source (a block given back is filled again, not zeroed) and the search of a tag in them.

use crate::error::{Error, Result};
use crate::idxread::ReadAt;

/// Each spectrum's `[start, end)` and header text. Offsets come from the `indexList` when the file has a valid one, else the file is walked.
pub(super) struct Source<'a, R: ReadAt> {
    pub(super) r: &'a mut R,
    pub(super) size: u64,
    /// A block given back (`give`): the next `read` fills it instead of zeroing a new one.
    pub(super) spare: Vec<u8>,
}

impl<R: ReadAt> Source<'_, R> {
    pub(super) fn read(&mut self, a: u64, b: u64) -> Result<Vec<u8>> {
        let n = b.min(self.size).saturating_sub(a) as usize;
        let mut v = std::mem::take(&mut self.spare);
        if v.len() >= n {
            v.truncate(n);
        } else {
            v.try_reserve_exact(n - v.len())
                .map_err(|_| Error::memory_budget())?;
            v.resize(n, 0);
        }
        self.r.read_at(a, &mut v)?;
        Ok(v)
    }

    /// `read` in pieces of 1 MB: how a page reads a file.
    pub(super) fn read_long(&mut self, a: u64, b: u64) -> Result<Vec<u8>> {
        let mut all = Vec::new();
        for at in (a..b).step_by(1 << 20) {
            let piece = self.read(at, b.min(at + (1 << 20)))?;
            all.extend_from_slice(&piece);
            self.give(piece);
        }
        Ok(all)
    }

    /// Only a short count needs this pass over the tail. Use the same XML-aware
    /// search as the walk, including when a comment or the end tag spans blocks.
    pub(super) fn mzml_closed(&mut self, from: u64) -> Result<bool> {
        Ok(self.close_span(from, b"</mzML")?.is_some())
    }

    /// XML-aware end tag, including whitespace and delimiters across blocks. For `SPECTRUM_END` also the next opener, an empty span where it starts.
    /// No matter how long the binary arrays are, only a block is searched at a time.
    pub(super) fn close_span(&mut self, from: u64, tag: &[u8]) -> Result<Option<(u64, u64)>> {
        let (mut buf, mut off, mut pos) = (Vec::new(), from, from);
        while let Some(at) = self.next_markup(&mut buf, &mut off, pos, Some(tag))? {
            if buf.get((at - off) as usize + 1) == Some(&b's') {
                return Ok(Some((at, at)));
            }
            let mut start = (at - off) as usize + tag.len();
            loop {
                if let Some(i) = buf[start..].iter().position(|b| !b.is_ascii_whitespace()) {
                    pos = off + (start + i) as u64;
                    if buf[start + i] == b'>' {
                        return Ok(Some((at, pos + 1)));
                    }
                    break;
                }
                off += buf.len() as u64;
                if off >= self.size {
                    return Ok(None);
                }
                self.give(buf);
                buf = self.read(off, off.saturating_add(1 << 16))?;
                start = 0;
            }
        }
        Ok(None)
    }

    pub(super) fn next_markup(
        &mut self,
        buf: &mut Vec<u8>,
        off: &mut u64,
        mut pos: u64,
        close: Option<&[u8]>,
    ) -> Result<Option<u64>> {
        let mut state = XmlState::default();
        while pos < self.size {
            let end = *off + buf.len() as u64;
            if (*off..end).contains(&pos) {
                let (consumed, found) = scan(&buf[(pos - *off) as usize..], &mut state, close);
                pos += consumed as u64;
                if found {
                    return Ok(Some(pos));
                }
                if end >= self.size {
                    break;
                }
            }
            let old = std::mem::replace(buf, self.read(pos, pos + (1 << 20))?);
            self.give(old);
            *off = pos;
        }
        Ok(None)
    }

    /// Keeps a block that is no longer needed for the next `read`.
    pub(super) fn give(&mut self, v: Vec<u8>) {
        if v.len() > self.spare.len() {
            self.spare = v;
        }
    }
}

/// Start of the next element named `tag` (`b"<spectrum"`): the name must be followed by XML white space, so `<spectrumList` does not count.
pub(super) fn find_tag(h: &[u8], tag: &[u8]) -> Option<usize> {
    let mut at = 0;
    while let Some(p) = find(h.get(at..)?, tag) {
        let p = at + p;
        if h.get(p + tag.len())
            .is_some_and(|c| matches!(c, b' ' | b'\t' | b'\r' | b'\n'))
        {
            return Some(p);
        }
        at = p + 1;
    }
    None
}

/// A partial comment or processing instruction requires a larger read.
pub(super) fn closing(h: &[u8], tag: &[u8]) -> Option<usize> {
    let (at, found) = scan(h, &mut XmlState::default(), Some(tag));
    found.then_some(at)
}

/// The end tag of a spectrum. A search for it also stops at the next `<spectrum`: a spectrum that lost its end tag ends there, it never takes the
/// peaks of the one after it.
pub(super) const SPECTRUM_END: &[u8] = b"</spectrum";

/// Byte range of the end tag of the spectrum at the start of `h`, including optional XML whitespace before the closing bracket, or the empty range
/// where the next spectrum starts. A split tag needs a larger read.
pub(super) fn spectrum_end(h: &[u8]) -> Option<(usize, usize)> {
    // past its own opener
    let mut at = usize::from(h.get(..10).is_some_and(is_spectrum_tag));
    loop {
        let start = at + closing(h.get(at..)?, SPECTRUM_END)?;
        if h.get(start + 1) == Some(&b's') {
            return Some((start, start));
        }
        at = start + SPECTRUM_END.len();
        while matches!(h.get(at), Some(b' ' | b'\t' | b'\r' | b'\n')) {
            at += 1;
        }
        if *h.get(at)? == b'>' {
            return Some((start, at + 1));
        }
    }
}

pub(super) fn find_spectrum(h: &[u8]) -> Option<usize> {
    let (at, found) = scan(h, &mut XmlState::default(), None);
    found.then_some(at)
}

#[derive(Default)]
struct XmlState {
    skip_until: Option<&'static [u8]>,
    doctype: bool,
    subset: bool,
}

/// Locate the requested close or the next spectrum opener. Keep the active XML
/// terminator across blocks, leaving any partial delimiter for the next read.
fn scan(h: &[u8], state: &mut XmlState, close: Option<&[u8]>) -> (usize, bool) {
    let mut at = 0;
    loop {
        let rest = &h[at..];
        if let Some(term) = state.skip_until {
            let Some(end) = find(rest, term) else {
                return (at + rest.len().saturating_sub(term.len() - 1), false);
            };
            at += end + term.len();
            state.skip_until = None;
            continue;
        }
        // A DOCTYPE can contain quoted tag text, comments and instructions.
        // Consume its internal subset without expanding any entities.
        if state.doctype {
            match rest.first() {
                None => return (at, false),
                Some(b'<') if rest.len() < 4 => return (at, false),
                Some(b'<') if rest.starts_with(b"<!--") => {
                    state.skip_until = Some(b"-->");
                    at += 4;
                    continue;
                }
                Some(b'<') if rest.starts_with(b"<?") => {
                    state.skip_until = Some(b"?>");
                    at += 2;
                    continue;
                }
                Some(b'"') => state.skip_until = Some(b"\""),
                Some(b'\'') => state.skip_until = Some(b"'"),
                Some(b'[') => state.subset = true,
                Some(b']') => state.subset = false,
                Some(b'>') if !state.subset => state.doctype = false,
                _ => {}
            }
            at += 1;
            continue;
        }
        let Some(p) = find(rest, b"<") else {
            return (h.len(), false);
        };
        at += p;
        let start = &h[at..];
        if start.starts_with(b"<!--") {
            state.skip_until = Some(b"-->");
            at += 4;
        } else if start.starts_with(b"<?") {
            state.skip_until = Some(b"?>");
            at += 2;
        } else if start.starts_with(b"<![CDATA[") {
            state.skip_until = Some(b"]]>");
            at += 9;
        } else if start.starts_with(b"<!DOCTYPE") {
            state.doctype = true;
            at += 9;
        } else if let Some(tag) = close {
            let item = tag == SPECTRUM_END;
            if start.starts_with(tag) || (item && start.get(..10).is_some_and(is_spectrum_tag)) {
                return (at, true);
            }
            if tag.starts_with(start)
                || (item && start.len() < 10 && b"<spectrum".starts_with(start))
                || b"<!--".starts_with(start)
                || b"<![CDATA[".starts_with(start)
                || b"<!DOCTYPE".starts_with(start)
            {
                return (at, false);
            }
            at += 1;
        } else if start.len() < 10 {
            return (at, false);
        } else if is_spectrum_tag(&start[..10]) {
            return (at, true);
        } else {
            at += 1;
        }
    }
}

/// Whether `h` (10 bytes) is the start of a `<spectrum` element.
pub(super) fn is_spectrum_tag(h: &[u8]) -> bool {
    h.len() == 10 && find_tag(h, b"<spectrum") == Some(0)
}

/// Where `pat` first is in `h`.
pub(super) fn find(h: &[u8], pat: &[u8]) -> Option<usize> {
    let (&first, rest) = pat.split_first()?;
    let last = h.len().checked_sub(pat.len())?;
    let mut i = 0;
    while i <= last {
        i += first_byte(h.get(i..=last)?, first)?;
        if h.get(i + 1..i + pat.len()) == Some(rest) {
            return Some(i);
        }
        i += 1;
    }
    None
}

/// Where `b` first is in `h`. The walk of a file crosses whole arrays of base64 (where `<` never is) looking for a tag: blocks of 32 bytes
/// compared with no early exit, so the compiler can use vector compares (SSE/AVX, wasm simd128).
fn first_byte(h: &[u8], b: u8) -> Option<usize> {
    let (blocks, tail) = h.as_chunks::<32>();
    for (k, blk) in blocks.iter().enumerate() {
        if blk.iter().fold(0u8, |acc, &c| acc | u8::from(c == b)) != 0 {
            return blk.iter().position(|&c| c == b).map(|p| k * 32 + p);
        }
    }
    tail.iter()
        .position(|&c| c == b)
        .map(|p| blocks.len() * 32 + p)
}
