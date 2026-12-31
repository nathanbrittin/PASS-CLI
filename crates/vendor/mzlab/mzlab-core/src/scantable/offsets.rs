//! The offsets of the spectra in the index list of an mzML.

use super::source::{find, is_spectrum_tag, Source};
use crate::error::Result;
use crate::idxread::ReadAt;

/// Largest index list that is read (128 MiB, about 3 million scans); a longer one is taken as a stale offset and the file is walked.
const INDEX_LIST_CAP: u64 = 128 << 20;

impl<R: ReadAt> Source<'_, R> {
    /// Whether the first and the last offset of a list start a `<spectrum` tag.
    fn starts_spectra(&mut self, offs: &[u64]) -> Result<bool> {
        for o in [offs[0], *offs.last().unwrap()] {
            if o + 10 > self.size || !is_spectrum_tag(&self.read(o, o + 10)?) {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// `_spectrum_offsets`
    pub(super) fn offsets(&mut self) -> Result<Option<Vec<u64>>> {
        let n = self.size;
        let tail = self.read(n.saturating_sub(2048), n)?;
        let Some(p) = find(&tail, b"<indexListOffset>") else {
            return Ok(None);
        };
        let after = &tail[p + 17..];
        let digits: Vec<u8> = after
            .iter()
            .copied()
            .skip_while(|c| c.is_ascii_whitespace())
            .take_while(|c| c.is_ascii_digit())
            .collect();
        let Ok(off) = std::str::from_utf8(&digits).unwrap_or("").parse::<u64>() else {
            return Ok(None);
        };
        // a real list is a few dozen bytes per scan; a stale offset near the start would read the whole file
        if off >= n || n - off > INDEX_LIST_CAP {
            return Ok(None);
        }
        let blob = self.read(off, n)?;
        let Some(a) = find(&blob, b"<index name=\"spectrum\"") else {
            return Ok(None);
        };
        let Some(gt) = blob[a..].iter().position(|c| *c == b'>') else {
            return Ok(None);
        };
        let body = &blob[a + gt + 1..];
        let end = find(body, b"</index>").unwrap_or(body.len());
        let body = &body[..end];
        let mut offs = Vec::new();
        let mut i = 0;
        while let Some(p) = find(&body[i..], b"<offset") {
            let s = i + p;
            let Some(g) = body[s..].iter().position(|c| *c == b'>') else {
                break;
            };
            let t: Vec<u8> = body[s + g + 1..]
                .iter()
                .copied()
                .skip_while(|c| c.is_ascii_whitespace())
                .take_while(|c| c.is_ascii_digit())
                .collect();
            if let Ok(v) = std::str::from_utf8(&t).unwrap_or("").parse::<u64>() {
                offs.push(v);
            }
            i = s + g + 1;
        }
        if offs.is_empty() || offs.windows(2).any(|w| w[1] <= w[0]) {
            return Ok(None);
        }
        if !self.starts_spectra(&offs)? {
            return Ok(None);
        }
        Ok(Some(offs))
    }
}
