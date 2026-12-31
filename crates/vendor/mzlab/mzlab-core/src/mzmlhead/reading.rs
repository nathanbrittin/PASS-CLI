//! Whole-header and time-axis readers of `Mzml` that stream or decode only what they need (polarity of the header, time array of a chromatogram).

use super::*;
use crate::mzmlarray::Inflate;
use crate::spechead::{self, Groups};

/// `<binary>` or `<binary ...>`, not `<binaryDataArray`.
fn has_binary_tag(chunk: &[u8]) -> bool {
    let mut at = 0;
    while let Some(p) = find(chunk, b"<binary", at) {
        if matches!(
            chunk.get(p + 7),
            Some(b'>' | b' ' | b'\t' | b'\r' | b'\n' | b'/')
        ) {
            return true;
        }
        at = p + 7;
    }
    false
}

const GROUP_REF: &[u8] = b"referenceableParamGroupRef";

/// What `in_spans` hands each chromatogram to: the entry, its bytes and the file's param groups.
type Each<'a> = dyn FnMut(&Chrom, &[u8], &Groups) -> Result<()> + 'a;

impl<R: ReadAt> Mzml<R> {
    /// Polarity written in the header (used when a file has no scans, e.g. MRM): positive, negative, mixed or unknown.
    pub fn header_polarity(&mut self) -> Result<String> {
        const POS: &[u8] = b"accession=\"MS:1000130\"";
        const NEG: &[u8] = b"accession=\"MS:1000129\"";
        const BLOCK: u64 = 4 << 20;
        let total = self.size.min(MAX_REGION);
        let (mut pos, mut neg) = (false, false);
        let mut buf: Vec<u8> = vec![];
        let mut at = 0u64;
        // Blocks overlap by the longest needle minus one byte, so a match across a block edge is seen; the scan stops at `</run>` or when both are found.
        while at < total && !(pos && neg) {
            let end = (at + BLOCK).min(total);
            buf.extend_from_slice(&self.read(at, end)?);
            at = end;
            let mut lim = buf.len();
            let mut last = false;
            if let Some(e) = find(&buf, b"</run>", 0) {
                (lim, last) = (e, true);
            } else if at == total {
                (lim, last) = (buf.len().saturating_sub(1), true);
            }
            let h = part(&buf, 0, lim);
            pos |= find(h, POS, 0).is_some();
            neg |= find(h, NEG, 0).is_some();
            if last {
                break;
            }
            let keep = (POS.len() - 1).max(5).min(buf.len());
            buf.drain(..buf.len() - keep);
        }
        Ok(match (pos, neg) {
            (true, false) => "positive",
            (false, true) => "negative",
            (true, true) => "mixed",
            _ => "unknown",
        }
        .into())
    }

    /// The points and intensity unit of one trace, read together as in `chromatograms_with_unit`.
    /// As for `chromatogram`, propagate damage to the caller requesting this specific trace.
    pub fn chromatogram_with_unit(&mut self, c: &Chrom) -> Result<(Vec<f64>, Vec<f64>, String)> {
        let chunk = self.read(c.start, c.end)?;
        let groups = self.groups_of(&chunk)?;
        let mut unit = String::new();
        let (t, y) = trace_of(&chunk, c, &groups, true, Some(&mut unit))?;
        Ok((t, y, unit))
    }

    /// The time axis (minutes) of a chromatogram, decoding only the time array; `None` when the declared length does not equal the decoded one (the caller then reads both arrays).
    pub fn chromatogram_times(&mut self, c: &Chrom) -> Result<Option<Vec<f64>>> {
        let chunk = self.read(c.start, c.end)?;
        let groups = self.groups_of(&chunk)?;
        times_of(&chunk, c, &groups)
    }

    /// The param groups of the file and its draft flag when `chunk` refers to a group or holds arrays (read once from the header and kept), else
    /// none: a chunk with neither costs no read.
    pub(crate) fn groups_of(&mut self, chunk: &[u8]) -> Result<Groups> {
        if find(chunk, GROUP_REF, 0).is_none() && !has_binary_tag(chunk) {
            return Ok(Groups::new());
        }
        if self.groups.is_none() {
            let head = self.head()?;
            self.groups = Some(spechead::groups(&head));
        }
        Ok(self.groups.clone().unwrap_or_default())
    }

    /// The time axis of each chromatogram of `cs` (in file order), as `chromatogram_times` with the full read as fallback, handed to `each`.
    pub fn chromatograms_times(
        &mut self,
        cs: &[&Chrom],
        mut each: impl FnMut(Vec<f64>),
    ) -> Result<()> {
        self.in_spans(cs, &mut |c, chunk, groups| {
            each(match or_empty(times_of(chunk, c, groups))? {
                Some(t) => t,
                None => or_empty(pair_of(chunk, c, groups))?.0,
            });
            Ok(())
        })
    }

    /// (time in minutes, intensity) of each chromatogram of `cs` (in file order), as `chromatogram`, handed to `each`; none of one that is damaged.
    pub fn chromatograms_each(
        &mut self,
        cs: &[&Chrom],
        mut each: impl FnMut(&Chrom, (Vec<f64>, Vec<f64>)),
    ) -> Result<()> {
        self.in_spans(cs, &mut |c, chunk, groups| {
            each(c, or_empty(pair_of(chunk, c, groups))?);
            Ok(())
        })
    }

    /// Like `chromatograms_each`, with the intensity unit from the same decoded header.
    pub(crate) fn chromatograms_with_unit(
        &mut self,
        cs: &[&Chrom],
        mut each: impl FnMut(&Chrom, (Vec<f64>, Vec<f64>), &str),
    ) -> Result<()> {
        self.in_spans(cs, &mut |c, chunk, groups| {
            let mut unit = String::new();
            let pair = or_empty(trace_of(chunk, c, groups, true, Some(&mut unit)))?;
            each(c, pair, &unit);
            Ok(())
        })
    }

    /// Calls `f` with each chromatogram of `cs` and its bytes. Neighbouring chromatograms are read together in spans of at most `SPAN` bytes:
    /// a file of thousands of SRM traces costs a few reads, not one per trace (each read is a Blob slice in the site). A chromatogram longer
    /// than `SPAN`, or out of file order, is a span of its own, so it reads (and refuses) exactly as `read(c.start, c.end)`.
    /// `f` is a `dyn`: one copy for every caller (one call per chromatogram, not per point).
    fn in_spans(&mut self, cs: &[&Chrom], f: &mut Each) -> Result<()> {
        const SPAN: u64 = 16 << 20;
        let mut groups: Option<Groups> = None;
        let mut rest = cs;
        while let Some((first, more)) = rest.split_first() {
            let (a, mut b, mut prev, mut n) = (first.start, first.end, first.end, 1);
            for c in more {
                if c.start < prev || c.end.saturating_sub(a) > SPAN {
                    break;
                }
                b = b.max(c.end);
                prev = c.end;
                n += 1;
            }
            let (group, tail) = rest.split_at_checked(n).unwrap_or((rest, &[]));
            let span = self.read(a, b)?;
            for c in group {
                let lo = usize::try_from(c.start.saturating_sub(a))
                    .map_or(span.len(), |v| v.min(span.len()));
                let hi = usize::try_from(c.end.min(b).saturating_sub(a))
                    .map_or(span.len(), |v| v.clamp(lo, span.len()));
                let chunk = span.get(lo..hi).unwrap_or_default();
                // the arrays too: the root of a draft says their byte order
                if groups.is_none()
                    && (find(chunk, GROUP_REF, 0).is_some() || has_binary_tag(chunk))
                {
                    groups = Some(self.groups_of(chunk)?);
                }
                f(c, chunk, groups.as_ref().unwrap_or(&Groups::new()))?;
            }
            rest = tail;
        }
        Ok(())
    }
}

/// One damaged chromatogram of many has no points, as in the parse (which counts it): it never takes the others with it. An array another module
/// decodes stays an error, which routes the file there.
fn or_empty<T: Default>(r: Result<T>) -> Result<T> {
    r.or_else(|e| {
        let elsewhere = matches!(e.key, "err.file.numpress" | "err.file.zstd");
        if crate::readers::damages_one(&e) && !elsewhere {
            Ok(T::default())
        } else {
            Err(e)
        }
    })
}

/// The time axis (minutes) of one chromatogram from its bytes, `None` when the declared length is not the decoded one.
fn times_of(chunk: &[u8], c: &Chrom, groups: &Groups) -> Result<Option<Vec<f64>>> {
    let (t, _) = trace_of(chunk, c, groups, false, None)?;
    Ok((c.n == i64::try_from(t.len()).ok()).then_some(t))
}

/// (time in minutes, intensity) of a chromatogram from its bytes (`chunk` = start..end of the element).
pub(super) fn pair_of(chunk: &[u8], c: &Chrom, groups: &Groups) -> Result<(Vec<f64>, Vec<f64>)> {
    trace_of(chunk, c, groups, true, None)
}

/// The routine of the parse (`mzml::trace`) on the chromatogram's own header and arrays, so its terms, number types and time unit are the spectrum
/// path's. An array may inflate to at least `MIN_VALUES` values: the declared length of a PDA matrix chromatogram is shorter than its array.
fn trace_of(
    chunk: &[u8],
    c: &Chrom,
    groups: &Groups,
    with_y: bool,
    unit: Option<&mut String>,
) -> Result<(Vec<f64>, Vec<f64>)> {
    let head = spechead::parse_binary(&text(chunk), groups).unwrap_or_default();
    if let Some(out) = unit {
        *out = crate::mzml::unit_of(&head);
    }
    let limit =
        c.n.and_then(|n| usize::try_from(n).ok())
            .unwrap_or(0)
            .max(MIN_VALUES);
    crate::mzml::trace(head, c.index, limit, with_y, &mut Inflate::new())
}

#[cfg(test)]
#[path = "reading_tests.rs"]
mod tests;
