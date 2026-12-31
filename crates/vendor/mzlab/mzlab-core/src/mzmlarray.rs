//! Decoding of one binary data array of an mzML: base64, zlib (one `Decompress` and one buffer reused by the whole parse) and the number type.
//! Errors are those of the reader before this module: `err.file.base64`, `err.file.zlib` (with the `flate2::read` messages), `error.memoryBudget`.

use std::io::ErrorKind;

use base64::Engine;
use flate2::{Decompress, FlushDecompress, Status};

use crate::error::{Error, Result};
use crate::numarray::Num;

/// What a caller keeps of a decoded array: the other width is never allocated.
#[derive(Clone, Copy, PartialEq)]
pub(crate) enum Want {
    F64,
    F32,
    Both,
}

/// The inflater of the parse: one `Decompress` and one output buffer reused by every array. The buffer is zeroed only when it grows (`decompress_vec`
/// would zero all its spare room on every call), and it grows with the stream, not to the limit: a chromatogram is read under a limit of
/// millions of values, far more than it holds.
pub(crate) struct Inflate {
    dec: Decompress,
    buf: Vec<u8>,
    /// Reusable base64 decode buffer (cleared before each array so large files allocate once).
    raw: Vec<u8>,
    /// Bytes of `buf` that hold the last array.
    n: usize,
    /// Arrays decoded since the last `take_rewidth`, and how many of them held the other width than their label said (`decode_array`).
    seen: usize,
    rewidth: usize,
    /// False: an array is always read at the width of its label (the second try of a spectrum where only some arrays disagreed).
    pub(crate) allow_rewidth: bool,
}

/// Output room of a first try, in compressed bytes: past it the buffer doubles.
const FIRST_RATIO: usize = 16;

impl Inflate {
    pub(crate) fn new() -> Self {
        Inflate {
            dec: Decompress::new(true),
            buf: Vec::new(),
            raw: Vec::new(),
            n: 0,
            seen: 0,
            rewidth: 0,
            allow_rewidth: true,
        }
    }

    /// (arrays decoded, of them read at the width their bytes prove) since the last call.
    pub(crate) fn take_rewidth(&mut self) -> (usize, usize) {
        (
            std::mem::take(&mut self.seen),
            std::mem::take(&mut self.rewidth),
        )
    }

    /// What the last `run` inflated.
    fn out(&self) -> &[u8] {
        &self.buf[..self.n]
    }

    /// Inflates the zlib stream into `self.buf` (at most `limit` bytes), with the errors of `flate2::read::ZlibDecoder`.
    fn run(&mut self, raw: &[u8], limit: usize) -> Result<()> {
        inflate_into(&mut self.dec, &mut self.buf, &mut self.n, raw, limit)
    }

    #[cfg(test)]
    fn grow(&mut self, len: usize) -> Result<()> {
        grow_buf(&mut self.buf, len)
    }
}

fn inflate_into(
    dec: &mut Decompress,
    buf: &mut Vec<u8>,
    n: &mut usize,
    raw: &[u8],
    limit: usize,
) -> Result<()> {
    dec.reset(true);
    *n = 0;
    // never more than `limit + 1` bytes: one over the limit is the proof of a bomb
    let max = limit.saturating_add(1);
    // room for the usual ratio first (real arrays compress 2 to 20 times), doubled by the loop when the stream holds more
    let first = limit
        .min(raw.len().saturating_mul(FIRST_RATIO).max(1 << 12))
        .saturating_add(1)
        .min(max);
    grow_buf(buf, first)?;
    let mut pos = 0usize;
    loop {
        if *n == buf.len() {
            let more = buf.len().max(1 << 16).min(max - *n);
            grow_buf(buf, *n + more)?;
        }
        let (before_in, before_out) = (dec.total_in(), dec.total_out());
        let st = dec
            .decompress(
                raw.get(pos..).unwrap_or_default(),
                &mut buf[*n..],
                FlushDecompress::None,
            )
            .map_err(|_| zlib_error(ErrorKind::InvalidInput, "corrupt deflate stream"))?;
        pos += usize::try_from(dec.total_in() - before_in).unwrap_or(raw.len());
        let made = usize::try_from(dec.total_out() - before_out).unwrap_or(0);
        *n += made;
        if *n > limit {
            return Err(Error::fixed_limit("zlib array", limit as u64));
        }
        match st {
            Status::StreamEnd => return Ok(()),
            _ if made == 0 && *n < buf.len() => {
                return Err(zlib_error(
                    ErrorKind::UnexpectedEof,
                    "incomplete deflate stream",
                ))
            }
            _ => {}
        }
    }
}

/// `buf` at least `len` bytes long (new bytes zeroed).
fn grow_buf(buf: &mut Vec<u8>, len: usize) -> Result<()> {
    if buf.len() < len {
        buf.try_reserve_exact(len - buf.len())
            .map_err(|_| Error::memory_budget())?;
        buf.resize(len, 0);
    }
    Ok(())
}

/// The little-endian values of `W` bytes of `bytes` (a partial last value is dropped), as `f64` and/or narrowed to `f32` as `want` says.
#[inline(always)]
fn convert<const W: usize>(
    bytes: &[u8],
    value: impl Fn([u8; W]) -> f64,
    want: Want,
    f64s: &mut Vec<f64>,
    f32s: &mut Vec<f32>,
) {
    let (chunks, _) = bytes.as_chunks::<W>();
    match want {
        Want::F64 => f64s.extend(chunks.iter().map(|c| value(*c))),
        Want::F32 => f32s.extend(chunks.iter().map(|c| narrow(value(*c)))),
        Want::Both => {
            for c in chunks {
                let v = value(*c);
                f64s.push(v);
                f32s.push(narrow(v));
            }
        }
    }
}

/// The 32-bit intensity of a value (exact for a value read from a 32-bit array).
fn narrow(v: f64) -> f32 {
    v as f32
}

fn zlib_error(kind: ErrorKind, msg: &str) -> Error {
    Error::new("err.file.zlib").with("detail", std::io::Error::new(kind, msg.to_string()))
}

/// Decodes base64 text into `out` (cleared first), returning `Ok(false)` when it holds nothing but white space.
/// Base64 text rarely holds white space, so the text is decoded directly and filtered only after a failure.
fn unbase64_into(text: &str, out: &mut Vec<u8>) -> Result<bool> {
    out.clear();
    if text.is_empty() {
        return Ok(false);
    }
    let b64 = &crate::numarray::BASE64;
    match b64.decode_vec(text.as_bytes(), out) {
        Ok(()) => Ok(true),
        Err(e) => {
            out.clear();
            if !text
                .bytes()
                .any(|b| matches!(b, b'\t'..=b'\r' | b' ' | 0x80..))
            {
                return Err(Error::new("err.file.base64").with("detail", e));
            }
            let clean: Vec<u8> = text
                .bytes()
                .filter(|b| !matches!(b, b'\t'..=b'\r' | b' '))
                .collect();
            if clean.is_empty() {
                return Ok(false);
            }
            // Non-ASCII whitespace (rare) falls back to chars().filter(|c| !c.is_whitespace()).
            let err = match b64.decode_vec(&clean, out) {
                Ok(()) => return Ok(true),
                Err(e) => e,
            };
            if text.is_ascii() {
                return Err(Error::new("err.file.base64").with("detail", err));
            }
            out.clear();
            let clean: String = text.chars().filter(|c| !c.is_whitespace()).collect();
            if clean.is_empty() {
                return Ok(false);
            }
            b64.decode_vec(clean.as_bytes(), out)
                .map(|()| true)
                .map_err(|e| Error::new("err.file.base64").with("detail", e))
        }
    }
}

/// The bytes of a base64 text, `None` when it holds nothing but white space.
fn unbase64(text: &str) -> Result<Option<Vec<u8>>> {
    let mut raw = Vec::new();
    Ok(unbase64_into(text, &mut raw)?.then_some(raw))
}

/// Values looked at to tell the byte order of an array of a draft.
const ORDER_SAMPLE: usize = 256;

/// The base64 text of an array of a pre-1.0 draft (big-endian values, maybe zlib) as the base64 text of the same values little-endian and not
/// compressed, which `decode_array` reads. The text of an empty array stays empty.
pub(crate) fn big_to_little(
    mut num: Num,
    zlib: bool,
    text: &str,
    declared: usize,
) -> Result<String> {
    let Some(mut raw) = unbase64(text)? else {
        return Ok(String::new());
    };
    if zlib {
        // the inflated bytes, their copy and the text need room before anything is inflated: the declared points must fit the budget
        crate::budget::points_fit(
            declared,
            num.width().max(8) * 4,
            crate::budget::TARGET_BYTES,
        )?;
        let mut inf = Inflate::new();
        // as `decode_array`: an array inflates to what the spectrum declares, else to what the bytes of the file explain
        let limit = match declared.saturating_mul(num.width().max(8)) {
            0 => crate::budget::undeclared_inflate(raw.len()),
            n => n,
        };
        inf.run(&raw, limit)?;
        raw = inf.out().to_vec();
    }
    // a wrong label of the width: the bytes of a value are turned at the width `decode_array` reads them
    num = proven_width(num, raw.len(), declared).unwrap_or(num);
    // the drafts say network order, and some files of theirs hold little-endian values all the same: the order that gives numbers is the one they have
    let sane = |c: &[u8], flip: bool| {
        let mut b = c.to_vec();
        if flip {
            b.reverse();
        }
        let v = num.value(&b).abs();
        v == 0.0 || (1e-6..1e13).contains(&v)
    };
    let count = |flip: bool| {
        raw.chunks_exact(num.width())
            .take(ORDER_SAMPLE)
            .filter(|c| sane(c, flip))
            .count()
    };
    if count(true) >= count(false) {
        for c in raw.chunks_exact_mut(num.width()) {
            c.reverse();
        }
    }
    Ok(base64::engine::general_purpose::STANDARD.encode(raw))
}

/// The other width of the type, when the bytes hold exactly the declared count at it and not at the width of the label (the 0.99 drafts).
fn proven_width(num: Num, bytes: usize, declared: usize) -> Option<Num> {
    let other = num.other_width()?;
    (declared > 0
        && bytes != declared.saturating_mul(num.width())
        && bytes == declared.saturating_mul(other.width()))
    .then_some(other)
}

pub(crate) fn decode_array(
    mut num: Num,
    zlib: bool,
    text: &str,
    expected: usize,
    inf: &mut Inflate,
    want: Want,
) -> Result<(Vec<f64>, Vec<f32>)> {
    if !unbase64_into(text, &mut inf.raw)? {
        return Ok((Vec::new(), Vec::new()));
    }
    let kept = match want {
        Want::F64 => 8,
        Want::F32 => 4,
        Want::Both => 12,
    };
    // the declared points must fit the budget of this target before a byte is inflated
    crate::budget::points_fit(expected, num.width() + kept, crate::budget::TARGET_BYTES)?;
    let bytes: &[u8] = if zlib {
        // an array inflates to what the spectrum declares; when it declares nothing, to what the bytes of the file explain: a zlib stream may claim far more.
        // A declared count allows the wider type: a label of 32 bits over 64-bit values is read at the width the bytes prove (below)
        let limit = match expected.saturating_mul(num.width().max(8)) {
            0 => crate::budget::undeclared_inflate(inf.raw.len()) / (1 + kept / num.width()),
            n => n,
        };
        inflate_into(&mut inf.dec, &mut inf.buf, &mut inf.n, &inf.raw, limit)?;
        inf.out()
    } else {
        &inf.raw
    };
    // the bytes win over a wrong label of the width, and the read says so
    let proven = proven_width(num, bytes.len(), expected).filter(|_| inf.allow_rewidth);
    let reread = proven.is_some();
    num = proven.unwrap_or(num);
    let n = bytes.len() / num.width();
    let mut f64s: Vec<f64> = Vec::new();
    let mut f32s: Vec<f32> = Vec::new();
    if want != Want::F32 {
        f64s.try_reserve_exact(n)
            .map_err(|_| Error::memory_budget())?;
    }
    if want != Want::F64 {
        f32s.try_reserve_exact(n)
            .map_err(|_| Error::memory_budget())?;
    }
    // one loop per number type, so the type is not matched again for every value
    match num {
        Num::F32 => convert(
            bytes,
            |c: [u8; 4]| f32::from_le_bytes(c) as f64,
            want,
            &mut f64s,
            &mut f32s,
        ),
        Num::I32 => convert(
            bytes,
            |c: [u8; 4]| i32::from_le_bytes(c) as f64,
            want,
            &mut f64s,
            &mut f32s,
        ),
        Num::F64 => convert(bytes, f64::from_le_bytes, want, &mut f64s, &mut f32s),
        Num::I64 => convert(
            bytes,
            |c: [u8; 8]| i64::from_le_bytes(c) as f64,
            want,
            &mut f64s,
            &mut f32s,
        ),
    }
    inf.seen += 1;
    inf.rewidth += usize::from(reread);
    Ok((f64s, f32s))
}

/// A chromatogram whose time or intensity holds a NaN or infinite point is a damaged file (`err.file.nonFiniteTrace`, like the readers' guard
/// `mzlab_lettori::finiti`): the parser (`mzml::finish_chromatogram`) and the page's chromatogram reader (`Mzml::chromatogram`) both ask here.
pub(crate) fn finite_points(id: &str, t: &[f64], y: &[f64]) -> Result<()> {
    let guasto = t
        .iter()
        .map(|v| ("time", *v))
        .chain(y.iter().map(|v| ("intensity", *v)));
    match guasto.into_iter().find(|(_, v)| !v.is_finite()) {
        Some((cosa, v)) => Err(Error::new("err.file.nonFiniteTrace")
            .with("trace", id)
            .with("what", cosa)
            .with("value", v)),
        None => Ok(()),
    }
}

#[cfg(test)]
mod tests_decode;
