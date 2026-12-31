//! The values of one binary array of the mzML in the number type of its column: base64, zlib, zstd or Numpress.
use base64::Engine;
use flate2::{Decompress, FlushDecompress};
use mzlab_core::error::{Error, Result};
use mzlab_core::idxread::ReadAt;
use mzlab_core::numarray::{Num, BASE64};
use mzlab_core::numpress::{self, Np};

use crate::zstd_array;

/// The most bytes a zstd array unpacks to.
const MOST: u64 = 1 << 32;

#[derive(Clone, Copy)]
pub enum Codec {
    Plain,
    Zlib,
    Numpress(Np, bool),
    /// The term of its zstd coding.
    Zstd(&'static str),
}

/// Where an array is in the file and how to read it.
#[derive(Clone, Copy)]
pub struct Place {
    pub at: u64,
    pub bytes: usize,
    pub num: Num,
    pub codec: Codec,
    /// Its unit in a minute, for the time axis (1 for any other array).
    pub per: f64,
}

/// Reads arrays: the inflater and the buffers are used again.
pub struct Decoder {
    inflate: Decompress,
    text: Vec<u8>,
    raw: Vec<u8>,
}

impl Default for Decoder {
    fn default() -> Self {
        Decoder {
            inflate: Decompress::new(true),
            text: Vec::new(),
            raw: Vec::new(),
        }
    }
}

impl Decoder {
    /// The bytes of an array of texts: unpacked, with no width or count to check them against.
    pub fn text(&mut self, src: &mut dyn ReadAt, p: &Place) -> Result<Vec<u8>> {
        self.load(src, p)?;
        match p.codec {
            Codec::Plain => Ok(std::mem::take(&mut self.raw)),
            Codec::Zstd(acc) => zstd_array::values(&self.raw, acc, 1, 0, MOST),
            Codec::Zlib => self.inflated(self.raw.len().saturating_mul(1040)),
            Codec::Numpress(..) => {
                Err(Error::new("err.file.mzmlCompression").with("term", "MS:1002312"))
            }
        }
    }

    /// Reads the text of the array and, unless Numpress takes the base64 itself, decodes it into `raw`.
    fn load(&mut self, src: &mut dyn ReadAt, p: &Place) -> Result<()> {
        self.text.resize(p.bytes, 0);
        src.read_at(p.at, &mut self.text)?;
        self.text.retain(|c| !c.is_ascii_whitespace());
        self.raw.clear();
        if !matches!(p.codec, Codec::Numpress(..)) {
            BASE64
                .decode_vec(&self.text, &mut self.raw)
                .map_err(|e| Error::new("err.file.base64").with("detail", e))?;
        }
        Ok(())
    }

    /// `raw` inflated, in no more than `room` bytes.
    fn inflated(&mut self, room: usize) -> Result<Vec<u8>> {
        let mut o = Vec::with_capacity(room + 1);
        self.inflate.reset(true);
        self.inflate
            .decompress_vec(&self.raw, &mut o, FlushDecompress::Finish)
            .map_err(|e| Error::new("err.file.zlib").with("detail", e.to_string()))?;
        Ok(o)
    }

    /// The `n` values of the array at `p` as little-endian bytes of the type `to`.
    pub fn read(
        &mut self,
        src: &mut dyn ReadAt,
        p: &Place,
        to: Num,
        n: usize,
        id: &str,
    ) -> Result<Vec<u8>> {
        self.load(src, p)?;
        let lengths = |m: usize| {
            Error::new("err.file.mzmlLengths")
                .with("scan", id)
                .with("a", n)
                .with("b", m)
        };
        let mut num = p.num;
        let bytes = match p.codec {
            Codec::Plain => std::mem::take(&mut self.raw),
            Codec::Numpress(np, z) => {
                let t = std::str::from_utf8(&self.text).unwrap_or_default();
                let v = numpress::decode_text(np, z, t, n)?;
                num = Num::F64;
                v.iter().flat_map(|v| v.to_le_bytes()).collect()
            }
            Codec::Zstd(acc) => zstd_array::values(&self.raw, acc, num.width(), n, MOST)?,
            // one byte more than the widest type needs, never more than a stream of this size can give
            Codec::Zlib => {
                self.inflated(n.saturating_mul(8).min(self.raw.len().saturating_mul(1040)))?
            }
        };
        if bytes.len() != n * num.width() {
            // a writer that names the wrong width: the bytes say the right one
            num = match num.other_width() {
                Some(o) if n > 0 && bytes.len() == n * o.width() => o,
                _ => return Err(lengths(bytes.len() / num.width())),
            };
        }
        if num == to && p.per == 1.0 {
            return Ok(bytes);
        }
        let values = bytes.chunks_exact(num.width());
        let mut out = Vec::with_capacity(n * to.width());
        for c in values {
            match (num, to) {
                (Num::I32 | Num::I64, Num::I64) => {
                    let mut b = [if c[c.len() - 1] > 127 { 255 } else { 0 }; 8];
                    b[..c.len()].copy_from_slice(c);
                    out.extend_from_slice(&b);
                }
                (_, Num::F32) => out.extend((num.value(c) as f32).to_le_bytes()),
                (_, Num::I32) => out.extend((num.value(c) as i32).to_le_bytes()),
                _ => out.extend((num.value(c) / p.per).to_le_bytes()),
            }
        }
        Ok(out)
    }
}
