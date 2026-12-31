//! Decompression of one page.
use crate::{snappy, Error, Result};

pub(crate) fn decompress(codec: i32, b: &[u8], size: usize) -> Result<Vec<u8>> {
    let out = match codec {
        0 => b.to_vec(),
        1 => snappy::snappy(b, size)?,
        2 => gzip(b, size)?,
        6 => zstd(b, size)?,
        7 => snappy::lz4_block(b, size)?,
        3 => return Err(Error::unsupported("codec LZO")),
        4 => return Err(Error::unsupported("codec Brotli")),
        5 => return Err(Error::unsupported("codec LZ4 (Hadoop framing)")),
        c => return Err(Error::unsupported(format!("codec {c}"))),
    };
    if out.len() != size {
        return Err(Error::damaged(
            "a page does not have the size its header says",
        ));
    }
    Ok(out)
}

#[cfg(feature = "gzip")]
fn gzip(b: &[u8], size: usize) -> Result<Vec<u8>> {
    use std::io::Read;
    let mut out = Vec::with_capacity(size);
    flate2::read::GzDecoder::new(b)
        .take(size as u64 + 1)
        .read_to_end(&mut out)
        .map_err(|e| Error::damaged(format!("gzip page: {e}")))?;
    Ok(out)
}

#[cfg(not(feature = "gzip"))]
fn gzip(_: &[u8], _: usize) -> Result<Vec<u8>> {
    Err(Error::unsupported("codec GZIP (not in this build)"))
}

#[cfg(feature = "zstd")]
fn zstd(b: &[u8], size: usize) -> Result<Vec<u8>> {
    use std::io::Read;
    let mut dec = ruzstd::decoding::StreamingDecoder::new(b)
        .map_err(|e| Error::damaged(format!("zstd page: {e}")))?;
    let mut out = Vec::with_capacity(size);
    (&mut dec)
        .take(size as u64 + 1)
        .read_to_end(&mut out)
        .map_err(|e| Error::damaged(format!("zstd page: {e}")))?;
    Ok(out)
}

/// What a build without `ruzstd` installs: the unpacking done elsewhere (the site loads a decoder module at the first zstd file).
#[cfg(not(feature = "zstd"))]
pub type ZstdFn = fn(&[u8], usize) -> Result<Vec<u8>>;
#[cfg(not(feature = "zstd"))]
static ZSTD: std::sync::OnceLock<ZstdFn> = std::sync::OnceLock::new();

#[cfg(not(feature = "zstd"))]
pub fn set_zstd(f: ZstdFn) {
    let _ = ZSTD.set(f);
}

/// Without `ruzstd` and without a function installed: `Error::NeedZstd`, the mark that the caller has to bring a decoder and read again.
#[cfg(not(feature = "zstd"))]
fn zstd(b: &[u8], size: usize) -> Result<Vec<u8>> {
    ZSTD.get().map_or(Err(Error::NeedZstd), |f| f(b, size))
}
