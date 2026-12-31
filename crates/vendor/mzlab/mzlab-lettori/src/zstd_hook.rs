//! The plain-zstd arrays of an mzML (MS:1003780) are unpacked here. With the feature `zstd` (the app, the CLI, the tests) by ruzstd; without it (the module `aperti` of the page,
//! 59 KB lighter) by a function the bridge installs (`set_hook`), which calls the decoder-only module `zstd` that the page loads when a file needs it; with no function, the
//! error `error.zstdModule` (not an `err.file.*`: a damaged spectrum is left out of a read, this one stops it) is the mark that sends the page to load it (lettori-worker.js).
use mzlab_core::error::{Error, Result};

/// `packed` unpacked, at most `cap` bytes (`error.fixedLimit` above that).
#[cfg(feature = "zstd")]
pub fn unpack(packed: &[u8], cap: u64) -> Result<Vec<u8>> {
    use std::io::Read;
    let mut dec = ruzstd::decoding::StreamingDecoder::new(packed)
        .map_err(|e| Error::new("err.file.zstd").with("detail", e))?;
    let mut raw = Vec::new();
    (&mut dec)
        .take(cap + 1)
        .read_to_end(&mut raw)
        .map_err(|e| Error::new("err.file.zstd").with("detail", e))?;
    if raw.len() as u64 > cap {
        return Err(Error::fixed_limit("zstd array", cap));
    }
    Ok(raw)
}

/// What a bridge without the decoder installs: the unpacking done elsewhere.
#[cfg(not(feature = "zstd"))]
pub type Hook = fn(&[u8], u64) -> Result<Vec<u8>>;
#[cfg(not(feature = "zstd"))]
static HOOK: std::sync::OnceLock<Hook> = std::sync::OnceLock::new();

#[cfg(not(feature = "zstd"))]
pub fn set_hook(h: Hook) {
    let _ = HOOK.set(h);
}

#[cfg(not(feature = "zstd"))]
pub fn unpack(packed: &[u8], cap: u64) -> Result<Vec<u8>> {
    match HOOK.get() {
        Some(h) => h(packed, cap),
        None => Err(Error::new("error.zstdModule")),
    }
}
