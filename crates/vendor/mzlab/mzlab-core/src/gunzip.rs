//! Streaming gunzip for the page: a `.mzML.gz` is inflated piece by piece (pieces of the File in, pieces of the mzML out) so the worker of the engine writes the mzML
//! into OPFS without ever holding it whole (docs/agenti/readers-open.md, «mzML gzip»). Several gzip members one after the other (bgzip, `cat a.gz b.gz`) are one stream, as
//! `Membri` reads them in `open/mzml_gz.rs` for the desktop app and the CLI: the bytes out are the same. Zero bytes after a whole member (a file padded to a block size)
//! end the stream, as GNU gzip reads them; a byte other than zero after that padding is `err.file.zlib`.

use std::io::{self, BufRead, Read, Write};

use flate2::write::GzDecoder;

use crate::error::{Error, Result};

/// The input given to the decoder at a time: a piece of highly repetitive XML inflates about 1000 times, so one push never makes more than ~64 MB.
const STEP: usize = 64 << 10;

/// The most bytes a gzip file of `packed` bytes may give, the `gzCap` of the page (`rust-carica.js`): an mzML packs 2 to 20 times, so past 200 times (4 GiB
/// for a small file) the file is damaged or made to fill the disk.
pub fn most(packed: u64) -> u64 {
    packed.saturating_mul(200).max(4 << 30)
}

/// The refusal of a stream that gives more than `cap` bytes.
pub fn huge(cap: u64) -> Error {
    Error::new("err.file.gzHuge").with("gb", cap / 1_000_000_000)
}

pub struct Gunzip {
    /// the decoder of the current member; its output is taken by `prendi`
    dec: GzDecoder<Vec<u8>>,
    /// the current member ended: the next bytes start another member or are padding
    between: bool,
    /// zero bytes of padding seen after a member: only zeros may follow
    zeri: bool,
    /// bytes of the mzML given out so far
    outside: u64,
    /// the most bytes the mzML may have (`err.file.gzHuge` beyond)
    cap: u64,
}

impl Gunzip {
    pub fn new(cap: u64) -> Self {
        Gunzip {
            dec: GzDecoder::new(Vec::new()),
            between: false,
            zeri: false,
            outside: 0,
            cap,
        }
    }

    /// The mzML bytes that `input` (the next piece of the gzip file) completes; empty while a block is still open.
    pub fn push(&mut self, input: &[u8]) -> Result<Vec<u8>> {
        let zlib = |e: io::Error| Error::new("err.file.zlib").with("detail", e);
        let mut out = Vec::new();
        for p in input.chunks(STEP) {
            let mut b = p;
            while !b.is_empty() {
                if self.between {
                    let z = b.iter().take_while(|x| **x == 0).count();
                    self.zeri |= z > 0;
                    b = &b[z..];
                    if b.is_empty() {
                        break;
                    }
                    if self.zeri {
                        return Err(Error::new("err.file.zlib")
                            .with("detail", "data after the zero padding"));
                    }
                    out.extend(self.prendi()?);
                    self.dec = GzDecoder::new(Vec::new());
                    self.between = false;
                }
                match self.dec.write(b).map_err(zlib)? {
                    // the member ended (header, data and CRC read): what follows is the next member or padding
                    0 => {
                        self.dec.try_finish().map_err(zlib)?;
                        self.between = true;
                    }
                    n => b = &b[n..],
                }
            }
            out.extend(self.prendi()?);
        }
        Ok(out)
    }

    /// The last bytes once the whole file was pushed, and whether the stream ended well (false: the file is cut short, as a stopped download; what was inflated stays
    /// and the reader counts the spectra it lacks, as `mzml_gz` does).
    pub fn finish(&mut self) -> Result<(Vec<u8>, bool)> {
        let integer = self.between || self.dec.try_finish().is_ok();
        Ok((self.prendi()?, integer))
    }

    pub fn written(&self) -> u64 {
        self.outside
    }

    fn prendi(&mut self) -> Result<Vec<u8>> {
        let out = std::mem::take(self.dec.get_mut());
        self.outside += out.len() as u64;
        if self.outside > self.cap {
            return Err(huge(self.cap));
        }
        Ok(out)
    }
}

/// The members of a gzip file one after the other as one stream, for the app and the CLI (`open/mzml_gz.rs`): the bytes `Gunzip` gives the page, zero padding
/// after a member included.
pub struct Members<R: BufRead> {
    dec: Option<flate2::bufread::GzDecoder<R>>,
}

impl<R: BufRead> Members<R> {
    pub fn new(r: R) -> Self {
        Members {
            dec: Some(flate2::bufread::GzDecoder::new(r)),
        }
    }
}

impl<R: BufRead> Read for Members<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        loop {
            let Some(d) = self.dec.as_mut() else {
                return Ok(0);
            };
            let n = d.read(buf)?;
            if n > 0 || buf.is_empty() {
                return Ok(n);
            }
            let mut r = self.dec.take().map(|d| d.into_inner()).expect("decoder");
            if !fine(&mut r)? {
                self.dec = Some(flate2::bufread::GzDecoder::new(r));
            }
        }
    }
}

/// After a whole member: true when the stream ends here (end of the input, or zero bytes up to it), false when another member starts.
fn fine(r: &mut impl BufRead) -> io::Result<bool> {
    let mut zeri = false;
    loop {
        let b = r.fill_buf()?;
        if b.is_empty() {
            return Ok(true);
        }
        let z = b.iter().take_while(|x| **x == 0).count();
        if z == 0 {
            return if zeri {
                Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "data after the zero padding",
                ))
            } else {
                Ok(false)
            };
        }
        zeri = true;
        r.consume(z);
    }
}

#[cfg(test)]
#[path = "gunzip_tests.rs"]
mod tests;
