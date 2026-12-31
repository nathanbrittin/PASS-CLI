//! Hashes taken while the bytes pass, so that a file is not read again to be hashed: `HashWrite` (SHA-256 of what is written) and `hash_read` (SHA-256 and
//! SHA-1 of a stream in one pass). Used by the converter of `mzlab-cli` for the output it makes and the input it reads.

use std::io::{Read, Result, Write};
use std::sync::Arc;

use sha1::Sha1;
use sha2::{Digest as _, Sha256};

fn hex(b: &[u8]) -> String {
    b.iter().map(|x| format!("{x:02x}")).collect()
}

/// A writer that counts the bytes and hashes them (SHA-256) on their way to `inner`.
pub struct HashWrite<W: Write> {
    inner: W,
    bytes: u64,
    sha: Sha256,
}

impl<W: Write> HashWrite<W> {
    pub fn new(inner: W) -> Self {
        HashWrite {
            inner,
            bytes: 0,
            sha: Sha256::new(),
        }
    }

    /// The writer back, the bytes that went through and their SHA-256 (hex).
    pub fn finish(self) -> (W, u64, String) {
        (self.inner, self.bytes, hex(&self.sha.finalize()))
    }
}

impl<W: Write> Write for HashWrite<W> {
    fn write(&mut self, buf: &[u8]) -> Result<usize> {
        let n = self.inner.write(buf)?;
        self.sha.update(buf.get(..n).unwrap_or_default());
        self.bytes += n as u64;
        Ok(n)
    }

    fn flush(&mut self) -> Result<()> {
        self.inner.flush()
    }
}

/// Size, SHA-256 and SHA-1 (hex) of everything `r` gives, read once in pieces of 1 MiB.
pub fn hash_read<R: Read>(r: &mut R) -> Result<(u64, String, String)> {
    hash_read_with(r, true).map(|(n, sha256, sha1)| (n, sha256, sha1.unwrap_or_default()))
}

/// Size and SHA-256 (hex) of everything `r` gives, read in pieces of 1 MiB; `each` gets a piece before it is hashed here.
fn pass<R: Read>(r: &mut R, mut each: impl FnMut(&Arc<Vec<u8>>)) -> Result<(u64, String)> {
    let (mut sha256, mut bytes) = (Sha256::new(), 0u64);
    loop {
        let mut piece = vec![0u8; 1 << 20];
        let n = r.read(&mut piece)?;
        if n == 0 {
            return Ok((bytes, hex(&sha256.finalize())));
        }
        piece.truncate(n);
        let piece = Arc::new(piece);
        each(&piece);
        sha256.update(piece.as_slice());
        bytes += n as u64;
    }
}

/// `hash_read` that takes the SHA-1 only when `sha1` asks for it: the SHA-256 alone costs about half the work.
/// With two cores the SHA-1 is taken on a thread of its own, beside the SHA-256.
pub fn hash_read_with<R: Read>(r: &mut R, sha1: bool) -> Result<(u64, String, Option<String>)> {
    let cores = || std::thread::available_parallelism().map_or(1, |n| n.get());
    if sha1 && !cfg!(target_family = "wasm") && cores() > 1 {
        return hash_beside(r);
    }
    let mut h = sha1.then(Sha1::new);
    let (bytes, sha256) = pass(r, |piece| {
        if let Some(h) = h.as_mut() {
            h.update(piece.as_slice());
        }
    })?;
    Ok((bytes, sha256, h.map(|h| hex(&h.finalize()))))
}

/// The SHA-256 here and the SHA-1 on another thread, over the same pieces.
fn hash_beside<R: Read>(r: &mut R) -> Result<(u64, String, Option<String>)> {
    std::thread::scope(|s| {
        // a few pieces wait at most: the memory stays the same however long the file
        let (send, pieces) = std::sync::mpsc::sync_channel::<Arc<Vec<u8>>>(4);
        let other = s.spawn(move || {
            let mut h = Sha1::new();
            pieces.iter().for_each(|p| h.update(p.as_slice()));
            hex(&h.finalize())
        });
        let (bytes, sha256) = pass(r, |piece| {
            // it fails only when the thread stopped, which `join` tells
            let _ = send.send(piece.clone());
        })?;
        drop(send);
        let sha1 = other
            .join()
            .map_err(|_| std::io::Error::other("the SHA-1 thread stopped"))?;
        Ok((bytes, sha256, Some(sha1)))
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::cast_possible_truncation)]
mod tests {
    use super::*;

    fn sample(n: usize) -> Vec<u8> {
        (0..n).map(|i| (i * 31 + i / 7) as u8).collect()
    }

    #[test]
    fn the_hash_of_what_is_written_is_the_hash_of_the_bytes_whatever_the_pieces() {
        let data = sample(3_000_001);
        let mut w = HashWrite::new(Vec::new());
        for piece in data.chunks(8191) {
            w.write_all(piece).unwrap();
        }
        w.flush().unwrap();
        let (out, bytes, sha) = w.finish();
        assert!(out == data);
        assert_eq!(bytes, data.len() as u64);
        assert_eq!(sha, hex(&Sha256::digest(&data)));
    }

    #[test]
    fn one_read_gives_both_hashes_and_the_size() {
        for n in [0, 1, (1 << 20) - 1, 1 << 20, (1 << 20) + 1, 2_500_000] {
            let data = sample(n);
            let (bytes, sha256, sha1) = hash_read(&mut data.as_slice()).unwrap();
            assert_eq!(bytes, n as u64);
            assert_eq!(sha256, hex(&Sha256::digest(&data)), "n={n}");
            assert_eq!(sha1, hex(&Sha1::digest(&data)), "n={n}");
            let (alone, sha256_alone, none) = hash_read_with(&mut data.as_slice(), false).unwrap();
            assert_eq!((alone, sha256_alone, none), (bytes, sha256, None), "n={n}");
        }
    }

    /// A reader that fails after its bytes.
    struct Broken<'a>(&'a [u8]);
    impl Read for Broken<'_> {
        fn read(&mut self, buf: &mut [u8]) -> Result<usize> {
            match self.0.read(buf)? {
                0 => Err(std::io::Error::other("the disk is gone")),
                n => Ok(n),
            }
        }
    }

    #[test]
    fn a_read_that_fails_is_an_error_with_and_without_the_sha1() {
        let data = sample(9 << 20);
        for sha1 in [false, true] {
            assert!(hash_read_with(&mut Broken(&data), sha1).is_err());
        }
    }
}
