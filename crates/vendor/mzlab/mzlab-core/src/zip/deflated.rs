//! A small archive held in memory with deflated entries (a `.flowpkg`). An entry never gives more bytes than it declares, and what it declares is refused before
//! anything is unpacked when deflate cannot give it or the archive would pass `MOST`. The same files give the same bytes on every build.

use flate2::{Decompress, FlushDecompress, Status};
use miniz_oxide::deflate::compress_to_vec;

/// What the entries of one archive may unpack to together: the size a package may have (docs/agenti/flow-package.md).
pub(super) const MOST: usize = 2 << 30;
/// Deflate never gives more than 1032 bytes for one.
const RATIO: usize = 1032;

fn inflate(data: &[u8], size: usize, left: usize) -> Result<Vec<u8>, String> {
    if size > left || size > data.len().saturating_mul(RATIO) {
        return Err("zip: an entry declares too many bytes".into());
    }
    // one byte more than declared, so that a longer entry is told from a whole one
    let mut out = vec![0; size + 1];
    let mut state = Decompress::new(false);
    let end = state.decompress(data, &mut out, FlushDecompress::Finish);
    if !matches!(end, Ok(Status::StreamEnd)) || state.total_out() != size as u64 {
        return Err("zip: a damaged entry, or not of the size declared".into());
    }
    out.truncate(size);
    Ok(out)
}

/// Level 6 of 1 to 9, the one of most zip tools. `miniz_oxide`, not flate2's backend: the same bytes on every processor, so site, app and CLI agree.
fn deflate(data: &[u8]) -> Vec<u8> {
    compress_to_vec(data, 6)
}

/// `zip_stored` with every entry deflated that gets smaller for it.
pub fn zip_deflated(files: &[(&str, &[u8])]) -> Result<Vec<u8>, String> {
    super::zip_with(files, Some(deflate))
}

/// `unzip_stored` that also reads deflated entries.
pub fn unzip(z: &[u8]) -> Result<Vec<(String, Vec<u8>)>, String> {
    super::unzip_with(z, Some(inflate))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::zip::{crc32, unzip_stored, zip_stored};

    /// The archive of one deflated entry `a` that declares `size` bytes.
    fn archive(data: &[u8], size: u32) -> Vec<u8> {
        let packed = compress_to_vec(data, 6);
        let mut z = zip_stored(&[("a", &packed)]).unwrap();
        let end = z.len() - 22;
        let dir = u32::from_le_bytes(z[end + 16..end + 20].try_into().unwrap()) as usize;
        for (method, crc, len) in [(8, 14, 22), (dir + 10, dir + 16, dir + 24)] {
            z[method] = 8;
            z[crc..crc + 4].copy_from_slice(&crc32(data).to_le_bytes());
            z[len..len + 4].copy_from_slice(&size.to_le_bytes());
        }
        z
    }

    #[test]
    fn a_deflated_entry_opens_only_where_it_is_asked_for() {
        let text = b"one two one two one two one two ".repeat(500);
        let z = archive(&text, text.len() as u32);
        assert!(z.len() < 1000);
        assert_eq!(unzip(&z).unwrap(), vec![("a".to_string(), text)]);
        assert_eq!(
            unzip_stored(&z).unwrap_err(),
            "zip: entry is compressed or encrypted"
        );
        assert_eq!(unzip(&archive(b"", 0)).unwrap()[0].1, b"");
        let stored = zip_stored(&[("a", b"xyz"), ("b", b"")]).unwrap();
        assert_eq!(unzip(&stored), unzip_stored(&stored));
    }

    #[test]
    fn an_entry_is_deflated_only_when_it_gets_smaller() {
        let text = b"one two one two one two one two ".repeat(500);
        let files: [(&str, &[u8]); 3] = [("a", &text), ("b", b"xyz"), ("c", b"")];
        let z = zip_deflated(&files).unwrap();
        assert!(z.len() < 1000);
        assert_eq!(z, zip_deflated(&files).unwrap());
        let back = unzip(&z).unwrap();
        assert!(back
            .iter()
            .zip(files)
            .all(|(a, b)| a.0 == b.0 && a.1 == b.1));
        assert_eq!(back.len(), 3);
        // entries that do not shrink stay stored, so an archive of only those opens with the stored reader
        let tiny = zip_deflated(&files[1..]).unwrap();
        assert_eq!(tiny, zip_stored(&files[1..]).unwrap());
    }

    #[test]
    fn an_entry_never_gives_more_than_it_declares() {
        let zeros = vec![0u8; 100_000];
        for (declared, says) in [
            (99_999, "not of the size declared"),
            (100_001, "not of the size declared"),
            (4_000_000_000, "declares too many bytes"),
        ] {
            let e = unzip(&archive(&zeros, declared)).unwrap_err();
            assert!(e.contains(says), "{declared}: {e}");
        }
        assert!(inflate(&compress_to_vec(&zeros, 6), 100_000, 99_999).is_err());
        let mut cut = archive(&zeros, 100_000);
        cut[31] ^= 0xFF;
        assert!(unzip(&cut).is_err());
    }
}
