//! Header of an index written by a newer program (`error.newerFormat`, docs/agenti/new-format.md).

/// Highest header version this reader knows (7: version 6 where an m/z or intensity array of level 2 or above is stored in 32 bits and read as 64, `idxshared/narrow.rs`; 6: version 5 with a section that reads its peaks from the table of another, `idxshared.rs`; 5: version 4 plus the end-time column 24 of the rows of combined spectra; 4: version 3 plus the fill-time column 23; 3: an mzML
/// index with its chromatogram list, or a vendor file with `READER_FLAG`, still read, without fill times; older ones are rebuilt).
pub const VERSION_MAX: u32 = 7;

/// The version of an index written by a newer program (a newer magic `MZIDX00N`, or a known magic with a header version above `VERSION_MAX`); `None` when the header is one this reader knows or is no index.
pub fn newer_version(h: &[u8]) -> Option<u32> {
    let magic = h.get(..8)?;
    if &magic[..5] != b"MZIDX" || !magic[5..].iter().all(u8::is_ascii_digit) {
        return None;
    }
    let n: u32 = std::str::from_utf8(&magic[5..]).ok()?.parse().ok()?;
    if n > 1 {
        return Some(n);
    }
    let v = u32::from_le_bytes(h.get(8..12)?.try_into().ok()?);
    (v > VERSION_MAX).then_some(v)
}
