//! The zip UNICORN 6 and 7 (Cytiva) export of a run: its files mean nothing alone, so the archive itself is the file of the run, written with the ending `.Result`.
use super::{bad, bare, known, Entry, STEP};
use crate::error::Result;
use crate::idxread::ReadAt;
use crate::pack_read::FileSink;

/// The method of the entry that is the whole archive; the directory of a zip gives 0 or 8.
const WHOLE: u16 = u16::MAX;
/// How the file of a curve ends, with the zip it may be in.
const CURVE: [&str; 2] = ["_True", "_True.zip"];

/// The archive as one entry, when it is such an export.
pub(super) fn whole(entries: &[Entry], archive: &str, len: u64) -> Option<Entry> {
    let curve = |e: &Entry| CURVE.iter().any(|c| e.name.ends_with(c));
    let xml = |e: &Entry| e.name.to_ascii_lowercase().ends_with(".xml");
    let run = entries.iter().any(curve) && entries.iter().any(xml);
    (run && !entries.iter().any(|e| known(&e.name))).then(|| Entry {
        name: format!("{}.Result", bare::stem(archive)),
        method: WHOLE,
        csize: len,
        size: len,
        crc: 0,
        offset: 0,
    })
}

/// Copies the archive when `e` is all of it; `None` for an entry of its directory.
pub(super) fn copy(
    src: &mut dyn ReadAt,
    len: u64,
    e: &Entry,
    sink: &mut dyn FileSink,
) -> Option<Result<()>> {
    (e.method == WHOLE).then(|| {
        if e.size != len {
            return Err(bad("truncated"));
        }
        let mut buf = vec![0; STEP];
        let mut at = 0;
        while at < len {
            let k = (len - at).min(STEP as u64) as usize;
            src.read_at(at, &mut buf[..k])?;
            sink.write(&buf[..k])?;
            at += k as u64;
        }
        Ok(())
    })
}
