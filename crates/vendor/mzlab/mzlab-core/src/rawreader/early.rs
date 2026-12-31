//! The provisional TIC of a Thermo `.raw` from its scan index and scan events alone (`opentfraw::RawFileReader::scan_head`): no log, trailer or
//! scan data is read, so it is drawn before the reader is opened whole, the file hashed or the index built. Same numbers as `readers::tic_ms1` over
//! the reader's index, bit for bit; when the head cannot say them (an SRM layout whose levels need the transition table) there is none.

use opentfraw::{RawFileReader, ScanHead};

use crate::readers::{tic_ms1_rows, FileSet};

use super::stream::Stream;
use super::MAGIC;

/// `rt[n]` and `tic[n]` of the MS1 scans of the `.raw` of `fs` (every scan when none is MS1), as `readers::tic_ms1` of its index; `None` when `fs`
/// holds no `.raw` or its head cannot say them. The member is read and given back to `fs`.
pub fn early_tic(fs: &mut FileSet) -> Option<(Vec<f64>, Vec<f64>)> {
    let i = fs.find(".raw")?;
    if fs.testa(i, MAGIC.len()) != MAGIC {
        return None;
    }
    let m = fs.members.get_mut(i)?;
    let mut src = Stream::new(
        std::mem::replace(&mut m.data, Box::new(Vec::<u8>::new())),
        m.dim,
    );
    let head = RawFileReader::scan_head(&mut src);
    m.data = src.inner;
    from_head(&head.ok()?)
}

/// The trace of [`early_tic`] from a head already read.
pub fn from_head(head: &ScanHead) -> Option<(Vec<f64>, Vec<f64>)> {
    // a guessed layout is not trusted until `open` has decoded a sample of scans: the head says nothing, and the reader gives the verdict of the full open
    if head.layout_guessed() {
        return None;
    }
    let rows = |named: bool| {
        head.scans().iter().enumerate().map(move |(k, e)| {
            // the level as the index row gives it: 0 when the file does not say it
            let l = head
                .level(k, named)
                .map_or(0, |l| u8::try_from(l).unwrap_or(u8::MAX));
            (e.start_time, e.total_current, l)
        })
    };
    let tic = tic_ms1_rows(rows(false));
    // a v66 flat-peak run: the levels follow the transition table the head does not read; a trace both readings agree on is the index's
    if head.level_needs_table() && tic_ms1_rows(rows(true)) != tic {
        return None;
    }
    Some(tic)
}

/// The provisional TIC of sample `c` of `fs`: [`early_tic`] for a `.raw`, else `readers::tic_ms1` of the index of the reader `open` gives (every other
/// format, and a `.raw` whose head cannot say it). The one entry of the site, the app and the CLI.
pub fn early_tic_or_index(
    mut fs: FileSet,
    c: usize,
    open: impl FnOnce(FileSet) -> crate::Result<Box<dyn crate::readers::Reader>>,
) -> crate::Result<(Vec<f64>, Vec<f64>)> {
    if c == 0
        && let Some(t) = early_tic(&mut fs)
    {
        return Ok(t);
    }
    Ok(crate::readers::tic_ms1(open(fs)?.index(c)?))
}
