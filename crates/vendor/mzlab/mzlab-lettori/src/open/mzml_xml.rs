//! An mzML named `.xml` (the PSI drafts of 2007 are: `tiny1.mzML0.93.xml`, the PDA sample): the extension tells nothing, so the root element decides. The file is read by
//! the reader of `mzml_numpress`, which also reads plain arrays and the big-endian arrays of the drafts, the same as if it were named `.mzML`.

use mzlab_core::error::Result;
use mzlab_core::readers::{Fiducia, FileSet, Limits, Reader, ReaderEntry, CONTRATTO};

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "mzml-xml",
    contratto: CONTRATTO,
    estensioni: &[],
    riconosci: recognize,
    open,
};

/// An `.xml` member (and no `.mzML` one, which the other readers take) whose first 4 KB hold an mzML root.
fn recognize(fs: &mut FileSet) -> Fiducia {
    if fs.find(".mzml").is_some() {
        return Fiducia::No;
    }
    let Some(i) = fs.find(".xml") else {
        return Fiducia::No;
    };
    let head = fs.testa(i, 4096);
    let t = String::from_utf8_lossy(&head);
    if t.contains("<mzML") || t.contains("<indexedmzML") {
        Fiducia::Si
    } else {
        Fiducia::No
    }
}

fn open(fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    super::mzml_numpress::open(fs, limits)
}
