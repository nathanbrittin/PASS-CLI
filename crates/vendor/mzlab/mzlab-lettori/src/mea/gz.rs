//! `.mea.gz`: a run of G.A.S. packed with gzip, inflated as a `.mzML.gz` is (`open::mzml_gz::inflate`, same limits) and read as its `.mea`. App and CLI: the page inflates it itself (`gz-flusso.js`).

use std::io::Read;

use mzlab_core::error::Result;
use mzlab_core::gunzip::Members;
use mzlab_core::readers::{Fiducia, FileSet, Limits, Reader, ReaderEntry, CONTRATTO};

const EXTENSION: &str = ".mea.gz";
const PROBE: usize = 64 << 10;

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "gas-mea-gz",
    contratto: CONTRATTO,
    estensioni: &[EXTENSION],
    riconosci: recognize,
    open,
};

fn recognize(fs: &mut FileSet) -> Fiducia {
    let Some(i) = fs.find(EXTENSION) else {
        return Fiducia::No;
    };
    let head = fs.testa(i, PROBE);
    if head.len() < 2 {
        return Fiducia::Forse;
    }
    if head[..2] != [0x1f, 0x8b] {
        return Fiducia::No;
    }
    let mut text = Vec::new();
    let _ = Members::new(&head[..])
        .take(super::LONGEST as u64)
        .read_to_end(&mut text);
    if text.is_empty() {
        return Fiducia::Forse;
    }
    if super::Head::read(&text).is_some() {
        Fiducia::Si
    } else if !text.contains(&0) && String::from_utf8_lossy(&text).contains(super::MARK) {
        Fiducia::Forse
    } else {
        Fiducia::No
    }
}

fn open(fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let inflated = crate::open::mzml_gz::inflate(fs, EXTENSION, limits)?;
    super::open(inflated, limits)
}
