//! A text of spectra as a run: one scan for each, in the order of the file.

use super::book::{self, Book};
use super::kind::{self, Kind};
use crate::exchange::run::{base, About, Layout, One, Points, Run};
use crate::exchange::{broken, named};
use mzlab_core::error::{Error, Result};
use mzlab_core::idxread::ReadAt;
use mzlab_core::readers::{Fiducia, FileSet, Limits, Reader, ReaderEntry, CONTRATTO};

const EXTENSIONS: [&str; 7] = [".mgf", ".ms1", ".ms2", ".dta", ".pkl", ".xy", ".txt"];
/// The first bytes of the file, enough for the parameters of an MGF and the text above two columns.
const HEAD: usize = 64 << 10;

/// A text that holds no mass spectrum, or two columns that do not say what they are.
pub(crate) const NOT_SPECTRUM: &str = "err.file.textNotSpectrum";

/// Is this file named like a text of spectra?
pub(crate) fn named_so(name: &str) -> bool {
    let name = name.to_ascii_lowercase();
    EXTENSIONS.iter().any(|e| name.ends_with(e))
}

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "peak-text",
    contratto: CONTRATTO,
    estensioni: &EXTENSIONS,
    riconosci: |fs| match find(fs) {
        Some(_) => Fiducia::Si,
        None => Fiducia::No,
    },
    open,
};

fn find(fs: &mut FileSet) -> Option<(usize, Kind)> {
    let (i, ending) = EXTENSIONS
        .iter()
        .find_map(|e| fs.find(e).map(|i| (i, *e)))?;
    let whole = fs.members[i].dim <= HEAD as u64;
    Some((i, kind::of(ending, &fs.testa(i, HEAD), whole)?))
}

struct Places(Vec<(u64, u64)>);

impl Layout for Places {
    fn points(&mut self, data: &mut dyn ReadAt, _c: usize, k: usize) -> Result<Points> {
        let place = self.0.get(k).copied();
        book::points(
            data,
            place.ok_or_else(|| Error::new("error.badIndex").with("k", k))?,
        )
    }
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let (i, kind) = find(&mut fs).ok_or_else(|| fs.not_accepted())?;
    let mut file = fs.members.remove(i);
    let name = base(&file.name).to_string();
    if kind == Kind::Unknown {
        return Err(Error::new(NOT_SPECTRUM).with("name", name));
    }
    let book = Book::read(kind, &mut *file.data, file.dim, limits).map_err(|e| named(e, &name))?;
    if book.scans.iter().all(|s| s.total == 0.0) {
        return Err(named(broken("no spectrum with points"), &name));
    }
    let one = One {
        scans: book.scans,
        about: About {
            fields: book
                .fields
                .into_iter()
                .map(|(n, v)| (n, v, false))
                .collect(),
            ..About::default()
        },
        ..One::default()
    };
    Ok(Run {
        id: ENTRY.id,
        not_carried: crate::not_carried::PEAK_TEXT,
        file,
        samples: vec![one],
        layout: Box::new(Places(book.places)),
    }
    .boxed())
}
