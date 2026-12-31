//! The two XML formats of analytical data (docs/agenti/small-formats.md): GAML of Thermo, which the converters of GRAMS write from the files of many makers, and AnIML of ASTM.
//! `xml`: the document as a flat list; `axes`: what an axis measures and the spectra, traces and diode arrays that follow from it; `gaml`, `animl`: where each format keeps them.
mod animl;
mod axes;
mod gaml;
pub(crate) mod xml;

use crate::exchange::run::{base, Run};
use crate::exchange::{broken, named};
use mzlab_core::error::Result;
use mzlab_core::readers::{Fiducia, FileSet, Limits, Reader, ReaderEntry, CONTRATTO};

pub const GAML: ReaderEntry = ReaderEntry {
    id: "gaml",
    contratto: CONTRATTO,
    estensioni: &[".gaml"],
    riconosci: |fs| recognize(fs, ".gaml", "GAML"),
    open: |fs, limits| open(fs, limits, ".gaml", GAML.id),
};

pub const ANIML: ReaderEntry = ReaderEntry {
    id: "animl",
    contratto: CONTRATTO,
    estensioni: &[".animl"],
    riconosci: |fs| recognize(fs, ".animl", "AnIML"),
    open: |fs, limits| open(fs, limits, ".animl", ANIML.id),
};

/// Enough for the declaration, a comment and the first tag.
const HEAD: usize = 4096;
const MARKED: [&[u8]; 2] = [&[0xff, 0xfe], &[0xfe, 0xff]];

fn recognize(fs: &mut FileSet, ending: &str, root: &str) -> Fiducia {
    let Some(i) = fs.find(ending) else {
        return Fiducia::No;
    };
    let mut head = fs.testa(i, HEAD);
    if MARKED.iter().any(|m| head.starts_with(m)) {
        head.retain(|&b| b != 0);
    }
    let found = head
        .windows(root.len() + 1)
        .any(|w| matches!(w[0], b'<' | b':') && &w[1..] == root.as_bytes());
    if found {
        Fiducia::Si
    } else {
        Fiducia::No
    }
}

fn open(
    mut fs: FileSet,
    limits: &Limits,
    ending: &str,
    id: &'static str,
) -> Result<Box<dyn Reader>> {
    let i = fs.find(ending).ok_or_else(|| fs.not_accepted())?;
    let mut file = fs.members.remove(i);
    let name = base(&file.name).to_string();
    limits.fits(file.dim)?;
    let mut bytes = vec![0; file.dim as usize];
    file.data.read_at(0, &mut bytes)?;
    let d = xml::Document::read(bytes, limits.entries, limits.profondita);
    let (read, not_carried) = match id {
        "gaml" => (gaml::read(&d, limits), crate::not_carried::GAML),
        _ => (animl::read(&d, limits), crate::not_carried::ANIML),
    };
    let found = read.and_then(|mut f| {
        f.samples.retain(|(s, _)| {
            !s.scans.is_empty() || !s.traces.is_empty() || s.dad.is_some() || s.lost > 0
        });
        match (f.samples.is_empty(), f.other.is_empty()) {
            (false, _) => Ok(f),
            (_, false) => Err(mzlab_core::error::Error::new("err.file.notMass")
                .with("kind", f.other)
                .with("name", &name)),
            _ => Err(broken("no trace and no spectrum")),
        }
    });
    let mut f = found.map_err(|e| named(e, &name))?;
    if let (true, Some((last, _))) = (d.cut, f.samples.last_mut()) {
        last.lost += 1;
    }
    let (samples, places) = f.samples.into_iter().unzip();
    Ok(Run {
        id,
        not_carried,
        file,
        samples,
        layout: Box::new(axes::Places {
            document: d,
            places,
            values: f.values,
        }),
    }
    .boxed())
}
