//! The results of UNICORN, the program of the ÄKTA systems of Cytiva (GE Healthcare): `.res` of the versions 3 to 5 (`res.rs`) and the zip the versions 6 and 7
//! export (`zip.rs`; `file unzip` gives it the ending `.Result`). The curves are drawn against the time; the volume is a curve too. Written from the descriptions of
//! PyCORN and from the files (docs/agenti/traces.md).
mod res;
mod zip;

use crate::traces::{kind_of, About, One, Run, TraceReader};
use mzlab_core::error::{Error, Result};
use mzlab_core::method::{sha1_hex_bytes, SrcFile};
use mzlab_core::mzml::Chromatogram;
use mzlab_core::readers::{Fiducia, FileSet, Limits, Reader, ReaderEntry, CONTRATTO};
use mzlab_core::zipread::Archive;

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "unicorn",
    contratto: CONTRATTO,
    estensioni: &[".res", ".result"],
    riconosci: recognize,
    open,
};

const ZIP: [u8; 4] = *b"PK\x03\x04";

fn find(fs: &mut FileSet) -> Option<usize> {
    (0..fs.members.len()).find(|&i| {
        let name = fs.members[i].name.to_ascii_lowercase();
        let ours = ENTRY.estensioni.iter().any(|e| name.ends_with(e));
        ours && {
            let head = fs.testa(i, res::HEAD);
            head.starts_with(&ZIP) || res::is(&head)
        }
    })
}

fn recognize(fs: &mut FileSet) -> Fiducia {
    match find(fs) {
        Some(_) => Fiducia::Si,
        None => Fiducia::No,
    }
}

fn refusal(detail: &str) -> Error {
    Error::new("err.file.traces").with("detail", detail)
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let i = find(&mut fs).ok_or_else(|| fs.not_accepted())?;
    let mut m = fs.members.remove(i);
    limits.fits(m.dim)?;
    let mut b = vec![0; m.dim as usize];
    m.data.read_at(0, &mut b)?;
    let files = vec![SrcFile {
        name: m.name.clone(),
        sha1: Some(sha1_hex_bytes(&b)),
        bytes: m.dim,
    }];
    let stem = crate::traces::stem(&m.name);
    let source: Box<dyn crate::traces::Source> = if b.starts_with(&ZIP) {
        let archive = Archive::open(Box::new(b), m.dim, limits)?;
        Box::new(zip::Export::read(archive, &stem)?)
    } else {
        let (run, about) = res::read(&b);
        if run.traces.is_empty() {
            return Err(refusal("the file holds no curve"));
        }
        Box::new(One {
            name: stem,
            run: Some(run),
            about: about.of_akta(),
        })
    };
    Ok(Box::new(TraceReader::new(ENTRY.id, source, files)))
}

impl About {
    fn of_akta(self) -> About {
        About {
            manufacturer: "Cytiva",
            term: ("MS:1000031", "instrument model"),
            ..self
        }
    }
}

/// A trace of `values` in `unit`, as the program writes it, at the times `time` (minutes).
fn curve(name: &str, unit: &str, time: Vec<f64>, values: Vec<f64>) -> Chromatogram {
    // some versions leave out the degree sign
    let unit = if unit == "C" { "°C" } else { unit };
    let (kind, unit, factor) = kind_of(unit);
    Chromatogram {
        index: 0,
        id: name.into(),
        kind,
        q1: None,
        q3: None,
        unit,
        time,
        intensity: values.into_iter().map(|v| v * factor).collect(),
    }
}

/// The minutes in a `unit` of time.
fn minutes(unit: &str) -> Option<f64> {
    match unit.to_ascii_lowercase().as_str() {
        "min" => Some(1.0),
        "s" | "sec" => Some(1.0 / 60.0),
        "h" => Some(60.0),
        _ => None,
    }
}

/// A tube, an injection or a line of the log: `volume` in the unit `ml`.
fn mark(
    name: String,
    text: &str,
    time: f64,
    volume: f64,
) -> (&'static str, String, String, String) {
    let text = match text.trim() {
        "" => String::new(),
        t => format!("{t}, "),
    };
    let value = format!("{text}{time:.3} min, {volume:.3} ml");
    ("unicorn", name, value, String::new())
}

/// The curve of the volume, once for a run.
fn add_volume(run: &mut Run, unit: &str, time: Vec<f64>, volume: Vec<f64>) {
    run.traces.push(curve("Volume", unit, time, volume));
}
