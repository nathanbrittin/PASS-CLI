//! What the LC of a Bruker run measured, without its mass data: a `.unt` or a `.u2` alone, or a `.d` folder that holds nothing else (docs/agenti/bruker.md).
use super::lc::{is_older, Lc};
use super::unt;
use crate::traces::{About, Run, Source, TraceReader};
use mzlab_core::error::{Error, Result};
use mzlab_core::readers::{Fiducia, FileSet, Limits, Member, Reader, ReaderEntry, CONTRATTO};

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "bruker-lc",
    contratto: CONTRATTO,
    estensioni: &[".unt", ".u2"],
    riconosci: recognize,
    open,
};

/// Where the headers of a `.unt` and of a `.u2` name the detector.
const DEVICES: [usize; 2] = [0xc60, 0x1cc];

fn recognize(fs: &mut FileSet) -> Fiducia {
    // mass data beside it are for their own reader to open or to refuse
    if fs.members.iter().any(masses) {
        return Fiducia::No;
    }
    let older = (0..fs.members.len()).find(|&i| is_older(&fs.members[i].name));
    match older {
        Some(i) if unt::is_file(&fs.testa(i, 16)) => Fiducia::Si,
        _ => Fiducia::No,
    }
}

fn masses(m: &Member) -> bool {
    let name = m.name.rsplit(['/', '\\']).next().unwrap_or("");
    let name = name.to_ascii_lowercase();
    let run = |end| name.strip_suffix(end) == Some("analysis");
    name == "ser" || name == "fid" || name.ends_with(".mcf") || MASSES.iter().any(run)
}

const MASSES: [&str; 6] = [".baf", ".yep", ".tdf", ".tdf_bin", ".tsf", ".tsf_bin"];

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let name = name(&fs);
    let mut device = None;
    for i in 0..fs.members.len() {
        let which = match &fs.members[i].name {
            n if !is_older(n) => continue,
            n => usize::from(!unt::is_name(n)),
        };
        let head = fs.testa(i, DEVICES[which] + 64);
        device = device.or_else(|| unt::text(&head, DEVICES[which], 64));
    }
    let mut lc = Lc::take(&mut fs, limits);
    let files = lc.files();
    let run = lc.into_run();
    if run.traces.is_empty() && run.dad.is_none() {
        let detail = "the file holds no trace of a detector";
        return Err(Error::new("err.file.brukerDamaged").with("detail", detail));
    }
    let source = HyStar {
        name,
        run: Some(run),
        device,
    };
    Ok(Box::new(TraceReader::new(
        ENTRY.id,
        Box::new(source),
        files,
    )))
}

/// The `.d` folder of the files, or the name of the file alone.
fn name(fs: &FileSet) -> String {
    let older = fs.members.iter().find(|m| is_older(&m.name));
    let path = older.map_or("", |m| m.name.as_str());
    let mut parts = path.rsplit(['/', '\\']);
    let file = parts.next().unwrap_or("");
    let folder = parts
        .next()
        .filter(|f| f.to_ascii_lowercase().ends_with(".d"));
    let name = folder.unwrap_or(file);
    name.rsplit_once('.').map_or(name, |n| n.0).to_string()
}

struct HyStar {
    name: String,
    run: Option<Run>,
    device: Option<String>,
}

impl Source for HyStar {
    fn names(&self) -> Vec<String> {
        vec![self.name.clone()]
    }

    fn run(&mut self, c: usize) -> Result<Run> {
        // the reader asks once: it keeps the run of a file with one
        self.run
            .take()
            .ok_or_else(|| Error::new("error.badIndex").with("c", c))
    }

    fn about(&self, _c: usize) -> About {
        About {
            manufacturer: "Bruker",
            term: ("MS:1000122", "Bruker Daltonics instrument model"),
            model: self.device.clone(),
            ..About::default()
        }
    }
}
