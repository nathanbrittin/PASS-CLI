//! `.cmbx`, the backup Chromeleon 7 (Thermo Fisher, Dionex) writes of its sequences: a zip with the items of the sequence (`items.rs`) and the raw data of each
//! channel (`points.rs`), with the Thermo `.raw` of a mass spectrometer. Every injection is a sample; its channels are read when it is opened. Written from the description of the format in the documentation
//! of rainbow and from the files themselves (docs/agenti/traces.md).
mod items;
mod lzma2;
mod points;

use crate::traces::{kind_of, matrix, About, Run, Source, TraceReader};
use items::{Channel, Injection};
use mzlab_core::error::{Error, Result};
use mzlab_core::method::{sha1_dyn, SrcFile};
use mzlab_core::mzml::{ChromKind, Chromatogram};
use mzlab_core::pressure_unit::pascal_per;
use mzlab_core::rawreader::ENTRY as RAW;
use mzlab_core::readers::{
    Fiducia, FileSet, Limits, Member, Reader, ReaderEntry, Summary, CONTRATTO,
};
use mzlab_core::wiff::dad::DadData;
use mzlab_core::zipread::{Archive, Entry};

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "chromeleon-cmbx",
    contratto: CONTRATTO,
    estensioni: &[".cmbx"],
    riconosci: recognize,
    open,
};

const HEADER: &str = "header.xml";

fn find(fs: &FileSet) -> Option<usize> {
    let ours = |n: &str| n.to_ascii_lowercase().ends_with(ENTRY.estensioni[0]);
    fs.members.iter().position(|m| ours(&m.name))
}

fn recognize(fs: &mut FileSet) -> Fiducia {
    match find(fs) {
        Some(i) if fs.testa(i, 4) == *b"PK\x03\x04" => Fiducia::Si,
        Some(_) => Fiducia::Forse,
        None => Fiducia::No,
    }
}

fn refusal(detail: impl std::fmt::Display) -> Error {
    Error::new("err.file.traces").with("detail", detail)
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let i = find(&fs).ok_or_else(|| fs.not_accepted())?;
    let mut m = fs.members.remove(i);
    let sha1 = sha1_dyn(&mut *m.data, m.dim).ok();
    let mut zip = Archive::open(m.data, m.dim, limits)?;
    let cmd = zip.entries.iter().find(|e| e.name.ends_with(".cmd"));
    let cmd = cmd.cloned().ok_or_else(|| refusal("no sequence in it"))?;
    let (cmd, whole) = zip.read(&cmd)?;
    let mut injections = items::read(&cmd);
    injections.retain(|i| {
        let detectors = i.channels.len() + i.fields.len() + i.unread.len();
        detectors > 0 || i.masses.is_some()
    });
    if injections.is_empty() {
        return Err(refusal(match whole {
            true => "the sequence holds no channel",
            false => "the copy ends inside the list of the sequence",
        }));
    }
    let list = zip.entries.iter().find(|e| e.name == HEADER).cloned();
    let list = list.and_then(|e| zip.read(&e).ok());
    let source = Backup {
        names: names(&list.map_or_else(String::new, |b| String::from_utf8_lossy(&b.0).into())),
        zip,
        injections,
        whole,
        limits: *limits,
    };
    let files = vec![SrcFile {
        name: m.name,
        sha1,
        bytes: m.dim,
    }];
    Ok(Box::new(TraceReader::new(
        ENTRY.id,
        Box::new(source),
        files,
    )))
}

/// The files of the raw data by their id, from the list `header.xml`.
fn names(xml: &str) -> Vec<(String, String)> {
    let element = |e: &str| {
        let get = |name: &str| {
            let (_, v) = e.split_once(&format!("{name}=\""))?;
            Some(v.split_once('"')?.0.to_string())
        };
        Some((get("RawDataFileId")?, get("RawDataFilename")?))
    };
    xml.split("<ChromeleonElement ")
        .filter_map(element)
        .collect()
}

struct Backup {
    zip: Archive,
    /// (id of raw data, file).
    names: Vec<(String, String)>,
    injections: Vec<Injection>,
    /// The list of the sequence is whole: channels past its damage are not known.
    whole: bool,
    limits: Limits,
}

impl Backup {
    /// The file of a channel: the one the list names, or the one named by the time in its id (`3_101112013.raw`).
    fn entry(&self, c: &Channel) -> Option<Entry> {
        let listed = self.names.iter().find(|n| n.0 == c.raw);
        let time = c.raw.rsplit(['\\', '/']).next()?;
        let named = |e: &&Entry| match listed {
            Some((_, file)) => e.name == *file,
            None => e.name.split_once('_').is_some_and(|n| n.1 == time),
        };
        self.zip.entries.iter().find(named).cloned()
    }

    /// The trace of a channel and whether it is whole.
    fn trace(&mut self, k: usize, n: usize) -> Result<Option<(Chromatogram, bool)>> {
        let Some(entry) = self.entry(&self.injections[k].channels[n]) else {
            return Ok(None);
        };
        let (raw, whole) = self.zip.read(&entry)?;
        let c = &self.injections[k].channels[n];
        let (points, all) = points::read(&raw);
        let whole = whole && all && points.len() >= c.points;
        let pascal = pascal_per(&c.unit);
        let factor = pascal.unwrap_or(1.0);
        let kind = match c.unit.as_str() {
            _ if pascal.is_some() => ChromKind::Pressure,
            // `AU` is also the unit of a current in arbitrary units
            "mAU" | "AU" if c.quantity != "Current" => ChromKind::Pda,
            _ => ChromKind::Analog,
        };
        let points = points.into_iter().map(|(t, y)| (t, y * factor));
        let (time, intensity) = points
            .filter(|p| p.0.is_finite() && p.1.is_finite())
            .unzip();
        let trace = Chromatogram {
            index: n,
            id: c.name.clone(),
            kind,
            q1: None,
            q3: None,
            unit: pascal.map_or(c.unit.clone(), |_| "pascal".into()),
            time,
            intensity,
        };
        Ok(Some((trace, whole)))
    }

    /// The spectra of the first diode array of injection `k`, and how many arrays were not read whole.
    fn dad(&mut self, k: usize) -> Result<(Option<DadData>, usize)> {
        let fields = &self.injections[k].fields;
        let Some(first) = fields.first() else {
            return Ok((None, 0));
        };
        let others = fields.len() - 1;
        let factor = kind_of(&first.unit).2 as f32;
        let Some(entry) = self.entry(first) else {
            return Ok((None, others + 1));
        };
        let (raw, there) = self.zip.read(&entry)?;
        let (mut field, all) = points::spectra(&raw);
        drop(raw);
        for y in field.rows.iter_mut().flat_map(|r| &mut r.1) {
            *y *= factor;
        }
        let lost = others + usize::from(!(there && all));
        let any = !field.rows.is_empty();
        Ok((any.then(|| matrix(field.nm, field.rows)), lost))
    }

    /// The reader of the `.raw` of injection `k`, and whether the backup holds all of it. A `.raw` that does not open joins the detectors not read.
    fn masses(&mut self, k: usize) -> (Option<Box<dyn Reader>>, bool) {
        let Some(c) = self.injections[k].masses.take() else {
            return (None, true);
        };
        let opened = self.entry(&c).and_then(|e| self.raw(&e).ok());
        match opened {
            Some((reader, whole)) => {
                self.injections[k].masses = Some(c);
                (Some(reader), whole)
            }
            None => {
                self.injections[k]
                    .unread
                    .push(format!("{} (MSRawItem)", c.name));
                (None, true)
            }
        }
    }

    fn raw(&self, e: &Entry) -> Result<(Box<dyn Reader>, bool)> {
        let file = self.zip.open_file(e)?;
        let member = Member {
            name: e.name.clone(),
            dim: file.len,
            data: file.data,
            sha1: None,
        };
        let set = FileSet {
            members: vec![member],
        };
        Ok(((RAW.open)(set, &self.limits)?, file.whole))
    }
}

impl Source for Backup {
    fn names(&self) -> Vec<String> {
        self.injections.iter().map(|i| i.name.clone()).collect()
    }

    fn known(&self) -> Vec<Summary> {
        let one = |i: &Injection| {
            let (ms, dad) = (i.masses.is_some(), !i.fields.is_empty());
            let kinds = [("ms", ms), ("dad", dad)];
            Summary {
                kinds: kinds.iter().filter(|k| k.1).map(|k| k.0).collect(),
                // to count its scans the whole `.raw` would be unpacked
                empty: ms.then_some(false),
                ..Summary::default()
            }
        };
        self.injections.iter().map(one).collect()
    }

    fn not_carried(&self) -> &'static [(&'static str, &'static str)] {
        let any = self.injections.iter().any(|i| i.masses.is_some());
        if any {
            mzlab_core::conv::THERMO
        } else {
            &[]
        }
    }

    fn run(&mut self, k: usize) -> Result<Run> {
        let (mut masses, mut there) = self.masses(k);
        // a cut `.raw` says itself what it lacks
        if let Some(m) = masses.as_mut().filter(|_| !there) {
            there = m.losses(0)?.partial();
        }
        let lost = self.injections[k].unread.len() + usize::from(!self.whole);
        let mut run = Run {
            masses,
            lost: lost + usize::from(!there),
            ..Run::default()
        };
        for n in 0..self.injections[k].channels.len() {
            let read = self.trace(k, n)?;
            run.lost += usize::from(!read.as_ref().is_some_and(|r| r.1));
            run.traces
                .extend(read.map(|r| r.0).filter(|t| !t.time.is_empty()));
        }
        let (dad, lost) = self.dad(k)?;
        run.dad = dad;
        run.lost += lost;
        Ok(run)
    }

    fn about(&self, k: usize) -> About {
        let i = &self.injections[k];
        let mut about = i.about.clone();
        let unread = |n: &String| ("chromeleon", "not read".into(), n.clone(), String::new());
        about.fields.extend(i.unread.iter().map(unread));
        about
    }
}
