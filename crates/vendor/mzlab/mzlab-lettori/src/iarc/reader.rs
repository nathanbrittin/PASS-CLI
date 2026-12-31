//! A `.iarc` as a `Reader`: each sample of the sequence is a run of traces, one for each collector and gas. The samples are listed when the file is opened, and the points of one are read
//! when it is asked for: a sequence has tens of samples.

use super::bags::document;
use super::broken;
use super::list::{Gas, List};
use super::points::{self, Points};
use super::task::{columns, seconds, whole_seconds, Task};
use crate::not_carried;
use crate::tracerun::{Trace, TraceReader, TraceRun};
use mzlab_core::error::{Error, Result};
use mzlab_core::idxread::ReadAt;
use mzlab_core::method;
use mzlab_core::method_fields::Field;
use mzlab_core::method_wiff::timestamp;
use mzlab_core::mzml::{Chromatogram, Spectrum};
use mzlab_core::mzmlwrite::Header;
use mzlab_core::readers::{
    ChromatogramEntry, Fiducia, Field as ScanField, FileSet, Format, Limits, Losses, Member,
    Reader, ReaderEntry, Sample, ScanEntry, CONTRATTO,
};
use mzlab_core::zipread::Archive;

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "elementar-iarc",
    contratto: CONTRATTO,
    estensioni: &[".iarc"],
    riconosci: recognize,
    open,
};

/// The points are in ampere; the program shows nA.
const UNIT: &str = "nA";
const NANO: f64 = 1e-9;
const POINTS: &str = ".hdf5";

fn recognize(fs: &mut FileSet) -> Fiducia {
    match fs.find(".iarc") {
        Some(i) if fs.members.len() == 1 && fs.testa(i, 4) == *b"PK\x03\x04" => Fiducia::Si,
        _ => Fiducia::No,
    }
}

/// A sample of the sequence, or an acquisition that no sample names (its document is damaged, or was after the cut of a copy).
enum Item {
    Task(Task),
    Alone(String),
}

struct Iarc {
    name: String,
    size: u64,
    sha1: Option<String>,
    limits: Limits,
    archive: Archive,
    items: Vec<Item>,
    samples: Vec<Sample>,
    lists: Vec<List>,
    /// The names of the values of a sample, by the number of the method.
    methods: Vec<(String, Vec<(String, String)>)>,
    /// Documents that do not read.
    lost: Vec<String>,
    /// The sample read last.
    held: Option<(usize, TraceReader)>,
}

/// The name of a file of the archive, without the folder an unzip and zip again may have added.
fn short(name: &str) -> &str {
    name.rsplit('/').next().unwrap_or(name)
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    if fs.members.is_empty() {
        return Err(fs.not_accepted());
    }
    let Member {
        name,
        dim: size,
        mut data,
        sha1,
    } = fs.members.remove(0);
    let sha1 = sha1.or_else(|| method::sha1_dyn(&mut *data, size).ok());
    let archive = Archive::open(data, size, limits).map_err(|e| {
        broken(
            e.params
                .iter()
                .find(|p| p.0 == "detail")
                .map_or("zip", |p| &p.1),
        )
    })?;
    let mut r = Iarc {
        name,
        size,
        sha1,
        limits: *limits,
        archive,
        items: Vec::new(),
        samples: Vec::new(),
        lists: Vec::new(),
        methods: Vec::new(),
        lost: Vec::new(),
        held: None,
    };
    r.documents()?;
    // a file without a point of any sample is damaged; most have them in the first
    for c in 0..r.items.len() {
        if !r.held(c)?.chromatograms(0)?.is_empty() {
            return Ok(Box::new(r));
        }
    }
    Err(broken("no points of any collector"))
}

impl Iarc {
    /// Reads the documents of the archive and lists its samples in the order they were run.
    fn documents(&mut self) -> Result<()> {
        let mut tasks = Vec::new();
        for e in self.archive.entries.clone() {
            let name = short(&e.name);
            let (kind, id) = name.split_once('_').unwrap_or_default();
            if !["Task", "ProcessingList", "Method"].contains(&kind) {
                continue;
            }
            let (bytes, _) = self.archive.read(&e)?;
            let Some(root) = document(&bytes) else {
                self.lost.push(name.to_string());
                continue;
            };
            match kind {
                "Task" => tasks.push(Task::read(id, &root)),
                "Method" => self.methods.push((id.to_string(), columns(&root))),
                _ => self.lists.push(List::read(&root)),
            }
        }
        // a task that acquired nothing (stopped, or a pause of the sequence) has nothing to show
        tasks.retain(|t| !t.runs.is_empty());
        tasks.sort_by(|a, b| (a.start, &a.name, &a.id).cmp(&(b.start, &b.name, &b.id)));
        let files = self.archive.entries.iter().map(|e| short(&e.name));
        let mut alone: Vec<String> = files
            .filter_map(|n| n.strip_suffix(POINTS))
            .filter(|n| !tasks.iter().any(|t| t.runs.iter().any(|r| r.id == *n)))
            .map(str::to_string)
            .collect();
        alone.sort_by_key(|n| (n.parse::<u64>().unwrap_or(u64::MAX), n.clone()));
        self.items = tasks.into_iter().map(Item::Task).collect();
        self.items.extend(alone.into_iter().map(Item::Alone));
        let sample = |(k, i): (usize, &Item)| Sample {
            id: k as u32,
            name: match i {
                Item::Task(t) if !t.name.is_empty() => t.name.clone(),
                Item::Task(t) => t.id.clone(),
                Item::Alone(n) => format!("{n}{POINTS}"),
            },
            scansioni: 0,
            size: None,
        };
        self.samples = self.items.iter().enumerate().map(sample).collect();
        Ok(())
    }

    /// The points of the acquisition `id`; why there are none.
    fn points(&mut self, id: &str) -> std::result::Result<Points, String> {
        let file = format!("{id}{POINTS}");
        let found = self.archive.entries.iter().find(|e| short(&e.name) == file);
        let e = found.cloned().ok_or("not in the file")?;
        let why = |e: Error| e.key.to_string();
        let (bytes, _) = self.archive.read(&e).map_err(why)?;
        points::read(bytes, &self.limits).map_err(why)
    }

    /// The sample `c` as a run of traces.
    fn run(&mut self, c: usize) -> Result<TraceRun> {
        let item = self
            .items
            .get(c)
            .ok_or_else(|| Error::new("error.badIndex").with("c", c))?;
        let mut run = TraceRun {
            instrument: ("Elementar", None),
            components: vec![
                ("source", "MS:1000389", "electron ionization"),
                ("analyzer", "MS:1000080", "magnetic sector"),
                ("detector", "MS:1000112", "faraday cup"),
            ],
            gaps: not_carried::IARC,
            ..TraceRun::default()
        };
        // (acquisition, seconds after the first one, seconds it took)
        let mut parts: Vec<(String, Option<f64>, Option<f64>)> = Vec::new();
        let mut list = String::new();
        match item {
            Item::Alone(id) => {
                parts.push((id.clone(), None, None));
                let place = format!("the sample of {id}{POINTS}: its name, its times");
                run.warnings.push(("meta.truncated", place));
                run.lost += 1;
            }
            Item::Task(t) => {
                let zero = t.runs.iter().find_map(|r| r.start);
                for r in &t.runs {
                    let since = zero.zip(r.start).map(|(z, s)| seconds(z, s));
                    let took = r.start.zip(r.end).map(|(s, e)| seconds(s, e));
                    parts.push((r.id.clone(), since, took.filter(|s| *s > 0.0)));
                }
                run.acquired = zero.or(t.start).map(|s| timestamp(whole_seconds(s)));
                run.sample = Some(t.name.clone()).filter(|n| !n.is_empty());
                list.clone_from(&t.list);
                run.fields.extend(self.about(t));
                let results = self.lists.iter().flat_map(|l| l.results_of(&t.id));
                run.fields.extend(results.map(copy));
            }
        }
        run.lost += self.lost.len();
        for name in &self.lost {
            run.warnings.push(("meta.truncated", name.clone()));
        }
        if !self.archive.listed {
            let place = "the end of the file, with samples or their names and results";
            run.warnings.push(("meta.truncated", place.into()));
            run.lost += 1;
        }
        for (id, since, took) in parts {
            match self.points(&id) {
                Ok(p) => {
                    let one = self.lists.iter().find(|l| l.id == list);
                    // a copy cut before the tasks can still have the list: with one there is no doubt
                    let one = one.or(self.lists.first().filter(|_| self.lists.len() == 1));
                    let gas = one.and_then(|l| l.gas(&p.gas));
                    acquisition(&mut run, &id, p, gas, since.zip(took));
                }
                Err(why) => {
                    run.lost += 1;
                    let place = format!("{id}{POINTS}: {why}");
                    run.warnings.push(("meta.truncated", place));
                }
            }
        }
        Ok(run)
    }

    /// What the analyst typed for a sample and how it ended.
    fn about(&self, t: &Task) -> Vec<Field> {
        let method = t.method.as_ref();
        let names = method.and_then(|m| self.methods.iter().find(|(id, _)| id == m));
        let mut v = Vec::new();
        for (id, value) in &t.values {
            let name = names.and_then(|(_, all)| all.iter().find(|(i, _)| i == id));
            let name = name.map_or(id.as_str(), |(_, n)| n);
            let f = Field::new("iarc:sequence", name, value);
            // a number (the weight, the vial) names nobody
            v.push(if value.parse::<f64>().is_ok() {
                f
            } else {
                f.id()
            });
        }
        v.extend((t.notes.as_ref()).map(|n| Field::new("iarc:sequence", "Notes", n).id()));
        v.extend((t.state.as_ref()).map(|s| Field::new("iarc:run", "completion", s)));
        v
    }

    fn held(&mut self, c: usize) -> Result<&mut TraceReader> {
        if self.held.as_ref().is_none_or(|(k, _)| *k != c) {
            self.held = None; // before the next one is read: two would take twice the memory
            let file = Member {
                name: self.name.clone(),
                dim: self.size,
                // its checksum is known: the bytes are not read again
                data: Box::new(Vec::new()) as Box<dyn ReadAt>,
                sha1: self.sha1.clone(),
            };
            let run = self.run(c)?;
            self.held = Some((c, TraceReader::new(ENTRY.id, file, run)));
        }
        let held = self.held.as_mut().map(|(_, r)| r);
        held.ok_or_else(|| Error::new("error.badIndex").with("c", c))
    }
}

fn copy(f: &Field) -> Field {
    Field::new(&f.origine, &f.key, &f.valore).unit(f.unita.as_deref().unwrap_or_default())
}

/// The traces of an acquisition. `clock`: seconds from the first acquisition of the sample to this one, and seconds it took. The file has no time for each point, only the number of the scan.
fn acquisition(
    run: &mut TraceRun,
    id: &str,
    p: Points,
    gas: Option<&Gas>,
    clock: Option<(f64, f64)>,
) {
    if p.scan.len() < p.declared {
        run.lost += 1;
        let place = format!("{}: {} of {} points", p.gas, p.scan.len(), p.declared);
        run.warnings.push(("meta.truncated", place));
    }
    if p.scan.is_empty() {
        return;
    }
    let time: Vec<f64> = match clock {
        Some((since, took)) => {
            let step = took / p.declared as f64;
            p.scan.iter().map(|s| (since + s * step) / 60.0).collect()
        }
        None => {
            let place = format!("the time axis of {id}{POINTS} holds: scan");
            run.warnings.push(("meta.notDecoded", place));
            p.scan.clone()
        }
    };
    if gas.is_none_or(|g| g.cups.is_empty()) {
        let place = format!("the masses of the collectors for {}", p.gas);
        run.warnings.push(("meta.notDecoded", place));
    }
    let place = format!("iarc:{}", p.gas);
    if let Some(h) = gas.and_then(|g| g.h3) {
        run.fields.push(Field::new(&place, "H3 factor", h));
    }
    for (beam, y) in p.beams {
        let mz = gas
            .and_then(|g| g.cups.iter().find(|(b, _)| *b == beam))
            .map(|c| c.1);
        run.fields
            .extend(mz.map(|m| Field::new(&place, &format!("{beam} m/z"), m)));
        let mut name = match mz {
            Some(_) => p.gas.clone(),
            None => format!("{} {beam}", p.gas).trim().to_string(),
        };
        if clock.is_none() {
            name = match mz {
                Some(m) => format!("{name} m/z {m} against scan"),
                None => format!("{name} against scan"),
            };
        }
        run.traces.push(Trace {
            mz,
            name,
            not_time: clock.is_none(),
            unit: UNIT,
            dwell: None,
            time: time.clone(),
            y: y.into_iter().map(|a| a / NANO).collect(),
        });
    }
}

impl Reader for Iarc {
    fn format(&self) -> Format {
        Format::Altro(ENTRY.id)
    }

    fn not_carried(&self) -> &'static [(&'static str, &'static str)] {
        not_carried::IARC
    }

    fn samples(&self) -> &[Sample] {
        &self.samples
    }

    fn losses(&mut self, c: usize) -> Result<Losses> {
        self.held(c)?.losses(0)
    }

    fn index(&mut self, c: usize) -> Result<&[ScanEntry]> {
        self.held(c)?.index(0)
    }

    fn scan(&mut self, c: usize, k: usize) -> Result<Spectrum> {
        self.held(c)?.scan(0, k)
    }

    fn scan_header(&mut self, c: usize, k: usize) -> Result<Vec<ScanField>> {
        self.held(c)?.scan_header(0, k)
    }

    fn chromatograms(&mut self, c: usize) -> Result<Vec<ChromatogramEntry>> {
        self.held(c)?.chromatograms(0)
    }

    fn chromatogram(&mut self, c: usize, id: &str) -> Result<Chromatogram> {
        self.held(c)?.chromatogram(0, id)
    }

    fn method(&mut self, c: usize) -> Result<String> {
        self.held(c)?.method(0)
    }

    fn mzml_header(&mut self, c: usize) -> Result<Option<Header>> {
        let mut h = self.held(c)?.mzml_header(0)?;
        if let Some(h) = &mut h {
            h.run.clone_from(&self.samples[c].name);
        }
        Ok(h)
    }
}
