//! `.raw` of the TRIFT instruments (ULVAC-PHI), a TOF-SIMS run saved ion by ion by WinCadence: a head in plain text, then blocks of ions, each with its flight time.
//! A spectrum counts the ions of one pass of the beam over the surface. By its ending the file would be one of Thermo: it starts with `SOFH`.

use super::plain::{File, Part, Peaks, PlainReader, Points};
use super::{broken, latin1};
use crate::tof_frames;
use mzlab_core::error::Result;
use mzlab_core::method_fields::Field;
use mzlab_core::readers::{Fiducia, FileSet, Limits, Reader, ReaderEntry, CONTRATTO};

const FORMAT: &str = "WinCadence";
const EXTENSIONS: [&str; 1] = [".raw"];
/// The ending the page gives to such a file, so that it does not choose the module of Thermo (`openFormats` of `upload-helpers.js`).
const ON_THE_PAGE: [&str; 2] = [".trift", ".TRIFT"];
/// The endings it had, in the same order: the program of the instrument writes capitals.
const ON_DISK: [&str; 2] = [".raw", ".RAW"];
const MAGIC: &[u8] = b"SOFH";
const END: &str = "EOFH";
/// The head is filled with spaces to `HeaderSize`.
const HEAD_MAX: usize = 1 << 16;
/// Kind (`u16`), milliseconds since the start (`u32`), six bytes that say nothing, length of the ions (`u32`).
const BLOCK_HEAD: usize = 16;
/// The kinds of a block. The two of a pass that ends hold no ion and come after the block with the record that says so.
const LAST: u16 = 0;
const IONS: u16 = 1;
const PASS_END: u16 = 2;
const PASS_START: u16 = 3;
/// An ion: its flight time in picoseconds with the highest bit set, then the point of the surface.
const ION: usize = 8;
const TIMED: u32 = 1 << 31;
/// In the second word: no ion, the beam starts again from the first point.
const NEXT_PASS: u32 = 1 << 30;
/// How much of a block is read at a time, a multiple of `ION`.
const CHUNK: u64 = 1 << 16;
const PER_MICROSECOND: f64 = 1e6;

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "trift",
    contratto: CONTRATTO,
    estensioni: &EXTENSIONS,
    riconosci: |fs| match member(fs) {
        Some(i) if fs.testa(i, MAGIC.len()) == MAGIC => Fiducia::Si,
        _ => Fiducia::No,
    },
    open,
};

fn member(fs: &FileSet) -> Option<usize> {
    fs.find(EXTENSIONS[0]).or_else(|| fs.find(ON_THE_PAGE[0]))
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let i = member(&fs).ok_or_else(|| fs.not_accepted())?;
    let mut m = fs.members.remove(i);
    for (page, disk) in ON_THE_PAGE.into_iter().zip(ON_DISK) {
        if let Some(stem) = m.name.strip_suffix(page) {
            m.name = format!("{stem}{disk}");
        }
    }
    let reader = PlainReader::open(ENTRY.id, crate::not_carried::TRIFT, m, |file, name| {
        let (part, points) = find(file, name, limits)?;
        Ok((vec![part], Box::new(points) as Box<dyn Points>))
    })?;
    Ok(Box::new(reader))
}

/// The lines `Key: value` of the head.
struct Head(Vec<(String, String)>);

impl Head {
    fn read(file: &mut File) -> Result<Head> {
        let n = file.len.min(HEAD_MAX as u64) as usize;
        let text = latin1(file.bytes(0, n)?.unwrap_or_default());
        let (lines, _) = text
            .split_once(END)
            .ok_or_else(|| broken(FORMAT, "cut before the end of the head"))?;
        let pair = |l: &str| {
            let (k, v) = l.split_once(':')?;
            Some((k.trim().to_string(), v.trim().to_string()))
        };
        Ok(Head(lines.lines().filter_map(pair).collect()))
    }

    fn get(&self, key: &str) -> &str {
        let found = self.0.iter().find(|p| p.0 == key);
        found.map_or("", |p| p.1.as_str())
    }

    fn number(&self, key: &str) -> Option<f64> {
        self.get(key).parse().ok().filter(|v: &f64| v.is_finite())
    }

    /// Only the layout that was checked is read: another one would give wrong numbers without a word.
    fn known(&self) -> Result<()> {
        for (key, value) in [("FileType", "RDSSM"), ("RawFileFormatVersion", "3.0")] {
            let found = self.get(key);
            if found != value {
                let detail = format!("{key} is '{found}', this program reads '{value}'");
                return Err(broken(FORMAT, detail));
            }
        }
        Ok(())
    }

    /// `14  4  8 16: 5: 5`: year in two digits, month, day, then the clock.
    fn date(&self) -> Option<String> {
        let text = self.get("AcqFileDate").replace(':', " ");
        let v: Vec<u32> = text
            .split_whitespace()
            .map_while(|w| w.parse().ok())
            .collect();
        let &[year, month, day, h, m, s] = v.as_slice() else {
            return None;
        };
        let good = (1..=12).contains(&month) && (1..=31).contains(&day);
        if !good || year > 99 || h > 23 || m > 59 || s > 59 {
            return None;
        }
        // the program is of the nineties
        let year = if year < 80 { 2000 + year } else { 1900 + year };
        Some(format!("{year}-{month:02}-{day:02}T{h:02}:{m:02}:{s:02}"))
    }

    fn polarity(&self) -> i8 {
        match self.get("SecIonPolarity") {
            "+" => 1,
            "-" => -1,
            _ => 0,
        }
    }
}

/// √(m/z) = `gain` · microseconds + `offset`; a bin is `step` picoseconds.
#[derive(Clone, Copy)]
struct Law {
    gain: f64,
    offset: f64,
    step: u32,
}

impl Law {
    fn of(h: &Head) -> Result<Law> {
        let gain = h.number("Mass/Time").filter(|g| *g > 0.0);
        let bin = h.number("SpecBinSize").map(|ns| (ns * 1000.0).round());
        let bin = bin.filter(|b| (1.0..1e6).contains(b));
        let law = gain.zip(h.number("MassOffset")).zip(bin);
        let ((gain, offset), bin) = law.ok_or_else(|| broken(FORMAT, "no mass scale"))?;
        let step = bin as u32;
        Ok(Law { gain, offset, step })
    }

    /// `None` before the time where the scale starts.
    fn mz(&self, bin: u32) -> Option<f64> {
        let time = f64::from(bin) * f64::from(self.step) / PER_MICROSECOND;
        let root = self.gain * time + self.offset;
        (root > 0.0).then_some(root * root)
    }
}

/// The ions of a block, or of its part in one pass.
#[derive(Clone, Copy)]
struct Stretch {
    at: u64,
    len: u64,
}

/// What the blocks hold, from one walk over the file.
struct Run {
    /// Where the ions of each pass are, and the milliseconds at its start.
    passes: Vec<(u64, Vec<Stretch>)>,
    /// The file breaks off, or a block makes no sense.
    cut: bool,
    /// Records that are neither an ion nor the start of a pass.
    unknown: u64,
    /// Ions with a time before the start of the mass scale.
    early: u64,
}

fn word(b: &[u8], at: usize) -> u32 {
    let v = b.get(at..at + 4).and_then(|v| v.try_into().ok());
    u32::from_le_bytes(v.unwrap_or_default())
}

/// Calls `f` with the place and the two words of each record of `s`.
fn records(file: &mut File, s: Stretch, mut f: impl FnMut(u64, u32, u32)) -> Result<()> {
    let end = s.at + s.len;
    let mut at = s.at;
    while at < end {
        let n = (end - at).min(CHUNK);
        let b = file.bytes(at, n as usize)?;
        let b = b.ok_or_else(|| broken(FORMAT, "a block that is not whole"))?;
        for (k, r) in b.chunks_exact(ION).enumerate() {
            f(at + (k * ION) as u64, word(r, 0), word(r, 4));
        }
        at += n;
    }
    Ok(())
}

fn walk(file: &mut File, start: u64, law: Law) -> Result<Run> {
    let mut run = Run {
        passes: vec![(0, Vec::new())],
        cut: false,
        unknown: 0,
        early: 0,
    };
    let (mut at, mut before) = (start, 0);
    loop {
        let Some(head) = file.bytes(at, BLOCK_HEAD)? else {
            run.cut = true;
            break;
        };
        let kind = u16::from_le_bytes([head[0], head[1]]);
        let (written, len) = (u64::from(word(head, 2)), u64::from(word(head, 12)));
        at += BLOCK_HEAD as u64;
        // the blocks are written one after the other: one written before the last is damaged (a head of zeros reads as the end)
        if written < before {
            run.cut = true;
            break;
        }
        match (kind, len) {
            (LAST, 0) => break,
            (PASS_END | PASS_START, 0) => {}
            (IONS, n) if n % ION as u64 == 0 => {}
            _ => {
                run.cut = true;
                break;
            }
        }
        let there = len.min(file.len - at) / ION as u64 * ION as u64;
        let whole = Stretch { at, len: there };
        let (mut from, mut starts) = (at, Vec::new());
        records(file, whole, |place, time, point| {
            if time & TIMED == 0 {
                run.unknown += 1;
            } else if point & NEXT_PASS != 0 {
                starts.push(place);
            } else if law.mz((time & !TIMED) / law.step).is_none() {
                run.early += 1;
            }
        })?;
        for place in starts {
            add(&mut run.passes, from, place);
            // a block says when it was written: the pass started after the one before
            run.passes.push((before, Vec::new()));
            from = place + ION as u64;
        }
        add(&mut run.passes, from, at + there);
        if there < len {
            run.cut = true;
            break;
        }
        (at, before) = (at + len, written);
    }
    // the beam went back and the run ended there
    if run.passes.last().is_some_and(|p| p.1.is_empty()) {
        run.passes.pop();
    }
    Ok(run)
}

/// The ions between two places of the file belong to the last pass.
fn add(passes: &mut [(u64, Vec<Stretch>)], from: u64, to: u64) {
    if let Some(p) = passes.last_mut().filter(|_| to > from) {
        p.1.push(Stretch {
            at: from,
            len: to - from,
        });
    }
}

fn find(file: &mut File, name: &str, limits: &Limits) -> Result<(Part, Passes)> {
    let head = Head::read(file)?;
    head.known()?;
    let law = Law::of(&head)?;
    let start = head.number("HeaderSize").filter(|s| *s > 0.0);
    let start = start.ok_or_else(|| broken(FORMAT, "no size of the head"))?;
    let run = walk(file, start as u64, law)?;
    if run.passes.is_empty() {
        return Err(broken(FORMAT, "no ion"));
    }
    let size = |p: &(u64, Vec<Stretch>)| p.1.iter().map(|s| s.len).sum::<u64>();
    limits.fits(2 * run.passes.iter().map(size).max().unwrap_or(0))?;
    let mut p = Part::new(name.to_string(), run.passes.len(), limits)?;
    // the pass that breaks off is given with the ions it has
    p.declared += usize::from(run.cut);
    p.profile = true;
    p.times(|k| run.passes[k].0 as f64 / 60_000.0);
    for r in &mut p.rows {
        r.polarita = head.polarity();
    }
    p.about.maker = "ULVAC-PHI";
    p.about.model = "TRIFT".into();
    p.about.software = head.get("SoftwareVersion").into();
    p.about.components = vec![
        ("source", "MS:1000402", "secondary ionization"),
        ("analyzer", "MS:1000084", "time-of-flight"),
    ];
    // by its ending it would be a file of Thermo
    p.about.source = vec![("MS:1000776", "scan number only nativeID format")];
    p.about.acquired = head.date();
    let field = |(k, v): &(String, String)| {
        let f = Field::new("wincadence", k, v);
        let person = ["Operator", "Comment", "AcqFilename"].contains(&k.as_str());
        if person {
            f.id()
        } else {
            f
        }
    };
    let told = head.0.iter().filter(|p| !p.1.is_empty());
    p.about.fields = told.map(field).collect();
    if head.get("Calibrated") == "no" {
        let text = "from the file, which says it is not calibrated";
        p.notes.push(("mass scale", text.into()));
    }
    let counts = [
        ("ions of the run with no m/z", run.early),
        ("records of the run not understood", run.unknown),
    ];
    let some = counts.into_iter().filter(|c| c.1 > 0);
    p.notes.extend(some.map(|(k, n)| (k, n.to_string())));
    let passes = run.passes.into_iter().map(|p| p.1).collect();
    Ok((p, Passes { passes, law }))
}

struct Passes {
    passes: Vec<Vec<Stretch>>,
    law: Law,
}

impl Points for Passes {
    fn points(&mut self, file: &mut File, _c: usize, k: usize) -> Result<Peaks> {
        let law = self.law;
        let mut ions = Vec::new();
        for s in &self.passes[k] {
            records(file, *s, |_, time, _| {
                if time & TIMED != 0 {
                    ions.push(((time & !TIMED) / law.step, 0, 1));
                }
            })?;
        }
        let bins = tof_frames::sum(&tof_frames::finished(ions, |b| law.mz(b)));
        let point = |(b, y)| (law.mz(b).unwrap_or(0.0), y);
        Ok(bins.into_iter().map(point).unzip())
    }
}
