//! The files of the SHRIMP ion microprobes, which date minerals: `.op`, a text with the counts, and the later `.xml` (`prawn_file`), which also has the masses.
//! Each spot is a sample; each mass is a trace with one point for each scan of the magnet, and one with the ion beam at the same moment.

use super::broken;
use super::plain::{File, Part, Peaks, PlainReader, Points, Trace};
use mzlab_core::error::Result;
use mzlab_core::method_fields::Field;
use mzlab_core::readers::{Fiducia, FileSet, Limits, Reader, ReaderEntry, CONTRATTO};

const FORMAT: &str = "SHRIMP";
/// An `.xml` is anything: only the ending of the older files is of this format.
const EXTENSIONS: [&str; 1] = [".op"];
const ENDINGS: [&str; 2] = [".op", ".xml"];
const PRAWN: &str = "<prawn_file";
/// The bytes in which the first lines, or the first element, are.
const START: usize = 2048;

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "shrimp",
    contratto: CONTRATTO,
    estensioni: &EXTENSIONS,
    riconosci: recognize,
    open,
};

/// The program ran on the old computers of Apple, where a line ends with a return alone.
fn text(b: &[u8]) -> String {
    let all: String = b.iter().map(|&c| char::from(c)).collect();
    all.replace("\r\n", "\n").replace('\r', "\n")
}

fn recognize(fs: &mut FileSet) -> Fiducia {
    if let Some(i) = fs.find(ENDINGS[0]) {
        let head = text(&fs.testa(i, START));
        let date = head.lines().nth(1).and_then(date_of);
        return match date.is_some() {
            true => Fiducia::Si,
            false => Fiducia::No,
        };
    }
    match fs.find(ENDINGS[1]) {
        Some(i) if text(&fs.testa(i, START)).contains(PRAWN) => Fiducia::Si,
        _ => Fiducia::No,
    }
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let i = ENDINGS.iter().find_map(|e| fs.find(e));
    let m = fs.members.remove(i.ok_or_else(|| fs.not_accepted())?);
    let reader = PlainReader::open(ENTRY.id, crate::not_carried::SHRIMP, m, |file, name| {
        limits.fits(file.len)?;
        let b = file.bytes(0, file.len as usize)?.unwrap_or_default();
        let all = text(b);
        let spots = match all.contains(PRAWN) {
            true => prawn(&all, name, limits)?,
            false => op(&all, name, limits)?,
        };
        if spots.is_empty() {
            return Err(broken(FORMAT, "no spot"));
        }
        Ok((spots, Box::new(NoSpectra) as Box<dyn Points>))
    })?;
    Ok(Box::new(reader))
}

struct NoSpectra;

impl Points for NoSpectra {
    fn points(&mut self, _file: &mut File, _c: usize, _k: usize) -> Result<Peaks> {
        Err(broken(FORMAT, "no spectra"))
    }
}

/// `12:48:10 19/ 8/2018` as `2018-08-19T12:48:10`, on the clock of the laboratory.
fn date_of(line: &str) -> Option<String> {
    let (time, day) = line.trim().split_once(' ')?;
    let number = |s: &str| s.trim().parse::<u32>().ok();
    let t: Option<Vec<u32>> = time.split(':').map(number).collect();
    let d: Option<Vec<u32>> = day.split('/').map(number).collect();
    match (&t?[..], &d?[..]) {
        (&[h, m, s], &[day, month, year]) if h < 24 && month <= 12 && day <= 31 => Some(format!(
            "{year:04}-{month:02}-{day:02}T{h:02}:{m:02}:{s:02}"
        )),
        _ => None,
    }
}

fn spot(name: &str, title: &str, limits: &Limits) -> Result<Part> {
    let mut p = Part::new(format!("{name} {title}").trim().to_string(), 0, limits)?;
    p.timed = true;
    p.about.maker = "Australian Scientific Instruments";
    p.about.model = FORMAT.into();
    p.about.sample = title.to_string();
    p.about.components = vec![
        ("source", "MS:1000402", "secondary ionization"),
        ("analyzer", "MS:1000080", "magnetic sector"),
    ];
    Ok(p)
}

fn numbers(line: &str, sep: char) -> Vec<f64> {
    let each = line.split(sep).map(|v| v.trim().parse());
    each.map_while(|v| v.ok()).collect()
}

/// The spots of an `.op`, one after the other: name, date, sets, scans, masses, then a line for each mass with the times, another with the counts, the zero of the beam monitor and
/// a line for each mass with the beam.
fn op(all: &str, name: &str, limits: &Limits) -> Result<Vec<Part>> {
    let mut lines = all.lines();
    let mut out = Vec::new();
    while let Some(title) = lines.by_ref().find(|l| !l.trim().is_empty()) {
        limits.ok_entries(out.len() as u64)?;
        let mut p = spot(name, title.trim(), limits)?;
        p.about.acquired = lines.next().and_then(date_of);
        let mut count = || {
            let n = lines.next().and_then(|l| l.trim().parse::<usize>().ok());
            n.unwrap_or(0)
        };
        let (_sets, scans, masses) = (count(), count(), count());
        if p.about.acquired.is_none() || masses == 0 {
            // what follows is not a spot: the file is damaged here
            p.lost = 1;
            if out.is_empty() {
                return Err(broken(FORMAT, "the first lines of a spot"));
            }
            out.push(p);
            break;
        }
        limits.ok_entries(masses as u64)?;
        let seconds = numbers(lines.next().unwrap_or_default(), '\t');
        let mut table = || -> Vec<Vec<f64>> {
            let rows = lines.by_ref().take(masses);
            rows.map(|l| numbers(l, '\t')).collect()
        };
        let (times, counts) = (table(), table());
        let zero = lines.next().unwrap_or_default().trim().to_string();
        let rows = lines.by_ref().take(masses);
        let beam: Vec<Vec<f64>> = rows.map(|l| numbers(l, '\t')).collect();
        p.about.fields = vec![Field::new("shrimp", "zero of the beam monitor", zero)];
        let none = Vec::new();
        for m in 0..masses {
            let time = times.get(m).unwrap_or(&none);
            for (what, y) in [("mass", &counts), ("beam at mass", &beam)] {
                let y = y.get(m).unwrap_or(&none);
                let n = time.len().min(y.len());
                p.lost += usize::from(n < scans.max(1));
                p.traces.push(Trace {
                    mz: None,
                    name: format!("{what} {}", m + 1),
                    dwell: seconds.get(m).copied(),
                    time: time[..n].iter().map(|t| t / 60.0).collect(),
                    y: y[..n].to_vec(),
                });
            }
        }
        out.push(p);
    }
    Ok(out)
}

/// The value of the first `<par name="NAME" value="…"/>` of a piece of the text.
fn par<'a>(piece: &'a str, name: &str) -> Option<&'a str> {
    let after = piece.split_once(&format!("name=\"{name}\""))?.1;
    let tag = after.split_once('>')?.0;
    let value = tag.split_once("value=\"")?.1;
    value.split_once('"').map(|v| v.0)
}

/// The pieces between `<open` and `</close>`; the last one can lack its end.
fn pieces<'a>(all: &'a str, open: &'a str, close: &'a str) -> impl Iterator<Item = &'a str> {
    let parts = all.split(open).skip(1);
    parts.map(move |p| p.split_once(close).map_or(p, |p| p.0))
}

fn prawn(all: &str, name: &str, limits: &Limits) -> Result<Vec<Part>> {
    let mut out = Vec::new();
    let version = pieces(all, "<software_version>", "</").next();
    for run in pieces(all, "<run>", "</run>") {
        limits.ok_entries(out.len() as u64)?;
        let mut p = spot(name, par(run, "title").unwrap_or_default(), limits)?;
        let set = run.split_once("<set>").map_or("", |s| s.1);
        if let Some((day, time)) = par(set, "date").zip(par(set, "time")) {
            p.about.acquired = Some(format!("{day}T{time}")).filter(|d| d.len() == 19);
        }
        p.about.software = version.unwrap_or_default().trim().to_string();
        let head = run.split_once("<run_table").map_or(run, |s| s.0);
        for e in head.split("<par ").skip(1) {
            let key = e.split('"').nth(1).unwrap_or_default();
            let v = par(e, key).unwrap_or_default();
            let f = Field::new("shrimp", key, v);
            p.about.fields.push(match key.contains("mount") {
                true => f.id(),
                false => f,
            });
        }
        let table = pieces(run, "<entry>", "</entry>");
        let number = |e: &str, key: &str| par(e, key)?.trim().parse::<f64>().ok();
        for e in table {
            let label = par(e, "label").unwrap_or_default();
            let mz = number(e, "amu").filter(|m| *m > 0.0);
            let trace = |name: String, mz| Trace {
                mz,
                name,
                dwell: number(e, "count_time_sec"),
                time: Vec::new(),
                y: Vec::new(),
            };
            p.traces.push(trace(label.to_string(), mz));
            p.traces.push(trace(format!("beam at {label}"), None));
        }
        limits.ok_entries(p.traces.len() as u64)?;
        let scans: usize = par(run, "scans").and_then(|n| n.parse().ok()).unwrap_or(0);
        for scan in pieces(set, "<scan ", "</scan>") {
            let each = pieces(scan, "<measurement>", "</measurement>");
            for (m, one) in each.enumerate() {
                let time = number(one, "time_stamp_sec");
                // the counts of the mass, then the beam, each in some parts
                for (b, d) in one.split("<data ").skip(1).take(2).enumerate() {
                    let list = d.split_once('>').and_then(|d| d.1.split_once("</data>"));
                    let trace = p.traces.get_mut(2 * m + b);
                    if let (Some(t), Some(list), Some(trace)) = (time, list, trace) {
                        trace.time.push(t / 60.0);
                        trace.y.push(numbers(list.0, ',').iter().sum());
                    }
                }
            }
        }
        p.lost = p.traces.iter().filter(|t| t.y.len() < scans).count();
        out.push(p);
    }
    Ok(out)
}
