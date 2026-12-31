//! The ICP-TOF instruments of Nu Instruments (Vitesse): a folder with `run.info` (the settings, JSON), `integrated.index` (which spectrum each file starts with) and the areas of the
//! peaks in `1.integ`, `2.integ` and so on. An image has a folder for each line, or group of lines, of the laser.

use super::plain::{File, Part, Peaks, PlainReader, Points};
use super::{broken, flatten, plain};
use flate2::read::GzDecoder;
use mzlab_core::error::Result;
use mzlab_core::json::{self, Value};
use mzlab_core::readers::{Fiducia, FileSet, Limits, Reader, ReaderEntry, CONTRATTO};
use mzlab_core::sortc::SortC as _;
use std::io::Read;

const FORMAT: &str = "Nu Instruments";
/// The files of a run: the first one is the settings.
const SETTINGS: &str = "run.info";
const INDEX: &str = "integrated.index";
const DATA: &str = ".integ";
/// Cycle, segment, acquisition and number of the peaks, then each peak: time, area and five bytes that are zero.
const HEAD: usize = 16;
const PEAK: usize = 13;
/// The time of a peak is in samples of half a nanosecond.
const SAMPLE_NS: f64 = 0.5;
const GZIP: [u8; 2] = [0x1f, 0x8b];

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "nu-tof",
    contratto: CONTRATTO,
    estensioni: &[],
    riconosci: recognize,
    open,
};

/// The number of an `.integ`, from its name.
fn number_of(name: &str) -> Option<u32> {
    let file = plain::short(name).to_ascii_lowercase();
    file.strip_suffix(DATA)?.parse().ok()
}

fn is(name: &str, file: &str) -> bool {
    plain::short(name).eq_ignore_ascii_case(file)
}

fn recognize(fs: &mut FileSet) -> Fiducia {
    let has = |file: &str| fs.members.iter().any(|m| is(&m.name, file));
    match has(SETTINGS) && has(INDEX) {
        true => Fiducia::Si,
        false => Fiducia::No,
    }
}

fn open(fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let mut members = fs.members;
    members.retain(|m| is(&m.name, SETTINGS) || is(&m.name, INDEX) || number_of(&m.name).is_some());
    members.sortc_by_key(|m| match number_of(&m.name) {
        Some(n) => (2, n),
        None => (u8::from(is(&m.name, INDEX)), 0),
    });
    let mut from = 0;
    let mut places = Vec::new();
    for m in &members {
        places.push((number_of(&m.name), from, m.dim));
        from += m.dim;
    }
    let path = members[0].name.replace('\\', "/");
    let folder = path.rsplit('/').nth(1).unwrap_or(&path);
    // a folder without an ending takes `.D` on its way through the app: it is not part of its name
    let name = match folder
        .len()
        .checked_sub(2)
        .and_then(|n| folder.split_at_checked(n))
    {
        Some((base, end)) if !base.is_empty() && end.eq_ignore_ascii_case(".d") => base,
        _ => folder,
    }
    .to_string();
    for m in &mut members {
        m.name = format!("{name}/{}", plain::short(&m.name));
    }
    let nc = crate::not_carried::NU;
    let reader = PlainReader::folder(ENTRY.id, nc, name, members, |file, name| {
        let (part, points) = find(file, name, &places, limits)?;
        Ok((vec![part], Box::new(points) as Box<dyn Points>))
    })?;
    Ok(Box::new(reader))
}

fn document(file: &mut File, at: u64, len: u64, limits: &Limits) -> Result<Value> {
    limits.fits(len)?;
    let b = file.bytes(at, len as usize)?.unwrap_or_default();
    json::parse(b).map_err(|_| broken(FORMAT, "the settings of the run"))
}

fn number(v: &Value, key: &str) -> Option<f64> {
    v.get(key)?.f64()
}

fn list<'a>(v: &'a Value, key: &str) -> &'a [Value] {
    match v.get(key) {
        Some(Value::Arr(l)) => l,
        _ => &[],
    }
}

/// The number of an `.integ`, where the file is in `File` and its length.
type Place = (Option<u32>, u64, u64);

struct Segment {
    /// Nanoseconds: of an acquisition, and from the pulse to the first sample.
    period: f64,
    delay: f64,
    /// Nanoseconds of the segments before it in a cycle.
    start: f64,
}

struct Row {
    /// Which file, and where in it the peaks start.
    data: usize,
    at: u64,
    peaks: u32,
    segment: usize,
}

/// The bytes of an `.integ`: in the file, or unpacked.
enum Data {
    Plain { from: u64, len: u64 },
    Held(Vec<u8>),
}

impl Data {
    fn len(&self) -> u64 {
        match self {
            Data::Plain { len, .. } => *len,
            Data::Held(b) => b.len() as u64,
        }
    }
}

struct Rows {
    data: Vec<Data>,
    rows: Vec<Row>,
    /// √(m/z) = first + second · time.
    law: (f64, f64),
    segments: Vec<Segment>,
}

/// The bytes at `at` of `data`, `None` past the end.
fn bytes<'a>(data: &'a Data, file: &'a mut File, at: u64, n: usize) -> Result<Option<&'a [u8]>> {
    match data {
        Data::Plain { from, len } => match at + n as u64 <= *len {
            true => file.bytes(from + at, n),
            false => Ok(None),
        },
        Data::Held(b) => Ok(b.get(at as usize..at as usize + n)),
    }
}

fn u32_at(b: &[u8], at: usize) -> u32 {
    let w = b.get(at..at + 4).and_then(|w| w.try_into().ok());
    u32::from_le_bytes(w.unwrap_or_default())
}

/// Unpacks what there is of a file that can break off; true when it ends well.
fn unpack(packed: &[u8], limits: &Limits) -> Result<(Vec<u8>, bool)> {
    let mut out = Vec::new();
    let max = limits.byte;
    let mut from = GzDecoder::new(packed).take(max + 1);
    let whole = from.read_to_end(&mut out).is_ok();
    limits.fits(out.len() as u64)?;
    Ok((out, whole))
}

/// The segments of a cycle, and its length in nanoseconds.
fn segments_of(run: &Value) -> (Vec<Segment>, f64) {
    let (mut segments, mut cycle) = (Vec::new(), 0.0);
    for s in list(run, "SegmentInfo") {
        let period = number(s, "AcquisitionPeriodNs").unwrap_or(0.0);
        let count = number(s, "AcquisitionCount").unwrap_or(0.0);
        segments.push(Segment {
            period,
            delay: number(s, "AcquisitionTriggerDelayNs").unwrap_or(0.0),
            start: cycle,
        });
        cycle += count * period;
    }
    (segments, cycle)
}

/// The spectra as the files give them, one after the other.
#[derive(Default)]
struct Found {
    segments: Vec<Segment>,
    cycle: f64,
    data: Vec<Data>,
    rows: Vec<Row>,
    /// Minutes.
    times: Vec<f64>,
    /// Files that are missing, spectra that break off.
    damaged: usize,
}

impl Found {
    fn read(
        mut self,
        file: &mut File,
        index: &Value,
        places: &[Place],
        limits: &Limits,
    ) -> Result<Found> {
        // the files the index names, in their order: one that is not in the folder is a loss
        let wanted: Vec<u32> = match index {
            Value::Arr(l) => (l.iter())
                .filter_map(|e| Some(number(e, "FileNum")? as u32))
                .collect(),
            _ => Vec::new(),
        };
        for w in &wanted {
            let Some(&(_, from, len)) = places.iter().find(|p| p.0 == Some(*w)) else {
                self.damaged += 1;
                continue;
            };
            let packed = file.bytes(from, 2)?.is_some_and(|b| b == GZIP);
            let one = if packed {
                limits.fits(len)?;
                let b = file.bytes(from, len as usize)?.unwrap_or_default();
                let (b, whole) = unpack(b, limits)?;
                self.damaged += usize::from(!whole);
                Data::Held(b)
            } else {
                Data::Plain { from, len }
            };
            let mut at = 0u64;
            while let Some(h) = bytes(&one, file, at, HEAD)? {
                let [c, s, a, peaks] = [0, 4, 8, 12].map(|k| u32_at(h, k));
                let next = at + HEAD as u64 + u64::from(peaks) * PEAK as u64;
                let segment = (s as usize).wrapping_sub(1);
                let Some(seg) = self
                    .segments
                    .get(segment)
                    .filter(|_| next <= one.len() && c > 0)
                else {
                    break;
                };
                let ns = f64::from(c - 1) * self.cycle + seg.start + f64::from(a) * seg.period;
                self.times.push(ns / 6e10);
                self.rows.push(Row {
                    data: self.data.len(),
                    at: at + HEAD as u64,
                    peaks,
                    segment,
                });
                limits.ok_entries(self.rows.len() as u64)?;
                at = next;
            }
            // a spectrum that breaks off
            self.damaged += usize::from(at != one.len() && !packed);
            self.data.push(one);
        }
        Ok(self)
    }
}

fn find(file: &mut File, name: &str, places: &[Place], limits: &Limits) -> Result<(Part, Rows)> {
    let run = document(file, places[0].1, places[0].2, limits)?;
    let index = document(file, places[1].1, places[1].2, limits)?;
    let law = match list(&run, "MassCalCoefficients") {
        [a, b, ..] => a.f64().zip(b.f64()),
        _ => None,
    };
    let law = law.filter(|l| l.1 != 0.0);
    let law = law.ok_or_else(|| broken(FORMAT, "no mass calibration"))?;
    let (segments, cycle) = segments_of(&run);
    let found = Found {
        segments,
        cycle,
        ..Found::default()
    };
    let found = found.read(file, &index, places, limits)?;
    if found.rows.is_empty() {
        return Err(broken(FORMAT, "no spectra"));
    }
    let mut p = Part::new(name.to_string(), found.rows.len(), limits)?;
    p.declared = found.rows.len() + found.damaged;
    p.times(|k| found.times[k]);
    let word = |key: &str| match run.get(key) {
        Some(Value::Str(s)) => s.clone(),
        _ => String::new(),
    };
    p.about.maker = FORMAT;
    p.about.model = "time-of-flight ICP-MS".into();
    p.about.sample = word("SampleName");
    p.about.acquired = Some(word("AnalysisDateTime")).filter(|d| d.len() >= 19);
    p.about.components = vec![
        ("source", "MS:1000059", "inductively coupled plasma"),
        ("analyzer", "MS:1000084", "time-of-flight"),
    ];
    if let Value::Obj(m) = &run {
        // the times at which each peak is added up are hundreds of numbers: the masses say the same
        for (key, v) in m.iter().filter(|e| e.0 != "IntegrationRegions") {
            flatten(v, "nu", key, &mut p.about.fields);
        }
    }
    let points = Rows {
        data: found.data,
        rows: found.rows,
        law,
        segments: found.segments,
    };
    Ok((p, points))
}

impl Points for Rows {
    fn points(&mut self, file: &mut File, _c: usize, k: usize) -> Result<Peaks> {
        let r = &self.rows[k];
        let b = bytes(&self.data[r.data], file, r.at, r.peaks as usize * PEAK)?;
        let b = b.ok_or_else(|| broken(FORMAT, "a spectrum that is not whole"))?;
        let delay = self.segments[r.segment].delay;
        let real = |b: &[u8], at: usize| f64::from(f32::from_bits(u32_at(b, at)));
        let mut list: Vec<(f64, f64)> = b
            .chunks_exact(PEAK)
            .map(|p| {
                let root = self.law.0 + self.law.1 * (real(p, 0) * SAMPLE_NS + delay);
                (root * root.max(0.0), real(p, 4))
            })
            .filter(|p| p.0 > 0.0 && p.1.is_finite())
            .collect();
        mzlab_core::sortc::by_first(&mut list);
        Ok(list.into_iter().unzip())
    }
}
