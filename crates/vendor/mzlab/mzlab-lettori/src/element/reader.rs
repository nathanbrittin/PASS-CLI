//! An ELEMENT `.dat` as a `Reader`: a trace for each mass and detector.

use super::broken;
use super::scans::{self, announced, next_scan, started, Scan, DETECTORS, MAGIC};
use crate::not_carried;
use crate::tracerun::{iso, whole, Trace, TraceReader, TraceRun};
use mzlab_core::error::Result;
use mzlab_core::method_fields::Field;
use mzlab_core::readers::{Fiducia, FileSet, Limits, Reader, ReaderEntry, CONTRATTO};

const EXTENSION: &str = ".dat";
/// What `recognize` reads of a `.dat` whose first bytes are not the ones of the format: the first scan is well before.
const HEAD: usize = 16_384;
/// The same mass in two scans, in m/z: the magnet drifts less, two masses of a method are farther.
const SAME: f64 = 0.3;
const UNITS: [&str; 3] = ["analog counts", "counts per second", "faraday counts"];

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "thermo-element",
    contratto: CONTRATTO,
    estensioni: &[EXTENSION],
    riconosci: recognize,
    open,
};

/// `.dat` is the name of many formats: only the content tells.
fn recognize(fs: &mut FileSet) -> Fiducia {
    let Some(i) = the_file(fs) else {
        return Fiducia::No;
    };
    let head = fs.testa(i, HEAD);
    if head.starts_with(MAGIC) {
        return Fiducia::Si;
    }
    match next_scan(&head, 0) {
        Some(_) => Fiducia::Forse,
        None => Fiducia::No,
    }
}

/// A lone file, or the `.dat` beside its `.inf`.
fn the_file(fs: &FileSet) -> Option<usize> {
    match fs.members.len() {
        1 => Some(0),
        2 if fs.find(".inf").is_some() => fs.find(EXTENSION),
        _ => None,
    }
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let i = the_file(&fs).ok_or_else(|| fs.not_accepted())?;
    let mut file = fs.members.remove(i);
    let b = whole(&mut file, limits)?;
    let run = read(&b)?;
    Ok(Box::new(TraceReader::new(ENTRY.id, file, run)))
}

/// A mass read by one detector, over the scans.
struct Line {
    place: usize,
    detector: usize,
    resolution: u32,
    mz: f64,
    dwell: f64,
    /// Readings at each point: one, or the points over the top of the peak.
    readings: usize,
    marked: usize,
    time: Vec<f64>,
    y: Vec<f64>,
}

/// Adds the masses of a scan to the lines; the mean of the readings is the value of a point.
fn add(lines: &mut Vec<Line>, s: &Scan) {
    for (place, m) in s.masses.iter().enumerate() {
        for detector in 0..DETECTORS.len() {
            let r = &m.readings[detector];
            if r.is_empty() && m.marked[detector] == 0 {
                continue;
            }
            let known = lines.iter().position(|l| {
                (l.place, l.detector, l.resolution) == (place, detector, s.resolution)
                    && (l.mz - m.mz).abs() < SAME
            });
            let k = known.unwrap_or_else(|| {
                lines.push(Line {
                    place,
                    detector,
                    resolution: s.resolution,
                    mz: m.mz,
                    dwell: m.dwell,
                    readings: r.len() + m.marked[detector],
                    marked: 0,
                    time: Vec::new(),
                    y: Vec::new(),
                });
                lines.len() - 1
            });
            let l = &mut lines[k];
            l.marked += m.marked[detector];
            if !r.is_empty() {
                l.time.push(f64::from(s.time) / 60_000.0);
                l.y.push(r.iter().sum::<f64>() / r.len() as f64);
            }
        }
    }
}

/// The scans of the file, the ones that are not whole, and the lines they give.
fn scans_of(b: &[u8]) -> (Vec<Scan>, usize) {
    let mut all: Vec<Scan> = Vec::new();
    let mut cut = 0;
    let mut at = next_scan(b, 0);
    while let Some(p) = at {
        at = next_scan(b, p + scans::SCAN_HEAD);
        match scans::scan(b, p, at.unwrap_or(b.len())) {
            Some(s) => {
                cut += usize::from(!s.whole);
                all.push(s);
            }
            None => cut += 1,
        }
    }
    (all, cut)
}

fn read(b: &[u8]) -> Result<TraceRun> {
    let (all, cut) = scans_of(b);
    let mut lines: Vec<Line> = Vec::new();
    all.iter().for_each(|s| add(&mut lines, s));
    // a damaged word gives a mass no other scan has
    let before = lines.len();
    if all.len() > 3 {
        lines.retain(|l| l.y.len() + l.marked > 1);
    }
    let strange = before - lines.len();
    if lines.iter().all(|l| l.y.is_empty()) {
        return Err(broken("no scan with a mass"));
    }
    mzlab_core::sortc::slice_by_key(&mut lines, |l| (l.resolution, l.place, l.detector));
    let mut run = TraceRun {
        instrument: ("Thermo Fisher Scientific", None),
        term: Some(("MS:1000125", "Thermo Finnigan instrument model")),
        components: vec![
            ("source", "MS:1000059", "inductively coupled plasma"),
            ("analyzer", "MS:1000080", "magnetic sector"),
            ("detector", "MS:1000253", "electron multiplier"),
        ],
        acquired: started(b).map(iso),
        gaps: not_carried::ELEMENT,
        ..TraceRun::default()
    };
    let expected = announced(b).unwrap_or(all.len()).max(all.len());
    let good = all.len() - cut.min(all.len());
    if good < expected || strange > 0 {
        run.lost = lines.len();
        let place = format!("{good} of {expected} scans");
        run.warnings.push(("meta.truncated", place));
    }
    if let Some(s) = all.first() {
        for (key, v) in [("ACF", s.acf), ("FCF", s.fcf)] {
            run.fields.push(Field::new("element:run", key, v));
        }
    }
    let several = lines.iter().any(|l| l.resolution != lines[0].resolution);
    for l in lines {
        let mz = (l.mz * 1e4).round() / 1e4;
        let mut name = DETECTORS[l.detector].to_string();
        if several {
            name += &format!(" R{}", l.resolution);
        }
        let place = format!("element:{mz} {name}");
        let mut put = |key: &str, v: usize| run.fields.push(Field::new(&place, key, v));
        put("resolution", l.resolution as usize);
        put("readings of each point", l.readings);
        if l.marked > 0 {
            put("readings marked as not valid, left out", l.marked);
        }
        run.traces.push(Trace {
            mz: Some(mz),
            name,
            not_time: false,
            unit: UNITS[l.detector],
            dwell: (l.dwell > 0.0).then_some(l.dwell),
            time: l.time,
            y: l.y,
        });
    }
    Ok(run)
}
