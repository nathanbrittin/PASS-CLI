//! The Q-TOF `.lcd` (LCMS-9030, storage `QTFL RawData`): survey and dependent scans as profiles, with the masses, intensities and precursors the maker's software gives (msconvert
//! uses it). The layout was learned from the Apache-2.0 crate `sage-plus-shimadzu` (rawbridge), which describes it stream by stream; see docs/agenti/shimadzu-qtof.md.

mod params;
mod pb;
mod points;
mod reader;
#[cfg(test)]
mod tests;

use mzlab_core::error::Result;
use mzlab_core::method_fields::Field;
use mzlab_core::ole::Ole;
use mzlab_core::readers::{Limits, Sample, ScanEntry};

use super::load::{Data, Event as Seen, Fam};
use super::lss::Lss;
use super::meta::{self, Meta};
use super::{cut_short, lost_streams, refusal};
use params::{Calibration, Dependent, Event};
use points::{u32_at, u64_at};

const STORAGE: &str = "QTFL RawData";
/// Bytes of a record of `Profile Index` and `Centroid Index`, and of `Retention Time`.
const INDEX: usize = 24;
const TIME: usize = 12;
/// The farthest (m/z) the peak of a precursor can be from the precursor the method wrote.
const PRECURSOR_REACH: f64 = 0.01;

/// Where a scan is and what the index does not say of it.
struct Row {
    /// Number of the scan, from 1.
    number: u64,
    /// Number of its cycle, from 1.
    cycle: u64,
    profile: u64,
    centroid: u64,
    event: Event,
    /// Sum of the raw intensities of the profile.
    sum: u64,
    /// m/z and intensity of the highest centroid.
    base: (f64, f64),
}

pub(super) struct QtofReader {
    name: String,
    dim: u64,
    sha1: String,
    samples: Vec<Sample>,
    profile: Vec<u8>,
    centroid: Vec<u8>,
    calibration: [Option<Calibration>; 2],
    rows: Vec<Row>,
    index: Vec<ScanEntry>,
    /// The events, as the method document lists them.
    seen: Data,
    meta: Meta,
    lss: Lss,
    /// Scans the file declares and that cannot be read.
    missing: usize,
    cut: bool,
    /// Streams of the container past the cut, and all of them.
    streams: (usize, usize),
}

/// The index streams of the file.
struct Streams {
    profile_index: Vec<u8>,
    centroid_index: Vec<u8>,
    times: Vec<u8>,
    sums: Vec<u8>,
}

/// Opens the Q-TOF data of `ole`; `cut`: the bytes the whole file needs when the copy is cut short.
pub(super) fn open(
    ole: Ole,
    (name, dim): (String, u64),
    cut: Option<u64>,
    limits: &Limits,
) -> Result<QtofReader> {
    let get = |n: &str| ole.read(&format!("{STORAGE}/{n}")).unwrap_or_default();
    let needed = [
        "QTFL RawData/Mass Parameters",
        "QTFL RawData/Profile Index",
        "QTFL RawData/Centroid Index",
        "QTFL RawData/Retention Time",
        "LCMSQTOF Tuning/TOF Calibration Table",
    ];
    if let Some(need) = cut
        && needed.iter().any(|n| ole.is_gone(n))
    {
        return Err(cut_short(&name, (dim, ole.blank_end()), need));
    }
    let other = |n: &str| ole.read(n).unwrap_or_default();
    let events = params::events(&get("Mass Parameters"))
        .filter(|e| !e.is_empty())
        .ok_or_else(|| refusal("Q-TOF data whose scan events are not described"))?;
    let calibration = params::calibrations(
        &other("LCMSQTOF Tuning/TOF Calibration Table"),
        &other("Mass Data Load Format/Mass Correction Cache"),
        events.iter().any(|e| e.level > 1),
    );
    if calibration.iter().all(Option::is_none) {
        return Err(refusal("Q-TOF data with no m/z calibration"));
    }
    let dependents = params::dependents(&get("DDA"));
    let streams = Streams {
        profile_index: get("Profile Index"),
        centroid_index: get("Centroid Index"),
        times: get("Retention Time"),
        sums: get("Profile TIC"),
    };
    let declared = streams.times.len() / TIME;
    let declared = limits.ok_entries(declared as u64)?;
    let mut meta = meta::collect(&ole, Fam::QTof);
    let lss = Lss::read(&ole, &mut meta, limits)?;
    let mut r = QtofReader {
        samples: Vec::new(),
        profile: get("Profile Data"),
        centroid: get("Centroid Data"),
        calibration,
        rows: Vec::new(),
        index: Vec::new(),
        seen: Data::default(),
        meta,
        lss,
        missing: 0,
        cut: cut.is_some(),
        streams: lost_streams(&ole),
        sha1: ole.sha1_hex(),
        name,
        dim,
    };
    r.list(&streams, declared, &events);
    r.precursors(&dependents);
    r.name_calibrations();
    r.missing = declared - r.rows.len();
    r.seen.events = seen(&events, &r.rows);
    r.samples.push(Sample {
        id: 0,
        name: r.name.clone(),
        scansioni: r.rows.len(),
        size: None,
    });
    Ok(r)
}

/// The events that made at least one scan.
fn seen(events: &[Event], rows: &[Row]) -> Vec<Seen> {
    events
        .iter()
        .map(|e| Seen {
            filter: filter(e, None),
            n: rows.iter().filter(|r| r.event.number == e.number).count(),
            mz: e.window,
        })
        .filter(|e| e.n > 0)
        .collect()
}

fn filter(e: &Event, precursor: Option<f64>) -> String {
    let n = e.number;
    match (e.level, precursor) {
        (1, _) => format!("TOF event {n} scan"),
        (_, None) => format!("TOF event {n} product ion"),
        (_, Some(p)) => format!("TOF event {n} product ion {p:.4}"),
    }
}

impl QtofReader {
    /// Puts in the method which calibration gives the m/z of the scans: the choice is the reader's, so the person can see it.
    fn name_calibrations(&mut self) {
        for (k, name) in ["positive", "negative"].iter().enumerate() {
            let used = self.rows.iter().any(|r| usize::from(r.event.negative) == k);
            if let (true, Some(c)) = (used, &self.calibration[k]) {
                let how = [", with the mass correction of the run", ""];
                self.meta.fields.push(Field::new(
                    "shimadzu:LCMSQTOF Tuning",
                    &format!("m/z calibration, {name} scans"),
                    format!(
                        "tuning table {}{}",
                        c.table,
                        how[usize::from(c.corrected.is_none())]
                    ),
                ));
            }
        }
    }

    /// The rows of the scans whose records agree with the index.
    fn list(&mut self, s: &Streams, declared: usize, events: &[Event]) {
        for i in 0..declared {
            if let Some((row, entry)) = self.read_row(s, i, events) {
                self.rows.push(row);
                self.index.push(entry);
            }
        }
    }

    fn read_row(&self, s: &Streams, i: usize, events: &[Event]) -> Option<(Row, ScanEntry)> {
        let p = s.profile_index.get(i * INDEX..(i + 1) * INDEX)?;
        let c = s.centroid_index.get(i * INDEX..(i + 1) * INDEX)?;
        let number = i as u64 + 1;
        let (at, centroid) = (u64_at(p, 0)?, u64_at(c, 0)?);
        let event = *events.iter().find(|e| Some(e.number) == u32_at(p, 20))?;
        let cal = self.calibration[usize::from(event.negative)]?;
        let (head, b) = points::record(&self.centroid, centroid)?;
        let own = |h: &points::Head| {
            h.scan_index == i as u32
                && u32::from(h.event) == event.number
                && h.level == u16::from(event.level)
        };
        if !own(&head) || head.profile {
            return None;
        }
        if !self.profile.is_empty() {
            let (h, _) = points::record(&self.profile, at)?;
            if !own(&h) || !h.profile {
                return None;
            }
        }
        // the sums and the highest peak are those of the centroids, as the maker's software gives them, also when the profile is read
        let (mut tic, mut base) = (0u64, (0.0, 0.0));
        for (t, y) in points::centroids(&head, b)? {
            let y = event.scale(y);
            tic += y;
            if y as f64 > base.1 {
                base = (cal.mz(t as f64), y as f64);
            }
        }
        let entry = ScanEntry {
            id: format!("scan={number}"),
            rt: f64::from(u32_at(&s.times, i * TIME)?) / 60_000.0,
            livello: event.level,
            polarita: if event.negative { -1 } else { 1 },
            tic: tic as f64,
            base_peak: Some(base.1),
            filtro: filter(&event, None),
            precursore: None,
            position: None,
        };
        let row = Row {
            number,
            cycle: u64::from(head.cycle),
            profile: at,
            centroid,
            event,
            sum: u64_at(&s.sums, i * 8)?,
            base,
        };
        Some((row, entry))
    }

    /// The precursors of the dependent scans: the peak of the survey scan the instrument chose, else the m/z it wrote.
    fn precursors(&mut self, dependents: &[Dependent]) {
        // the first survey scan of each cycle
        let mut surveys: Vec<usize> = Vec::new();
        for (k, r) in self.rows.iter().enumerate() {
            let last = surveys.last().map(|&s| self.rows[s].cycle);
            if r.event.level == 1 && last.is_none_or(|c| c < r.cycle) {
                surveys.push(k);
            }
        }
        for d in dependents {
            let k = self.rows.partition_point(|r| r.number < d.scan);
            let Some(row) = self.rows.get(k) else {
                continue;
            };
            if row.number != d.scan || row.event.level != 2 {
                continue;
            }
            let s = surveys.partition_point(|&s| self.rows[s].cycle < d.cycle);
            let survey = surveys.get(s).filter(|&&s| self.rows[s].cycle == d.cycle);
            let peak = d.peak.zip(survey);
            let mz = peak
                .and_then(|(y, &s)| self.nearest(s, y, d.mz))
                .unwrap_or_else(|| params::round4(d.mz));
            self.index[k].filtro = filter(&row.event, Some(mz));
            self.index[k].precursore = Some(mz);
        }
    }

    /// The m/z of the centroid of scan `k` with the raw intensity `y`, the nearest to `mz`.
    fn nearest(&self, k: usize, y: u64, mz: f64) -> Option<f64> {
        let row = self.rows.get(k)?;
        let cal = self.calibration[usize::from(row.event.negative)]?;
        let (h, b) = points::record(&self.centroid, row.centroid)?;
        let mut best: Option<f64> = None;
        for (t, i) in points::centroids(&h, b)? {
            let near = |m: f64| (m - mz).abs();
            let m = cal.mz(t as f64);
            if u64::from(i) == y && near(m) <= best.map_or(PRECURSOR_REACH, near) {
                best = Some(m);
            }
        }
        best
    }
}
