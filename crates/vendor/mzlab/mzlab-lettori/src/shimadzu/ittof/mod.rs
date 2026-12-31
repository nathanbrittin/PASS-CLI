//! The LCMS-IT-TOF `.lcd` (storage `TTFL Raw Data`): MS, MS2 and MSn scans as profiles, both polarities. No other program is known to read these files: the layout was found from the
//! files themselves, and the m/z were checked against peak lists the maker's software had exported from the same runs. See docs/agenti/shimadzu-ittof.md.

mod calibration;
mod reader;
mod record;
#[cfg(test)]
mod tests;

use mzlab_core::error::Result;
use mzlab_core::method_fields::Field;
use mzlab_core::ole::Ole;
use mzlab_core::readers::{Limits, Sample, ScanEntry};
use mzlab_core::sortc::SortC as _;

use super::load::{Data, Event as Seen, Fam};
use super::lss::Lss;
use super::meta::{self, Meta};
use super::{cut_short, lost_streams, refusal};
use calibration::Calibration;
use record::{i32_at, Head};

pub(super) const STORAGE: &str = "TTFL Raw Data";
/// Bytes of a record of `Data Index`.
const INDEX: usize = 16;
/// `MS Parameter`: where the events start, the bytes of each, and what an m/z is multiplied by.
const EVENTS: usize = 18_144;
const EVENT: usize = 6144;
const MZ: f64 = 1e4;

/// Where a scan is and what its header says.
struct Row {
    /// Number of the scan, from 1.
    number: usize,
    at: usize,
    head: Head,
    /// m/z and intensity of the highest point.
    base: (f64, f64),
}

pub(super) struct IttofReader {
    name: String,
    dim: u64,
    sha1: String,
    samples: Vec<Sample>,
    raw: Vec<u8>,
    calibration: [Option<Calibration>; 2],
    /// The m/z range of each event, by its number from 0.
    windows: Vec<(f64, f64)>,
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

/// The storage holds spectra.
pub(super) fn holds(ole: &Ole) -> bool {
    ole.read(&format!("{STORAGE}/MS Raw Data"))
        .is_some_and(|b| !b.is_empty())
}

/// Opens the IT-TOF data of `ole`; `cut`: the bytes the whole file needs when the copy is cut short.
pub(super) fn open(
    ole: Ole,
    (name, dim): (String, u64),
    cut: Option<u64>,
    limits: &Limits,
) -> Result<IttofReader> {
    let index_name = format!("{STORAGE}/Data Index");
    let get = |n: &str| ole.read(n).unwrap_or_default();
    let offsets = get(&index_name);
    // the index is written in blocks between the blocks of the scans: a copy cut short holds the first part of both
    let lost = offsets.len() < INDEX || calibration::STREAMS.iter().all(|n| ole.is_gone(n));
    if let (Some(need), true) = (cut, lost) {
        return Err(cut_short(&name, (dim, ole.blank_end()), need));
    }
    let calibration = calibration::read(&ole);
    if calibration.iter().all(Option::is_none) {
        return Err(refusal("LCMS-IT-TOF data with no m/z calibration"));
    }
    let whole = ole.size_of(&index_name).filter(|_| cut.is_some());
    let declared = limits.ok_entries(whole.unwrap_or(offsets.len() as u64) / INDEX as u64)?;
    let mut meta = meta::collect(&ole, Fam::ItTof);
    let lss = Lss::read(&ole, &mut meta, limits)?;
    let mut r = IttofReader {
        samples: Vec::new(),
        raw: get(&format!("{STORAGE}/MS Raw Data")),
        calibration,
        windows: windows(&get("TTFL Instrument Param/MS Parameter")),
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
    for k in 0..declared {
        if let Some((row, entry)) = r.read_row(&offsets, k) {
            r.rows.push(row);
            r.index.push(entry);
        }
    }
    r.missing = declared - r.rows.len();
    r.name_calibrations();
    r.seen.events = r.seen();
    r.samples.push(Sample {
        id: 0,
        name: r.name.clone(),
        scansioni: r.rows.len(),
        size: None,
    });
    Ok(r)
}

/// The m/z range each event of the method scans; none for an event whose record does not hold one.
fn windows(b: &[u8]) -> Vec<(f64, f64)> {
    let events = b.get(EVENTS..).unwrap_or(&[]).chunks_exact(EVENT);
    events
        .map(|e| {
            let mz = |at| f64::from(i32_at(e, at).unwrap_or(0)) / MZ;
            (mz(24), mz(28))
        })
        .collect()
}

fn filter(h: &Head) -> String {
    let n = u32::from(h.event) + 1;
    match (h.level, h.precursor()) {
        (1, _) => format!("TOF event {n} scan"),
        (l, None) => format!("TOF event {n} product ion MS{l}"),
        (l, Some(p)) => format!("TOF event {n} product ion MS{l} {p:.4}"),
    }
}

impl IttofReader {
    fn read_row(&self, offsets: &[u8], k: usize) -> Option<(Row, ScanEntry)> {
        let at = i32_at(offsets, k * INDEX)? as u32 as usize;
        let b = self.raw.get(at..)?;
        let head = Head::of(b).filter(|h| h.index == k as u32)?;
        let cal = self.calibration[usize::from(head.negative)]?;
        let (mut sum, mut top) = (0u64, (0u32, 0u16));
        record::counts(&head, b, |sample, n| {
            sum += u64::from(n);
            if n > top.1 {
                top = (sample, n);
            }
        })?;
        // the file keeps the total of each scan: points that do not add up to it are damaged
        if sum.checked_mul(u64::from(head.scale))? != head.total {
            return None;
        }
        let high = f64::from(top.1) * f64::from(head.scale);
        let base = if top.1 > 0 {
            (cal.mz(f64::from(head.start) + f64::from(top.0)), high)
        } else {
            (0.0, 0.0)
        };
        let entry = ScanEntry {
            id: format!("scan={}", k + 1),
            rt: f64::from(head.time) / 60_000.0,
            livello: head.level,
            polarita: if head.negative { -1 } else { 1 },
            tic: head.total as f64,
            base_peak: Some(high),
            filtro: filter(&head),
            precursore: head.precursor(),
            position: None,
        };
        let row = Row {
            number: k + 1,
            at,
            head,
            base,
        };
        Some((row, entry))
    }

    /// The m/z range of a scan: that of its event in the method, else the ends of its time axis.
    fn window(&self, h: &Head) -> Option<(f64, f64)> {
        let method = self.windows.get(usize::from(h.event));
        method
            .copied()
            .filter(|w| 0.0 < w.0 && w.0 < w.1)
            .or_else(|| {
                let cal = self.calibration[usize::from(h.negative)]?;
                let start = f64::from(h.start);
                Some((cal.mz(start), cal.mz(start + f64::from(h.samples))))
            })
    }

    /// The events that made at least one scan.
    fn seen(&self) -> Vec<Seen> {
        let mut out: Vec<(u16, Seen)> = Vec::new();
        for r in &self.rows {
            let event = r.head.event;
            if let Some((_, e)) = out.iter_mut().find(|(n, _)| *n == event) {
                e.n += 1;
            } else if let Some(mz) = self.window(&r.head) {
                let mut head = r.head;
                head.ion = 0;
                let filter = filter(&head);
                out.push((event, Seen { filter, n: 1, mz }));
            }
        }
        out.sortc_by_key(|(n, _)| *n);
        out.into_iter().map(|(_, e)| e).collect()
    }

    /// Puts in the method how the m/z of the scans were made and how well the curve fits the ions it comes from.
    fn name_calibrations(&mut self) {
        for (k, name) in ["positive", "negative"].iter().enumerate() {
            let used = self.rows.iter().any(|r| usize::from(r.head.negative) == k);
            if let (true, Some(c)) = (used, &self.calibration[k]) {
                self.meta.fields.push(Field::new(
                    "shimadzu:TTFL Tuning",
                    &format!("m/z calibration, {name} scans"),
                    format!(
                        "{} ions of the tuning, largest residual {:.1} ppm",
                        c.ions, c.residual
                    ),
                ));
            }
        }
    }
}
