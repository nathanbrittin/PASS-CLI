//! `.sms` files (docs/agenti/varian-sms.md): the runs of the ion traps of Varian (Saturn, 4000 series). The container is that of `.xms`; in `MSData` a record of
//! 39 bytes says when a scan was measured and where its peaks are, and the peaks are packed: the step of the mass in tenths and the counts, each in one to four bytes.
//! The layout was worked out from public files with an mzML of the same run beside them; no code of another reader is used.

use super::log::Log;
use super::parts::{bytes, Directory};
use super::scans::{Event, Scan, Scans, Window};
use super::{broken, f64_at, u16_at, u32_at};
use mzlab_core::error::Result;
use mzlab_core::method_fields::Field;
use mzlab_core::readers::{Limits, Member};

/// The first bytes of a file, as in `.xms` with another version.
pub const MAGIC: [u8; 4] = [0x1c, 0x00, 0x09, 0x03];
/// The bytes of the head of `MSData`, and of a segment and of a scan after it.
const HEAD: usize = 0x42;
const SEGMENT: usize = 55;
const RECORD: usize = 39;
/// In the part of the method: the name of the first segment, how long it can be, and the bytes from one to the next.
const TITLE: usize = 54;
const TITLE_BYTES: usize = 20;
const TITLE_STEP: usize = 649;

/// What a scan of an ion trap has and one of a quadrupole has not.
#[derive(Clone, Copy)]
pub struct Trap {
    /// The masses scanned, 0 and 0 while the filament is off.
    pub low: f64,
    pub high: f64,
    /// How long the trap was filled, ms.
    pub fill_ms: f64,
}

pub struct Run {
    pub scans: Scans,
    /// Start of the acquisition, in seconds from 1970, UTC.
    pub started: u32,
    pub sample: String,
    pub log: Log,
}

/// Text of one byte a character, up to its end mark.
fn narrow(b: &[u8]) -> String {
    let text = b.split(|&c| c == 0).next().unwrap_or(b);
    let text: String = text.iter().map(|&c| char::from(c)).collect();
    text.trim().to_string()
}

/// The peaks of a scan: pairs of a step from the mass before, in tenths, and of counts; a pair of zeros ends them. The two high bits of the first byte of a number
/// say how many bytes follow it, the rest is the number, high byte first. `None` when a number is not whole.
pub fn peaks(b: &[u8]) -> Option<Vec<(f64, f64)>> {
    let mut rest = b.iter();
    let number = |rest: &mut std::slice::Iter<u8>| {
        let first = *rest.next()?;
        (0..first >> 6).try_fold(u32::from(first & 0x3F), |v, _| {
            Some(v << 8 | u32::from(*rest.next()?))
        })
    };
    let (mut tenths, mut out) = (0u64, Vec::with_capacity(b.len() / 2));
    loop {
        let (step, counts) = (number(&mut rest)?, number(&mut rest)?);
        if step == 0 && counts == 0 {
            // the pair of zeros is the end of the bytes: zeros before it are a part a stopped download left blank
            return rest.as_slice().is_empty().then_some(out);
        }
        tenths += u64::from(step);
        out.push((tenths as f64 / 10.0, f64::from(counts)));
    }
}

fn scan(r: &[u8], from: u64) -> Scan {
    Scan {
        number: u32_at(r, 8),
        time: f64_at(r, 12),
        total: f64::from(u32_at(r, 22)),
        q1: Window::Open,
        q3: Window::Open,
        top: f64::from(u32_at(r, 32)),
        segment: u16_at(r, 36),
        place: 0,
        event: Event::default(),
        at: from + u64::from(u32_at(r, 4)),
        length: u32_at(r, 0),
        trap: Some(Trap {
            low: f64::from(u16_at(r, 28)),
            high: f64::from(u16_at(r, 26)),
            fill_ms: f64::from(u16_at(r, 20)) / 1000.0,
        }),
    }
}

/// The segments of the method as settings: name, times, longest filling.
fn segments(head: &[u8], method: &[u8]) -> Vec<Field> {
    let of = |(k, s): (usize, &[u8])| {
        let group = format!("sms:Segment {}", u16_at(s, 0));
        let title = method.get(TITLE + TITLE_STEP * k..).unwrap_or(&[]);
        let title = narrow(&title[..title.len().min(TITLE_BYTES)]);
        [
            ("Name", title),
            ("Start (min)", format!("{:.2}", f64_at(s, 2))),
            ("End (min)", format!("{:.2}", f64_at(s, 10))),
            ("Longest ionization (µs)", u32_at(s, 35).to_string()),
        ]
        .map(|(n, v)| Field::new(&group, n, &v))
    };
    let all = head.chunks_exact(SEGMENT).enumerate().flat_map(of);
    all.filter(|f| !f.valore.is_empty()).collect()
}

impl Run {
    pub fn read(m: &mut Member, limits: &Limits) -> Result<Run> {
        let directory = Directory::read(m, limits)?;
        let (from, end) = directory
            .find(|n| n == b"MSData")
            .ok_or_else(|| broken("no part MSData"))?;
        let head = bytes(m, from, from + HEAD as u64, limits)?;
        let place = |at: usize| from + u64::from(u32_at(&head, at));
        let (list, records, data) = (place(0x2A), place(0x32), place(0x3A));
        if !(from < list && list <= records && records <= data && data <= end) {
            return Err(broken("the parts of MSData do not follow one another"));
        }
        let room = (data - records) / RECORD as u64;
        let declared = limits.ok_entries(room.min(u32_at(&head, 0x1E).into()))?;
        let b = bytes(m, records, records + (declared * RECORD) as u64, limits)?;
        let held = end.min(m.dim);
        let whole = |s: &Scan| {
            let timed = s.time.is_finite() && s.time >= 0.0;
            // the scans are numbered from 1: a record of zeros was left blank
            timed && s.number > 0 && s.at + u64::from(s.length) <= held
        };
        let kept = b
            .chunks_exact(RECORD)
            .map(|r| scan(r, data))
            .filter(whole)
            .collect::<Vec<_>>();
        let mut scans = Scans {
            lost: declared - kept.len(),
            list: kept,
            cut: m.dim < end,
        };
        scans.check(m, limits)?;
        let mut part = |name: &[u8]| match directory.find(|n| n.starts_with(name)) {
            Some((from, to)) => bytes(m, from, to, limits),
            None => Ok(Vec::new()),
        };
        // the name stands after a count and a time
        let sample = narrow(part(b"InjectionLog")?.get(6..28).unwrap_or(&[]));
        let program = part(b"ModAttr.")?;
        let program = [2..0x52, 0x52..0x70].map(|r| narrow(program.get(r).unwrap_or(&[])));
        let method = part(b"Method.0017.")?;
        let count = usize::from(u16_at(&head, 0x18));
        let list = bytes(
            m,
            list,
            records.min(list + (count * SEGMENT) as u64),
            limits,
        )?;
        Ok(Run {
            scans,
            started: u32_at(&head, 0x10),
            sample,
            log: Log {
                software: Some(program.join(" ").trim().to_string()).filter(|s| !s.is_empty()),
                fields: segments(&list, &method),
                ..Log::default()
            },
        })
    }
}
