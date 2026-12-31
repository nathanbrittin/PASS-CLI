//! The traces of a run in the `.unt` of HyStar 3 (docs/agenti/bruker.md, "The LC"): a header of 0x45C8 bytes, then blocks of `f32` with 40 bytes after each
//! that say what they are. A block of times serves the blocks of values that follow it. Written from the files themselves.
use super::lc::in_order;
use mzlab_core::mzml::{ChromKind, Chromatogram};
use mzlab_core::pressure_unit::pascal_per;

const MAGIC: &[u8] = b"#BFALCCHROM#";
const DATA: usize = 0x45c8;
/// The bytes after a block: what it is (`u16`), its rate, its values (`u32` at 20) and the two `f64` that never change.
const TAIL: usize = 40;
const COUNT: usize = 20;
const CLOSE: [f64; 2] = [1.0, -1.0];
/// The table of the channels: type (1 = UV), name.
const CHANNELS: usize = 0x1ed0;
const CHANNEL: usize = 584;
const CHANNEL_NAME: usize = 0x20;
const UV: u32 = 1;
/// The program of the pump: its rows, what each sets (2 = flow, mL/min) and the values, 32 bytes each.
const ROWS: usize = 0x3490;
const SETS: usize = 0x37b8;
const VALUES: usize = 0x3940;
const FLOW: u32 = 2;
/// The rows there is room for between `SETS` and `VALUES`.
const ROWS_MAX: usize = (VALUES - SETS) / 4;

#[derive(Default)]
pub(super) struct Unt {
    pub(super) traces: Vec<Chromatogram>,
    /// Traces not read whole.
    pub(super) lost: usize,
}

pub(super) fn is_name(name: &str) -> bool {
    name.to_ascii_lowercase().ends_with(".unt")
}

pub(super) fn is_file(b: &[u8]) -> bool {
    b.starts_with(MAGIC)
}

fn u32_at(b: &[u8], a: usize) -> Option<u32> {
    Some(u32::from_le_bytes(b.get(a..a + 4)?.try_into().ok()?))
}

fn f64_at(b: &[u8], a: usize) -> Option<f64> {
    Some(f64::from_le_bytes(b.get(a..a + 8)?.try_into().ok()?))
}

/// The text of a field of the header, which other bytes can follow after its zero.
pub(super) fn text(b: &[u8], a: usize, room: usize) -> Option<String> {
    let t = b.get(a..a + room)?.split(|c| *c == 0).next()?;
    let t: String = t.iter().map(|&c| char::from(c)).collect();
    Some(t.trim().to_string()).filter(|t| !t.is_empty())
}

/// What a block holds.
enum Holds {
    Times { mass: bool },
    Mass,
    Uv,
    Lc(&'static str, &'static str),
    Unknown,
}

fn holds(id: u16) -> Holds {
    match id {
        0x10 => Holds::Times { mass: true },
        0x20 | 0x40 | 0x101 => Holds::Times { mass: false },
        0x04 => Holds::Mass,
        0x02 | 0x80 => Holds::Uv,
        0x102 => Holds::Lc("Pump pressure", "bar"),
        0x103 => Holds::Lc("Pump pressure 2", "bar"),
        0x104 => Holds::Lc("Pump pressure 3", "bar"),
        0x105 => Holds::Lc("Flow", ""),
        0x106 => Holds::Lc("%A", "%"),
        0x107 => Holds::Lc("%B", "%"),
        0x108 => Holds::Lc("%C", "%"),
        0x109 => Holds::Lc("%D", "%"),
        _ => Holds::Unknown,
    }
}

/// The blocks (what they are, their values) and whether something between them or after the last one is not a block.
fn blocks(b: &[u8]) -> (Vec<(u16, &[u8])>, bool) {
    let mut out = Vec::new();
    let mut odd = false;
    let (mut from, mut at) = (DATA, DATA);
    while let Some(tail) = b.get(at..at + TAIL) {
        let closes = f64_at(tail, 24) == Some(CLOSE[0]) && f64_at(tail, 32) == Some(CLOSE[1]);
        if !closes {
            at += 4;
            continue;
        }
        let n = u32_at(tail, COUNT).map_or(0, |n| n as usize * 4);
        // a damaged stretch before the block is not its values
        odd |= n != at - from;
        if n <= at - from {
            out.push((u16::from_le_bytes([tail[0], tail[1]]), &b[at - n..at]));
        }
        at += TAIL;
        from = at;
    }
    (out, odd || from < b.len())
}

fn floats(b: &[u8]) -> impl Iterator<Item = f64> + '_ {
    let all = b.as_chunks::<4>().0.iter();
    all.map(|v| f64::from(f32::from_le_bytes(*v)))
}

pub(super) fn read(b: &[u8]) -> Unt {
    let mut found = Unt::default();
    if !is_file(b) {
        found.lost = 1;
        return found;
    }
    let mut names = uv_names(b).into_iter();
    let (list, odd) = blocks(b);
    // the times in use, and whether they are those of the mass spectrometer
    let mut times: Option<(&[u8], bool)> = None;
    for (id, values) in list {
        let (name, unit, kind) = match holds(id) {
            Holds::Times { mass } => {
                times = Some((values, mass));
                continue;
            }
            Holds::Mass => continue, // the mass data give it
            Holds::Uv => {
                let name = names.next();
                (name.unwrap_or_else(|| "UV".into()), "mAU", ChromKind::Pda)
            }
            Holds::Lc(name, "bar") => (name.into(), "bar", ChromKind::Pressure),
            Holds::Lc(name, unit) => (name.into(), unit, ChromKind::Analog),
            Holds::Unknown if times.is_some_and(|t| t.1) => continue,
            Holds::Unknown => (format!("Trace {id:#x}"), "", ChromKind::Analog),
        };
        let Some((time, _)) = times.filter(|t| t.0.len() == values.len()) else {
            found.lost += 1;
            continue;
        };
        let pascal = pascal_per(unit);
        let factor = pascal.unwrap_or(1.0);
        let points = floats(time).zip(floats(values).map(|y| y * factor));
        let (time, intensity) = points
            .filter(|p| p.0.is_finite() && p.1.is_finite())
            .unzip();
        let mut t = Chromatogram {
            index: 0,
            id: name,
            kind,
            q1: None,
            q3: None,
            unit: pascal.map_or(unit, |_| "pascal").into(),
            time,
            intensity,
        };
        // the pump is read more often than it answers: the same time comes more than once, and its last value is the answer
        in_order(&mut t);
        let later = |k: usize| t.time.get(k + 1) != Some(&t.time[k]);
        let keep: Vec<usize> = (0..t.time.len()).filter(|&k| later(k)).collect();
        t.intensity = keep.iter().map(|&k| t.intensity[k]).collect();
        t.time = keep.iter().map(|&k| t.time[k]).collect();
        if t.id == "Flow" {
            t.unit = flow_unit(b, &t.intensity).into();
        }
        // a long trace is in more than one block, each with its times
        match found.traces.iter_mut().find(|o| o.id == t.id) {
            Some(o) if o.time.last() < t.time.first() => {
                o.time.append(&mut t.time);
                o.intensity.append(&mut t.intensity);
            }
            _ if t.time.is_empty() => {}
            _ => found.traces.push(t),
        }
    }
    // a channel of the method that measured nothing is one zero at time zero
    let unused = |t: &Chromatogram| t.time == [0.0] && t.intensity == [0.0];
    found.traces.retain(|t| !unused(t));
    found.lost += usize::from(odd);
    found
}

/// The names of the UV channels; HyStar calls one by its wavelength.
fn uv_names(b: &[u8]) -> Vec<String> {
    let channel = |k: usize| {
        let at = CHANNELS + k * CHANNEL;
        let name = text(b, at + CHANNEL_NAME, 64)?;
        (u32_at(b, at)? == UV).then(|| match name.parse::<f64>() {
            Ok(nm) => format!("UV {nm} nm"), // «280.000000» in some files
            Err(_) => name,
        })
    };
    (0..8).filter_map(channel).collect()
}

/// The unit of the flow: the file leaves it out, a pump writes mL/min or uL/min. The program of the pump, in mL/min, says which; "" when it does not.
fn flow_unit(b: &[u8], flow: &[f64]) -> &'static str {
    let rows = u32_at(b, ROWS).map_or(0, |n| (n as usize).min(ROWS_MAX));
    let set = (0..rows).filter(|k| u32_at(b, SETS + 4 * k) == Some(FLOW));
    let set: Vec<f64> = set
        .filter_map(|k| f64_at(b, VALUES + 32 * k + 8))
        .filter(|v| v.is_finite() && *v > 0.0)
        .collect();
    let near = |a: f64, v: f64| (a / v - 1.0).abs() < 0.02;
    let agree = |factor: f64| {
        let one = |f: &&f64| **f > 0.0 && set.iter().any(|v| near(**f, v * factor));
        flow.iter().filter(one).count() * 2 > flow.len()
    };
    match (agree(1.0), agree(1000.0)) {
        (true, false) => "mL/min",
        (false, true) => "µL/min",
        _ => "",
    }
}
