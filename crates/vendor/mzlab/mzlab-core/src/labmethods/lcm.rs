//! A Shimadzu LabSolutions method (`.lcm`) of a triple quadrupole as a loaded method: the `Method` a `.dam` gives, so `check_against` compares both the same way.
//! OLE2 container; the mass spectrometer part is a hexadecimal block inside an XML stream, a list of blocks that each state their length (`docs/agenti/method-shimadzu.md`).
//! The pump program is not read; a value the block does not hold is absent, never guessed.

use crate::error::{Error, Result};
use crate::json::round;
use crate::methodinfo::{Experiment, Kind, Lc, Method, Transition};
use crate::ole::Ole;
use crate::readers::Limits;

/// Every spectrometer of the maker has a storage with this start; the triple quadrupoles (8030 to 8060) go on with `3030.`.
const ANY: &str = "GUMM_Information/ShimadzuLCMS";
const TRIPLE: &str = "3030.";
const MASS: &[u8] = b"<UPD ID=\"Mass\"><Val>";
/// The bytes of the part before its first block.
const HEADER: usize = 260;
/// The lengths that tell the blocks of an event apart.
const EVENT: usize = 156;
const SETTINGS: [usize; 2] = [186, 194];
const TRANSITION: usize = 110;
/// The last event leaves out the end of its closing block.
const TAIL: usize = 12;
const MRM: u32 = 15;
const PRODUCT: u32 = 14;

fn bad(message: String) -> Error {
    Error::new("err.dam.unreadable").with("message", message)
}

/// `n` bytes at `at`, little-endian. The callers read inside a block whose length was checked; past the end it is 0.
fn le(b: &[u8], at: usize, n: usize) -> u32 {
    (0..n)
        .rev()
        .fold(0, |v, i| v << 8 | u32::from(*b.get(at + i).unwrap_or(&0)))
}

/// An m/z, stored in ten-thousandths.
fn mz(b: &[u8], at: usize) -> f64 {
    f64::from(le(b, at, 4)) / 1e4
}

/// The `Mass` value of the UTF-16 XML `stream`, `size TAB 1 TAB hexadecimal digits`, as bytes: as many as it states.
fn mass_part(stream: &[u8]) -> Result<Vec<u8>> {
    // the markup and the value are ASCII: the low byte of each character is enough
    let xml: Vec<u8> = stream.iter().step_by(2).copied().collect();
    let at = xml.windows(MASS.len()).position(|w| w == MASS);
    let Some(at) = at else {
        return Err(bad("no spectrometer part in the method".into()));
    };
    let (mut size, mut tabs, mut half) = (0usize, 0, None);
    let mut out = Vec::new();
    for &c in &xml[at + MASS.len()..] {
        let Some(d) = char::from(c).to_digit(16) else {
            if c != b'\t' {
                break;
            }
            tabs += 1;
            continue;
        };
        match (tabs, half.take()) {
            (0, _) => size = size.saturating_mul(10).saturating_add(d as usize),
            (2, None) => half = Some(d),
            (2, Some(h)) => out.push((h << 4 | d) as u8),
            _ => {}
        }
    }
    if size == out.len() {
        return Ok(out);
    }
    Err(bad(format!(
        "{} of {size} bytes of the spectrometer part",
        out.len()
    )))
}

/// The compound of the event: bytes up to the first zero or control character, UTF-8 or one character per byte.
fn name_of(head: &[u8]) -> String {
    let raw = &head[12..140];
    let raw = &raw[..raw.iter().position(|&b| b < b' ').unwrap_or(raw.len())];
    match std::str::from_utf8(raw) {
        Ok(t) => t.trim().to_string(),
        Err(_) => raw.iter().map(|&b| char::from(b)).collect(),
    }
}

/// The collision energy (V) as a magnitude: the file gives it the sign of the polarity. Some files store -19999 for 20 V.
fn energy(t: &[u8]) -> f64 {
    round(f64::from(le(t, 98, 4).cast_signed()).abs() / 1e3, 1)
}

/// The experiment an event opens, from its first block.
fn opened(head: &[u8], n: usize) -> Result<Kind> {
    match le(head, 148, 2) {
        MRM => Ok(Kind::Mrm(vec![])),
        PRODUCT => Ok(Kind::Scan {
            range: None,
            ce: vec![],
            ces: vec![],
            dp: vec![],
            precursor: None,
            code: None,
        }),
        code => Err(bad(format!(
            "event {n} is of a type that is not known yet ({code})"
        ))),
    }
}

/// The transition a block of that length holds, of the compound `name`.
fn transition(block: &[u8], name: &str) -> Transition {
    Transition {
        q1: mz(block, 6),
        q3: mz(block, 10),
        dwell: f64::from(le(block, 18, 4)) / 10.0,
        name: name.to_string(),
        ce: Some(energy(block)),
        ..Default::default()
    }
}

/// Adds what a later block of the event says.
fn add(kind: &mut Kind, block: &[u8], name: &str) {
    let len = block.len();
    match kind {
        Kind::Mrm(rows) if len == TRANSITION => rows.push(transition(block, name)),
        Kind::Scan { ce, .. } if len == TRANSITION => ce.push(energy(block)),
        // Q1 from and to, Q3 from and to, before the last 100 bytes of the settings
        Kind::Scan {
            range, precursor, ..
        } if SETTINGS.contains(&len) => {
            let (lo, hi) = (mz(block, len - 92), mz(block, len - 88));
            *range = (lo < hi).then_some([lo, hi]);
            *precursor = Some(mz(block, len - 100)).filter(|q| *q > 0.0);
        }
        _ => {}
    }
}

/// The method of an `.lcm` file (`data`) named `name`. A cut file, a method of another spectrometer or an event of a type never seen is an error, not a shorter method.
pub fn read(name: &str, data: Vec<u8>) -> Result<Method> {
    let ole = Ole::open(data, name, &Limits::default())?;
    let mut other = None;
    for path in ole.paths_list() {
        let Some(model) = path.strip_prefix(ANY) else {
            continue;
        };
        if model.starts_with(TRIPLE) && model.ends_with("/GUM.METHOD") {
            return from_part(name, &mass_part(&ole.read(path).unwrap_or_default())?);
        }
        other = model.split('.').next();
    }
    Err(bad(match other {
        Some(m) => format!(
            "a method of a Shimadzu {}: only triple quadrupoles (8030 to 8060) are read",
            m.trim_start_matches('-')
        ),
        None => "no method of a Shimadzu mass spectrometer".into(),
    }))
}

/// The transitions of each event of the method a run (`.lcd`) was acquired with; `None` when it holds none that can be read. Apart from `read`, because the reader of the
/// runs is a module of the site at its size cap and needs only these.
pub fn transitions(ole: &Ole) -> Option<Vec<Vec<Transition>>> {
    let path = ole.paths_list().find(|p| {
        p.strip_prefix(ANY)
            .is_some_and(|m| m.starts_with(TRIPLE) && m.ends_with("/GUM.METHOD"))
    })?;
    let b = mass_part(&ole.read(path)?).ok()?;
    let mut events: Vec<Vec<Transition>> = Vec::new();
    let (mut at, mut name) = (HEADER, String::new());
    while at + TAIL < b.len() {
        let block = b[at..].get(..le(&b, at, 4) as usize)?;
        match block.len() {
            0..=4 => return None,
            EVENT => {
                name = name_of(block);
                events.push(Vec::new());
            }
            TRANSITION => events.last_mut()?.push(transition(block, &name)),
            _ => {}
        }
        at += block.len();
    }
    Some(events)
}

/// The method of the spectrometer part `b`.
fn from_part(name: &str, b: &[u8]) -> Result<Method> {
    let want = le(b, 254, 2) as usize;
    let mut experiments: Vec<Experiment> = Vec::new();
    let (mut at, mut end, mut signs, mut compound) = (HEADER, 0, [false; 2], String::new());
    while at + TAIL < b.len() {
        let len = le(b, at, 4) as usize;
        let n = experiments.len();
        let block = b[at..].get(..len).filter(|b| b.len() > 4);
        match (block, experiments.last_mut()) {
            (Some(head), _) if len == EVENT => {
                compound = name_of(head);
                end = end.max(le(head, 144, 4));
                if let Some(s) = signs.get_mut(le(head, 150, 2) as usize) {
                    *s = true;
                }
                experiments.push(Experiment {
                    index: n,
                    period: 0,
                    kind: opened(head, n + 1)?,
                    damaged: vec![],
                    fill: None,
                    q1_resolution: None,
                });
            }
            (Some(block), Some(e)) => add(&mut e.kind, block, &compound),
            _ => {
                return Err(bad(format!(
                    "the spectrometer part is damaged at event {}",
                    n + 1
                )))
            }
        }
        at += len;
    }
    let empty = |e: &Experiment| matches!(&e.kind, Kind::Mrm(t) if t.is_empty());
    if let Some(i) = experiments.iter().position(empty) {
        return Err(bad(format!("event {} has no transition", i + 1)));
    }
    if experiments.is_empty() || experiments.len() != want {
        return Err(bad(format!("{} of {want} events", experiments.len())));
    }
    let mut polarity = Vec::new();
    for (on, word) in [(signs[1], "negative"), (signs[0], "positive")] {
        if on {
            polarity.push(word);
        }
    }
    Ok(Method {
        name: name.to_string(),
        experiments,
        lc: (end > 0).then(|| Lc {
            gradient: vec![],
            flow: None,
            b0: None,
            run_time: Some(round(f64::from(end) / 6e4, 3)),
            pda: Default::default(),
            channels: vec![],
            oven: None,
            src: vec![],
        }),
        maker: "Shimadzu",
        polarity,
        ..Default::default()
    })
}

#[cfg(test)]
#[path = "lcm_tests.rs"]
mod tests;
