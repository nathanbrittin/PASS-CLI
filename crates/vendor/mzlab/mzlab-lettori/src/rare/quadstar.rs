//! `.sac` of Quadstar (Balzers, Inficon, Pfeiffer): the quadrupoles that watch a gas. A cycle measures one or more ranges of masses, each with its detector: each range of each cycle is a spectrum.

use super::plain::{File, Part, Peaks, PlainReader, Points};
use super::{broken, latin1};
use mzlab_core::error::Result;
use mzlab_core::method_fields::Field;
use mzlab_core::method_wiff::timestamp;
use mzlab_core::readers::{Fiducia, FileSet, Limits, Reader, ReaderEntry, CONTRATTO};

const FORMAT: &str = "Quadstar";
const EXTENSIONS: [&str; 1] = [".sac"];
/// The start of the file: who and when, how many cycles, the time, then a row of 9 bytes for each block of a cycle.
const HEAD: usize = 0xc8;
const ROW: usize = 9;
/// The kind of a block with a range of masses.
const SCAN: u8 = 0x11;
/// The description of a range, with the names of its axes.
const RANGE: usize = 137;

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "quadstar",
    contratto: CONTRATTO,
    estensioni: &EXTENSIONS,
    riconosci: recognize,
    open,
};

fn u16_at(b: &[u8], at: usize) -> u16 {
    let w = b.get(at..at + 2).and_then(|w| w.try_into().ok());
    u16::from_le_bytes(w.unwrap_or_default())
}

fn u32_at(b: &[u8], at: usize) -> u32 {
    let w = b.get(at..at + 4).and_then(|w| w.try_into().ok());
    u32::from_le_bytes(w.unwrap_or_default())
}

fn f32_at(b: &[u8], at: usize) -> f32 {
    f32::from_bits(u32_at(b, at))
}

/// No signature: the date, the number of the cycles and their length must make sense.
fn recognize(fs: &mut FileSet) -> Fiducia {
    let Some(i) = fs.find(EXTENSIONS[0]) else {
        return Fiducia::No;
    };
    let b = fs.testa(i, HEAD);
    let date = b.len() == HEAD
        && b[8] < 60
        && b[9] < 60
        && b[10] < 24
        && (1..=31).contains(&b[11])
        && (1..=12).contains(&b[12]);
    match date && u32_at(&b, 0x64) > 0 && u16_at(&b, 0x68) > 0 && u32_at(&b, 0x6a) > 0 {
        true => Fiducia::Si,
        false => Fiducia::No,
    }
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let i = fs.find(EXTENSIONS[0]).ok_or_else(|| fs.not_accepted())?;
    let m = fs.members.remove(i);
    let reader = PlainReader::open(ENTRY.id, crate::not_carried::QUADSTAR, m, |file, name| {
        let (part, points) = find(file, name, limits)?;
        Ok((vec![part], Box::new(points) as Box<dyn Points>))
    })?;
    Ok(Box::new(reader))
}

struct Range {
    /// Where its values are in the first cycle.
    at: u64,
    first: f64,
    /// Points of a mass, and all of them.
    each: usize,
    points: usize,
}

struct Ranges {
    ranges: Vec<Range>,
    /// Bytes of a cycle.
    cycle: u64,
}

fn find(file: &mut File, name: &str, limits: &Limits) -> Result<(Part, Ranges)> {
    let cut = || broken(FORMAT, "cut before the measurements");
    let head = file.bytes(0, HEAD)?.ok_or_else(cut)?.to_vec();
    let (cycles, blocks) = (u32_at(&head, 0x64) as usize, u16_at(&head, 0x68) as usize);
    let cycle = u64::from(u32_at(&head, 0x6a));
    let rows = file.bytes(HEAD as u64, ROW * blocks)?;
    let rows = rows.ok_or_else(cut)?.to_vec();
    let mut fields = vec![Field::new("quadstar", "user", latin1(&head[14..0x64])).id()];
    let mut ranges = Vec::new();
    let mut units = Vec::new();
    for r in rows.chunks_exact(ROW).filter(|r| r[0] == SCAN) {
        let b = file.bytes(u64::from(u32_at(r, 1)), RANGE)?;
        let b = b.ok_or_else(cut)?;
        let (first, wide, each) = (f32_at(b, 122), u16_at(b, 126), b[128]);
        let points = usize::from(wide) * usize::from(each);
        if points == 0 || !first.is_finite() {
            return Err(broken(FORMAT, "a range of masses"));
        }
        let n = ranges.len() + 1;
        let unit = latin1(&b[15..28]);
        let to = first + f32::from(wide);
        fields.push(Field::new(
            "quadstar",
            &format!("range {n}"),
            format!("{first} to {to}"),
        ));
        for (key, v) in [
            ("signal", latin1(&b[2..15])),
            ("unit", unit.clone()),
            ("comment", latin1(&b[55..114])),
        ] {
            fields.push(Field::new("quadstar", &format!("range {n}, {key}"), v));
        }
        units.push(format!("{first} to {to} ({unit})"));
        ranges.push(Range {
            at: u64::from(u32_at(r, 5)),
            first: f64::from(first),
            each: usize::from(each),
            points,
        });
    }
    // the time of a cycle is before its first range
    let start = ranges.first().map(|r| r.at).and_then(|a| a.checked_sub(6));
    let start = start.ok_or_else(|| broken(FORMAT, "no range of masses"))?;
    let end = |r: &Range| r.at + 6 + 4 * r.points as u64;
    let last = ranges.iter().map(end).max().unwrap_or(0);
    let there = match file.len.checked_sub(last) {
        Some(rest) => (rest / cycle + 1).min(cycles as u64) as usize,
        None => 0,
    };
    limits.ok_entries((cycles * ranges.len()) as u64)?;
    let mut p = Part::new(name.to_string(), there * ranges.len(), limits)?;
    p.declared = cycles * ranges.len();
    p.profile = true;
    let mut times = Vec::with_capacity(there);
    for k in 0..there as u64 {
        let b = file.bytes(start + k * cycle, 6)?.ok_or_else(cut)?;
        // tenths of a millisecond
        times.push((f64::from(u32_at(b, 0)) + f64::from(u16_at(b, 4)) * 1e-4) / 60.0);
    }
    let n = ranges.len();
    p.times(|k| times[k / n]);
    for (k, r) in p.rows.iter_mut().enumerate() {
        r.filtro = units[k % n].clone();
    }
    p.about.maker = "Pfeiffer Vacuum (Balzers, Inficon)";
    p.about.model = "quadrupole".into();
    p.about.software = format!("Quadstar {}.{}", head[6], head[7]);
    let base = u32_at(&head, 0xc2);
    p.about.acquired = (base > 0).then(|| timestamp(i64::from(base)) + "Z");
    p.about.components = vec![
        ("source", "MS:1000389", "electron ionization"),
        ("analyzer", "MS:1000081", "quadrupole"),
    ];
    p.about.fields = fields;
    Ok((p, Ranges { ranges, cycle }))
}

impl Points for Ranges {
    fn points(&mut self, file: &mut File, _c: usize, k: usize) -> Result<Peaks> {
        let r = &self.ranges[k % self.ranges.len()];
        let at = r.at + (k / self.ranges.len()) as u64 * self.cycle;
        let b = file.bytes(at, 6 + 4 * r.points)?;
        let b = b.ok_or_else(|| broken(FORMAT, "a range that is not whole"))?;
        // a value over the full scale of the detector is written as the highest number: it is not a measurement
        let full = 10f64.powi(i32::from(u16_at(b, 4) as i16));
        let y = b[6..].chunks_exact(4).map(|c| f64::from(f32_at(c, 0)));
        let list = y.enumerate().filter(|(_, y)| *y <= full);
        Ok(list
            .map(|(i, y)| (r.first + i as f64 / r.each as f64, y))
            .unzip())
    }
}
