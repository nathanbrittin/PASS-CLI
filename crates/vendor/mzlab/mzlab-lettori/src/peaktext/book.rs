//! The spectra of the file, read once from start to end: what the text says of each one and where its points are.

use super::kind::Kind;
use super::line::{decode, number, numbers, peak, words};
use crate::exchange::by_mz;
use crate::exchange::run::{Points, Scan};
use crate::jcamp::lines::Lines;
use mzlab_core::elements::PROTON;
use mzlab_core::error::{Error, Result};
use mzlab_core::idxread::ReadAt;
use mzlab_core::readers::Limits;

mod mgf;

/// The most fields kept of one spectrum or of the file, and the longest value.
const FIELDS_MAX: usize = 100;
const VALUE_MAX: usize = 4096;

pub(super) struct Book {
    pub(super) scans: Vec<Scan>,
    /// The bytes of the points of each spectrum.
    pub(super) places: Vec<(u64, u64)>,
    /// What the file says before the first spectrum: (name, value).
    pub(super) fields: Vec<(String, String)>,
    /// An MGF: a part of the file was lost (zero bytes, a block without its first line).
    lost: bool,
    /// An MGF: the lines up to the next block belong to nothing that can be told.
    skip: bool,
}

/// The spectrum being read.
struct Open {
    scan: Scan,
    from: Option<u64>,
    points: Points,
    /// Lines among the points that are not one, and headers with a value that cannot be read.
    odd: usize,
    /// The file stops inside this spectrum.
    cut: bool,
    charges: Vec<i32>,
    /// A block of an MGF, which ends with a line of its own.
    block: bool,
    /// What a block of an MGF says in another key, used when the usual one is missing.
    other: mgf::Other,
}

impl Open {
    fn new(level: u8) -> Open {
        Open {
            scan: Scan {
                level,
                ..Scan::default()
            },
            from: None,
            points: Points::default(),
            odd: 0,
            cut: false,
            charges: Vec::new(),
            block: false,
            other: mgf::Other::default(),
        }
    }

    fn line(&mut self, at: u64, line: &[u8]) {
        match peak(line) {
            Some((x, y)) => {
                self.from.get_or_insert(at);
                self.points.0.push(x);
                self.points.1.push(y);
            }
            None if nonfinite_mass(line) => self.scan.invalid_peak = true,
            None => self.odd += usize::from(!line.trim_ascii().is_empty()),
        }
    }

    fn field(&mut self, name: &str, value: &str) {
        keep(&mut self.scan.fields, name, value);
    }
}

fn keep(all: &mut Vec<(String, String)>, name: &str, value: &str) {
    let value = value.trim();
    if all.len() < FIELDS_MAX && !value.is_empty() {
        let cut = value
            .char_indices()
            .nth(VALUE_MAX)
            .map_or(value.len(), |c| c.0);
        all.push((name.trim().to_string(), value[..cut].to_string()));
    }
}

/// NaN and infinity start with letters but still belong to the peak list.
/// Let Open::line account for them like any other invalid numeric field.
fn point_line(line: &[u8]) -> bool {
    !line.first().is_some_and(u8::is_ascii_alphabetic) || nonfinite_mass(line)
}

fn nonfinite_mass(line: &[u8]) -> bool {
    let Ok(text) = std::str::from_utf8(line.trim_ascii_start()) else {
        return false;
    };
    let Some((first, rest)) =
        text.split_once(|c: char| c.is_whitespace() || matches!(c, ',' | ';'))
    else {
        return false;
    };
    !rest.trim_start().starts_with('=') && first.parse::<f64>().is_ok_and(|v| !v.is_finite())
}

impl Book {
    pub(super) fn read(
        kind: Kind,
        data: &mut dyn ReadAt,
        size: u64,
        limits: &Limits,
    ) -> Result<Book> {
        let mut b = Book {
            scans: Vec::new(),
            places: Vec::new(),
            fields: Vec::new(),
            lost: false,
            skip: false,
        };
        let mut open: Option<Open> = None;
        Lines::new(data, 0, size).each(|at, line| {
            // no line end after the last line: an unreadable one was cut short
            let last = at + line.len() as u64 == size;
            let odd = open.as_ref().map_or(0, |o| o.odd);
            let line = line.strip_prefix(b"\xEF\xBB\xBF").unwrap_or(line);
            match kind {
                Kind::Mgf => b.mgf(&mut open, at, line, last),
                Kind::Ms => b.ms(&mut open, at, line),
                Kind::Dta | Kind::Joined => b.dta(&mut open, at, line, kind == Kind::Joined),
                Kind::Pkl => b.pkl(&mut open, at, line),
                Kind::Columns | Kind::Unknown => b.columns(&mut open, at, line),
            }
            if let Some(o) = open.as_mut().filter(|o| last && o.odd > odd) {
                o.cut = true;
            }
            if open
                .as_ref()
                .is_some_and(|o| o.points.0.len() as u64 * 12 > limits.byte)
            {
                return Err(Error::memory_budget());
            }
            limits.ok_entries(b.scans.len() as u64).map(|_| ())
        })?;
        // the block of an MGF says where it ends: this one was cut
        if kind == Kind::Mgf {
            open.iter_mut().for_each(|o| o.cut |= o.block);
        }
        b.close(&mut open, size);
        let told = b.scans.iter().any(|s| s.partial || s.unread_line);
        if let Some(s) = b.scans.last_mut().filter(|_| b.lost && !told) {
            s.unread_line = true;
        }
        Ok(b)
    }

    /// Ends the spectrum being read at byte `end`.
    fn close(&mut self, open: &mut Option<Open>, end: u64) {
        let Some(mut o) = open.take() else { return };
        o.fill();
        // a list of a precursor whose fragments were all left out has no point: it stays, empty
        let from = o.from.unwrap_or(end);
        if let [one] = o.charges[..] {
            o.scan.isolated.charge = Some(one);
        } else if !o.charges.is_empty() {
            let all: Vec<String> = o.charges.iter().map(i32::to_string).collect();
            o.field("charges", &all.join(", "));
        }
        let shape = Scan::of(&by_mz(o.points));
        self.scans.push(Scan {
            total: shape.total,
            top: shape.top,
            profile: shape.profile,
            partial: o.cut,
            unread_line: o.odd > 0,
            ..o.scan
        });
        self.places.push((from, end));
    }

    fn ms(&mut self, open: &mut Option<Open>, at: u64, line: &[u8]) {
        let tag = line.first().copied().unwrap_or(b' ');
        if point_line(line) {
            if let Some(o) = open {
                o.line(at, line);
            }
            return;
        }
        let t = decode(&line[1..]);
        let w = words(&t);
        let rest = || {
            let mut w = t.trim().splitn(2, char::is_whitespace);
            Some((w.next()?, w.next().unwrap_or_default()))
        };
        match (tag, open.as_mut()) {
            (b'S', _) => {
                self.close(open, at);
                let mz = w.get(2).and_then(|v| number(v)).filter(|v| *v > 0.0);
                let mut o = Open::new(if mz.is_some() { 2 } else { 1 });
                o.scan.precursor = mz;
                o.field("scan", w.first().unwrap_or(&""));
                *open = Some(o);
            }
            (b'H', None) => {
                if let Some((name, value)) = rest() {
                    keep(&mut self.fields, name, value);
                }
            }
            (b'Z', Some(o)) => o
                .charges
                .extend(w.first().and_then(|z| z.parse::<i32>().ok())),
            (b'I', Some(o)) => {
                if let Some((name, value)) = rest() {
                    if matches!(name, "RTime" | "RetTime") {
                        o.scan.time = number(value.trim());
                    } else {
                        o.field(name, value);
                    }
                }
            }
            _ => {}
        }
    }

    fn dta(&mut self, open: &mut Option<Open>, at: u64, line: &[u8], joined: bool) {
        let line = line.trim_ascii();
        if joined && line.starts_with(b"===") {
            self.close(open, at);
            let t = decode(line);
            let name = t.trim_matches(|c: char| c == '=' || c.is_whitespace() || c == '"');
            let mut o = Open::new(2);
            o.field("title", name);
            *open = Some(o);
            return;
        }
        let o = open.get_or_insert_with(|| Open::new(2));
        // A damaged header still consumes the header slot. Never interpret
        // the first fragment as a replacement precursor.
        if line.is_empty() || o.scan.precursor.is_some() || o.odd > 0 {
            return o.line(at, line);
        }
        match numbers(line).as_deref() {
            Some([mass, z, ..]) if *mass > 0.0 && z.fract() == 0.0 && z.abs() < 100.0 => {
                let z = z.abs();
                o.scan.precursor = Some(if z > 1.0 {
                    (mass + (z - 1.0) * PROTON) / z
                } else {
                    *mass
                });
                o.charges.extend((z >= 1.0).then_some(z as i32));
            }
            _ => o.odd += 1,
        }
    }

    /// A PKL header has three fields, a peak has two. A damaged charge
    /// must not turn the header into a peak of the previous spectrum.
    fn pkl(&mut self, open: &mut Option<Open>, at: u64, line: &[u8]) {
        let header = std::str::from_utf8(line).ok().and_then(|text| {
            let fields = words(text);
            let [mz, height, z] = fields.as_slice() else {
                return None;
            };
            Some((number(mz)?, number(height)?, number(z)))
        });
        if let Some((mz, height, charge)) = header {
            self.close(open, at);
            let mut o = Open::new(2);
            o.scan.precursor = Some(mz).filter(|v| *v > 0.0);
            o.scan.isolated.height = Some(height).filter(|h| *h > 0.0);
            if let Some(charge) = charge {
                o.charges.extend((charge >= 1.0).then_some(charge as i32));
            } else {
                o.odd += 1;
            }
            *open = Some(o);
        } else if let Some(o) = open {
            o.line(at, line);
        }
    }

    fn columns(&mut self, open: &mut Option<Open>, at: u64, line: &[u8]) {
        let points = open.as_ref().is_some_and(|o| o.from.is_some());
        if points || peak(line).is_some() {
            open.get_or_insert_with(|| Open::new(1)).line(at, line);
        } else {
            let t = decode(line.trim_ascii());
            let cut = t.find(['=', ':', ' ', '\t']).unwrap_or(0);
            let (name, value) = t.split_at(cut);
            let value = value.trim_matches(|c: char| c.is_whitespace() || "=:\"".contains(c));
            let name = if name.is_empty() { "text" } else { name };
            keep(&mut self.fields, name, if cut == 0 { &t } else { value });
        }
    }
}

/// The points between two bytes of the file, in the order of m/z.
pub(super) fn points(data: &mut dyn ReadAt, (from, end): (u64, u64)) -> Result<Points> {
    let mut out = Points::default();
    Lines::new(data, from, end).each(|_, line| {
        let line = line.strip_prefix(b"\xEF\xBB\xBF").unwrap_or(line);
        // a field among the points starts with a letter; a line with zero bytes is damage
        if let Some((x, y)) = peak(line).filter(|_| !line.contains(&0)) {
            out.0.push(x);
            out.1.push(y);
        }
        Ok(())
    })?;
    Ok(by_mz(out))
}
