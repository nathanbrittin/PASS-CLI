//! `.prm`, a chromatogram of DataApex Clarity: the signal of each detector, the spectra of a diode array and the curves of the instrument (docs/agenti/traces.md).
//! An archive of named values: a byte with the length of the name, the name, a byte for the type, the value. Its tree is not read: the values come in a
//! known order. Written from the public description of rainbow and from the files.
use crate::traces::{iso_day, matrix, stem, About, One, Run, TraceReader};
use mzlab_core::error::{Error, Result};
use mzlab_core::method::{sha1_hex_bytes, SrcFile};
use mzlab_core::mzml::{ChromKind, Chromatogram};
use mzlab_core::readers::{Fiducia, FileSet, Limits, Reader, ReaderEntry, CONTRATTO};
use std::io::Read;

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "clarity-prm",
    contratto: CONTRATTO,
    estensioni: &[".prm"],
    riconosci: recognize,
    open,
};

const MAGIC: [u8; 2] = [0x5a, 0xa5];
/// The first section of the archive, after a head of fixed size.
const ROOT: &[u8] = b"\xff\xfe\xff\x04R\0o\0o\0t\0";
const BODY: usize = 0x100;
/// The start of a text, before the count of its characters.
const TEXT: [u8; 3] = [0xff, 0xfe, 0xff];
/// The last value of a whole file.
const LAST: &str = "RTFComments";
/// The type of the line of the log that says when the detector started.
const STARTED: i32 = 19716;

fn find(fs: &FileSet) -> Option<usize> {
    let prm = |n: &str| n.to_ascii_lowercase().ends_with(ENTRY.estensioni[0]);
    fs.members.iter().position(|m| prm(&m.name))
}

fn recognize(fs: &mut FileSet) -> Fiducia {
    let head = find(fs).map(|i| fs.testa(i, BODY + ROOT.len()));
    match head {
        Some(b) if b.starts_with(&MAGIC) && b.ends_with(ROOT) => Fiducia::Si,
        _ => Fiducia::No,
    }
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let i = find(&fs).ok_or_else(|| fs.not_accepted())?;
    let mut m = fs.members.remove(i);
    limits.fits(m.dim)?;
    let mut b = vec![0; m.dim as usize];
    m.data.read_at(0, &mut b)?;
    let mut found = Found::default();
    found.read(&b, limits.byte.saturating_sub(m.dim));
    if found.run.traces.is_empty() && found.run.dad.is_none() {
        let detail = "the file holds no trace of a detector";
        return Err(Error::new("err.file.traces").with("detail", detail));
    }
    let source = One {
        name: stem(&m.name),
        run: Some(found.run),
        about: About {
            manufacturer: "DataApex",
            term: ("MS:1000031", "instrument model"),
            ..found.about
        },
    };
    let files = vec![SrcFile {
        sha1: Some(sha1_hex_bytes(&b)),
        name: m.name,
        bytes: m.dim,
    }];
    Ok(Box::new(TraceReader::new(
        ENTRY.id,
        Box::new(source),
        files,
    )))
}

/// A value of the archive.
enum Value<'a> {
    Int(i32),
    Real(f64),
    Text(String),
    /// Bytes, as they are or packed (gzip); `whole` is false when the file ends before them.
    Bytes {
        b: &'a [u8],
        whole: bool,
    },
    /// The name of a section.
    Section(String),
}

fn at<const N: usize>(b: &[u8], p: usize) -> Option<[u8; N]> {
    b.get(p..)?.first_chunk::<N>().copied()
}

/// The text at `p` and where it ends.
fn text(b: &[u8], p: usize) -> Option<(String, usize)> {
    if at(b, p)? != TEXT {
        return None;
    }
    let (n, from) = match usize::from(*b.get(p + 3)?) {
        0xff => match u16::from_le_bytes(at(b, p + 4)?) {
            u16::MAX => (u32::from_le_bytes(at(b, p + 6)?) as usize, p + 10),
            n => (usize::from(n), p + 6),
        },
        n => (n, p + 4),
    };
    let end = from.checked_add(n.checked_mul(2)?)?;
    let units = b.get(from..end)?.as_chunks::<2>().0.iter();
    let units: Vec<u16> = units.map(|u| u16::from_le_bytes(*u)).collect();
    Some((String::from_utf16_lossy(&units), end))
}

/// The value at `p` with its name, and where it ends.
fn field(b: &[u8], p: usize) -> Option<(&str, Value<'_>, usize)> {
    if let Some((name, end)) = text(b, p) {
        return Some(("", Value::Section(name), end));
    }
    let n = usize::from(*b.get(p)?);
    let name = b.get(p + 1..p + 1 + n).filter(|s| !s.is_empty())?;
    let name = std::str::from_utf8(name).ok()?;
    if !name.bytes().all(|c| c.is_ascii_graphic()) {
        return None;
    }
    let from = p + 2 + n;
    let (value, end) = match b.get(from - 1)? {
        1 => (Value::Int(i32::from_le_bytes(at(b, from)?)), from + 4),
        2 | 6 => (Value::Real(f64::from_le_bytes(at(b, from)?)), from + 8),
        3 => {
            let (t, end) = text(b, from)?;
            (Value::Text(t), end)
        }
        4 | 5 => {
            let from = from + 4;
            let len = u32::from_le_bytes(at(b, from - 4)?) as usize;
            let end = from.checked_add(len)?.min(b.len());
            let whole = end - from == len;
            (
                Value::Bytes {
                    b: &b[from..end],
                    whole,
                },
                end,
            )
        }
        _ => return None,
    };
    Some((name, value, end))
}

/// The values a packed block gives, and whether it unpacks to its end.
fn unpack(b: &[u8], left: u64) -> (Vec<f32>, bool) {
    let mut raw = Vec::new();
    let read = flate2::read::GzDecoder::new(b)
        .take(left)
        .read_to_end(&mut raw);
    let (values, rest) = raw.as_chunks::<4>();
    let values = values.iter().map(|v| f32::from_le_bytes(*v)).collect();
    (
        values,
        read.is_ok() && rest.is_empty() && (raw.len() as u64) < left,
    )
}

/// A unit and the factor of its values to it, as the program writes them: `AU` and 0.001 is mAU.
#[derive(Clone, Default)]
struct Unit {
    base: String,
    factor: Option<f64>,
}

impl Unit {
    /// The kind of a trace, its unit, and the factor to it.
    fn of(&self) -> (ChromKind, String, f64) {
        let factor = self.factor.unwrap_or(1.0);
        match (self.base.as_str(), factor) {
            ("Pa", f) => (ChromKind::Pressure, "pascal".into(), f),
            ("AU", f) => (ChromKind::Pda, "mAU".into(), f * 1000.0),
            (base, 0.001) => (ChromKind::Analog, format!("m{base}"), 1.0),
            (base, f) => (ChromKind::Analog, base.into(), f),
        }
    }

    fn trace(&self, id: &str, points: Vec<(f64, f64)>) -> Chromatogram {
        let (kind, unit, factor) = self.of();
        let (time, y): (Vec<f64>, Vec<f64>) = points.into_iter().unzip();
        Chromatogram {
            index: 0,
            id: id.into(),
            kind,
            q1: None,
            q3: None,
            unit,
            time,
            intensity: y.into_iter().map(|v| v * factor).collect(),
        }
    }
}

/// What is known of a detector or of a curve before the value that ends it.
#[derive(Default)]
struct Pending {
    values: Option<Vec<f32>>,
    /// Points a minute.
    rate: f64,
    /// Points the file says there are.
    points: usize,
    damaged: bool,
    /// The arrays of a curve: the times and the values.
    arrays: [Vec<f64>; 2],
}

/// The spectra of a diode array.
#[derive(Default)]
struct Spectra {
    from: f64,
    to: f64,
    /// Spectra a second.
    rate: f64,
    wavelengths: usize,
    spectra: usize,
}

#[derive(Default)]
struct Found {
    run: Run,
    about: About,
    unit: Unit,
    /// The unit of each detector by its name.
    units: Vec<(String, Unit)>,
    now: Pending,
    dad: Spectra,
    section: String,
    /// The day the last line of the log was written.
    day: f64,
    /// The detectors the file counts, and the ones that gave a signal.
    detectors: usize,
    read: usize,
    axis: String,
}

impl Found {
    fn read(&mut self, b: &[u8], mut left: u64) {
        let (mut p, mut last) = (BODY, false);
        while p < b.len() {
            let Some((name, value, end)) = field(b, p) else {
                p += 1;
                continue;
            };
            last = name == LAST;
            match value {
                Value::Section(name) => self.section = name,
                Value::Int(v) => self.int(name, v),
                Value::Real(v) => self.real(name, v),
                Value::Text(v) => self.text(name, v),
                Value::Bytes { b, whole } => self.bytes(name, b, whole, &mut left),
            }
            p = end;
        }
        self.run.lost += self.detectors.saturating_sub(self.read);
        if self.run.lost == 0 && !last {
            // what followed the last value of a cut file is not known
            self.run.lost = 1;
        }
    }

    fn int(&mut self, name: &str, v: i32) {
        let n = usize::try_from(v).unwrap_or(0);
        match name {
            "SPoints" => self.dad.wavelengths = n,
            "TPoints" => self.dad.spectra = n,
            "RAWSize" => self.now.points = n,
            // the unit of a detector without one is not the one of the detector before
            "BaseUnitValid" => self.unit = Unit::default(),
            "CountOfDetectors" => self.detectors = n,
            "Type" if v == STARTED => self.about.acquired = iso_day(self.day),
            "VialNumber" => self.say("vial", v.to_string(), ""),
            _ => {}
        }
    }

    fn real(&mut self, name: &str, v: f64) {
        match name {
            "WaveFrom" => self.dad.from = v,
            "WaveTo" => self.dad.to = v,
            "SampleRate" => self.dad.rate = v,
            "MinTicks" => self.now.rate = v,
            "Date" => self.day = v,
            // in mL
            "InjVolume" if v > 0.0 => self.say(
                "injection volume",
                format!("{}", (v * 1e6).round() / 1e3),
                "µL",
            ),
            "CoefToBase" => {
                self.unit.factor = Some(v).filter(|f| f.is_finite() && *f > 0.0);
                self.curve();
            }
            _ => {}
        }
    }

    fn text(&mut self, name: &str, v: String) {
        match name {
            "BaseUnit" => {
                self.unit = Unit {
                    base: v,
                    factor: None,
                }
            }
            "AxisName" => self.axis = v,
            "Name" if !self.unit.base.is_empty() => {
                self.units.push((v, self.unit.clone()));
            }
            "DetName" => self.detector(&v),
            "Sample" | "SampleID" if !v.is_empty() => {
                self.about.sample.get_or_insert_with(|| v.clone());
                self.say(
                    if name == "Sample" {
                        "sample"
                    } else {
                        "sample id"
                    },
                    v,
                    "",
                );
            }
            "Analyst" => self.about.operator = Some(v).filter(|v| !v.is_empty()),
            "InstrumentName" => self.about.model = Some(v).filter(|v| !v.is_empty()),
            "MethodFileName" => self.say("method", v, ""),
            "Column" => self.say("column", v, ""),
            _ => {}
        }
    }

    /// The last value of a name stands: the ones of the method come before the ones of the run.
    fn say(&mut self, name: &str, v: String, unit: &str) {
        self.about.fields.retain(|f| f.1 != name);
        if !v.trim().is_empty() {
            let field = ("clarity", name.to_string(), v, unit.to_string());
            self.about.fields.push(field);
        }
    }

    fn bytes(&mut self, name: &str, b: &[u8], whole: bool, left: &mut u64) {
        match name {
            "RAWData6" | "DataFloat" => {
                let (values, ended) = unpack(b, *left);
                *left -= (values.len() as u64 * 4).min(*left);
                let damaged = !(ended && whole);
                if name == "RAWData6" {
                    (self.now.values, self.now.damaged) = (Some(values), damaged);
                } else {
                    self.spectra(values, damaged);
                }
            }
            "Array" => {
                let of = match self.section.as_str() {
                    "Time" => 0,
                    "Signal" => 1,
                    _ => return,
                };
                let values = b.as_chunks::<8>().0.iter();
                self.now.arrays[of] = values.map(|v| f64::from_le_bytes(*v)).collect();
            }
            _ => {}
        }
    }

    /// The name of a detector comes after its signal.
    fn detector(&mut self, name: &str) {
        let now = std::mem::take(&mut self.now);
        let Some(values) = now
            .values
            .filter(|_| now.rate > 0.0 && now.rate.is_finite())
        else {
            return;
        };
        self.read += 1;
        self.run.lost += usize::from(now.damaged || now.points > values.len());
        let unit = self.units.iter().rev().find(|u| u.0 == name);
        let unit = unit.map(|u| u.1.clone()).unwrap_or_default();
        let points = values.iter().enumerate();
        let points = points.map(|(k, y)| (k as f64 / now.rate, f64::from(*y)));
        self.run.traces.push(unit.trace(name, points.collect()));
    }

    /// The unit of a curve comes after its arrays and its name.
    fn curve(&mut self) {
        let [time, y] = std::mem::take(&mut self.now.arrays);
        if time.is_empty() || y.is_empty() {
            return;
        }
        self.run.lost += usize::from(time.len() != y.len());
        let points = time.into_iter().zip(y).collect();
        self.run.traces.push(self.unit.trace(&self.axis, points));
    }

    fn spectra(&mut self, values: Vec<f32>, damaged: bool) {
        let d = &self.dad;
        let n = d.wavelengths;
        if n < 2 || !(d.to > d.from && d.from > 0.0 && d.rate > 0.0) || values.len() < n {
            self.run.lost += 1;
            return;
        }
        let step = (d.to - d.from) / (n - 1) as f64;
        let nm = (0..n).map(|k| d.from + k as f64 * step).collect();
        let rows = values.chunks_exact(n).enumerate();
        let rows: Vec<_> = rows
            .map(|(k, y)| (k as f64 / d.rate / 60.0, y.to_vec()))
            .collect();
        self.run.lost += usize::from(damaged || rows.len() < d.spectra);
        self.run.dad = Some(matrix(nm, rows));
    }
}
