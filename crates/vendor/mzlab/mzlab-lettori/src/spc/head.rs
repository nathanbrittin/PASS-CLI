//! The header of the file: the new one is 512 bytes long, the old one 224.

use super::arr;

/// Points of 16 bits.
const SHORT: u8 = 0x01;
/// More than one sub-file.
const MULTI: u8 = 0x04;
/// Each sub-file has its own X values.
const OWN_X: u8 = 0x40;
/// The X values are written, not spaced evenly.
const WRITTEN_X: u8 = 0x80;

pub(super) const NEW_LEN: u64 = 512;
pub(super) const OLD_LEN: u64 = 224;
/// The bytes of a sub-file before its points.
pub(super) const SUB_LEN: u64 = 32;
/// The exponent that marks 32-bit floats.
const FLOATS: i8 = -128;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Axis {
    Mz,
    Minutes,
    Seconds,
    Nanometers,
    /// Any other, with its code.
    Other(u8),
}

impl Axis {
    fn of(code: u8) -> Axis {
        match code {
            3 => Axis::Nanometers,
            4 => Axis::Seconds,
            5 => Axis::Minutes,
            9 => Axis::Mz,
            c => Axis::Other(c),
        }
    }

    /// What a value on this axis is multiplied by to give minutes.
    pub(super) fn minutes(self) -> Option<f64> {
        match self {
            Axis::Minutes => Some(1.0),
            Axis::Seconds => Some(1.0 / 60.0),
            _ => None,
        }
    }

    /// The name the published layout gives to the axis.
    pub(super) fn name(self) -> &'static str {
        match self {
            Axis::Mz => "Mass (M/z)",
            Axis::Minutes => "Minutes",
            Axis::Seconds => "Seconds",
            Axis::Nanometers => "Nanometers (nm)",
            Axis::Other(c) => match c {
                1 => "Wavenumber (cm-1)",
                2 => "Micrometers (um)",
                6 => "Hertz (Hz)",
                7 => "Kilohertz (KHz)",
                8 => "Megahertz (MHz)",
                10 => "Parts per million (PPM)",
                11 => "Days",
                12 => "Years",
                13 => "Raman Shift (cm-1)",
                14 => "eV",
                16 => "Diode Number",
                17 => "Channel",
                18 => "Degrees",
                19 => "Temperature (F)",
                20 => "Temperature (C)",
                21 => "Temperature (K)",
                22 => "Data Points",
                23 => "Milliseconds (mSec)",
                24 => "Microseconds (uSec)",
                25 => "Nanoseconds (nSec)",
                26 => "Gigahertz (GHz)",
                27 => "Centimeters (cm)",
                28 => "Meters (m)",
                29 => "Millimeters (mm)",
                30 => "Hours",
                _ => "Arbitrary",
            },
        }
    }
}

/// How the values of a sub-file are written.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Values {
    Float,
    /// 16-bit integers with the factor of the exponent.
    Short(f64),
    /// 32-bit integers with the factor of the exponent.
    Long(f64),
    /// The same with the two halves swapped, in the old files.
    Swapped(f64),
}

impl Values {
    pub(super) fn bytes(self) -> u64 {
        if matches!(self, Values::Short(_)) {
            2
        } else {
            4
        }
    }
}

#[derive(Debug, Clone)]
pub(super) struct Head {
    pub(super) old: bool,
    pub(super) flags: u8,
    exponent: i16,
    /// Points of each sub-file; the offset of the directory when each has its own X values.
    pub(super) points: u32,
    pub(super) first: f64,
    pub(super) last: f64,
    /// Sub-files; `None` in the old files, which do not count them.
    pub(super) subs: Option<u32>,
    pub(super) x: Axis,
    pub(super) y: u8,
    pub(super) z: Axis,
    /// Between the Z values of two sub-files when they do not write their own.
    pub(super) step: f64,
    pub(super) acquired: Option<String>,
    pub(super) comment: String,
    /// (name, value) of the other texts: resolution, source, method.
    pub(super) texts: Vec<(&'static str, String)>,
    pub(super) source: String,
    /// The names the program gave to the X, Y and Z axes, over those of the codes; empty when it gave none.
    pub(super) labels: [String; 3],
}

/// A text field up to its zero, without the control characters some programs leave.
fn text(b: &[u8], at: usize, n: usize) -> String {
    let t = b.get(at..at + n).unwrap_or(&[]);
    let t = t.split(|c| *c == 0).next().unwrap_or(&[]);
    let t: String = t.iter().map(|&c| char::from(c)).collect();
    t.replace(char::is_control, " ").trim().to_string()
}

/// A date of the header as ISO 8601: two digits of the year are of the 1900s.
fn iso(y: u32, month: u32, day: u32, hour: u32, minute: u32) -> Option<String> {
    let y = if y < 100 { y + 1900 } else { y };
    let good = (1970..2100).contains(&y)
        && (1..=12).contains(&month)
        && (1..=31).contains(&day)
        && hour < 24
        && minute < 60;
    good.then(|| format!("{y:04}-{month:02}-{day:02}T{hour:02}:{minute:02}:00"))
}

fn labels(b: &[u8], at: usize) -> [String; 3] {
    let mut parts = b.get(at..at + 30).unwrap_or(&[]).split(|c| *c == 0);
    std::array::from_fn(|_| {
        let p = parts.next().unwrap_or(&[]);
        text(p, 0, p.len())
    })
}

impl Head {
    /// `None` when these bytes do not start a file of this format. The one with big-endian numbers (`4C`) was never met.
    pub(super) fn read(b: &[u8]) -> Option<Head> {
        let (flags, version) = (*b.first()?, *b.get(1)?);
        let f4 = |at| f64::from(f32::from_le_bytes(arr(b, at)));
        let f8 = |at| f64::from_le_bytes(arr(b, at));
        let u4 = |at| u32::from_le_bytes(arr(b, at));
        let mut head = match version {
            0x4B if b.len() as u64 >= NEW_LEN => {
                let d = u4(32);
                let source = text(b, 45, 9);
                Head {
                    old: false,
                    flags,
                    exponent: i16::from(i8::from_le_bytes(arr(b, 3))),
                    points: u4(4),
                    first: f8(8),
                    last: f8(16),
                    subs: Some(u4(24).max(1)),
                    x: Axis::of(b[28]),
                    y: b[29],
                    z: Axis::of(b[30]),
                    step: f4(308),
                    acquired: iso(d >> 20, d >> 16 & 15, d >> 11 & 31, d >> 6 & 31, d & 63),
                    comment: text(b, 88, 130),
                    // the program leaves four bytes before the name of the method
                    texts: vec![
                        ("resolution", text(b, 36, 9)),
                        ("method", {
                            let at = if b[260] == 0 { 264 } else { 260 };
                            text(b, at, 308 - at)
                        }),
                    ],
                    source,
                    labels: labels(b, 218),
                }
            }
            0x4D if b.len() as u64 >= OLD_LEN => {
                let points = f4(4);
                let year = u32::from(u16::from_le_bytes(arr(b, 18)));
                let of = |k: usize| u32::from(b[k]);
                Head {
                    old: true,
                    flags,
                    exponent: i16::from_le_bytes(arr(b, 2)),
                    points: if points.fract() == 0.0 {
                        points as u32
                    } else {
                        0
                    },
                    first: f4(8),
                    last: f4(12),
                    subs: None,
                    x: Axis::of(b[16]),
                    y: b[17],
                    z: Axis::of((year >> 12) as u8),
                    step: 0.0,
                    acquired: iso(year & 0xFFF, of(20), of(21), of(22), of(23)),
                    comment: text(b, 64, 130),
                    texts: vec![("resolution", text(b, 24, 8))],
                    source: String::new(),
                    labels: labels(b, 194),
                }
            }
            _ => return None,
        };
        let mass = head.labels[0].to_ascii_lowercase();
        if head.x == Axis::Other(0) && (mass.contains("m/z") || mass.starts_with("mass")) {
            head.x = Axis::Mz;
        }
        // an axis no program writes, or no point: another kind of file
        let sound = head.first.is_finite()
            && head.last.is_finite()
            && b[if head.old { 16 } else { 28 }] <= 30;
        (sound && head.points > 0).then_some(head)
    }

    pub(super) fn multi(&self) -> bool {
        self.flags & MULTI != 0
    }

    pub(super) fn own_x(&self) -> bool {
        !self.old && self.flags & OWN_X != 0
    }

    /// One list of X values for every sub-file, before the first.
    pub(super) fn shared_x(&self) -> bool {
        !self.old && self.flags & WRITTEN_X != 0 && !self.own_x()
    }

    pub(super) fn len(&self) -> u64 {
        if self.old {
            OLD_LEN
        } else {
            NEW_LEN
        }
    }

    /// How the values of a sub-file with this exponent are written; the exponent of the header counts in a file with one.
    pub(super) fn values(&self, sub: i8) -> Values {
        let e = if self.multi() {
            i16::from(sub)
        } else {
            self.exponent
        };
        let scale = |bits: i32| 2f64.powi(i32::from(e) - bits);
        if e == i16::from(FLOATS) {
            Values::Float
        } else if self.flags & SHORT != 0 {
            Values::Short(scale(16))
        } else if self.old {
            Values::Swapped(scale(32))
        } else {
            Values::Long(scale(32))
        }
    }
}
