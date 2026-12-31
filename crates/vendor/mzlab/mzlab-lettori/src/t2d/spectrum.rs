//! The one spectrum of a `.t2d` file: a header of fixed places, the calibration in use and a zlib stream of `f32` counts, one every `step` ns.

use super::broken;
use flate2::read::ZlibDecoder;
use mzlab_core::error::Result;
use mzlab_core::readers::{Limits, Member};
use std::io::Read;

/// The first bytes of every file.
pub const MAGIC: [u8; 8] = [0xF1, 0xB6, 0xA4, 0x00, 0x34, 0x12, 0x5A, 0xA5];
/// Where the stream starts: what comes before is the header.
const DATA: usize = 484;
/// The bytes of the checksum that ends a stream. Zeros in all of them are a part that was never written.
const BLANK: usize = 4;

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Kind {
    Linear,
    Reflector,
    MsMs,
    /// A number never seen: the calibration says the level.
    Other(i16),
}

/// Flight time to m/z. With `s = √c1 · (t − c0)`, `√(m/z) = x` solves `s = x · (1 − bend · x)`: in an MS spectrum `bend` is the third coefficient; in an MS/MS one it is
/// divided by the root of the fourth, the m/z of the precursor.
#[derive(Clone, Debug)]
pub struct Calibration {
    /// Number of the equation: 1 (MS) or 3 (MS/MS).
    pub equation: i16,
    pub coefficients: Vec<f64>,
}

impl Calibration {
    fn read(b: &[u8], at: usize) -> Result<Calibration> {
        let equation = i16_at(b, at);
        let count = match equation {
            1 => 3,
            3 => 4,
            n => return Err(broken(format!("calibration equation {n} is not known"))),
        };
        let coefficients: Vec<f64> = (0..count).map(|k| f64_at(b, at + 4 + 8 * k)).collect();
        let sound = i16_at(b, at + 2) == count as i16
            && coefficients.iter().all(|c| c.is_finite())
            && coefficients[1] > 0.0
            && coefficients.get(3).is_none_or(|&m| m > 0.0);
        if !sound {
            return Err(broken("the calibration in use"));
        }
        Ok(Calibration {
            equation,
            coefficients,
        })
    }

    pub fn precursor(&self) -> Option<f64> {
        self.coefficients.get(3).copied()
    }

    /// m/z of the flight time `t` (ns); `None` before time zero and where the equation has no solution.
    fn mz(&self, t: f64) -> Option<f64> {
        let c = &self.coefficients;
        let s = c[1].sqrt() * (t - c[0]);
        let bend = c[2] / self.precursor().map_or(1.0, f64::sqrt);
        // the root of `bend · x² − x + s` near `s`, in the form that holds for any bend, zero too
        let x = 2.0 * s / (1.0 + (1.0 - 4.0 * bend * s).sqrt());
        (s >= 0.0 && x.is_finite()).then_some(x * x)
    }
}

pub struct T2d {
    pub kind: Kind,
    pub serial: i32,
    pub shots: i32,
    pub sub_spectra: i32,
    /// Flight time of the first point and between two points, in ns.
    pub start: f64,
    pub step: f64,
    pub calibration: Calibration,
    /// The file ends inside the stream: the points are those before the cut.
    pub cut: bool,
    pub mz: Vec<f64>,
    pub intensity: Vec<f32>,
}

fn i16_at(b: &[u8], at: usize) -> i16 {
    i16::from_le_bytes([b[at], b[at + 1]])
}

fn i32_at(b: &[u8], at: usize) -> i32 {
    i32::from_le_bytes(b[at..at + 4].try_into().expect("four bytes"))
}

fn f64_at(b: &[u8], at: usize) -> f64 {
    f64::from_le_bytes(b[at..at + 8].try_into().expect("eight bytes"))
}

impl T2d {
    pub fn read(m: &mut Member, limits: &Limits) -> Result<T2d> {
        if m.dim < DATA as u64 {
            return Err(broken(format!("{} bytes, less than a header", m.dim)));
        }
        let mut b = [0; DATA];
        m.data.read_at(0, &mut b)?;
        let kind = match i16_at(&b, 0xC0) {
            1 => Kind::Linear,
            2 => Kind::Reflector,
            3 => Kind::MsMs,
            n => Kind::Other(n),
        };
        let (points, packed) = (i32_at(&b, 0xC8), i32_at(&b, 0xCC));
        let (Ok(points), Ok(packed)) = (u32::try_from(points), u32::try_from(packed)) else {
            return Err(broken(format!("{points} points in {packed} bytes")));
        };
        let points = limits.ok_entries(points.into())?;
        let (start, step) = (f64_at(&b, 0xD0), f64_at(&b, 0xD8));
        if !(start.is_finite() && step.is_finite() && step > 0.0) {
            return Err(broken(format!("times from {start} ns, one every {step}")));
        }
        let calibration = Calibration::read(&b, 0x15C)?;
        let held = (m.dim - DATA as u64).min(packed.into());
        let mut cut = held < u64::from(packed);
        let mut stream = vec![0; held as usize];
        m.data.read_at(DATA as u64, &mut stream)?;
        let counts = match unpack(&stream, points, cut) {
            Err(e) => {
                // a copy that was not written to its end: read on, the zeros would unpack to counts nobody measured
                let end = stream.iter().rposition(|&v| v != 0).map_or(0, |i| i + 1);
                if stream.len() - end < BLANK {
                    return Err(e);
                }
                stream.truncate(end);
                cut = true;
                unpack(&stream, points, cut)?
            }
            read => read?,
        };
        let time = |i: usize| start + i as f64 * step;
        let point = |(i, y): (usize, f32)| Some((calibration.mz(time(i))?, y));
        let (mz, intensity): (Vec<f64>, Vec<f32>) =
            counts.into_iter().enumerate().filter_map(point).unzip();
        if mz.is_empty() || !mz.is_sorted() {
            return Err(broken("the calibration in use gives no rising m/z"));
        }
        Ok(T2d {
            kind,
            serial: i32_at(&b, 0xBC),
            shots: i32_at(&b, 0x100),
            sub_spectra: i32_at(&b, 0x104),
            start,
            step,
            calibration,
            cut,
            mz,
            intensity,
        })
    }

    pub fn level(&self) -> u8 {
        match (self.kind, self.calibration.equation) {
            (Kind::MsMs, _) | (Kind::Other(_), 3) => 2,
            _ => 1,
        }
    }
}

/// The counts of `stream`; fewer than `points` only when the file is `cut` inside it. A cut that took only the checksum leaves them all.
fn unpack(stream: &[u8], points: usize, cut: bool) -> Result<Vec<f32>> {
    let mut raw = Vec::new();
    // one byte more than declared: the end of the stream, with its checksum, is read too
    let read = ZlibDecoder::new(stream)
        .take(4 * points as u64 + 1)
        .read_to_end(&mut raw);
    let whole = read.is_ok() && raw.len() == 4 * points;
    if !whole && !(cut && raw.len() <= 4 * points) {
        return Err(broken(format!(
            "{} bytes unpacked for {points} points",
            raw.len()
        )));
    }
    let four = raw.chunks_exact(4);
    Ok(four
        .map(|v| f32::from_le_bytes(v.try_into().expect("four bytes")))
        .collect())
}

#[cfg(test)]
mod tests {
    use super::Calibration;

    #[test]
    fn the_flight_time_gives_back_the_mz_it_was_made_from() {
        for (equation, bend) in [(1, 2e-5), (1, 0.0), (3, -3e-4), (3, 3e-4)] {
            let mut coefficients = vec![120.0, 4e-6, bend];
            if equation == 3 {
                coefficients.push(1444.0);
            }
            let c = Calibration {
                equation,
                coefficients,
            };
            for mz in [100.0f64, 900.0, 2500.0] {
                let (x, m) = (mz.sqrt(), if equation == 3 { 38.0 } else { 1.0 });
                let t = 120.0 + x * (1.0 - bend / m * x) / 2e-3;
                assert!((c.mz(t).unwrap() - mz).abs() < 1e-8, "{equation} {bend}");
            }
            assert_eq!(c.mz(119.0), None);
        }
    }
}
