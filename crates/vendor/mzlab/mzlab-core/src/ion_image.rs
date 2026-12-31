//! `/api/ionimage` (`trace image`, `docs/agenti/ion-image.md`): the image of one m/z, or of the total ion current, over the places of the scans of an
//! imaging run (`ion-image/1`); of a run of transitions, `traces.rs`. Site (`mzlab-raw-wasm`), app and CLI run `Routes::ion_image_route`, so the bytes are the same.

use crate::error::{Error, Result};
use crate::idxread::ReadAt;
use crate::json::{decode_f32, encode_f32, parse, round, Out, Value};
use crate::routes::{Query, Routes};

mod traces;
pub use traces::{has_stage, places_image, trace_image, trace_places};

/// Pixels of the longest side of an image: the step of a sparser or larger raster is widened to fit.
const SIDE: usize = 2500;
/// Decimals of a place: 10 nm of the stage, over the noise of its 32-bit numbers.
const DEC: usize = 5;
/// Half window of the ion when the request gives none (ppm).
const PPM: f64 = 20.0;

/// One axis of the raster: the place of the first pixel, the distance between two and their number.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Axis {
    from: f64,
    step: f64,
    n: usize,
    /// The distance between two pixels of the file, when `step` is larger to keep the image under `SIDE`.
    own: Option<f64>,
}

impl Axis {
    fn new(v: &[f64], step: f64) -> Axis {
        let lo = v.iter().copied().fold(f64::INFINITY, f64::min);
        let hi = v.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let own = step;
        let step = own.max((hi - lo) / (SIDE - 1) as f64);
        let own = (step > own).then_some(own);
        let step = if step > 0.0 { step } else { 1.0 };
        // `step` keeps the count under `SIDE`
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let n = ((hi - lo) / step).round() as usize + 1;
        Axis {
            from: lo,
            step,
            n,
            own,
        }
    }

    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // a place of the axis: from 0 to `n - 1`
    fn at(&self, v: f64) -> usize {
        (((v - self.from) / self.step).round() as usize).min(self.n - 1)
    }

    fn write(&self, o: &mut Out) {
        o.raw("{\"n\":")
            .int(self.n as i64)
            .raw(",\"from\":")
            .num(round(self.from, DEC))
            .raw(",\"step\":")
            .num(round(self.step, DEC))
            .raw("}");
    }
}

/// The step of a raster of whole pixels: the greatest one that every place is a multiple of (some rasters number every second pixel).
#[allow(clippy::cast_possible_truncation)] // an `f32` that is a whole number
fn whole_step(v: &[f64]) -> Option<f64> {
    if v.iter().any(|x| x.fract() != 0.0) {
        return None;
    }
    let first = *v.first()? as i64;
    let mut g = 0i64;
    for x in v {
        let mut b = (*x as i64 - first).abs();
        while b != 0 {
            (g, b) = (b, g % b);
        }
    }
    Some(g.max(1) as f64)
}

/// The step of the stage: the middle one of its moves from scan to scan along this axis. A move under a ten-thousandth of the range is noise.
fn stage_step(v: &[f64]) -> f64 {
    let lo = v.iter().copied().fold(f64::INFINITY, f64::min);
    let hi = v.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let moves = v.windows(2).map(|w| (w[1] - w[0]).abs());
    let mut moves: Vec<f64> = moves.filter(|d| *d > (hi - lo) * 1e-4).collect();
    crate::sortc::slice_by(&mut moves, f64::total_cmp);
    moves.get(moves.len() / 2).copied().unwrap_or(0.0)
}

/// What an image is of.
struct Ask {
    /// m/z and half window in Da; `None`: the total ion current.
    ion: Option<(f64, f64)>,
    precursor: Option<f64>,
    /// Divided by the total of the scan.
    tic: bool,
    /// The section, of an image of several.
    z: Option<f64>,
}

fn bad(name: &str, v: impl std::fmt::Display) -> Error {
    Error::new("err.request.badValue")
        .with("name", name)
        .with("value", v)
}

fn ask(q: &Query) -> Result<Ask> {
    let positive = |name: &str| match q.num(name)? {
        Some(v) if !(v.is_finite() && v > 0.0) => Err(bad(name, v)),
        v => Ok(v),
    };
    let ion = match positive("mz")? {
        None => None,
        Some(mz) => {
            let ppm = positive("ppm")?.unwrap_or(PPM);
            Some((mz, positive("tol")?.unwrap_or(mz * ppm * 1e-6)))
        }
    };
    Ok(Ask {
        ion,
        precursor: positive("precursor")?,
        tic: share(q)?,
        z: q.num("z")?,
    })
}

/// `norm=tic`: each scan divided by its total.
fn share(q: &Query) -> Result<bool> {
    match q.some("norm") {
        None | Some("none") => Ok(false),
        Some("tic") => Ok(true),
        Some(v) => Err(bad("norm", v)),
    }
}

/// One scan taken: its index, its place and its value.
struct Cell {
    scan: usize,
    x: f64,
    y: f64,
    /// Its intensity, and its share of `total` with `norm=tic`.
    v: f64,
    total: f64,
}

/// What the answer says before the raster.
struct Head {
    /// The value of `level` and the members after it, up to `norm`.
    what: String,
    tic: bool,
    /// The places are in mm.
    mm: bool,
    /// The members after `unit`: the size of a pixel and the section.
    place: String,
}

impl<R: ReadAt> Routes<R> {
    /// `/api/ionimage?[mz=M[&ppm=20|&tol=DA]][&level=N][&precursor=P][&norm=none|tic][&z=N]`: without `mz` the total ion current. The level defaults to the
    /// lowest one that has scans with a place, the section `z` of an image of several to the first.
    pub fn ion_image_route(&mut self, q: &Query) -> Result<Option<String>> {
        let places = self
            .idx
            .pixels()
            .ok_or_else(|| Error::new("err.image.none"))?;
        let level = match q.num("level")? {
            Some(_) => q.level(),
            None => {
                let has = |k: usize| places.xy.get(2 * k).is_some_and(|x| x.is_finite());
                let scans = self.idx.scans.iter().enumerate();
                let levels = scans.filter(|(k, _)| has(*k)).map(|(_, s)| s.level);
                levels.min().unwrap_or(1)
            }
        };
        let ask = ask(q)?;
        let sections = places.sections();
        let section = match ask.z {
            Some(z) if !sections.contains(&z) => return Err(bad("z", z)),
            z => z.or(sections.first().copied()),
        };
        let none = || Error::new("err.dad.msNoLevel").with("level", level);
        let si = self.idx.trace_section(level, self.pol).ok_or_else(none)?;
        let y = match ask.ion {
            Some((mz, tol)) => Some(self.xic_in(Some(si), mz, tol)?.1),
            None => None,
        };
        let a = self.idx.arrays(si)?;
        let (ids, total) = (a.scan_ids.clone(), a.sumint.clone());
        let y = y.unwrap_or_else(|| total.clone());
        let mut points = Vec::with_capacity(ids.len());
        for (i, id) in ids.iter().enumerate() {
            let Ok(k) = usize::try_from(*id) else {
                continue;
            };
            let at = (places.xy.get(2 * k), places.xy.get(2 * k + 1));
            let (Some(&x), Some(&w)) = at else { continue };
            let other = |p: f64| {
                let own = self.idx.scans.get(k).and_then(|s| s.precursor);
                own.is_none_or(|v| (v - p).abs() > 0.01)
            };
            let aside = |z: f64| places.z.get(k).is_none_or(|own| f64::from(*own) != z);
            if !(x.is_finite() && w.is_finite())
                || section.is_some_and(aside)
                || ask.precursor.is_some_and(other)
            {
                continue;
            }
            points.push(Cell {
                scan: k,
                x: f64::from(x),
                y: f64::from(w),
                v: y[i],
                total: total[i],
            });
        }
        if points.is_empty() {
            return Err(none());
        }
        let mut what = Out::default();
        what.int(i64::from(level));
        match ask.ion {
            Some((mz, tol)) => what
                .raw(",\"mz\":")
                .num(mz)
                .raw(",\"tol\":")
                .num(round(tol, 6)),
            None => what.raw(",\"mz\":null,\"tol\":null"),
        };
        let head = Head {
            what: what.0,
            tic: ask.tic,
            mm: places.mm,
            place: place_text(places.size.filter(|_| !places.mm), section, &sections),
        };
        Ok(Some(raster(&head, &points, None)))
    }
}

/// The members of the answer for the size of a pixel (µm) and the section, when the file has them.
fn place_text(size: Option<[f64; 2]>, section: Option<f64>, sections: &[f64]) -> String {
    let mut o = Out::default();
    if let Some([x, y]) = size {
        o.raw(",\"pixel\":{\"x\":").num(x);
        o.raw(",\"y\":").num(y).raw("}");
    }
    if let Some(z) = section {
        o.raw(",\"z\":").num(z).raw(",\"sections\":[");
        for (i, s) in sections.iter().enumerate() {
            o.raw(["", ","][usize::from(i > 0)]).num(*s);
        }
        o.raw("]");
    }
    o.0
}

/// The answer from the scans taken; `times` (of each of them) for a run whose scans the page cannot ask for.
#[allow(
    clippy::cast_possible_truncation,
    clippy::cast_precision_loss,
    clippy::cast_sign_loss
)] // the values are drawn on a colour scale: 32 bits hold more than it shows
fn raster(head: &Head, points: &[Cell], times: Option<&[f32]>) -> String {
    let along = |f: fn(&Cell) -> f64| {
        let v: Vec<f64> = points.iter().map(f).collect();
        let whole = if head.mm { None } else { whole_step(&v) };
        Axis::new(&v, whole.unwrap_or_else(|| stage_step(&v)))
    };
    let (ax, ay) = (along(|p| p.x), along(|p| p.y));
    let cells = ax.n * ay.n;
    let (mut sum, mut many, mut first) = (vec![0f64; cells], vec![0u32; cells], vec![-1f32; cells]);
    // with `norm=tic` the intensities go beside their shares
    let mut raw = vec![0f64; if head.tic { cells } else { 0 }];
    for p in points {
        let c = ay.at(p.y) * ax.n + ax.at(p.x);
        if head.tic {
            raw[c] += p.v;
            sum[c] += if p.total > 0.0 { p.v / p.total } else { 0.0 };
        } else {
            sum[c] += p.v;
        }
        many[c] += 1;
        if many[c] == 1 {
            first[c] = p.scan as f32;
        }
    }
    let mean = |sum: &[f64]| -> Vec<f32> {
        let each = sum.iter().zip(&many).map(|(s, n)| match n {
            0 => f32::NAN,
            n => (s / f64::from(*n)) as f32,
        });
        each.collect()
    };
    let data = mean(&sum);
    let max = data.iter().copied().fold(0f32, f32::max);
    let mut o = Out::default();
    o.raw("{\"schema\":\"ion-image/1\",\"level\":")
        .raw(&head.what);
    o.raw(",\"norm\":")
        .str(if head.tic { "tic" } else { "none" });
    o.raw(",\"unit\":").str(if head.mm { "mm" } else { "px" });
    o.raw(&head.place).raw(",\"x\":");
    ax.write(&mut o);
    o.raw(",\"y\":");
    ay.write(&mut o);
    if ax.own.or(ay.own).is_some() {
        let own = |a: &Axis| round(a.own.unwrap_or(a.step), DEC);
        o.raw(",\"merged\":{\"x\":").num(own(&ax));
        o.raw(",\"y\":").num(own(&ay)).raw("}");
    }
    o.raw(",\"scans\":")
        .int(points.len() as i64)
        .raw(",\"pixels\":")
        .int(many.iter().filter(|n| **n > 0).count() as i64);
    o.raw(",\"max\":").num(f64::from(max)).raw(",\"data\":\"");
    encode_f32(&data, &mut o.0);
    if head.tic {
        o.raw("\",\"raw\":\"");
        encode_f32(&mean(&raw), &mut o.0);
    }
    o.raw("\",\"scan\":\"");
    encode_f32(&first, &mut o.0);
    if let Some(t) = times {
        let at = |k: &f32| t.get(*k as usize).filter(|_| *k >= 0.0);
        let at: Vec<f32> = first
            .iter()
            .map(|k| at(k).map_or(f32::NAN, |t| *t))
            .collect();
        o.raw("\",\"rt\":\"");
        encode_f32(&at, &mut o.0);
    }
    o.raw("\"}");
    o.0
}

/// An answer of the route as CSV: `x,y,intensity,scan` of every pixel that has a scan, row by row; `scan` is the place of its (first) scan in the file, from 0.
/// With `norm=tic` a last column `raw`: the intensity before the division.
pub fn csv(answer: &str) -> Result<String> {
    use std::fmt::Write;
    let broken = || bad("answer", "ionimage");
    let v = parse(answer.as_bytes())?;
    let axis = |name: &str| {
        let a = v.get(name)?;
        let one = |k: &str| a.get(k).and_then(Value::f64);
        Some((one("n")?, one("from")?, one("step")?))
    };
    let cells = |name: &str| v.get(name).and_then(Value::str).and_then(decode_f32);
    let (x, y) = axis("x").zip(axis("y")).ok_or_else(broken)?;
    let (data, scan) = cells("data").zip(cells("scan")).ok_or_else(broken)?;
    let raw = cells("raw");
    let mut o = String::from("x,y,intensity,scan");
    o.push_str(if raw.is_some() { ",raw\n" } else { "\n" });
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // a count this module wrote
    let n = (x.0 as usize).max(1);
    for (c, (value, k)) in data.iter().zip(&scan).enumerate() {
        if !value.is_nan() {
            let place = |a: (f64, f64, f64), i: usize| round(a.1 + i as f64 * a.2, DEC);
            let _ = write!(o, "{},{},{value},{k}", place(x, c % n), place(y, c / n));
            if let Some(v) = raw.as_ref().and_then(|r| r.get(c)) {
                let _ = write!(o, ",{v}");
            }
            o.push('\n');
        }
    }
    Ok(o)
}

#[cfg(test)]
#[path = "ion_image_tests.rs"]
mod tests;
