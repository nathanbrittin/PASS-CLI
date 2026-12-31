//! `NAME.run` of the Axima MALDI instruments of Shimadzu (Kratos), with `NAME.raw` (the counts) and `NAME.cal` (the calibration) beside it: one spectrum (docs/agenti/axima-run.md).

use crate::axima_alone::{incomplete, LONGEST, VALUES};
use crate::exchange::run::{base, About, Layout, One, Points, Run, Scan};
use crate::exchange::{broken, named};
use mzlab_core::error::{Error, Result};
use mzlab_core::idxread::ReadAt;
use mzlab_core::method_wiff::timestamp;
use mzlab_core::readers::{Fiducia, FileSet, Limits, Member, Reader, ReaderEntry, CONTRATTO};

const RUN: &str = ".run";
const RAW: &str = ".raw";
const CAL: &str = ".cal";
const MARK: &[u8] = b"Kratos MALDI Run File ";
/// The version of the settings whose places are known.
const VERSION: &[u8] = b"13";
/// Written before the coefficients of the calibration.
const COEFFICIENTS: &[u8] = &[3, 2, 0, 0, 0, 4, 0, 0, 0];

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "axima-run",
    contratto: CONTRATTO,
    estensioni: &[RUN],
    riconosci: |fs| match fs.find(RUN) {
        Some(i) if fs.testa(i, MARK.len()) == MARK => Fiducia::Si,
        _ => Fiducia::No,
    },
    open,
};

fn u32_at(b: &[u8], at: usize) -> Option<u32> {
    Some(u32::from_le_bytes(b.get(at..at + 4)?.try_into().ok()?))
}

/// What comes after the three lines of text that open the `.run` and the `.cal`.
fn body(b: &[u8]) -> Option<&[u8]> {
    let mut rest = b;
    for _ in 0..3 {
        let end = rest.windows(2).position(|w| w == b"\r\n")?;
        rest = &rest[end + 2..];
    }
    Some(rest)
}

/// m/z = a t² + b t + c, with t the number of the point.
#[derive(Debug, Clone, Copy)]
struct Curve([f64; 3]);

impl Curve {
    fn at(self, t: usize) -> f64 {
        let ([a, b, c], t) = (self.0, t as f64);
        (a * t + b) * t + c
    }
}

/// A curve for the low masses and one for the high ones, and the m/z where the second takes over.
struct Calibration {
    low: Curve,
    high: Curve,
    from: f64,
    /// The last number, the end of the range of the second curve, is there. In every file it is above zero: a zero is the end of a copy that did not arrive.
    whole: bool,
}

/// The numbers of one curve in the file: the coefficients, the ends of the overlap with the other, the range.
const BLOCK: usize = 12;
const OVERLAP_END: usize = 7;

impl Calibration {
    fn read(b: &[u8]) -> Option<Calibration> {
        let b = body(b)?;
        let at = b
            .windows(COEFFICIENTS.len())
            .position(|w| w == COEFFICIENTS)?;
        let b = &b[at + COEFFICIENTS.len()..];
        let numbers: Vec<f64> = b
            .as_chunks::<8>()
            .0
            .iter()
            .take(2 * BLOCK)
            .map(|v| f64::from_le_bytes(*v))
            .collect();
        let curve = |k: usize| {
            let c = Curve(numbers.get(k..k + 3)?.try_into().ok()?);
            c.0.iter().all(|v| v.is_finite()).then_some(c)
        };
        Some(Calibration {
            low: curve(0)?,
            high: curve(BLOCK)?,
            from: *numbers.get(OVERLAP_END)?,
            whole: numbers
                .get(2 * BLOCK - 1)
                .is_some_and(|v| v.is_normal() && *v > 0.0),
        })
    }

    /// The m/z of the point `t`, given the curve in use so far.
    fn mz(&self, t: usize, high: &mut bool) -> f64 {
        if !*high {
            let m = self.low.at(t);
            if m < self.from {
                return m;
            }
            *high = true;
        }
        self.high.at(t)
    }
}

/// The counts of the `.raw` with the zero before and after each group, and how many points it has in all.
fn counts(b: &[u8]) -> (Vec<(usize, u32)>, usize) {
    let mut words = b.as_chunks::<4>().0.iter().map(|w| u32::from_le_bytes(*w));
    let (mut out, mut at) = (Vec::new(), 0usize);
    while let Some(w) = words.next() {
        let n = (w & !VALUES) as usize;
        if at + n > LONGEST {
            return (out, at);
        }
        if w & VALUES == 0 {
            if n > 0 {
                out.push((at, 0));
            }
            if n > 1 {
                out.push((at + n - 1, 0));
            }
        } else {
            for k in 0..n {
                let Some(v) = words.next() else {
                    return (out, at + k);
                };
                out.push((at + k, v));
            }
        }
        at += n;
    }
    (out, at)
}

struct Spectrum(Points);

impl Layout for Spectrum {
    fn points(&mut self, _data: &mut dyn ReadAt, _c: usize, k: usize) -> Result<Points> {
        match k {
            0 => Ok(self.0.clone()),
            _ => Err(Error::new("error.badIndex").with("k", k)),
        }
    }
}

fn whole(m: &mut Member, limits: &Limits) -> Result<Vec<u8>> {
    limits.fits(m.dim)?;
    let mut b = vec![0; m.dim as usize];
    m.data.read_at(0, &mut b)?;
    Ok(b)
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let i = fs.find(RUN).ok_or_else(|| fs.not_accepted())?;
    let name = base(&fs.members[i].name).to_string();
    let (Some(raw), Some(cal)) = (fs.find(RAW), fs.find(CAL)) else {
        let missing: Vec<_> = [RAW, CAL]
            .into_iter()
            .filter(|e| fs.find(e).is_none())
            .collect();
        return Err(incomplete(&name, &missing));
    };
    let settings = whole(&mut fs.members[i], limits)?;
    let raw = whole(&mut fs.members[raw], limits)?;
    let cal = whole(&mut fs.members[cal], limits)?;
    let (mut scan, points, held) = spectrum(&raw, &cal).map_err(|e| named(e, &name))?;
    let mut about = About {
        maker: Some("Shimadzu".into()),
        ..About::default()
    };
    if settings[MARK.len()..].starts_with(VERSION)
        && let Some(b) = body(&settings)
    {
        say(b, &mut scan, &mut about);
        scan.partial |= u32_at(b, DECLARED).is_some_and(|n| held < n as usize);
    }
    let stem = name.len() - RUN.len();
    about.sample = Some(name[..stem].to_string());
    let one = One {
        name: None,
        scans: vec![scan],
        about,
        ..One::default()
    };
    Ok(Run {
        id: ENTRY.id,
        not_carried: crate::not_carried::AXIMA_RUN,
        file: fs.members.swap_remove(i),
        samples: vec![one],
        layout: Box::new(Spectrum(points)),
    }
    .boxed())
}

/// The spectrum, and how many points the `.raw` holds.
fn spectrum(raw: &[u8], cal: &[u8]) -> Result<(Scan, Points, usize)> {
    let cal = Calibration::read(cal).ok_or_else(|| broken("no calibration in the .cal"))?;
    let (counts, held) = counts(raw);
    let mut points = Points::default();
    let (mut last, mut high) = (0.0, false);
    for (t, n) in counts {
        let m = cal.mz(t, &mut high);
        // the start of the flight, before the first mass, and the few points where the two curves overlap
        if m > last {
            points.0.push(m);
            points.1.push(n as f32);
            last = m;
        }
    }
    if points.0.is_empty() {
        return Err(broken("no point in the .raw"));
    }
    let mut scan = Scan::of(&points);
    scan.profile = true;
    scan.partial = !cal.whole;
    Ok((scan, points, held))
}

const PROFILES: usize = 4;
const MODEL: usize = 0x3E2;
const STARTED: usize = 0x400;
/// How many points the digitizer recorded.
const DECLARED: usize = 0x4C3;
const PRECURSORS: usize = 0x7BB;
/// The ions chosen one after the other, up to MS5.
const STAGES: usize = 4;
/// Where the name of the tuning lies, with the polarity as its first word.
const TUNING: usize = 0x6000;

/// What the settings say of the spectrum.
fn say(b: &[u8], scan: &mut Scan, about: &mut About) {
    let ions = (0..STAGES).map_while(|k| {
        let m = f32::from_bits(u32_at(b, PRECURSORS + 4 * k)?);
        (m > 0.0 && m.is_finite()).then_some(f64::from(m))
    });
    let ions: Vec<f64> = ions.collect();
    scan.level = 1 + ions.len() as u8;
    scan.precursor = ions.last().copied();
    let tuning = b.get(TUNING..).unwrap_or(&[]);
    let has = |word: &[u8]| {
        tuning
            .windows(word.len())
            .any(|w| w.eq_ignore_ascii_case(word))
    };
    scan.polarity = match (has(b"\0positive"), has(b"\0negative")) {
        (true, false) => 1,
        (false, true) => -1,
        _ => 0,
    };
    if ions.len() > 1 {
        let all: Vec<String> = ions.iter().map(|m| format!("{m:.2}")).collect();
        scan.fields
            .push(("ions chosen in turn".into(), all.join(", ")));
    }
    if let Some(n) = u32_at(b, PROFILES) {
        scan.fields.push(("profiles added".into(), n.to_string()));
    }
    let model = b.get(MODEL..STARTED).unwrap_or(&[]);
    let model = model.split(|c| *c == 0).next().unwrap_or(&[]);
    let model = String::from_utf8_lossy(model).into_owned();
    about.model = Some(model).filter(|m| !m.is_empty());
    let started = u32_at(b, STARTED).filter(|&s| s > 0);
    about.acquired = started.map(|s| timestamp(i64::from(s)) + "Z");
}
