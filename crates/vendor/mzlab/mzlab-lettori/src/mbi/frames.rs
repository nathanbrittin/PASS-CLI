//! What the run says of its frames: `data-description/global-description` for the run and `data-description/frame-N-metadata` for each frame, all as attributes, and the
//! total counts of each frame in `rt-tic`.

use super::{broken, own};
use crate::hdf5::value::Val;
use crate::hdf5::{Dataset, File};
use mzlab_core::error::Result;
use mzlab_core::json::{self, Value};

/// Names and values, in the order of the file.
pub type Values = Vec<(String, String)>;

/// The text named `name`, when it is not empty.
pub fn word<'a>(v: &'a Values, name: &str) -> Option<&'a str> {
    let x = v.iter().find(|x| x.0 == name)?;
    Some(x.1.trim()).filter(|t| !t.is_empty())
}

pub fn number(v: &Values, name: &str) -> Option<f64> {
    word(v, name)?.parse().ok().filter(|x: &f64| x.is_finite())
}

/// The flight time of a sample as m/z: `(slope · (t − intercept))²`, less the error in ppm that a polynomial of `t` gives; `t` in µs.
#[derive(Debug, Clone, PartialEq)]
pub struct Law {
    slope: f64,
    intercept: f64,
    terms: Vec<f64>,
    /// µs from a sample to the next.
    width: f64,
}

impl Law {
    /// From `cal-ms-traditional` (JSON) of a frame and the samples in a second.
    fn new(text: &str, rate: f64) -> Option<Law> {
        let v = json::parse(text.as_bytes()).ok()?;
        let of = |n: &str| v.get(n).and_then(Value::f64).filter(|x| x.is_finite());
        let terms = v.get("mz_residual_terms").map_or(&[][..], Value::arr);
        let law = Law {
            slope: of("slope").filter(|s| *s > 0.0)?,
            intercept: of("intercept")?,
            terms: terms.iter().map(Value::f64).collect::<Option<_>>()?,
            width: 1e6 / rate,
        };
        law.terms.iter().all(|t| t.is_finite()).then_some(law)
    }

    /// `None` for a sample before the time zero, which no ion has.
    pub fn mz(&self, sample: u32) -> Option<f64> {
        let t = f64::from(sample) * self.width;
        let root = self.slope * (t - self.intercept);
        let ppm = self.terms.iter().rev().fold(0.0, |s, c| s * t + c);
        let mz = root * root * (1.0 - ppm / 1e6);
        (root > 0.0 && mz > 0.0 && mz.is_finite()).then_some(mz)
    }
}

/// A frame: what its spectrum needs, and where its attributes and its counts are.
pub struct Frame {
    pub number: u32,
    pub law: Law,
    /// Seconds from the start of the run.
    pub start: f64,
    pub polarity: i8,
    /// ms from a scan to the next; `None` when the ions were let in by a coded gate, whose scans are not drift times.
    pub step: Option<f64>,
    /// The collision energies of the frame, lowest and highest, in V.
    pub energy: Option<(f64, f64)>,
    pub tic: f64,
    pub metadata: u64,
    pub data: u64,
}

pub struct Frames {
    pub run: Values,
    pub frames: Vec<Frame>,
    /// Frames without a calibration, and frames that do not read.
    pub lost: usize,
    pub damaged: usize,
}

/// A value as the text the file would show.
fn text(v: &Val) -> String {
    match v {
        Val::S(s) => s.clone(),
        Val::F(x) => x.to_string(),
        Val::I(x) => x.to_string(),
        Val::U(x) => x.to_string(),
        _ => String::new(),
    }
}

/// The attributes of the object at `addr` that `keep` names and that say something. One that does not read is an error, unless `rest`: then the others are enough.
pub fn attributes(
    file: &mut File,
    addr: u64,
    rest: bool,
    keep: &dyn Fn(&str) -> bool,
) -> Result<Values> {
    let mut out = Values::new();
    for (name, v) in file.attributes(addr, keep).map_err(own)? {
        match v {
            Ok(v) => out.push((name, text(&v))),
            Err(e) if rest && mzlab_core::readers::damages_one(&e) => {}
            Err(e) => return Err(own(e)),
        }
    }
    out.retain(|(_, v)| !v.trim().is_empty());
    Ok(out)
}

/// The whole numbers of a dataset.
pub fn whole(file: &mut File, ds: &mut Dataset) -> Result<Vec<i64>> {
    let (t, n) = (ds.dtype, ds.len);
    if t.class != 0 || !matches!(t.size, 1 | 2 | 4 | 8) {
        return Err(broken("counts that are not whole numbers"));
    }
    let b = file.read_le(ds, 0, n).map_err(own)?;
    let empty = 64 - 8 * t.size as u32;
    let one = |c: &[u8]| {
        let mut w = [0; 8];
        w[..c.len()].copy_from_slice(c);
        let x = i64::from_le_bytes(w) << empty;
        match t.signed {
            true => x >> empty,
            false => (x as u64 >> empty) as i64,
        }
    };
    Ok(b.chunks_exact(t.size).map(one).collect())
}

/// The members `frame-N` + `end` of a group: `N` and where each is, in order.
fn numbered(file: &mut File, group: u64, end: &str) -> Result<Vec<(u32, u64)>> {
    let mut out = Vec::new();
    for (name, at) in file.members(group).map_err(own)? {
        let n = name
            .strip_prefix("frame-")
            .and_then(|n| n.strip_suffix(end));
        out.extend(n.and_then(|n| n.parse().ok()).map(|n| (n, at)));
    }
    mzlab_core::sortc::slice_ord(&mut out);
    Ok(out)
}

/// The lowest and highest energy of `{"setpoints":[{"collision_energy_v":21.0},...]}`, or of a plain number.
fn energy(t: &str) -> Option<(f64, f64)> {
    let v = json::parse(t.as_bytes()).ok()?;
    let steps = v.get("setpoints").map_or(&[][..], Value::arr);
    let of = |s: &Value| s.get("collision_energy_v").and_then(Value::f64);
    let all: Vec<f64> = match v.f64() {
        Some(x) => vec![x],
        None => steps.iter().filter_map(of).collect(),
    };
    let first = all.first()?.abs();
    let far = |(lo, hi): (f64, f64), x: &f64| (lo.min(x.abs()), hi.max(x.abs()));
    Some(all.iter().fold((first, first), far))
}

/// The attributes of a frame that its row needs.
const NEEDED: [&str; 7] = [
    "cal-ms-traditional",
    "frm-polarity",
    "frm-start-time",
    "frm-dt-period",
    "frm-collision-energy",
    "frm-mux-gate",
    "frm-mux-sequence",
];

impl Frames {
    pub fn read(file: &mut File) -> Result<Frames> {
        let at = |file: &mut File, path: &str| -> Result<u64> {
            let found = file.lookup(path).map_err(own)?;
            found.ok_or_else(|| broken(format!("{path} is missing")))
        };
        let described = at(file, "data-description")?;
        let cubes = at(file, "data-cubes")?;
        let run = at(file, "data-description/global-description")?;
        let run = attributes(file, run, true, &|_| true)?;
        let rate = number(&run, "adc-sample-rate").filter(|r| *r > 0.0);
        let rate = rate.ok_or_else(|| broken("the run does not say its sampling rate"))?;

        let frames = numbered(file, described, "-metadata")?;
        let data = numbered(file, cubes, "-data")?;
        // a file cut short may have lost it: the counts of each frame then say its total
        let tics = file.dataset("rt-tic").ok().flatten();
        let tics = tics.and_then(|mut d| whole(file, &mut d).ok());

        let declared = tics.as_ref().map_or(0, Vec::len).max(data.len());
        let mut out = Frames {
            run,
            frames: Vec::with_capacity(frames.len()),
            lost: 0,
            damaged: declared.saturating_sub(frames.len()),
        };
        for (number, metadata) in frames {
            let total = |n: u32| tics.as_ref()?.get((n as usize).checked_sub(1)?).copied();
            let counts = data.binary_search_by_key(&number, |d| d.0);
            let one = one(
                file,
                (number, metadata, counts.ok().map(|i| data[i].1)),
                rate,
                total(number),
            );
            match one {
                Ok(Some(f)) => out.frames.push(f),
                Ok(None) => out.lost += 1,
                Err(e) if mzlab_core::readers::damages_one(&e) => out.damaged += 1,
                Err(e) => return Err(e),
            }
        }
        Ok(out)
    }
}

/// The frame `number`; `None` when it has no calibration.
fn one(
    file: &mut File,
    (number, metadata, data): (u32, u64, Option<u64>),
    rate: f64,
    tic: Option<i64>,
) -> Result<Option<Frame>> {
    let v = attributes(file, metadata, false, &|n| NEEDED.contains(&n))?;
    let data = data.ok_or_else(|| broken(format!("frame {number} has no counts")))?;
    let Some(law) = word(&v, NEEDED[0]).and_then(|t| Law::new(t, rate)) else {
        return Ok(None);
    };
    let tic = match tic {
        Some(t) => t,
        None => {
            let of = file.members(data).map_err(own)?;
            let at = of.iter().find(|m| m.0 == "at-tic");
            let at = at.ok_or_else(|| broken("a frame without its totals"))?.1;
            let mut d = file.dataset_at(at, "at-tic").map_err(own)?;
            whole(file, &mut d)?.iter().sum()
        }
    };
    let coded = is_on(&v, "frm-mux-gate") || word(&v, "frm-mux-sequence").is_some();
    let start = self::number(&v, "frm-start-time");
    Ok(Some(Frame {
        number,
        law,
        start: start.ok_or_else(|| broken(format!("frame {number} has no time")))?,
        polarity: match word(&v, "frm-polarity").map(str::to_ascii_lowercase) {
            Some(p) if p.starts_with("pos") || p == "+" => 1,
            Some(p) if p.starts_with("neg") || p == "-" => -1,
            _ => 0,
        },
        step: self::number(&v, "frm-dt-period").filter(|s| *s > 0.0 && !coded),
        energy: word(&v, "frm-collision-energy").and_then(energy),
        tic: tic as f64,
        metadata,
        data,
    }))
}

/// A switch that is on: any value but none, zero and false.
fn is_on(v: &Values, name: &str) -> bool {
    word(v, name).is_some_and(|t| t.parse::<f64>() != Ok(0.0) && !t.eq_ignore_ascii_case("false"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_mass_is_the_square_less_its_error_in_ppm() {
        let text = r#"{"slope": 0.5, "intercept": 1.0, "mz_residual_terms": [10.0, 2.0]}"#;
        let law = Law::new(text, 2e9).unwrap();
        // sample 42000 is at 21 µs: (0.5 · 20)² less 10 + 2 · 21 ppm
        let mz = law.mz(42_000).unwrap();
        assert!((mz - 100.0 * (1.0 - 52e-6)).abs() < 1e-9, "{mz}");
        // at the time zero and before it
        assert_eq!((law.mz(2000), law.mz(0)), (None, None));
        let plain = Law::new(r#"{"slope": 0.5, "intercept": 1.0}"#, 2e9).unwrap();
        assert_eq!(plain.mz(42_000), Some(100.0));
        for not in [
            "",
            "{}",
            r#"{"slope": 0, "intercept": 1}"#,
            r#"{"slope": 1}"#,
        ] {
            assert_eq!(Law::new(not, 2e9), None, "{not}");
        }
    }

    #[test]
    fn the_energy_is_one_or_a_range() {
        let one = r#"{"interval_ms": 1.0, "setpoints": [{"interval_count": 1, "collision_energy_v": 21.0}]}"#;
        assert_eq!(energy(one), Some((21.0, 21.0)));
        let two = r#"{"setpoints": [{"collision_energy_v": 30}, {"collision_energy_v": 0}]}"#;
        assert_eq!(energy(two), Some((0.0, 30.0)));
        assert_eq!(energy("-15.5"), Some((15.5, 15.5)));
        assert_eq!((energy(""), energy("{}"), energy("x")), (None, None, None));
    }
}
