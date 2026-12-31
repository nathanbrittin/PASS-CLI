//! The parameters of the run and of its frames. Two layouts: one row of `Global_Parameters` and one row per frame of `Frame_Parameters` (before 2015), or a row per
//! parameter in `Global_Params` and `Frame_Params`, named by `Frame_Param_Keys`. A file may hold both: the newer one is complete and wins.

use super::{broken, own};
use crate::bruker::sqlite_min::{Range, Sqlite, Val};
use mzlab_core::error::Result;
use mzlab_core::readers::Limits;
use std::collections::BTreeMap;

/// Names and values, in the order of the file.
pub type Values = Vec<(String, String)>;

/// The first value named `names` (the two layouts name some of them in two ways) that is a number.
pub fn number(v: &Values, names: &[&str]) -> Option<f64> {
    let named = |n: &str| v.iter().find(|x| x.0.eq_ignore_ascii_case(n));
    let x = names.iter().find_map(|n| named(n))?;
    x.1.trim().parse().ok().filter(|x: &f64| x.is_finite())
}

/// The first text named `names` that is not empty.
pub fn word<'a>(v: &'a Values, names: &[&str]) -> Option<&'a str> {
    let named = |n: &str| v.iter().find(|x| x.0.eq_ignore_ascii_case(n));
    let x = names.iter().find_map(|n| named(n))?;
    Some(x.1.trim()).filter(|t| !t.is_empty())
}

/// The flight time of a bin as m/z: `(slope · (bin · width − zero))²`, times in µs.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Law {
    slope: f64,
    zero: f64,
    width: f64,
    shift: f64,
}

impl Law {
    fn new(run: &Values, frame: &Values) -> Option<Law> {
        let of = |n: &[&str]| number(frame, n);
        let law = Law {
            slope: of(&["CalibrationSlope"])?,
            zero: of(&["CalibrationIntercept"])?,
            width: number(run, &["BinWidth"]).filter(|w| *w > 0.0)? / 1000.0,
            shift: number(run, &["TOFCorrectionTime"]).unwrap_or(0.0) / 1000.0,
        };
        (law.slope > 0.0).then_some(law)
    }

    /// `None` for a bin before the time zero, which no ion has.
    pub fn mz(&self, bin: u32) -> Option<f64> {
        let t = f64::from(bin) * self.width - self.shift - self.zero;
        let root = self.slope * t;
        (root > 0.0).then_some(root * root)
    }
}

/// A frame: its parameters and where its scans are.
pub struct Frame {
    pub number: i64,
    pub values: Values,
    pub law: Law,
    /// 1 MS (0 in old files), 2 MS/MS, 3 calibration, 4 prescan.
    pub kind: i64,
    /// Minutes; an old file may count them from midnight.
    pub start: f64,
    /// The drift time of one scan (ms); `None` when the pulses overlap (a multiplexed frame not decoded): its scans are not drift times.
    pub step: Option<f64>,
    /// The rows of its scans.
    pub rows: Vec<(i64, i64)>,
    pub first: i64,
    pub tic: f64,
}

pub struct Tables {
    pub run: Values,
    pub frames: Vec<Frame>,
    /// Root of the table of the scans, with the columns of the scan number, of the sum and of the intensities.
    pub scans: (u32, [usize; 3]),
    /// Frames with scans that have no m/z: without parameters or with a calibration that gives none.
    pub lost: usize,
    /// Frames some of whose scans or parameters are on a damaged page.
    pub damaged: usize,
}

/// The rows of `name` as names and values; none when there is no such table.
fn rows(db: &mut Sqlite, name: &str, mut f: impl FnMut(&[String], &[Val])) -> Result<()> {
    let Some(t) = db.table(name).cloned() else {
        return Ok(());
    };
    db.rows(&t, |v| {
        f(&t.colonne, v);
        Ok(true)
    })
    .map_err(own)
}

fn pairs(columns: &[String], v: &[Val]) -> Values {
    let one = |(c, v): (&String, &Val)| Some((c.clone(), v.as_text()?));
    columns.iter().zip(v).filter_map(one).collect()
}

/// The value of the column `name` of a row.
fn at<'a>(columns: &[String], v: &'a [Val], name: &str) -> Option<&'a Val> {
    let i = columns.iter().position(|c| c.eq_ignore_ascii_case(name))?;
    v.get(i)
}

/// Refuses the file when a page of the table read last, which every frame needs, is damaged.
fn whole(db: &mut Sqlite, name: &str) -> Result<()> {
    match db.take_skips() {
        (0, 0) => Ok(()),
        _ => Err(broken(format!("{name} is damaged"))),
    }
}

fn run(db: &mut Sqlite) -> Result<Values> {
    let mut out = Values::new();
    rows(db, "Global_Params", |c, v| {
        let text = |n: &str| at(c, v, n).and_then(Val::as_text);
        out.extend(text("ParamName").zip(text("ParamValue")));
    })?;
    if out.is_empty() {
        rows(db, "Global_Parameters", |c, v| {
            if out.is_empty() {
                out = pairs(c, v);
            }
        })?;
    }
    whole(db, "the table of the run parameters")?;
    Ok(out)
}

/// The parameters of each frame by its number, and whether some are lost: a frame without all of its own is then left out.
fn frames(db: &mut Sqlite) -> Result<(BTreeMap<i64, Values>, bool)> {
    let mut names = BTreeMap::new();
    rows(db, "Frame_Param_Keys", |c, v| {
        let id = at(c, v, "ParamID").and_then(Val::i64);
        names.extend(id.zip(at(c, v, "ParamName").and_then(Val::as_text)));
    })?;
    whole(db, "Frame_Param_Keys")?;
    let mut out: BTreeMap<i64, Values> = BTreeMap::new();
    rows(db, "Frame_Params", |c, v| {
        let int = |n: &str| at(c, v, n).and_then(Val::i64);
        let name = int("ParamID").and_then(|p| names.get(&p)).cloned();
        let value = at(c, v, "ParamValue").and_then(Val::as_text);
        if let (Some(f), Some(p)) = (int("FrameNum"), name.zip(value)) {
            out.entry(f).or_default().push(p);
        }
    })?;
    let mut lost = db.take_skips() != (0, 0);
    if lost {
        let most = out.values().map(Vec::len).max().unwrap_or(0);
        out.retain(|_, v| v.len() == most);
    }
    if out.is_empty() {
        rows(db, "Frame_Parameters", |c, v| {
            if let Some(f) = at(c, v, "FrameNum").and_then(Val::i64) {
                out.insert(f, pairs(c, v));
            }
        })?;
    }
    lost |= db.take_skips() != (0, 0);
    Ok((out, lost))
}

/// The rows of a frame, its first scan and the sum of its counts.
#[derive(Default)]
struct Scans {
    rows: Vec<(i64, i64)>,
    first: Option<i64>,
    tic: f64,
}

impl Scans {
    /// Whether rows that are not read (`gaps`) may be of this frame: they lie among its own or beside them.
    fn cut(&self, gaps: &[Range]) -> bool {
        let (Some(a), Some(b)) = (self.rows.first(), self.rows.last()) else {
            return false;
        };
        let (from, to) = (a.0.saturating_sub(1), b.1.saturating_add(1));
        gaps.iter().any(|g| g.1 >= from && g.0 <= to)
    }
}

impl Tables {
    pub fn read(db: &mut Sqlite, limits: &Limits) -> Result<Tables> {
        // a damaged page takes the frames it holds, not the run
        db.tolerant = true;
        let run = run(db)?;
        // "ADC is int, TDC is short, FOLDED is float": no file of the last two has been seen
        if let Some(t) = word(&run, &["TOFIntensityType"]).filter(|t| !t.starts_with("ADC")) {
            return Err(broken(format!("intensities of type {t} are not read")));
        }
        let (mut parameters, some_lost) = frames(db)?;
        let all = parameters.len();
        let t = db.table("Frame_Scans").cloned();
        let t = t.ok_or_else(|| broken("no table of scans"))?;
        let column = |n: &str| t.col(n).ok_or_else(|| broken(format!("no column {n}")));
        let (frame, scan, sum) = (column("FrameNum")?, column("ScanNum")?, column("TIC")?);
        let (points, last) = (column("Intensities")?, frame.max(scan).max(sum));
        if points < last || t.alias_rowid.is_some() || t.ordine.is_some() {
            return Err(broken("the table of scans has another layout"));
        }
        // the intensities stay unread: they come after the numbers, most of them on pages of their own
        let mut found: BTreeMap<i64, Scans> = BTreeMap::new();
        let mut n = 0u64;
        let gaps = db
            .heads(t.radice, last + 1, |row, v| {
                n += 1;
                limits.ok_entries(n)?;
                let int = |i: usize| v.get(i).and_then(Val::i64);
                let (f, s) = int(frame)
                    .zip(int(scan))
                    .ok_or_else(|| broken("a scan without its number"))?;
                let e = found.entry(f).or_default();
                match e.rows.last_mut() {
                    Some(r) if r.1.checked_add(1) == Some(row) => r.1 = row,
                    _ => e.rows.push((row, row)),
                }
                e.first = Some(e.first.map_or(s, |x| x.min(s)));
                e.tic += v.get(sum).and_then(Val::f64).unwrap_or(0.0);
                Ok(())
            })
            .map_err(own)?;
        let of = found.len();
        found.retain(|_, s| !s.cut(&gaps));
        let mut damaged = of - found.len();
        // the frames that have their parameters and no scan left
        if !gaps.is_empty() {
            damaged = all.saturating_sub(found.len()).max(damaged);
        }
        let of = found.len();
        let frames: Vec<Frame> = found
            .into_iter()
            .filter_map(|(k, s)| one(k, parameters.remove(&k)?, s, &run))
            .collect();
        let mut lost = of - frames.len();
        if some_lost {
            damaged += std::mem::take(&mut lost);
        }
        Ok(Tables {
            lost,
            damaged,
            run,
            frames,
            scans: (t.radice, [scan, sum, points]),
        })
    }
}

fn one(number_of: i64, values: Values, s: Scans, run: &Values) -> Option<Frame> {
    let of = |n: &[&str]| number(&values, n);
    let overlapped = of(&["MPBitOrder"]).is_some_and(|n| n > 0.0) && of(&["Decoded"]) != Some(1.0);
    let step = of(&["AverageTOFLength"]).filter(|t| *t > 0.0 && !overlapped);
    Some(Frame {
        number: number_of,
        law: Law::new(run, &values)?,
        kind: of(&["FrameType"]).unwrap_or(0.0) as i64,
        start: of(&["StartTime"]).unwrap_or(0.0),
        step: step.map(|ns| ns / 1e6),
        rows: s.rows,
        first: s.first?,
        tic: s.tic,
        values,
    })
}
