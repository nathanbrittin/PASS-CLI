//! The spectra of a sample: every `fid` with the parameter file beside it, or every spectrum of a container, read once for its totals, in the order they were acquired.

use super::broken;
use super::calib::Calibration;
use super::container::Spectrum;
use super::index::Names;
use super::params::{epoch_ms, Params, MAX_SIZE};
use mzlab_core::error::Result;
use mzlab_core::readers::{Limits, Member, ScanEntry};
use mzlab_core::scantable::raster::Stop;
use mzlab_core::scantable::{place, PIXEL};
use mzlab_core::sortc::SortC as _;
use std::collections::BTreeMap;

/// Where the counts and the parameters of a spectrum are.
pub enum Data {
    /// Two members.
    Files {
        fid: usize,
        acqu: usize,
        points: usize,
        big_endian: bool,
    },
    // boxed: a spectrum of a container is far larger than the two members
    Blobs(Box<Spectrum>),
}

/// The zeros at the end of a `fid` that are looked at, and how many times longer they must be than any other row of zeros in it (`Row::ends_blank`).
const BLANK: usize = 256;
const LONGER: usize = 16;

/// One spectrum.
pub struct Row {
    pub data: Data,
    /// The folder of the spectrum below the sample folder, `0_B1/1/1SRef`; the spot and the run in a container, `0_B1/1`.
    pub place: String,
    pub calibration: Calibration,
    pub level: u8,
    polarity: i8,
    pub parent: Option<f64>,
    pub spot: Option<String>,
    /// `MOTPOS`, the place of the target in micrometres: `(-1250.0,300.0)`.
    motor: Option<[f64; 2]>,
    pub shots: Option<String>,
    pub date: Option<String>,
    epoch: Option<i64>,
    /// `Some(true)` with the reflector.
    reflector: Option<bool>,
    /// `SPType` when it is neither an MS nor a LIFT spectrum.
    pub unknown_type: Option<String>,
    tic: f64,
    base: f64,
}

fn split(name: &str) -> (&str, &str) {
    name.rsplit_once(['/', '\\']).unwrap_or(("", name))
}

/// The files of one spectrum folder: `fid` and its parameters, `acqus`, or `acqu` where a copy has only that one. A copy may lack either.
pub type Pair = (Option<usize>, Option<usize>);

pub fn pairs(members: &[Member]) -> Vec<Pair> {
    let mut folders: BTreeMap<&str, [Option<usize>; 3]> = BTreeMap::new();
    for (i, m) in members.iter().enumerate() {
        let (folder, file) = split(&m.name);
        let names = ["fid", "acqus", "acqu"];
        if let Some(k) = names.iter().position(|n| file.eq_ignore_ascii_case(n)) {
            folders.entry(folder).or_default()[k] = Some(i);
        }
    }
    let one = |[fid, acqus, acqu]: [Option<usize>; 3]| (fid, acqus.or(acqu));
    folders.into_values().map(one).collect()
}

/// The sample folder of a file of a spectrum: above the spot, or the folder of the file when no spot is in its path.
pub fn sample_folder(name: &str) -> String {
    let parts: Vec<&str> = split(name).0.split(['/', '\\']).collect();
    let mut all = parts.clone();
    all.push("fid");
    let n = mzlab_core::flexname::sample_len(&all).unwrap_or(parts.len());
    parts[..n].join("/")
}

/// `(-1250.0,300.0)`
fn pair(t: &str) -> Option<[f64; 2]> {
    let (x, y) = t.strip_prefix('(')?.strip_suffix(')')?.split_once(',')?;
    Some([x.trim().parse().ok()?, y.trim().parse().ok()?])
}

fn content(m: &mut Member, most: u64) -> Result<Vec<u8>> {
    if m.dim > most {
        return Err(broken(format!("{} is too large", m.name)));
    }
    let mut b = vec![0u8; m.dim as usize];
    m.data.read_at(0, &mut b)?;
    Ok(b)
}

/// Region, column and row of a spot of an image: `R00X012Y034`.
fn cell(spot: &str) -> Option<[u32; 3]> {
    let (region, at) = spot.split_once('X')?;
    let (x, y) = at.split_once('Y')?;
    let number = |s: &str| s.parse::<u32>().ok();
    Some([number(region.strip_prefix('R')?)?, number(x)?, number(y)?])
}

/// The pixel a spot of an image stands for: flexImaging names it by the region, the column and the row.
pub fn pixel(spot: &str) -> Option<[(String, String); 2]> {
    let [_, x, y] = cell(spot)?;
    Some(place(PIXEL, x.into(), y.into()))
}

impl Row {
    /// The pixel of an image.
    pub fn pixel(&self) -> Option<[(String, String); 2]> {
        pixel(self.spot.as_deref()?)
    }

    /// The pixel with the place of the target.
    pub fn stop(&self) -> Option<Stop> {
        let [region, x, y] = cell(self.spot.as_deref()?)?;
        Some(Stop {
            region: region.into(),
            at: [x.into(), y.into()],
            motor: self.motor?,
        })
    }

    pub fn read(members: &mut [Member], files: Pair, sample: &str, limits: &Limits) -> Result<Row> {
        let lacks =
            |have: usize, what: &str| broken(format!("no {what} beside {}", members[have].name));
        let (fid, acqu) = match files {
            (Some(f), Some(a)) => (f, a),
            (Some(f), None) => return Err(lacks(f, "acqus")),
            (None, Some(a)) => return Err(lacks(a, "fid")),
            (None, None) => return Err(broken("no spectrum")),
        };
        let p = Params::new(&content(&mut members[acqu], MAX_SIZE)?);
        // what a cut file lost may be the calibration: the m/z would move without a word
        if !p.whole() {
            return Err(broken(format!("{} is cut or damaged", members[acqu].name)));
        }
        let points = p
            .number("TD")
            .filter(|n| *n >= 0.0)
            .ok_or_else(|| broken("no TD in the parameters"))? as usize;
        if p.number("DTYPA").is_some_and(|v| v != 0.0) {
            return Err(broken("the counts are not 32-bit whole numbers"));
        }
        let name = split(&members[fid].name).0.replace('\\', "/");
        let place = name
            .strip_prefix(sample)
            .map_or(name.as_str(), |n| n.trim_start_matches('/'));
        let data = Data::Files {
            fid,
            acqu,
            points,
            big_endian: p.number("BYTORDA") == Some(1.0),
        };
        let row = Row::new(data, place.to_string(), &p, Calibration::new(&p)?);
        row.with_totals(members, limits)
    }

    /// A spectrum of a container.
    pub fn of_container(
        members: &mut [Member],
        s: &Spectrum,
        names: &Names,
        limits: &Limits,
    ) -> Result<Row> {
        let p = s.params(members, names, limits)?;
        let calibration = Calibration::of_container(&p, s.law(members, limits)?)?;
        let part = |n: &str| p.text(n).unwrap_or("0");
        let place = format!("{}_{}/{}", part("CHIPNO"), part("SPOTNO"), part("EXPNO"));
        Row::new(Data::Blobs(Box::new(s.clone())), place, &p, calibration)
            .with_totals(members, limits)
    }

    fn with_totals(mut self, members: &mut [Member], limits: &Limits) -> Result<Row> {
        let counts = self.counts(members, limits)?;
        self.tic = counts.iter().map(|&y| i64::from(y)).sum::<i64>() as f64;
        self.base = f64::from(counts.iter().copied().max().unwrap_or(0));
        Ok(self)
    }

    fn new(data: Data, place: String, p: &Params, calibration: Calibration) -> Row {
        let kind = p.text("SPType").unwrap_or("0");
        let lift = calibration.is_lift() || kind == "2";
        Row {
            data,
            place,
            level: if lift { 2 } else { 1 },
            polarity: match p.text("POLARI") {
                Some("1") => 1,
                Some("0") => -1,
                _ => 0,
            },
            parent: p.number("Parent").filter(|m| lift && *m > 0.0),
            spot: p.text("SPOTNO").map(str::to_string),
            motor: p.text("MOTPOS").and_then(pair),
            shots: p.text("NoSHOTS").filter(|n| *n != "0").map(str::to_string),
            date: p.text("AQ_DATE").map(str::to_string),
            epoch: p.text("AQ_DATE").and_then(epoch_ms),
            reflector: p.number("AQOP_m").map(|v| v == 1.0),
            unknown_type: (!matches!(kind, "0" | "2")).then(|| kind.to_string()),
            tic: 0.0,
            base: 0.0,
            calibration,
        }
    }

    /// The parameters of the spectrum.
    pub fn params(&self, members: &mut [Member], names: &Names, limits: &Limits) -> Result<Params> {
        match &self.data {
            Data::Files { acqu, .. } => {
                content(&mut members[*acqu], MAX_SIZE).map(|b| Params::new(&b))
            }
            Data::Blobs(s) => s.params(members, names, limits),
        }
    }

    /// The end of the `fid` is blank, as in a copy that did not arrive: its last counts are zeros, many more in a row than anywhere else in it. The digitizer
    /// writes its noise up to the last count; a run without noise has long rows of zeros in other places too.
    pub fn ends_blank(&self, members: &mut [Member], limits: &Limits) -> bool {
        let Data::Files { fid, points, .. } = &self.data else {
            return false;
        };
        let mut last = [0u8; BLANK * 4];
        let from = (*points as u64 * 4).checked_sub(last.len() as u64);
        let read = from.is_some_and(|at| members[*fid].data.read_at(at, &mut last).is_ok());
        if !read || last.iter().any(|b| *b != 0) {
            return false;
        }
        let Ok(counts) = self.counts(members, limits) else {
            return false;
        };
        let end = counts.iter().rposition(|v| *v != 0).map_or(0, |i| i + 1);
        let rows = counts[..end].split(|v| *v != 0).map(<[i32]>::len);
        counts.len() - end > LONGER * rows.max().unwrap_or(0)
    }

    pub fn counts(&self, members: &mut [Member], limits: &Limits) -> Result<Vec<i32>> {
        let (fid, points, big_endian) = match &self.data {
            Data::Blobs(s) => return s.counts(members, limits),
            Data::Files {
                fid,
                points,
                big_endian,
                ..
            } => (*fid, *points, *big_endian),
        };
        let m = &mut members[fid];
        let size = points as u64 * 4;
        if m.dim < size {
            return Err(broken(format!(
                "{} is cut: {} bytes of {size}",
                m.name, m.dim
            )));
        }
        limits.fits(size)?;
        let mut b = vec![0u8; size as usize];
        m.data.read_at(0, &mut b)?;
        let (words, _) = b.as_chunks::<4>();
        let one = |w: &[u8; 4]| match big_endian {
            true => i32::from_be_bytes(*w),
            false => i32::from_le_bytes(*w),
        };
        Ok(words.iter().map(one).collect())
    }

    pub fn entry(&self, source: usize, start: Option<i64>) -> ScanEntry {
        let mode = match self.reflector {
            Some(true) => " reflector",
            Some(false) => " linear",
            None => "",
        };
        // the folder stands in brackets, as the scan range of other makers: spectra of the same kind keep the same type, whatever their spot
        let filtro = match (self.level, self.parent) {
            (1, _) => format!("TOF MS{mode} [{}]", self.place),
            (l, Some(p)) => format!("TOF MS{l} {p:.4} LIFT [{}]", self.place),
            (l, None) => format!("TOF MS{l} LIFT [{}]", self.place),
        };
        ScanEntry {
            id: match &self.data {
                Data::Files { .. } => format!("file=SRC{source}"),
                Data::Blobs(s) => format!("uuid={}", s.id()),
            },
            rt: self
                .epoch
                .zip(start)
                .map_or(0.0, |(t, s)| (t - s) as f64 / 60_000.0),
            livello: self.level,
            polarita: self.polarity,
            tic: self.tic,
            base_peak: Some(self.base),
            filtro,
            precursore: self.parent,
            position: None,
        }
    }
}

/// Sorts by time, then by folder, and gives the time of the first; the spectra without a date come last.
pub fn in_order(rows: &mut [Row]) -> Option<i64> {
    rows.sortc_by(|a, b| {
        let key = |r: &Row| (r.epoch.is_none(), r.epoch);
        key(a).cmp(&key(b)).then_with(|| a.place.cmp(&b.place))
    });
    rows.first().and_then(|r| r.epoch)
}
