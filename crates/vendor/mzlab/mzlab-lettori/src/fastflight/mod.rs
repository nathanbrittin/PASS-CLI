//! `MsData.FFC` (index) with `MsData.FFT` (spectra) of the first JEOL AccuTOF, recorded by a FastFlight digitizer (docs/agenti/fastflight.md).
mod calibration;
mod frames;

use crate::exchange::run::{base, About, Layout, One, Points, Run, Scan};
use crate::exchange::{broken, named};
use calibration::{grows, Calibration};
use frames::{record, Record};
use mzlab_core::error::{Error, Result};
use mzlab_core::idxread::ReadAt;
use mzlab_core::readers::{Fiducia, FileSet, Limits, Member, Reader, ReaderEntry, CONTRATTO};
use mzlab_core::sortc::SortC as _;

const INDEX: &str = ".ffc";
const SPECTRA: &str = ".fft";
const CALIBRATION: &str = ".mzcal";
/// Before the records, a count that is not that of the spectra held.
const HEAD: usize = 4;
const ROW: usize = 36;
/// The clock ticks every 2.5 ms.
const TICKS_PER_MINUTE: f64 = 24_000.0;
/// The longest spectrum, in bytes.
const LONGEST: u64 = 1 << 26;
/// How many of the strongest channels are named, for who writes the calibration.
const STRONGEST: usize = 10;
/// Two peaks are at least so many channels apart.
const APART: usize = 20;

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "jeol-fastflight",
    contratto: CONTRATTO,
    estensioni: &[INDEX],
    riconosci: |fs| match fs.find(INDEX) {
        Some(i) if is_index(&fs.testa(i, HEAD + ROW)) => Fiducia::Si,
        _ => Fiducia::No,
    },
    open,
};

/// One record of the `.FFC`.
struct Row {
    time: u32,
    total: u64,
    offset: u64,
    /// The time counts ticks of the digitizer, and not of a multiplier of its own.
    ticks: bool,
}

fn row(b: &[u8]) -> Option<Row> {
    let four = |at: usize| Some(u32::from_le_bytes(b.get(at..at + 4)?.try_into().ok()?));
    let eight = |at: usize| Some(u64::from_le_bytes(b.get(at..at + 8)?.try_into().ok()?));
    Some(Row {
        time: four(4)?,
        total: eight(12)?,
        offset: eight(20)?,
        ticks: eight(28)? == 0,
    })
}

/// The file has no mark: its first record must point past the head of the `.FFT`, with a total and a protocol that fit.
fn is_index(b: &[u8]) -> bool {
    let protocol = b.get(HEAD..HEAD + 4).map(|p| p[1..] == [0; 3]);
    protocol == Some(true)
        && row(&b[HEAD..])
            .is_some_and(|r| r.offset > 0 && r.offset >> 40 == 0 && r.total >> 40 == 0)
}

/// Where the spectra lie, and how to give them masses.
struct Spectra {
    at: Vec<(u64, usize)>,
    /// From the first channel to the last of all the spectra.
    channels: std::ops::RangeInclusive<u32>,
    calibration: Option<Calibration>,
}

impl Layout for Spectra {
    fn uncalibrated(&self) -> usize {
        match self.calibration {
            Some(_) => 0,
            None => self.at.len(),
        }
    }

    fn points(&mut self, data: &mut dyn ReadAt, _c: usize, k: usize) -> Result<Points> {
        let (Some(&(at, n)), Some(cal)) = (self.at.get(k), &self.calibration) else {
            return Err(Error::new("error.badIndex").with("k", k));
        };
        let mut b = vec![0; n];
        data.read_at(at, &mut b)?;
        let r = record(&b).ok_or_else(|| broken("no frame of the digitizer"))?;
        let zero = zero_of(&r);
        let mut points = Points::default();
        for (channel, v) in r.values {
            if let Some(m) = cal.mz(channel) {
                points.0.push(m);
                points.1.push(v.saturating_sub(zero) as f32);
            }
        }
        Ok(points)
    }
}

/// The digitizer adds a constant to every channel. Most channels have no ion, so their median is that constant. A compressed spectrum has only the peaks: there the values stay.
fn zero_of(r: &Record) -> u32 {
    let mut all: Vec<u32> = r.values.iter().map(|v| v.1).collect();
    if all.is_empty() || !r.dense() {
        return 0;
    }
    let middle = all.len() / 2;
    *all.select_nth_unstable(middle).1
}

fn whole(m: &mut Member, limits: &Limits) -> Result<Vec<u8>> {
    limits.fits(m.dim)?;
    let mut b = vec![0; m.dim as usize];
    m.data.read_at(0, &mut b)?;
    Ok(b)
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let i = fs.find(INDEX).ok_or_else(|| fs.not_accepted())?;
    let name = base(&fs.members[i].name).to_string();
    let Some(spectra) = fs.find(SPECTRA) else {
        return Err(Error::new("err.file.fastflightSet").with("name", name));
    };
    let index = whole(&mut fs.members[i], limits)?;
    let mut wrong = None;
    let calibration = match fs.find(CALIBRATION) {
        Some(c) => {
            let text = whole(&mut fs.members[c], limits)?;
            let file = base(&fs.members[c].name).to_string();
            wrong = Some(Error::new("err.file.fastflightCalibration").with("name", file));
            Calibration::read(&String::from_utf8_lossy(&text))
        }
        None => None,
    };
    let mut file = fs.members.swap_remove(spectra);
    let (one, layout) =
        decode(&index, &mut file, calibration, limits).map_err(|e| named(e, &name))?;
    if let Some(e) = wrong {
        let fits = layout.calibration.as_ref();
        if !fits.is_some_and(|c| grows(c, layout.channels.clone())) {
            return Err(e);
        }
    }
    Ok(Run {
        id: ENTRY.id,
        not_carried: crate::not_carried::FASTFLIGHT,
        file,
        samples: vec![one],
        layout: Box::new(layout),
    }
    .boxed())
}

/// What the spectra read so far say of the run.
struct Seen {
    scans: Vec<Scan>,
    at: Vec<(u64, usize)>,
    low: u32,
    high: u32,
    highest: u32,
    strongest: String,
}

impl Seen {
    /// The spectrum `r` read from `from`; `row` is its record in the index.
    fn add(&mut self, from: u64, r: &Record, row: Option<&Row>, time: Option<i64>) {
        let zero = zero_of(r);
        let above = |v: u32| v.saturating_sub(zero);
        let top = r.values.iter().map(|v| above(v.1)).max().unwrap_or(0);
        if top > self.highest {
            self.highest = top;
            self.strongest = peaks(r, zero);
        }
        if let (Some(first), Some(last)) = (r.values.first(), r.values.last()) {
            self.low = self.low.min(first.0);
            self.high = self.high.max(last.0);
        }
        let stated = row.map(|row| row.total).or(r.total);
        let sum = || r.values.iter().map(|v| u64::from(above(v.1))).sum();
        self.at.push((from, r.used));
        self.scans.push(Scan {
            time: time.map(|t| t as f64 / TICKS_PER_MINUTE),
            level: 1,
            profile: true,
            total: stated.unwrap_or_else(sum) as f64,
            stated: stated.is_some(),
            top: f64::from(top),
            partial: !r.whole,
            fields: vec![("zero level of the digitizer".into(), zero.to_string())],
            ..Scan::default()
        });
    }
}

/// Every spectrum is read once: its highest point is not in the index, and only the bytes say whether it is whole.
fn decode(
    index: &[u8],
    file: &mut Member,
    calibration: Option<Calibration>,
    limits: &Limits,
) -> Result<(One, Spectra)> {
    let rows = index.get(HEAD..).unwrap_or(&[]).chunks(ROW);
    // the last record may be cut: its spectrum is then found in the `.FFT`
    let rows: Vec<Row> = rows.filter_map(row).collect();
    let first = rows
        .first()
        .ok_or_else(|| broken("no record in the .FFC"))?;
    let mut seen = Seen {
        scans: Vec::new(),
        at: Vec::new(),
        low: u32::MAX,
        high: 0,
        highest: 0,
        strongest: String::new(),
    };
    // the index states the end of a spectrum, the digitizer its start
    let (mut lost, mut late, mut next, mut k) = (0, 0, first.offset, 0);
    while k < rows.len() || next < file.dim {
        if seen.scans.len() >= limits.entries {
            return Err(broken("too many spectra"));
        }
        let known = rows.get(k);
        let from = known.map_or(next, |r| r.offset);
        let after = rows.get(k + 1).map(|r| r.offset).filter(|o| *o > from);
        k += 1;
        let Some(r) = one_at(file, from, after)? else {
            lost += usize::from(known.is_some());
            if k >= rows.len() {
                break;
            }
            continue;
        };
        next = from + r.used as u64;
        let clock = r.clock.map(i64::from);
        if let (Some(row), Some(c)) = (known, clock) {
            late = i64::from(row.time) - c;
        }
        let time = match known {
            Some(row) => row.ticks.then_some(i64::from(row.time)),
            None => clock.filter(|_| first.ticks).map(|c| c + late),
        };
        seen.add(from, &r, known, time);
    }
    if seen.scans.is_empty() {
        return Err(broken("no spectrum in the .FFT"));
    }
    let layout = Spectra {
        at: seen.at,
        channels: seen.low..=seen.high,
        calibration,
    };
    let sample = folder(&file.name).map(String::from);
    let one = One {
        name: sample.clone(),
        scans: seen.scans,
        lost,
        about: about(sample, seen.strongest),
        ..One::default()
    };
    Ok((one, layout))
}

/// The spectrum that starts at `from` and ends before `after`, the start of the next one. `None` when no value is there.
fn one_at(file: &mut Member, from: u64, after: Option<u64>) -> Result<Option<Record>> {
    let end = after.unwrap_or(file.dim).min(file.dim);
    let end = end.min(from.saturating_add(LONGEST));
    let mut b = vec![0; end.saturating_sub(from) as usize];
    if !b.is_empty() {
        file.data.read_at(from, &mut b)?;
    }
    Ok(record(&b).filter(|r| !r.values.is_empty()))
}

fn about(sample: Option<String>, strongest: String) -> About {
    let analyzer = ["analyzer", "MS:1000084", "time-of-flight"].map(String::from);
    About {
        maker: Some("JEOL".into()),
        sample,
        components: vec![analyzer.into()],
        fields: vec![("channels of the strongest peaks".into(), strongest, false)],
        ..About::default()
    }
}

/// The channels of the strongest peaks, in order, each at the centre of its three highest points.
fn peaks(r: &Record, zero: u32) -> String {
    let high = |k: usize| f64::from(r.values[k].1.saturating_sub(zero));
    let mut order: Vec<usize> = (1..r.values.len().saturating_sub(1)).collect();
    order.sortc_by_key(|&k| std::cmp::Reverse(r.values[k].1));
    let mut found = Vec::<usize>::new();
    for k in order {
        let apex = high(k) > 0.0 && high(k) >= high(k - 1) && high(k) >= high(k + 1);
        if apex && found.iter().all(|f| f.abs_diff(k) > APART) {
            found.push(k);
        }
        if found.len() == STRONGEST {
            break;
        }
    }
    found.sortc();
    let centre = |k: usize| {
        let (mut sum, mut moment) = (0.0, 0.0);
        for j in k - 1..=k + 1 {
            sum += high(j);
            moment += high(j) * f64::from(r.values[j].0);
        }
        format!("{:.2}", moment / sum)
    };
    let all: Vec<String> = found.into_iter().map(centre).collect();
    all.join(", ")
}

/// Every run has the same file names: its own is that of its folder.
fn folder(name: &str) -> Option<&str> {
    let file = base(name);
    let dirs = name[..name.len() - file.len()].trim_end_matches(['/', '\\']);
    Some(base(dirs)).filter(|d| !d.is_empty())
}
