//! Ion-mobility runs (6560): `MSScan.bin` has one record per drift bin of each frame and `IMSFrame.bin` one per frame, both laid out as their xsd says
//! (`docs/agenti/agilent-ims.md`). A frame is one spectrum, its points added over the drift time: the file stores that sum in the record of drift bin 0.
//! The points of the single bins, with their drift time, go to the mzML (`SpectrumExtra::frame`). `MSScan.bin` holds a record for every bin of the run,
//! so it is read in pieces and only the place of each frame is kept.

use std::collections::{BTreeSet, HashMap};

use sha1::{Digest as _, Sha1};

use super::lcprofile::bad;
use super::scan::{elements, strip_comments, ScanRec};
use super::{AgilentD, Files, SCAN_FULL};
use crate::error::{Error, Result};
use crate::idxread::ReadAt;
#[cfg(feature = "mobility")]
use crate::mzmlwrite::{Frame, DRIFT_ARRAY};

#[path = "ims_block.rs"]
mod block;
use block::{agree, Block};
#[path = "ims_row.rs"]
mod row;
use row::{start, Row, HEAD};

/// The offset of the first record in `MSScan.bin` and in `IMSFrame.bin`.
const SCAN_START: usize = 88;
const FRAME_START: usize = 72;
/// Records of `MSScan.bin` read at once.
const PIECE: usize = 4096;
/// The most bytes of one frame.
const MAX_FRAME: u64 = 1 << 28;
/// Bytes a point of a frame holds while it is sorted: time, bin and intensity, then m/z, intensity and drift time.
const POINT: usize = 40;

/// The fields of a frame that `ScanRec` has no member for (`AgilentD::extra_names`), named as in the files.
const EXTRA: [&str; 9] = [
    "MassCalOffset",
    "CalibrationID",
    "FrameDtPeriod",
    "FragClass",
    "ImsField",
    "ImsPressure",
    "ImsTemperature",
    "ImsTrapTime",
    "NumTransients",
];

/// What a method of `IMSFrameMeth.xml` says of its frames.
#[derive(Clone, Default)]
struct Method {
    /// Milliseconds of a drift bin.
    period: f64,
    polarity: Option<i32>,
    calibration: f64,
    energy: Option<f64>,
    /// The gate opened many times in a frame and nothing took the packets apart: a bin is not a drift time.
    multiplexed: bool,
}

fn methods(xml: &str) -> HashMap<i64, Method> {
    let clean = strip_comments(xml);
    let parts = clean.split("<FrameMethod ").skip(1);
    let of = |part: &str| {
        let id = part.split('"').nth(1)?.trim().parse().ok()?;
        let num = |tag: &str| -> Option<f64> {
            let v = part.split_once(&format!("<{tag}>"))?.1;
            v.split('<').next()?.trim().parse().ok()
        };
        let m = Method {
            period: num("FrameDtPeriod").filter(|v| v.is_finite() && *v > 0.0)?,
            polarity: num("IonPolarity").map(|v| v as i32),
            calibration: num("DefMassCalId").unwrap_or(1.0),
            // a ramp of energies over the drift time has no single value
            multiplexed: num("ImsGateMode") == Some(2.0) && num("ImsMuxProcessing") == Some(1.0),
            energy: num("FragEnergy").filter(|_| num("FragEnergyMode") != Some(2.0)),
        };
        Some((id, m))
    };
    parts.filter_map(of).collect()
}

/// The records of a frame in `MSScan.bin`.
#[derive(Clone, Copy)]
struct Place {
    first: u64,
    count: usize,
    /// The ion current of its bins added.
    tic: f64,
    /// Whether the stored sum is the one of the bins. The instrument counts now and then a few ions in the sum that no bin has: that frame is added here,
    /// so that the spectrum on screen is the one the mzML gives.
    exact: bool,
    /// Where its last block ends in `MSProfile.bin`.
    end: u64,
    /// The end of one of its records is blank: a bin with ions and no place of its points, or a frame without its number of pulses.
    blank: bool,
}

/// `MSScan.bin` of an ion-mobility run, and what turns a frame into points.
pub(super) struct Ims {
    scan: Box<dyn ReadAt>,
    row: Row,
    start: u64,
    /// One for each record of `AgilentD::records`.
    places: Vec<Kept>,
    /// Frames that are not whole: those whose bins do not decode have no drift times, others lack a bin or what the instrument says of them (`Place::blank`).
    pub(super) flat: BTreeSet<usize>,
}

/// What a frame has besides its record.
struct Kept {
    place: Place,
    /// Milliseconds of a drift bin; `None` when a bin is not a drift time.
    period: Option<f64>,
    /// Half of the isolation window of a frame with a precursor.
    half: Option<f64>,
}

/// The files of the frames, read whole.
pub(super) struct FrameFiles<'a> {
    pub xsd: &'a [u8],
    pub frames: &'a [u8],
    pub frames_xsd: &'a [u8],
    pub methods: &'a [u8],
}

/// Whether the xsd of `MSScan.bin` is the one of an ion-mobility run.
pub(super) fn is_ims(xsd: &[u8]) -> bool {
    let clean = strip_comments(&String::from_utf8_lossy(xsd));
    elements(&clean, "ScanRecordType").is_ok_and(|e| super::scan::ims(&e).is_some())
}

/// The frames of `MSScan.bin` in the order of the file, with the record of their sum (drift bin 0), and the SHA-1 of the file.
type Found = (Vec<(i64, Place, Option<Vec<u8>>)>, String);

impl Ims {
    /// The run of the folder `name`: `scan` is `MSScan.bin` (`len` bytes), `f` the small files, `profile` the size of `MSProfile.bin`.
    pub(super) fn open(
        name: &str,
        (mut scan, len): (Box<dyn ReadAt>, u64),
        ims: &FrameFiles,
        f: &Files,
        profile: u64,
    ) -> Result<(AgilentD, Ims)> {
        let row = Row::from_xsd(
            ims.xsd,
            "ScanRecordType",
            &[
                "FrameID",
                "DriftBin",
                "TIC",
                "MsProfByteCount",
                "MsProfOffset",
                "MsProfPointCount",
            ],
        )?;
        let of = Row::from_xsd(
            ims.frames_xsd,
            "FrameRecordType",
            &["FrameId", "FrameMethodId", "FrameScanTime"],
        )?;
        let mut head = vec![0u8; HEAD.min(usize::try_from(len).unwrap_or(HEAD))];
        scan.read_at(0, &mut head)?;
        let start_scan = start(&head, SCAN_START, "MSScan.bin")?;
        let (found, sha1) = frames_of(&mut scan, len, start_scan, &row)?;
        let (records, places, missing) = join(found, &row, &of, ims, profile)?;
        let blank = |(k, p): (usize, &Kept)| p.place.blank.then_some(k);
        let flat = places.iter().enumerate().filter_map(blank).collect();
        if records.is_empty() {
            return Err(match missing {
                0 => bad("no frames".into()),
                _ => Error::new("err.file.agilentCut").with("name", name),
            });
        }
        let names = EXTRA.map(str::to_string).to_vec();
        let mut notes = Vec::new();
        if places.iter().any(|p| p.period.is_none()) {
            notes.push("IMSFrameMeth.xml: drift times of a multiplexed gate".to_string());
        }
        let mut d = AgilentD::of(name, f, (records, missing, 0), (names, notes));
        // the points are all in MSProfile.bin; MSPeak.bin is named as not decoded
        d.two_files = false;
        d.file_sha1.insert(0, ("AcqData/MSScan.bin".into(), sha1));
        let sha1 = hex(Sha1::digest(ims.frames).as_slice());
        d.file_sha1.insert(1, ("AcqData/IMSFrame.bin".into(), sha1));
        Ok((
            d,
            Ims {
                scan,
                row,
                start: start_scan,
                places,
                flat,
            },
        ))
    }

    /// The points of frame `k` added over the drift time: the sum the file stores, or that of its bins when it stores none.
    pub(super) fn sum(
        &mut self,
        d: &AgilentD,
        k: usize,
        data: &mut dyn ReadAt,
    ) -> Result<(Vec<f64>, Vec<f64>)> {
        let r = &d.records[k];
        let points = if self.places[k].place.exact {
            let mut b = vec![0u8; usize::try_from(u64::from(r.bytes).min(MAX_FRAME)).unwrap_or(0)];
            data.read_at(r.offset, &mut b)?;
            Block::read(&b, r.points, r.tic)?.points(r.points as usize, |t, y| (t, y))
        } else {
            let mut all: Vec<(f64, f64)> = Vec::new();
            for (t, _, y) in self.bins(k, limit_of(&d.records[k]), data)? {
                match all.last_mut().filter(|l| l.0 == t) {
                    Some(l) => l.1 += f64::from(y),
                    None => all.push((t, f64::from(y))),
                }
            }
            let (t, y): (Vec<f64>, Vec<f64>) = all.into_iter().unzip();
            return Ok((d.to_mz(r, &t)?, y));
        };
        let (t, y): (Vec<f64>, Vec<i32>) = points.into_iter().unzip();
        Ok((d.to_mz(r, &t)?, y.into_iter().map(f64::from).collect()))
    }

    /// The points of frame `k` with their drift time, in the order of their m/z.
    #[cfg(feature = "mobility")]
    pub(super) fn frame(
        &mut self,
        d: &AgilentD,
        k: usize,
        data: &mut dyn ReadAt,
    ) -> Result<Option<Frame>> {
        let Some(period) = self.places[k].period else {
            return Ok(None);
        };
        let bins = self.bins(k, limit_of(&d.records[k]), data)?;
        // the bins share their flight times: each m/z is computed once
        let mut times: Vec<f64> = bins.iter().map(|p| p.0).collect();
        times.dedup();
        let mz = d.to_mz(&d.records[k], &times)?;
        let mut at = 0;
        let n = bins.len();
        let (mut out, mut intensity) = (Vec::with_capacity(n), Vec::with_capacity(n));
        let mut drift = Vec::with_capacity(n);
        for (t, bin, y) in bins {
            while times[at] != t {
                at += 1;
            }
            out.push(mz[at]);
            intensity.push(y as f32);
            drift.push(((f64::from(bin) - 1.0) * period) as f32);
        }
        Ok(Some(Frame {
            mz: out,
            intensity: intensity.into(),
            mobility: drift.into(),
            array: DRIFT_ARRAY,
            curve: None,
        }))
    }

    /// Half of the isolation window of frame `k`.
    pub(super) fn half(&self, k: usize) -> Option<f64> {
        self.places[k].half
    }

    /// (flight time, drift bin, intensity) of the points of frame `k`, sorted.
    fn bins(
        &mut self,
        k: usize,
        limit: usize,
        data: &mut dyn ReadAt,
    ) -> Result<Vec<(f64, u16, i32)>> {
        let p = self.places[k].place;
        let mut b = vec![0u8; p.count * self.row.len];
        self.scan
            .read_at(self.start + p.first * self.row.len as u64, &mut b)?;
        let bin = |r: &[u8]| {
            let n = self
                .row
                .int(r, "DriftBin")
                .and_then(|v| u16::try_from(v).ok())?;
            Some((
                n,
                self.row.block(r)?,
                self.row.real(r, "TIC").unwrap_or(0.0),
            ))
            .filter(|(n, ..)| *n > 0)
        };
        let blocks: Vec<_> = b.chunks_exact(self.row.len).filter_map(bin).collect();
        let end = |b: &(u16, (u64, u32, u32), f64)| b.1 .0.saturating_add(u64::from(b.1 .1));
        let (Some(from), Some(to)) = (
            blocks.iter().map(|b| b.1 .0).min(),
            blocks.iter().map(end).max(),
        ) else {
            return Ok(Vec::new());
        };
        // the blocks of a frame lie side by side
        if to - from > MAX_FRAME {
            return Err(Error::memory_budget());
        }
        let mut raw = vec![0u8; (to - from) as usize];
        data.read_at(from, &mut raw)?;
        let mut out = Vec::new();
        for (n, (at, len, points), tic) in blocks {
            let at = (at - from) as usize;
            let b = Block::read(&raw[at..at + len as usize], points, tic)?;
            crate::budget::points_fit(
                out.len() + b.y.len() * 3,
                POINT,
                crate::budget::TARGET_BYTES,
            )?;
            out.extend(b.points(limit, |t, y| (t, n, y)));
        }
        crate::sortc::slice_by(&mut out, |a: &(f64, u16, i32), b| {
            a.0.total_cmp(&b.0).then(a.1.cmp(&b.1))
        });
        Ok(out)
    }
}

/// The records of the frames that are whole, what each has besides, and how many are not.
fn join(
    found: Vec<(i64, Place, Option<Vec<u8>>)>,
    row: &Row,
    of: &Row,
    ims: &FrameFiles,
    profile: u64,
) -> Result<(Vec<ScanRec>, Vec<Kept>, usize)> {
    let methods = methods(&String::from_utf8_lossy(ims.methods));
    let from = start(ims.frames, FRAME_START, "IMSFrame.bin")? as usize;
    let rows: Vec<&[u8]> = ims
        .frames
        .get(from..)
        .unwrap_or(&[])
        .chunks_exact(of.len)
        .collect();
    // a frame has a record in both files: the ones only one of them has are of a copy cut short
    let mut by_id: HashMap<i64, (Place, Option<Vec<u8>>)> = found
        .into_iter()
        .map(|(id, p, sum)| (id, (p, sum)))
        .collect();
    let (mut records, mut places, mut missing) = (Vec::new(), Vec::new(), 0);
    let mut lack = None;
    // the last field of a frame, never zero in a whole one
    let pulses = |r: &[u8]| of.int(r, "NumTransients").unwrap_or(0) > 0;
    let counted = rows.iter().any(|r| pulses(r));
    for r in rows {
        let id = of.int(r, "FrameId").unwrap_or(0);
        let method_id = of.int(r, "FrameMethodId").unwrap_or(0);
        let Some(m) = methods.get(&method_id) else {
            lack.get_or_insert((id, method_id));
            by_id.remove(&id);
            missing += 1;
            continue;
        };
        let time = of.real(r, "FrameScanTime");
        let Some(((mut place, sum), time)) = by_id.remove(&id).zip(time) else {
            missing += 1;
            continue;
        };
        let block = sum.as_deref().and_then(|s| row.block(s));
        // one of its totals is that of its bins, else a file is cut or damaged; a program that drops weak points leaves `FrameTic` as it was
        let own = |t: f64| agree(t, place.tic);
        let summed = sum.as_deref().and_then(|s| row.real(s, "TIC"));
        let whole = of.real(r, "FrameTic").is_none_or(own) || summed.is_some_and(own);
        if !whole || place.end > profile {
            missing += 1;
            continue;
        }
        let stored = sum.as_deref().map(|s| (row, s));
        let mut rec = record(of, r, m, (id, method_id, time), stored, block);
        place.exact = block.is_some() && rec.tic == place.tic;
        place.blank |= counted && !pulses(r);
        if !place.exact {
            rec.tic = place.tic;
        }
        records.push(rec);
        places.push(Kept {
            place,
            period: (!m.multiplexed).then_some(m.period),
            half: of
                .real(r, "IsolationEndMz")
                .zip(of.real(r, "IsolationStartMz"))
                .map(|(b, a)| (b - a) / 2.0)
                .filter(|h| *h > 0.0),
        });
    }
    missing += by_id.len();
    if let Some((id, method)) = lack.filter(|_| records.is_empty()) {
        return Err(bad(format!(
            "frame {id}: no method {method} in IMSFrameMeth.xml"
        )));
    }
    Ok((records, places, missing))
}

/// The record of a frame as the reader keeps the scans of every other run.
fn record(
    of: &Row,
    r: &[u8],
    m: &Method,
    (id, method_id, time): (i64, i64, f64),
    sum: Option<(&Row, &[u8])>,
    block: Option<(u64, u32, u32)>,
) -> ScanRec {
    let own = |n: &str| of.real(r, n);
    let stored = |n: &str| sum.and_then(|(row, s)| row.real(s, n));
    let (offset, bytes, points) = block.unwrap_or_default();
    let fragments = of.int(r, "FragClass") == Some(2);
    let extra = |n: &str| match n {
        "CalibrationID" => m.calibration,
        "FrameDtPeriod" => m.period,
        _ => own(n).unwrap_or(0.0),
    };
    let base = stored("BaseAbund")
        .or(own("FrameBaseAbund"))
        .unwrap_or(0.0)
        .max(0.0);
    ScanRec {
        // every frame takes the mean calibration of the run (`Calibration::average`)
        ordinal: 0,
        id: sum.and_then(|(row, s)| row.int(s, "ScanID")).unwrap_or(id) as i32,
        method_id: method_id as i32,
        segment: of.int(r, "TimeSegmentId").unwrap_or(1) as i32 - 1,
        time_min: time,
        level: if fragments { 2 } else { 1 },
        scan_type: SCAN_FULL,
        tic: stored("TIC").or(own("FrameTic")).unwrap_or(0.0),
        base_mz: stored("TfsBasePeakMz").unwrap_or(0.0),
        base_value: base,
        cycle: of.int(r, "CycleNumber").unwrap_or(0) as i32,
        ion_mode: 0,
        polarity: m.polarity.unwrap_or(-1),
        fragmentor: 0.0,
        collision_energy: own("FragEnergy").filter(|v| *v > 0.0).or(m.energy),
        mz_of_interest: own("IsolationMz").filter(|_| fragments).unwrap_or(0.0),
        format: 1,
        offset,
        bytes,
        uncompressed: Some(points.saturating_mul(4).saturating_add(16)),
        points,
        max_y: base,
        extra: EXTRA.map(extra).to_vec(),
    }
}

/// The points of the time axis of a frame: of its stored sum, so that the bins keep the same zeros as the sum.
fn limit_of(r: &ScanRec) -> usize {
    match r.bytes {
        0 => usize::MAX,
        _ => r.points as usize,
    }
}

fn hex(b: &[u8]) -> String {
    b.iter().map(|x| format!("{x:02x}")).collect()
}

/// Reads `MSScan.bin` once, in pieces.
fn frames_of(scan: &mut dyn ReadAt, len: u64, start: u64, row: &Row) -> Result<Found> {
    let mut sha = Sha1::new();
    let mut head = vec![0u8; usize::try_from(start.min(len)).unwrap_or(0)];
    scan.read_at(0, &mut head)?;
    sha.update(&head);
    let mut out: Vec<(i64, Place, Option<Vec<u8>>)> = Vec::new();
    let (mut at, mut n) = (start.min(len), 0u64);
    let mut b = vec![0u8; PIECE * row.len];
    while at < len {
        let take = (len - at).min(b.len() as u64) as usize;
        let b = &mut b[..take];
        scan.read_at(at, b)?;
        sha.update(&*b);
        at += take as u64;
        for r in b.chunks_exact(row.len) {
            let id = row.int(r, "FrameID").unwrap_or(0);
            match out.last_mut().filter(|l| l.0 == id) {
                Some(l) => l.1.count += 1,
                None => {
                    let p = Place {
                        first: n,
                        count: 1,
                        tic: 0.0,
                        exact: false,
                        end: 0,
                        blank: false,
                    };
                    out.push((id, p, None));
                }
            }
            n += 1;
            let Some(l) = out.last_mut() else { continue };
            // every bin with ions has its points
            let block = row.block(r);
            l.1.blank |= block.is_none() && row.real(r, "TIC").is_some_and(|t| t > 0.0);
            let end = block.map_or(0, |b| b.0.saturating_add(b.1.into()));
            l.1.end = l.1.end.max(end);
            match row.int(r, "DriftBin") {
                Some(0) => l.2 = Some(r.to_vec()),
                _ => l.1.tic += row.real(r, "TIC").unwrap_or(0.0),
            }
        }
    }
    // a frame in two places is a damaged one, left to be counted (`join`)
    let mut seen: HashMap<i64, u32> = HashMap::new();
    out.iter().for_each(|f| *seen.entry(f.0).or_default() += 1);
    let some = !out.is_empty();
    out.retain(|f| seen[&f.0] == 1);
    if some && out.is_empty() {
        return Err(bad(
            "MSScan.bin: the records of a frame are not together".into()
        ));
    }
    Ok((out, hex(sha.finalize().as_slice())))
}
