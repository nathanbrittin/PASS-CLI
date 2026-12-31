//! `data.ms`: the ChemStation file (type bytes `01 32`, «GC / MS Data File») that a MassHunter folder was converted from, and the only data file of an older `.D`.
//! Big-endian. The header holds Pascal strings (file type at 0x04, sample at 0x18, operator at 0x94, date at 0xB2, instrument at 0xD0, method at 0xE4), the number of
//! scans (`u32` at 0x116) and where the first record starts (`u16` at 0x10A, in words, minus 2). A record: `u16` length in words, `u32` time (ms), `u16` offset, `u16`
//! flag, `u16` 0, `u16` n, then n+1 pairs `(u16 m/z×20, u16 abundance)`: the base peak first, then the peaks from the highest m/z down; then `u16` 5, `u16` 4, `u16` 0
//! and `u32` TIC. Abundance: the top 2 bits are an exponent e, the value is `(low 14 bits) << 3e`. The m/z is a whole number of twentieths: coarser than the calibrated
//! values of `MSPeak.bin` (up to 0.05 apart; abundances differ by calibration too), the times and TICs are equal. Checked on three real runs (`tests/agilent_real.rs`).
//! A record that does not frame ends the read: the scans before it are read, the rest counted (`AgilentD::damaged`); whole records past the declared count are read.

use super::{
    hashes, info, lcmsd, meta, metadata, method, AgilentD, Files, ScanRec, SCAN_FULL, SCAN_SIM,
};
use crate::error::{Error, Result};
use crate::readers::text_end;

fn bad(detail: String) -> Error {
    Error::new("err.file.agilent").with("detail", detail)
}

/// A scan of `data.ms`.
#[derive(Debug, Clone, PartialEq)]
pub struct DmScan {
    pub time_min: f64,
    pub tic: f64,
    pub base_mz: f64,
    pub base_value: f64,
    /// Ascending.
    pub mz: Vec<f64>,
    pub y: Vec<f64>,
    /// Low byte of the flag word of the record: 1 in full-scan files, 3 in SIM files (LC/MSD and GC/MSD alike).
    pub kind: u8,
}

/// `DmScan::kind` of a SIM scan.
pub const KIND_SIM: u8 = 3;

/// Scans a `data.ms` that does not parse declares in its header: they are lost with it, and counted.
pub(super) fn declared_lost(b: &[u8]) -> usize {
    if b.get(..2) != Some(&[0x01, 0x32]) {
        return 0;
    }
    be32(b, COUNT_AT).map_or(0, |n| n as usize)
}

#[derive(Debug, Clone, PartialEq)]
pub struct DataMs {
    /// (offset, text) of the Pascal strings of the header.
    pub strings: Vec<(usize, String)>,
    pub scans: Vec<DmScan>,
    /// Where the records start and end: the bytes after `end` (a table that is not decoded) are declared by `AgilentD::metadata`.
    pub start: usize,
    pub end: usize,
    /// Scans the header declares (`u32` at 0x116); the records read can be more (whole records past them) or fewer (`cut`, `damaged`).
    pub declared: usize,
    /// Declared scans past the end of the file.
    pub cut: usize,
    /// Declared scans after a record that does not frame: the next record cannot be found.
    pub damaged: usize,
}

const STRING_AT: [(usize, &str); 6] = [
    (0x04, "file type"),
    (0x18, "sample name"),
    (0x94, "operator"),
    (0xB2, "date"),
    (0xD0, "instrument"),
    (0xE4, "method"),
];
const COUNT_AT: usize = 0x116;
const START_AT: usize = 0x10A;
const FIXED: usize = 14 + 10;
/// What stands between the peaks of a record and its total: 5, 4 and 0.
const TRAILER: [u8; 6] = [0, 5, 0, 4, 0, 0];

/// The name of a Pascal string of the header, as `(label, text)`.
pub fn string_label(offset: usize) -> String {
    STRING_AT
        .iter()
        .find(|s| s.0 == offset)
        .map_or_else(|| format!("string at 0x{offset:X}"), |s| s.1.to_string())
}

pub fn parse(b: &[u8]) -> Result<DataMs> {
    if b.get(..2) != Some(&[0x01, 0x32]) {
        return Err(bad(
            "data.ms: not a ChemStation GC/MS data file (type bytes 01 32)".into(),
        ));
    }
    let n =
        be32(b, COUNT_AT).ok_or_else(|| bad("data.ms is shorter than its header".into()))? as usize;
    let start = (be16(b, START_AT).unwrap_or(0) * 2).saturating_sub(2);
    if n == 0 || start < 0x130 || start >= b.len() {
        return Err(bad(format!("data.ms: {n} scans, records from {start}")));
    }
    let mut strings = Vec::new();
    for (o, _) in STRING_AT {
        let len = b.get(o).copied().unwrap_or(0) as usize;
        if let Some(s) = b
            .get(o + 1..o + 1 + len)
            .filter(|s| len > 0 && s.iter().all(|c| (32..127).contains(c)))
        {
            strings.push((o, String::from_utf8_lossy(s).into_owned()));
        }
    }
    let mut scans = Vec::new();
    scans
        .try_reserve_exact(n.min(1 << 20))
        .map_err(|_| Error::memory_budget())?;
    let (mut at, mut lost) = (start, Lost::None);
    while scans.len() < n {
        match scan_at(b, at) {
            Ok((s, len)) => {
                scans.push(s);
                at += len;
            }
            Err(why) => {
                lost = why;
                break;
            }
        }
    }
    if scans.is_empty() {
        return Err(bad(match lost {
            Lost::Cut => "data.ms: record 1 lies past the end".into(),
            _ => format!(
                "data.ms: record 1 has {} words for {} peaks",
                be16(b, start).unwrap_or(0),
                be16(b, start + 12).unwrap_or(0)
            ),
        }));
    }
    // a header count damaged to a smaller number would drop the scans after it: the whole records past the declared ones are read too
    if lost == Lost::None {
        let last_ms = scans
            .last()
            .map_or(0, |s| (s.time_min * 60000.0).round() as u32);
        for _ in 0..whole_records_after(b, at, last_ms) {
            let Ok((s, len)) = scan_at(b, at) else { break };
            scans.push(s);
            at += len;
        }
    }
    if lost == Lost::None && ends_blank(b, at, &scans) {
        scans.pop();
        lost = Lost::Damaged;
    }
    let left = n.saturating_sub(scans.len());
    let (cut, damaged) = if lost == Lost::Cut {
        (left, 0)
    } else {
        (0, left)
    };
    Ok(DataMs {
        strings,
        scans,
        start,
        end: at,
        declared: n,
        cut,
        damaged,
    })
}

/// The end of the last record, which ends at `at`, is blank (a disk that reserved the space first): it has no `5 4 0`, or a total below its own base peak.
/// The record before it must have both.
fn ends_blank(b: &[u8], at: usize, scans: &[DmScan]) -> bool {
    let [.., before, last] = scans else {
        return false;
    };
    let whole = |s: &DmScan, end: usize| {
        let top = s.y.iter().copied().fold(0.0, f64::max);
        b.get(end - 10..end - 4) == Some(&TRAILER[..]) && 2.0 * s.tic >= top
    };
    whole(before, at - (FIXED + 4 * (last.mz.len() + 1))) && !whole(last, at)
}

/// Why the records of `data.ms` stopped before the declared count: none, the file ends, or a record does not frame (the next one cannot be found).
#[derive(Debug, Clone, Copy, PartialEq)]
enum Lost {
    None,
    Cut,
    Damaged,
}

/// The scan of the record at `at` and its length in bytes.
fn scan_at(b: &[u8], at: usize) -> std::result::Result<(DmScan, usize), Lost> {
    let words = be16(b, at).ok_or(Lost::Cut)?;
    let peaks = be16(b, at + 12).unwrap_or(usize::MAX);
    if peaks > 20_000 || 2 * words != FIXED + 4 * (peaks + 1) {
        return Err(Lost::Damaged);
    }
    if at + 2 * words > b.len() {
        return Err(Lost::Cut);
    }
    let pair = |i: usize| {
        (
            be16(b, at + 14 + 4 * i).unwrap_or(0),
            be16(b, at + 16 + 4 * i).unwrap_or(0),
        )
    };
    let (bm, bv) = pair(0);
    let (mut mz, mut y) = (Vec::with_capacity(peaks), Vec::with_capacity(peaks));
    for i in (1..=peaks).rev() {
        let (m, a) = pair(i);
        mz.push(m as f64 / 20.0);
        y.push(abundance(a));
    }
    let s = DmScan {
        time_min: be32(b, at + 2).unwrap_or(0) as f64 / 60000.0,
        tic: be32(b, at + 2 * words - 4).unwrap_or(0) as f64,
        base_mz: bm as f64 / 20.0,
        base_value: abundance(bv),
        mz,
        y,
        kind: b.get(at + 9).copied().unwrap_or(0),
    };
    Ok((s, 2 * words))
}

/// The header strings of `data.ms`, and the parts of the file that are not decoded (the header numbers, the table after the records), with size and SHA-1.
pub(super) fn items(d: &DataMs, b: &[u8]) -> Vec<meta::Item> {
    items_of("data.ms", d, b)
}

/// `items` of the ChemStation file `file` (`data.ms`, `dataSim.ms`, `MSD1.MS`).
pub(super) fn items_of(file: &str, d: &DataMs, b: &[u8]) -> Vec<meta::Item> {
    let mut out: Vec<meta::Item> = d
        .strings
        .iter()
        .map(|(o, s)| meta::Item {
            origin: file.into(),
            name: string_label(*o),
            value: s.clone(),
        })
        .collect();
    out.push(meta::Item {
        origin: file.into(),
        name: "scans".into(),
        value: d.scans.len().to_string(),
    });
    if d.declared != d.scans.len() {
        out.push(meta::Item {
            origin: file.into(),
            name: "scans declared by the header".into(),
            value: d.declared.to_string(),
        });
    }
    let (head, after) = (format!("{file}#header"), format!("{file}#after-records"));
    out.extend(meta::collect(&[
        (head.as_str(), &b[..d.start]),
        (after.as_str(), b.get(d.end..).unwrap_or(&[])),
    ]));
    out
}

/// How many whole records follow one another from `at`: the length its peak count gives, the `5 4 0` trailer, a time not before `after_ms`.
fn whole_records_after(b: &[u8], mut at: usize, mut after_ms: u32) -> usize {
    let mut k = 0;
    while let (Some(words), Some(peaks), Some(ms)) =
        (be16(b, at), be16(b, at + 12), be32(b, at + 2))
    {
        let tail = at + 14 + 4 * (peaks + 1);
        let whole = peaks <= 20_000
            && 2 * words == FIXED + 4 * (peaks + 1)
            && at + 2 * words <= b.len()
            && b.get(tail..tail + 6) == Some(&TRAILER[..])
            && ms >= after_ms;
        if !whole {
            break;
        }
        k += 1;
        after_ms = ms;
        at += 2 * words;
    }
    k
}

fn be16(b: &[u8], o: usize) -> Option<usize> {
    Some(u16::from_be_bytes([*b.get(o)?, *b.get(o + 1)?]) as usize)
}

fn be32(b: &[u8], o: usize) -> Option<u32> {
    Some(u32::from_be_bytes([
        *b.get(o)?,
        *b.get(o + 1)?,
        *b.get(o + 2)?,
        *b.get(o + 3)?,
    ]))
}

/// The instrument the header names (the string at 0xD0, «5977B GCM»): the device of a run without `Devices.xml`.
fn header_device(d: &DataMs) -> Option<info::Device> {
    let (_, s) = d.strings.iter().find(|(o, _)| *o == 0xD0)?;
    Some(info::Device {
        model: s.trim().to_string(),
        ..Default::default()
    })
    .filter(|x| !x.model.is_empty())
}

/// The record of scan `k` of a ChemStation file.
fn record(k: usize, s: &DmScan, scan_type: i32, polarity: i32) -> ScanRec {
    let n = s.mz.len() as u32;
    ScanRec {
        ordinal: k,
        id: k as i32 + 1,
        method_id: 1,
        segment: 0,
        time_min: s.time_min,
        level: 1,
        scan_type,
        tic: s.tic,
        base_mz: s.base_mz,
        base_value: s.base_value,
        cycle: k as i32 + 1,
        ion_mode: 0,
        polarity,
        fragmentor: 0.0,
        collision_energy: None,
        mz_of_interest: 0.0,
        format: 1,
        offset: 0,
        bytes: 16 * n,
        uncompressed: None,
        points: n,
        max_y: s.y.iter().copied().fold(0.0, f64::max),
        extra: Vec::new(),
    }
}

/// The SIM file of a Scan/SIM run of ChemStation, next to `data.ms`.
pub const SIM_FILE: &str = "dataSim.ms";

/// The name of the main ChemStation file of `f`: `data.ms`, or the one the folder gave (`MSD1.MS`).
pub(super) fn main_file<'a>(f: &Files<'a>) -> &'a str {
    if f.data_name.is_empty() {
        "data.ms"
    } else {
        f.data_name
    }
}

fn abundance(v: usize) -> f64 {
    ((v & 0x3fff) << (3 * (v >> 14))) as f64
}

/// The `dataSim.ms` of a run: one that cannot be read leaves the scans of the main file, is named in `notes` and its declared scans are counted lost.
fn read_sim(f: &Files, notes: &mut Vec<String>) -> (Option<DataMs>, usize) {
    match f.data_sim.map(parse) {
        Some(Ok(s)) => (Some(s), 0),
        Some(Err(e)) => {
            notes.push(format!("{SIM_FILE}: could not be read ({})", e.key));
            (None, f.data_sim.map_or(0, declared_lost))
        }
        None => (None, 0),
    }
}

/// The m/z and the intensities of one scan.
type MzAndY = (Vec<f64>, Vec<f64>);

/// The scans of the two files in time order: their records and their peaks. A scan is SIM when its record or the method says so.
fn in_time_order(
    main: Option<&DataMs>,
    sim: Option<&DataMs>,
    sim_method: bool,
    polarity: i32,
) -> (Vec<ScanRec>, Vec<MzAndY>) {
    let mut all: Vec<&DmScan> = main
        .iter()
        .flat_map(|m| &m.scans)
        .chain(sim.iter().flat_map(|s| &s.scans))
        .collect();
    crate::sortc::slice_by(&mut all, |a, b| a.time_min.total_cmp(&b.time_min));
    let mut inline = Vec::with_capacity(all.len());
    let mut records = Vec::with_capacity(all.len());
    for (k, s) in all.into_iter().enumerate() {
        let scan_type = if s.kind == KIND_SIM || sim_method {
            SCAN_SIM
        } else {
            SCAN_FULL
        };
        records.push(record(k, s, scan_type, polarity));
        inline.push((s.mz.clone(), s.y.clone()));
    }
    (records, inline)
}

impl AgilentD {
    /// A run that has only ChemStation files (and the side files): the scans of `data.ms` (`MSD1.MS` of an LC/MSD) and of `dataSim.ms`, the SIM half of a
    /// Scan/SIM run, in time order, with the m/z in twentieths as the files hold them. A scan is SIM when its record says so or the method is SIM.
    pub(super) fn open_data_ms(name: &str, f: &Files, bytes: &[u8]) -> Result<AgilentD> {
        let method = f.acqmeth.map(method::parse);
        let sim_method = method
            .as_ref()
            .is_some_and(|m| m.mode.eq_ignore_ascii_case("SIM"));
        // a `dataSim.ms` that cannot be read leaves the scans of the main file, and is named
        let mut notes = Vec::new();
        let mut main_lost = 0;
        let (sim, sim_lost) = read_sim(f, &mut notes);
        // the main file is read on its own too: a damaged one leaves the SIM scans (and is named); the run is refused only when neither file reads
        let d = match parse(bytes) {
            Ok(d) => Some(d),
            Err(e) if sim.is_some() => {
                // the scans the unreadable file declared are lost: counted, not silently dropped
                main_lost = declared_lost(bytes);
                notes.push(format!("{}: could not be read ({})", main_file(f), e.key));
                None
            }
            Err(e) => return Err(e),
        };
        // an LC/MSD signal has the polarity its method says, the GC `data.ms` is positive
        let side = |n: &str| f.others.iter().find(|o| o.0 == n).map(|o| o.1);
        let signal = lcmsd::number(main_file(f));
        let polarity = signal.map_or(0, |n| lcmsd::signal(side(lcmsd::ACQ), n).polarity);
        let model = signal.and_then(|_| lcmsd::model(side(lcmsd::INFO)?));
        let (records, inline) = in_time_order(d.as_ref(), sim.as_ref(), sim_method, polarity);
        let mut metadata = metadata(f);
        if let Some(d) = &d {
            metadata.extend(items_of(main_file(f), d, bytes));
        }
        if let (Some(s), Some(b)) = (&sim, f.data_sim) {
            metadata.extend(items_of(SIM_FILE, s, b));
        }
        let (sim_cut, sim_damaged) = sim.as_ref().map_or((0, 0), |s| (s.cut, s.damaged));
        Ok(AgilentD {
            name: name.to_string(),
            records,
            segments: f.ms_ts.map(info::segments).unwrap_or_default(),
            device: f
                .devices
                .and_then(|d| info::devices(d).into_iter().next())
                .or_else(|| {
                    Some(info::Device {
                        model: model?,
                        name: "LC/MSD".into(),
                        ..Default::default()
                    })
                })
                .or_else(|| d.as_ref().and_then(header_device)),
            contents: f.contents.and_then(info::contents),
            tree: None,
            method,
            metadata,
            extra_names: Vec::new(),
            file_sha1: hashes(f),
            inline: Some(inline),
            missing: d.as_ref().map_or(0, |m| m.cut) + sim_cut,
            damaged: [sim_damaged, main_lost, sim_lost]
                .into_iter()
                .fold(d.as_ref().map_or(0, |m| m.damaged), usize::saturating_add),
            calibration: Default::default(),
            lcm: None,
            transitions: Vec::new(),
            devices_all: Vec::new(),
            data_file: "AcqData/MSPeak.bin",
            visits_lost: 0,
            no_file: None,
            two_files: false,
            all_ions: None,
            notes,
            traces: Vec::new(),
            uv: None,
            detectors_lost: 0,
            beside: None,
            traces_damaged: 0,
            settings_cut: f.acqmeth.is_some_and(text_end::blank),
            unit: super::COUNTS,
            icp_quads: 0,
            rules: Vec::new(),
            profiles: Vec::new(),
        })
    }
}
