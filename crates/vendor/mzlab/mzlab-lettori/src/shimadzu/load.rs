//! The data of a Shimadzu file read once at `open`: the raw stream, the index of the scans (time, TIC, event, SIM or scan), the chromatograms (TIC, and one SRM per transition of an MRM
//! file) and the events seen. What a spectrum holds is decoded on request (`rec.rs`); the stream layout is in docs/agenti/shimadzu.md.

use std::collections::HashMap;

use mzlab_core::error::{Error, Result};
use mzlab_core::labmethods::shimadzu_transitions;
use mzlab_core::mzml::{ChromKind, Chromatogram};
use mzlab_core::ole::Ole;
use mzlab_core::readers::{Limits, ScanEntry};

use super::mrm::{self, Channel, Traces};
use super::product::Product;
use super::profile::{self, Axis};
use super::rec::{self, Shape};

pub(super) const UNITS: &str = "number of detector counts";
/// A list of at most this many m/z that repeats in at least `REPEATED_SIM` records is a SIM list.
const SIM_POINTS: usize = 64;
const REPEATED_SIM: u32 = 3;

/// The kind of data, told by the storage that holds the raw stream.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Fam {
    /// `GCMS Raw Data` of a `.qgd`.
    Gc,
    /// `Mass Raw Data` of a `.lcd` (LCMS-2020/2050).
    Lc,
    /// `TLM Raw Data` of a `.lcd` of a triple quadrupole (MRM).
    Tlm,
    /// `QTFL RawData` of a `.lcd` of a Q-TOF: read by `qtof`, not here.
    QTof,
    /// `TTFL Raw Data` of a `.lcd` of an LCMS-IT-TOF: read by `ittof`, not here.
    ItTof,
    /// `LSS Raw Data` alone, a run without masses: read by `lss`, not here.
    Lss,
}

impl Fam {
    pub(super) fn storage(self) -> &'static str {
        match self {
            Fam::Gc => "GCMS Raw Data",
            Fam::Lc => "Mass Raw Data",
            Fam::Tlm => "TLM Raw Data",
            Fam::QTof => "QTFL RawData",
            Fam::ItTof => super::ittof::STORAGE,
            Fam::Lss => super::lss::STORAGE,
        }
    }
}

/// The kinds of data read here, in the order they are looked for.
pub(super) fn families() -> [Fam; 3] {
    [Fam::Gc, Fam::Tlm, Fam::Lc]
}

/// The kind of data of the container: the first storage whose `MS Raw Data` holds bytes (the storages of the other families exist, empty, in every `.lcd`).
pub(super) fn choose(ole: &Ole) -> Option<Fam> {
    families().into_iter().find(|f| {
        ole.read(&format!("{}/MS Raw Data", f.storage()))
            .is_some_and(|b| !b.is_empty())
    })
}

/// The scans that share one filter text, and the m/z range seen.
pub(super) struct Event {
    pub filter: String,
    pub n: usize,
    pub mz: (f64, f64),
}

#[derive(Default)]
pub(super) struct Data {
    pub raw: Vec<u8>,
    /// (offset, length) in `raw` and layout of each scan of the index.
    pub pos: Vec<(usize, usize, Shape)>,
    pub indice: Vec<ScanEntry>,
    pub cromat: Vec<Chromatogram>,
    pub events: Vec<Event>,
    /// (Q1, Q3, polarity) of the SRM chromatograms.
    pub transitions: Vec<(f64, f64, i8)>,
    /// The head of each scan of `TLM Raw Data` (one per entry of the index); empty for the other families.
    pub products: Vec<Product>,
    pub records: usize,
    pub unreadable: usize,
    /// Records that stay and whose points and TIC do not agree (`Data::compare`): one of the two was not written.
    pub unlike: usize,
    /// The m/z axis of the profile scans of a single quadrupole, when the file confirms it.
    pub axis: Option<Axis>,
    /// Of the unreadable records, the profile scans of a single quadrupole (`rec::is_profile`) with no confirmed axis: they are whole.
    pub profiles: usize,
    /// The profile scans were left out on request (`leave_profiles`).
    pub left: bool,
}

impl Data {
    /// The instrument writes the sum of the points of a record as its TIC. Points beside a TIC of zero, or the contrary, are the end of a copy that did not
    /// arrive; so is any difference in the last record, which can be written in part.
    fn compare(&mut self, last: bool, points: impl Iterator<Item = u64>, tic: f64) {
        let sum = points.fold(0, u64::saturating_add) as f64;
        self.unlike += usize::from(sum != tic && (last || sum == 0.0 || tic == 0.0));
    }

    /// Drops the profile scans of a confirmed axis from the index and counts them among the records not read; their TIC stays in the trace of the run.
    pub fn leave_profiles(&mut self) -> usize {
        let Some(axis) = self.axis.take() else {
            return 0;
        };
        let raw = &self.raw;
        let stays: Vec<bool> = (self.pos.iter())
            .map(|&(a, n, _)| !raw.get(a..a + n).is_some_and(|r| axis.covers(r)))
            .collect();
        let (mut i, mut j) = (stays.iter(), stays.iter());
        self.indice.retain(|_| i.next() != Some(&false));
        self.pos.retain(|_| j.next() != Some(&false));
        let n = stays.len() - self.indice.len();
        self.unreadable += n;
        self.profiles += n;
        self.left = n > 0;
        n
    }
}

fn absent(n: &str) -> Error {
    Error::new("err.file.shimadzu").with("detail", format!("stream {n} is missing"))
}

/// The TIC of record `i`, without the mark of the instrument.
fn tic_at(b: &[u8], i: usize) -> f64 {
    b.get(8 * i..8 * i + 8)
        .and_then(|s| s.try_into().ok())
        .map_or(0.0, |s| (u64::from_le_bytes(s) & rec::TIC_COUNTS) as f64)
}

fn moment(rt: &[u8], i: usize) -> f64 {
    rt.get(4 * i..4 * i + 4)
        .and_then(|s| s.try_into().ok())
        .map_or(0.0, |s| f64::from(u32::from_le_bytes(s)) / 60_000.0)
}

/// The records of the run and how many of the first ones have their time, TIC and (for `TLM Raw Data`, whose records do not say where they start) place in the file.
/// The tables are written in blocks between the blocks of the records, so a copy cut short holds the first part of each.
fn held(ole: &Ole, fam: Fam, streams: [&[u8]; 3], cut: bool) -> Result<(usize, usize)> {
    let [idx, rt, tic] = streams;
    if !cut {
        return Ok((rt.len() / 4, rt.len() / 4));
    }
    let declared = |n: &str| ole.size_of(&format!("{}/{n}", fam.storage()));
    let mut held = rt.len() / 4;
    if declared("TIC Data") != Some(0) {
        held = held.min(tic.len() / 8);
    }
    if fam == Fam::Tlm {
        held = held.min(idx.len() / 24);
    }
    let all = declared("Retention Time").map_or(0, |n| n as usize / 4);
    if held == 0 && all > 0 {
        return Err(absent("Retention Time"));
    }
    Ok((all, held))
}

/// Where the first `n` records of `.qgd` and `Mass Raw Data` start, and where the last of them ends. `declared`: the records of the run.
fn places(
    idx: &[u8],
    raw: &[u8],
    fam: Fam,
    lost: bool,
    (declared, n): (usize, usize),
) -> Result<Vec<u64>> {
    if lost {
        // a copy cut short lost its index or a part of it: the records say where they start (`rec::rebuild`), the ones past the cut are counted
        let mut o = rec::rebuild(raw, fam == Fam::Gc, n);
        o.resize(n + 1, raw.len() as u64);
        return Ok(o);
    }
    rec::offset(idx, declared).ok_or_else(|| {
        Error::new("err.file.shimadzu").with("detail", "Spectrum Index does not fit the records")
    })
}

/// Reads the streams of `fam` and builds the index and the chromatograms; `cut`: the file is a copy cut short, and the records past its end are counted as unreadable.
pub(super) fn load(ole: &Ole, fam: Fam, cut: bool, limits: &Limits) -> Result<Data> {
    let g = fam.storage();
    let get = |n: &str| ole.read(&format!("{g}/{n}")).ok_or_else(|| absent(n));
    let (raw, idx, rt, tic) = (
        get("MS Raw Data")?,
        get("Spectrum Index")?,
        get("Retention Time")?,
        get("TIC Data")?,
    );
    let (records, n) = held(ole, fam, [&idx, &rt, &tic], cut)?;
    limits.ok_entries(records as u64)?;
    let mut d = Data {
        records,
        unreadable: records - n,
        ..Data::default()
    };
    let mut srm = Traces::default();
    let prints = if fam == Fam::Tlm {
        tlm(&mut d, (&raw, &idx, &rt, &tic), n, &mut srm, limits)?
    } else {
        let lost = cut && ole.is_gone(&format!("{g}/Spectrum Index"));
        let offs = places(&idx, &raw, fam, lost, (records, n))?;
        if fam == Fam::Lc {
            let status = ole.read(&format!("{g}/Status")).unwrap_or_default();
            d.axis = profile::axis(&status, |i| record(&raw, &offs, i), n);
        }
        scans(&mut d, (fam, &raw, &offs, &rt, &tic), n, &mut srm, limits)?
    };
    if ole.is_gone(&format!("{g}/TIC Data")) {
        // the copy lost the TIC, not the points: it is told as a lost stream
        d.unlike = 0;
    }
    if !tic.is_empty() {
        d.cromat.push(Chromatogram {
            index: 0,
            id: "TIC".into(),
            kind: ChromKind::Tic,
            q1: None,
            q3: None,
            unit: UNITS.into(),
            time: (0..n).map(|i| moment(&rt, i)).collect(),
            intensity: (0..n).map(|i| tic_at(&tic, i)).collect(),
        });
    }
    if fam == Fam::Tlm && !srm.series.is_empty() {
        // a run whose method cannot be read keeps its channels, told by their masses alone
        if let Some(m) = shimadzu_transitions(ole) {
            srm.name(&m);
        }
    }
    let da = d.cromat.len();
    d.cromat.extend(srm.chromatograms(da));
    d.transitions = srm.series.iter().map(|s| (s.q1, s.q3, s.pol)).collect();
    mark_sim(&mut d, &prints);
    d.raw = raw;
    Ok(d)
}

/// The records of `TLM Raw Data`: the points of the MRM ones into `srm`, the scans into `d` (index and place); returns the m/z range of each scan, with no hash (none is SIM).
fn tlm(
    d: &mut Data,
    (raw, idx, rt, tic): (&[u8], &[u8], &[u8], &[u8]),
    n: usize,
    srm: &mut Traces,
    limits: &Limits,
) -> Result<Vec<(u64, (f64, f64))>> {
    let mut ranges = Vec::new();
    let offs = mrm::offset_tlm(idx, n, limits)?;
    let shared = mrm::shared(raw, &offs);
    for (i, off) in offs.into_iter().enumerate() {
        let r = if shared.get(i) == Some(&true) {
            None
        } else {
            mrm::record(raw, off)
        };
        let Some(r) = r else {
            d.unreadable += 1;
            continue;
        };
        if let Some(p) = Product::of(&r) {
            limits.ok_entries(d.indice.len() as u64 + 1)?;
            d.indice
                .push(product_entry(&p, i, moment(rt, i), tic_at(tic, i)));
            let len = mrm::end(raw, off).unwrap_or(off) - off;
            d.pos.push((off, len, Shape::default()));
            d.products.push(p);
            ranges.push((0, p.window()));
            continue;
        }
        let Some(pts) = mrm::points(&r) else {
            d.unreadable += 1;
            continue;
        };
        if !tic.is_empty() {
            d.compare(i + 1 == n, pts.iter().map(|p| p.2), tic_at(tic, i));
        }
        let (event, pol) = (mrm::event_tlm(&r), mrm::polarity_tlm(&r));
        for (place, (q1, q3, y)) in pts.into_iter().enumerate() {
            let c = Channel {
                event,
                place,
                q1,
                q3,
                pol,
            };
            srm.add(c, 100.0, moment(rt, i), y as f64, limits)?;
        }
    }
    Ok(ranges)
}

/// The index entry of the scan of record `i`.
fn product_entry(p: &Product, i: usize, rt: f64, tic: f64) -> ScanEntry {
    ScanEntry {
        id: format!("scan={}", i + 1),
        rt,
        livello: p.level(),
        polarita: p.polarity,
        tic,
        base_peak: None,
        filtro: p.filter(),
        precursore: p.precursor(),
        position: None,
    }
}

/// Record `i` of a raw stream whose records start at `offs`.
fn record<'a>(raw: &'a [u8], offs: &[u64], i: usize) -> Option<&'a [u8]> {
    let a = usize::try_from(*offs.get(i)?).ok()?;
    raw.get(a..offs.get(i + 1).map_or(raw.len(), |&o| o as usize))
}

/// The scan records of `.qgd` and `Mass Raw Data` into `d.pos`/`d.indice` (MRM records of a `.qgd` into `srm`); returns the hash of the m/z list and the m/z range of each scan.
fn scans(
    d: &mut Data,
    (fam, raw, offs, rt, tic): (Fam, &[u8], &[u64], &[u8], &[u8]),
    n: usize,
    srm: &mut Traces,
    limits: &Limits,
) -> Result<Vec<(u64, (f64, f64))>> {
    let mut prints = Vec::new();
    for i in 0..n {
        let r = record(raw, offs, i);
        let axis = d.axis.filter(|a| r.is_some_and(|r| a.covers(r)));
        let f = r.and_then(|r| match &axis {
            Some(a) => rec::lc_profile(r, a.inside()),
            None if fam == Fam::Gc => rec::gc_shape(r, rec::gc_place(r)),
            None => rec::lc_shape(r),
        });
        let (Some(r), Some(f)) = (r, f) else {
            d.unreadable += 1;
            d.profiles += usize::from(fam == Fam::Lc && r.is_some_and(rec::is_profile));
            continue;
        };
        if axis.is_none() && !tic.is_empty() {
            let y = (0..f.npk).map(|j| rec::point(r, &f, j).2);
            d.compare(i + 1 == n, y, tic_at(tic, i));
        }
        let t = moment(rt, i);
        if f.mrm {
            for j in 0..f.npk {
                let (q1, q3, y) = rec::point(r, &f, j);
                // a `.qgd` record does not say its event
                let c = Channel {
                    event: 0,
                    place: 0,
                    q1: q1.into(),
                    q3: q3.unwrap_or(0).into(),
                    pol: 0,
                };
                srm.add(c, 20.0, t, y as f64, limits)?;
            }
            continue;
        }
        // an unused channel of a SIM record is a point at m/z 0
        let mz = (0..f.npk)
            .map(|j| f64::from(rec::point(r, &f, j).0) / 20.0)
            .filter(|&v| v > 0.0);
        let (mn, mx) = match &axis {
            Some(a) => (a.low, a.high),
            None => mz.fold((f64::MAX, 0.0f64), |(a, b), v| (a.min(v), b.max(v))),
        };
        let filter = if fam == Fam::Gc {
            format!("EI {}", if rec::gc_is_sim(r) { "SIM" } else { "scan" })
        } else {
            format!("Q1 event {} scan", usize::from(f.ev) + 1)
        };
        limits.ok_entries(d.indice.len() as u64 + 1)?;
        d.indice.push(ScanEntry {
            id: format!("scan={}", i + 1),
            rt: t,
            livello: 1,
            polarita: if fam == Fam::Lc {
                rec::lc_polarity(r)
            } else {
                0
            },
            tic: tic_at(tic, i),
            base_peak: None,
            filtro: filter,
            precursore: None,
            position: None,
        });
        d.pos.push((offs[i] as usize, r.len(), f));
        // a `.qgd` record says itself that it is SIM
        let h = if fam == Fam::Lc && axis.is_none() && f.npk <= SIM_POINTS {
            rec::fingerprint(r, &f)
        } else {
            0
        };
        prints.push((h, (mn, mx)));
    }
    Ok(prints)
}

/// A scan of `Mass Raw Data` whose m/z list (at most 64 values) repeats is SIM: its filter says so, and the events are tallied with the m/z range seen.
fn mark_sim(d: &mut Data, prints: &[(u64, (f64, f64))]) {
    let mut n: HashMap<u64, u32> = HashMap::new();
    for (h, _) in prints.iter().filter(|(h, _)| *h != 0) {
        *n.entry(*h).or_default() += 1;
    }
    for (v, (h, (mn, mx))) in d.indice.iter_mut().zip(prints) {
        if *h != 0 && n.get(h).is_some_and(|&c| c >= REPEATED_SIM) {
            v.filtro = v.filtro.replace(" scan", " SIM");
        }
        match d.events.iter_mut().find(|e| e.filter == v.filtro) {
            Some(e) => {
                e.n += 1;
                e.mz = (e.mz.0.min(*mn), e.mz.1.max(*mx));
            }
            None => d.events.push(Event {
                filter: v.filtro.clone(),
                n: 1,
                mz: (*mn, *mx),
            }),
        }
    }
}
