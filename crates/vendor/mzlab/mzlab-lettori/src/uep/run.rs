//! The scans of one injection: a row for each scan in the first stream of a function, and its packed points in the second, one scan after the other.

use super::channels::{Channels, Function, Rows, Time, Trace};
use super::curve::Curve;
use super::lock::{self, Lock, Origin};
use super::package::{find, read_part, Package, Part};
use super::{broken, lzrw3};
use mzlab_core::error::Result;
use mzlab_core::readers::{Limits, Member, ScanEntry};
use mzlab_core::sortc::slice_by;

/// The most points of a scan: more than the steps of the detector.
const POINTS: u64 = 1 << 24;

/// A scan before its points are read.
#[derive(Debug, Clone)]
pub(super) struct Scan {
    /// Its place in `Channels::functions`, and its row there.
    pub(super) function: usize,
    pub(super) row: usize,
    /// Positions and intensities, packed.
    blocks: [Part; 2],
}

pub(super) struct Run {
    pub(super) channels: Channels,
    pub(super) index: Vec<ScanEntry>,
    pub(super) scans: Vec<Scan>,
    /// The rows of each function as the file has them.
    rows: Vec<Vec<u8>>,
    curves: Vec<Option<Curve>>,
    pub(super) lock: Option<Lock>,
    /// The user left the correction out: the m/z are the measured ones.
    pub(super) uncorrected: bool,
    /// Scans that have a row and whose points are not in the file.
    pub(super) lost: usize,
}

/// The whole rows of a stream; none when it is not in the file.
fn rows_of(p: &mut Package, rows: &Rows, limits: &Limits) -> Result<Vec<u8>> {
    let Some(&part) = p.streams.get(&rows.stream) else {
        return Ok(Vec::new());
    };
    limits.ok_entries(part.size / rows.width as u64)?;
    let mut b = read_part(&mut p.file, part, limits)?;
    b.truncate(b.len() / rows.width * rows.width);
    Ok(b)
}

/// How many scans the injection has, from the size of its streams.
pub(super) fn scans_of(p: &Package, c: &Channels) -> usize {
    let one = |f: &Function| {
        let part = p.streams.get(&f.rows.stream);
        let here = f.blocks.iter().all(|b| p.streams.contains_key(&b.stream));
        part.filter(|_| here && f.curve().is_some())
            .map_or(0, |s| (s.size / f.rows.width as u64) as usize)
    };
    c.functions.iter().map(one).sum()
}

impl Function {
    fn curve(&self) -> Option<Curve> {
        Curve::new(&self.masses, &self.positions, &self.errors)
    }

    pub(super) fn is_lock(&self) -> bool {
        !self.references.is_empty()
    }

    /// The high-energy function of an MSe run: every ion is fragmented, none is selected.
    pub(super) fn is_high(&self) -> bool {
        self.energy == "HIGH"
    }

    /// As the reader of the MassLynx folders names them: `scanname.rs` and `functions.rs` read these words.
    fn filter(&self, selected: bool) -> String {
        let n = self.number;
        if self.is_lock() {
            format!("function {n} lock mass")
        } else if selected {
            format!("function {n} MS/MS")
        } else if self.energy.is_empty() {
            format!("function {n} MS")
        } else {
            format!("function {n} MSe")
        }
    }
}

impl Run {
    pub(super) fn read(p: &mut Package, channels: Channels, limits: &Limits) -> Result<Run> {
        let mut run = Run {
            index: Vec::new(),
            scans: Vec::new(),
            rows: Vec::new(),
            curves: Vec::new(),
            lock: None,
            uncorrected: false,
            lost: 0,
            channels,
        };
        let mut all: Vec<(ScanEntry, Scan)> = Vec::new();
        for i in 0..run.channels.functions.len() {
            let f = &run.channels.functions[i];
            let curve = f.curve();
            let rows = rows_of(p, &f.rows, limits)?;
            if curve.is_some() {
                run.lost += entries(f, i, &rows, p, &mut all);
            } else {
                let kind = "no mass calibration".to_string();
                run.channels.unread.push((f.name.clone(), kind));
            }
            run.rows.push(rows);
            run.curves.push(curve);
        }
        slice_by(&mut all, |a, b| {
            let by = a.0.rt.total_cmp(&b.0.rt);
            by.then((a.1.function, a.1.row).cmp(&(b.1.function, b.1.row)))
        });
        (run.index, run.scans) = all.into_iter().unzip();
        run.lock = match run.table(p, limits)? {
            Some(l) => Some(l),
            None => run.measured(&mut p.file, limits)?,
        };
        Ok(run)
    }

    pub(super) fn value(&self, s: &Scan, name: &str) -> Option<f64> {
        let f = &self.channels.functions[s.function];
        let at = s.row * f.rows.width;
        let row = self.rows[s.function].get(at..at + f.rows.width)?;
        Some(f.rows.column(name)?.of(row)).filter(|v| v.is_finite())
    }

    /// The collision energy at the start and at the end of a scan, eV; the two differ in a ramp.
    pub(super) fn energy(&self, s: &Scan) -> Option<(f64, f64)> {
        let start = self
            .value(s, "collisionEnergyVector")
            .filter(|v| *v > 0.0)?;
        let end = self.value(s, "collisionEnergyRampEndVector");
        Some((start, end.filter(|v| *v > 0.0).unwrap_or(start)))
    }

    /// The collision energy of function `i`, from its first scan.
    pub(super) fn energies(&self, i: usize) -> Option<(f64, f64)> {
        self.energy(self.scans.iter().find(|s| s.function == i)?)
    }

    /// The table UNIFI keeps.
    fn table(&self, p: &mut Package, limits: &Limits) -> Result<Option<Lock>> {
        let Some(t) = &self.channels.locks else {
            return Ok(None);
        };
        let names = ["rtVector", "referenceMassVector", "massVector"];
        let [Some(rt), Some(reference), Some(found)] = names.map(|n| t.column(n)) else {
            return Ok(None);
        };
        let b = rows_of(p, t, limits)?;
        let rows = b
            .chunks_exact(t.width)
            .map(|r| (rt.of(r), reference.of(r), found.of(r)));
        Ok(Lock::new(rows, Origin::Table))
    }

    /// The reference measured in its own scans.
    fn measured(&self, file: &mut Member, limits: &Limits) -> Result<Option<Lock>> {
        let mut rows = Vec::new();
        for (i, f) in self.channels.functions.iter().enumerate() {
            let Some(curve) = &self.curves[i] else {
                continue;
            };
            for &reference in &f.references {
                let mut scans = Vec::new();
                for (s, e) in self.scans.iter().zip(&self.index) {
                    if s.function != i {
                        continue;
                    }
                    // a damaged scan is no measure; it is counted when it is read
                    let Ok(mut points) = self.points(file, s, limits) else {
                        continue;
                    };
                    points.retain(|p| (curve.mz(p.0 as f64) - reference).abs() <= lock::WINDOW);
                    scans.push((e.rt, points));
                }
                let found = lock::centres(&scans).into_iter();
                rows.extend(found.map(|(rt, at)| (rt, reference, curve.mz(at))));
            }
        }
        Ok(Lock::new(rows.into_iter(), Origin::Scans))
    }

    /// The points of a scan: position on the detector and counts.
    pub(super) fn points(
        &self,
        file: &mut Member,
        s: &Scan,
        limits: &Limits,
    ) -> Result<Vec<(i64, i64)>> {
        let n = self.value(s, "scanSizeVector").unwrap_or(0.0);
        if !(0.0..=POINTS as f64).contains(&n) {
            return Err(broken("the number of points of a scan"));
        }
        let n = n as usize;
        let repairs = |name| self.value(s, name).unwrap_or(0.0).clamp(0.0, n as f64) as usize;
        let [at, counts] = [
            (s.blocks[0], repairs("indexRepairVector"), false),
            (s.blocks[1], repairs("intensityRepairVector"), true),
        ]
        .map(|(part, repairs, signed)| {
            let b = read_part(file, part, limits)?;
            sums(&b, n, repairs, signed).ok_or_else(|| broken("the points of a scan"))
        });
        let (at, counts) = (at?, counts?);
        if at.windows(2).any(|w| w[0] >= w[1]) {
            return Err(broken("the points of a scan are not in order"));
        }
        Ok(at.into_iter().zip(counts).collect())
    }

    /// The m/z of a position in scan `k`: corrected by the lock mass, except in the scans of the lock mass, which show what was measured.
    pub(super) fn mz(&self, k: usize) -> impl Fn(i64) -> f64 + '_ {
        let curve = self.curves[self.scans[k].function].as_ref();
        let ratio = self.ratio(k).unwrap_or(1.0);
        move |at| curve.map_or(0.0, |c| c.mz(at as f64)) * ratio
    }

    /// The lock mass correction of scan `k`, when it has one and it is applied.
    pub(super) fn ratio(&self, k: usize) -> Option<f64> {
        let lock = self.lock.as_ref().filter(|_| !self.uncorrected)?;
        let f = &self.channels.functions[self.scans[k].function];
        (!f.is_lock()).then(|| lock.ratios.at(self.index[k].rt))
    }

    /// Whether scan `k` has a correction that was left out.
    pub(super) fn left_out(&self, k: usize) -> bool {
        let f = &self.channels.functions[self.scans[k].function];
        self.uncorrected && self.lock.is_some() && !f.is_lock()
    }

    pub(super) fn trace(
        &self,
        p: &mut Package,
        t: &Trace,
        limits: &Limits,
    ) -> Result<(Vec<f64>, Vec<f64>)> {
        let b = rows_of(p, &t.rows, limits)?;
        let rows = || b.chunks_exact(t.rows.width);
        let time = match t.time {
            Time::Stored(c) => rows().map(|r| c.of(r)).collect(),
            Time::Steps(start, step) => {
                (0..rows().len()).map(|i| start + i as f64 * step).collect()
            }
        };
        Ok((time, rows().map(|r| t.value.of(r)).collect()))
    }
}

/// The rows of function `f`, the `i`-th, as scans; how many have no points in the file.
fn entries(
    f: &Function,
    i: usize,
    rows: &[u8],
    p: &Package,
    out: &mut Vec<(ScanEntry, Scan)>,
) -> usize {
    let of = |name: &str, r: &[u8]| {
        let v = f.rows.column(name).map(|c| c.of(r));
        v.filter(|v| v.is_finite())
    };
    let places = [0, 1, 2].map(|b| p.streams.get(&f.blocks[b].stream).copied());
    // how much of each stream the scans before have taken; blocks of the same stream follow each other
    let mut taken = [0u64; 3];
    let place = |b: usize| {
        (0..b)
            .find(|&a| f.blocks[a].stream == f.blocks[b].stream)
            .unwrap_or(b)
    };
    let mut lost = 0;
    for (row, r) in rows.chunks_exact(f.rows.width).enumerate() {
        let mut blocks = [Part::default(); 3];
        let mut whole = true;
        for b in 0..3 {
            let size = f.blocks[b].size.of(r).max(0.0) as u64;
            let at = &mut taken[place(b)];
            let from = *at;
            *at = at.saturating_add(size);
            match places[b].filter(|s| *at <= s.size) {
                Some(s) => {
                    let start = s.start.saturating_add(from);
                    blocks[b] = Part { start, size };
                }
                None => whole = false,
            }
        }
        if !whole {
            lost += 1;
            continue;
        }
        let selected = of("setMassVector", r).filter(|m| *m > 0.0 && !f.is_lock());
        let entry = ScanEntry {
            id: format!("function={} process=0 scan={}", f.number, row + 1),
            rt: of("rtVector", r).unwrap_or(0.0),
            livello: 1 + u8::from(!f.is_lock() && (f.is_high() || selected.is_some())),
            polarita: f.polarity,
            tic: of("ticVector", r).unwrap_or(0.0),
            base_peak: of("bpIntensityVector", r),
            filtro: f.filter(selected.is_some()),
            precursore: selected,
            position: None,
        };
        let [positions, counts, _] = blocks;
        let scan = Scan {
            function: i,
            row,
            blocks: [positions, counts],
        };
        out.push((entry, scan));
    }
    lost
}

/// The `n` numbers of a block: each is the difference from the one before, in 16 bits. The differences that do not fit follow the packed ones, as pairs of
/// place and value.
fn sums(b: &[u8], n: usize, repairs: usize, signed: bool) -> Option<Vec<i64>> {
    let (packed, end) = lzrw3::unpack(b, n.checked_mul(2)?)?;
    let more = b.get(end..)?;
    if more.len() != repairs * 8 {
        return None;
    }
    let mut v: Vec<i64> = packed
        .chunks_exact(2)
        .map(|c| match [c[0], c[1]] {
            c if signed => i64::from(i16::from_le_bytes(c)),
            c => i64::from(u16::from_le_bytes(c)),
        })
        .collect();
    let int = |c: &[u8]| i64::from(i32::from_le_bytes([c[0], c[1], c[2], c[3]]));
    for pair in more.chunks_exact(8) {
        *v.get_mut(usize::try_from(int(pair)).ok()?)? = int(&pair[4..]);
    }
    let mut sum = 0i64;
    for x in &mut v {
        sum = sum.checked_add(*x)?;
        *x = sum;
    }
    Some(v)
}

/// The name of the instrument, from the settings of the injection: the driver is `ID|program|instrument`.
pub(super) fn instrument(p: &mut Package, records: &[Part], limits: &Limits) -> Option<String> {
    const DRIVER: &[u8] = b"driver=&quot;";
    const END: &[u8] = b"&quot;";
    for r in records {
        let Ok(b) = read_part(&mut p.file, *r, limits) else {
            continue;
        };
        let mut at = 0;
        while let Some(i) = find(&b, at, DRIVER) {
            let from = i + DRIVER.len();
            let to = find(&b, from, END)?;
            at = to;
            let driver = String::from_utf8_lossy(&b[from..to]);
            let name = driver.rsplit('|').next().unwrap_or_default().trim();
            if driver.contains('|')
                && ["tof", "tq", "da"]
                    .iter()
                    .any(|w| name.to_ascii_lowercase().contains(w))
            {
                return Some(name.to_string());
            }
        }
    }
    None
}
