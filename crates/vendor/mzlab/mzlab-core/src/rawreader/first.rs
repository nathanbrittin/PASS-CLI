//! The first window on a Thermo `.raw` from one reading of its head: the provisional TIC (`early_tic`) and one scan as `early_scan::bytes` gives it,
//! with the container opened from the head already read (`RawFileReader::from_head`) and the trailer of that one scan read, no other. The reader
//! behind the index reads the trailer of every scan first: on the site that is most of a second per 40,000 scans before the first spectrum.
//! Anything this path cannot say exactly as the reader would (a damaged or non-finite scan, levels from the transition table) gives `None`, and the
//! caller goes on with the reader as before.

use opentfraw::RawFileReader;

use crate::early_scan;
use crate::readers::FileSet;

use super::stream::Stream;
use super::MAGIC;

/// What [`first`] read: the provisional TIC (`rt`, `tic`) and the bytes of `early_scan/1` of the scan asked, or `None` when only the TIC could be said.
pub struct First {
    pub rt: Vec<f64>,
    pub tic: Vec<f64>,
    pub scan: Option<Vec<u8>>,
}

/// Which scan [`first`] reads: number `k` of the index, the one of the provisional TIC nearest to a time (minutes), or the one at the apex of the
/// TIC (its first highest point, the scan the page shows first).
#[derive(Clone, Copy)]
pub enum Which {
    K(usize),
    Rt(f64),
    Apex,
}

/// The TIC and one scan of the `.raw` of `fs` (sample 0 of a dataset whose reader opens without centroiding); `None` when `fs` holds no `.raw` or its
/// head cannot say the TIC. `on_tic` hears the TIC as soon as it is read, before the scan (the page draws it meanwhile). The member is read and
/// given back to `fs`.
pub fn first(
    fs: &mut FileSet,
    which: Which,
    on_tic: &mut dyn FnMut(&[f64], &[f64]),
) -> Option<First> {
    let i = fs.find(".raw")?;
    if fs.testa(i, MAGIC.len()) != MAGIC {
        return None;
    }
    let m = fs.members.get_mut(i)?;
    let mut src = Stream::new(
        std::mem::replace(&mut m.data, Box::new(Vec::<u8>::new())),
        m.dim,
    );
    let got = read(&mut src, which, on_tic);
    m.data = src.inner;
    got
}

fn read(src: &mut Stream, which: Which, on_tic: &mut dyn FnMut(&[f64], &[f64])) -> Option<First> {
    let head = RawFileReader::scan_head(&mut *src).ok()?;
    let (rt, tic) = super::early::from_head(&head)?;
    on_tic(&rt, &tic);
    let (rows, finite) = rows(&head);
    let scan = pick(which, &rt, &tic, &rows)
        .filter(|_| finite)
        .and_then(|k| {
            let raw = opened(head, src, rows.len())?;
            scan(&raw, src, rows.len(), k)
        });
    Some(First { rt, tic, scan })
}

/// The rows of the index as far as the head says them (time and level: `from_head` has checked that the levels are the index's), and whether every
/// time and TIC is a number: one that is not makes the reader refuse the index (`readers_finite`), so that file goes the reader's way.
fn rows(head: &opentfraw::ScanHead) -> (Vec<(f64, u8)>, bool) {
    let rows = head
        .scans()
        .iter()
        .enumerate()
        .map(|(k, e)| {
            let l = head.level(k, false);
            (
                e.start_time,
                l.map_or(0, |l| u8::try_from(l).unwrap_or(u8::MAX)),
            )
        })
        .collect();
    let finite = head
        .scans()
        .iter()
        .all(|e| e.start_time.is_finite() && e.total_current.is_finite());
    (rows, finite)
}

/// The number of the scan `which` names.
fn pick(which: Which, rt: &[f64], tic: &[f64], rows: &[(f64, u8)]) -> Option<usize> {
    match which {
        Which::K(k) => Some(k),
        Which::Rt(t) => early_scan::nearest_rows(rows, t),
        Which::Apex => apex(rt, tic).and_then(|t| early_scan::nearest_rows(rows, t)),
    }
}

/// Rows looked at for the first MS2 of a survey: several cycles of any method.
const CHILD_ROWS: usize = 256;

/// A `.raw` kept open after its head is read: the container opened once from that head, so each scan asked later reads its own trailer and points
/// and nothing else (the clicks on the provisional TIC of the site while the index is built). Each answer is the one [`first`] gives for the same
/// [`Which`], byte for byte.
pub struct Warm {
    src: Stream,
    raw: RawFileReader,
    rows: Vec<(f64, u8)>,
    rt: Vec<f64>,
    tic: Vec<f64>,
}

impl Warm {
    /// Opens the `.raw` of `fs` (it keeps that member); `None` when [`first`] would give no scan of it (no `.raw`, a head that cannot say the TIC,
    /// a time or TIC that is not a number, a container that does not open from the head). `on_tic` hears the TIC of [`first`] as soon as it is read.
    pub fn open(mut fs: FileSet, on_tic: &mut dyn FnMut(&[f64], &[f64])) -> Option<Warm> {
        let i = fs.find(".raw")?;
        if fs.testa(i, MAGIC.len()) != MAGIC {
            return None;
        }
        let m = fs.members.swap_remove(i);
        let mut src = Stream::new(m.data, m.dim);
        let head = RawFileReader::scan_head(&mut src).ok()?;
        let (rt, tic) = super::early::from_head(&head)?;
        on_tic(&rt, &tic);
        let (rows, finite) = rows(&head);
        let raw = opened(head, &mut src, rows.len()).filter(|_| finite)?;
        Some(Warm {
            src,
            raw,
            rows,
            rt,
            tic,
        })
    }

    /// The bytes of `early_scan/1` of the scan `which` names; `None` when that scan is left to the reader (past the index, damaged).
    pub fn scan(&mut self, which: Which) -> Option<Vec<u8>> {
        let k = pick(which, &self.rt, &self.tic, &self.rows)?;
        scan(&self.raw, &mut self.src, self.rows.len(), k)
    }

    /// The first MS2 started by this survey: the next row, or, on an instrument that records the next surveys while it still fragments, the first
    /// later row whose trailer names this one as its master. Only trailers are read on the way, and one packet.
    pub fn child(&mut self, parent: usize) -> Option<Vec<u8>> {
        if self.rows.get(parent)?.1 != 1 {
            return None;
        }
        for k in parent + 1..self.rows.len().min(parent + 1 + CHILD_ROWS) {
            if self.rows[k].1 != 2 {
                continue;
            }
            match self.master(parent, k)? {
                (p, source) if p == parent => return self.child_with(parent, k, source),
                (p, _) if p > parent => return None,
                _ => {}
            }
        }
        None
    }

    /// The survey that started row `k`, and how the file says it: `master` when the trailer names it, `dependent` when no trailer names one (then it is
    /// the survey before, `after` or later: `None` otherwise). As rawreader::extra::scan_extra: "Master Index" is not a scan number.
    fn master(&mut self, after: usize, k: usize) -> Option<(usize, &'static str)> {
        let first = self.raw.run_header.sample_info.first_scan_number;
        let number = first.checked_add(u32::try_from(k).ok()?)?;
        let named = self
            .raw
            .scan_params_known(&mut self.src, number)
            .and_then(|t| t.0.get_i32("Master Scan Number:"));
        match named {
            None | Some(0) => (after..k)
                .rev()
                .find(|&p| self.rows[p].1 == 1)
                .map(|p| (p, "dependent")),
            Some(n) => Some((
                u32::try_from(n).ok()?.checked_sub(first)? as usize,
                "master",
            )),
        }
    }

    /// One requested product of this survey: its level and its master are checked before it is decoded, never a retention time.
    pub fn child_at(&mut self, parent: usize, k: usize) -> Option<Vec<u8>> {
        if self.rows.get(parent)?.1 != 1 || k <= parent || self.rows.get(k)?.1 != 2 {
            return None;
        }
        let (p, source) = self.master(parent, k)?;
        (p == parent)
            .then(|| self.child_with(parent, k, source))
            .flatten()
    }

    fn child_with(&mut self, parent: usize, k: usize, source: &'static str) -> Option<Vec<u8>> {
        let raw = &self.raw;
        if raw.flat_peaks || crate::raw::events_refused(raw) {
            return None;
        }
        let pol = raw.scan_event(parent)?.preamble.polarity()?;
        let event = raw.scan_event(k)?;
        if !event.preamble.is_dependent() || event.preamble.polarity()? != pol {
            return None;
        }
        let (s, (m, params)) = decoded(raw, &mut self.src, k)?;
        let p = m.precursor.as_ref()?;
        if (params.is_none() && raw.scan_parameters.width() != 0)
            || m.is_dia
            || m.is_wideband
            || m.event_by_class
            || m.ms_level != Some(2)
            || p.reactions.len() > 1
            || p.reactions.iter().any(|r| r.multiple)
            || !p.sps_mz.is_empty()
            || s.mz.is_empty()
        {
            return None;
        }
        let row = super::entry(raw, &m);
        let prec = row.precursore.filter(|x| x.is_finite() && *x > 0.0)?;
        let isolation = match (p.target_mz, p.isolation_width) {
            (Some(t), Some(w)) if t.is_finite() && w.is_finite() && w > 0.0 && t > w / 2.0 => {
                Some((t - w / 2.0, t + w / 2.0))
            }
            (None, _) | (_, None) => None,
            _ => return None,
        };
        let product = early_scan::Product {
            parent,
            source,
            prec,
            isolation,
        };
        Some(early_scan::packet(
            &row,
            k,
            self.rows.len(),
            &s,
            Some(product),
        ))
    }
}

/// The time of the first highest point of the TIC (`apex` of tic-provvisorio.js).
pub fn apex(rt: &[f64], tic: &[f64]) -> Option<f64> {
    let mut b = 0;
    for i in 1..tic.len() {
        // a total the file does not state (NaN) is never the apex
        if tic[i] > tic[b] || (tic[b].is_nan() && !tic[i].is_nan()) {
            b = i;
        }
    }
    rt.get(b).copied()
}

/// The container opened from the head already read, when it has the scans of the head.
fn opened(head: opentfraw::ScanHead, src: &mut Stream, n: usize) -> Option<RawFileReader> {
    let raw = RawFileReader::from_head(head, &mut *src).ok()?;
    (raw.num_scans as usize == n).then_some(raw)
}

/// Scan `k` as `early_scan::bytes` of the reader gives it: its row (`entry` of its metadata, the trailer of this scan alone) and its points.
fn scan(raw: &RawFileReader, src: &mut Stream, n: usize, k: usize) -> Option<Vec<u8>> {
    if k >= n {
        return None;
    }
    let (s, (meta, _)) = decoded(raw, src, k)?;
    Some(early_scan::bytes_of(&super::entry(raw, &meta), k, n, &s))
}

/// Read the trailer once. Its master number is needed for a dependent scan.
fn decoded(
    raw: &RawFileReader,
    src: &mut Stream,
    k: usize,
) -> Option<(crate::mzml::Spectrum, crate::raw::Kept)> {
    let idx = u32::try_from(k).ok()?;
    let (s, bad, kept) = crate::raw::scan_or_row_kept(raw, src, idx, false)?;
    let (meta, params) = kept?;
    let s = crate::mzidx_reader::cut(s).ok()?;
    let finite = meta.retention_time_min.is_finite()
        && meta.total_ion_current.is_finite()
        && s.mz.iter().all(|v| v.is_finite())
        && (0..s.mz.len()).all(|i| s.intensity_f64(i).is_finite());
    (!bad && finite).then_some((s, (meta, params)))
}
