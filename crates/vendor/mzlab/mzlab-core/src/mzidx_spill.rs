//! Scratch file of the `.mzidx` builder (`docs/agenti/mzidx.md`, «Spillover»): when the peaks of pass 1 do not fit in the budget they are not dropped
//! (the stream would be decoded again for every round) but written to a scratch file, split by m/z into `PARTS` partitions. A round of the builder then
//! reads only the partitions that hold its buckets, in the order the peaks were written (the order of the scans). One decoding of the stream in all.
//! The scratch file is where the caller says (a second file of OPFS in the browser, a temporary file on the desktop): it is not part of the index.

use std::io::{Read, Seek, SeekFrom, Write};

use crate::error::{Error, Result};
use crate::mzidx::{bucket, NB};

/// A scratch area with random access: written at offsets, read back at offsets. Files and `Cursor<Vec<u8>>` implement it; the browser gives callbacks.
pub trait Spill {
    fn put(&mut self, offset: u64, data: &[u8]) -> Result<()>;
    fn get(&mut self, offset: u64, buf: &mut [u8]) -> Result<()>;
    /// Who orders the rounds read from here on other instances (`mzidx/rounds.rs`); `None`: the builder does.
    fn rounds(&mut self) -> Option<&mut dyn crate::mzml::Corriere> {
        None
    }
}

fn io_error(e: std::io::Error) -> Error {
    Error::io("err.file.index", e)
}

impl<T: Read + Write + Seek> Spill for T {
    fn put(&mut self, offset: u64, data: &[u8]) -> Result<()> {
        self.seek(SeekFrom::Start(offset)).map_err(io_error)?;
        self.write_all(data).map_err(io_error)
    }
    fn get(&mut self, offset: u64, buf: &mut [u8]) -> Result<()> {
        self.seek(SeekFrom::Start(offset)).map_err(io_error)?;
        self.read_exact(buf).map_err(io_error)
    }
}

/// Half of a scratch file shared by two builders (`quale` 0 or 1): the slots of the two alternate, so each sees its own file and neither knows about the other.
pub struct Meta<'a, 'b> {
    pub sp: &'a std::cell::RefCell<&'b mut dyn Spill>,
    pub which: u64,
}

impl Meta<'_, '_> {
    fn at(&self, offset: u64) -> u64 {
        let c = CHUNK as u64;
        (offset / c * 2 + self.which) * c + offset % c
    }
}

impl Spill for Meta<'_, '_> {
    fn put(&mut self, offset: u64, data: &[u8]) -> Result<()> {
        self.sp.borrow_mut().put(self.at(offset), data)
    }
    fn get(&mut self, offset: u64, buf: &mut [u8]) -> Result<()> {
        self.sp.borrow_mut().get(self.at(offset), buf)
    }
}

/// Bytes of one slot of the scratch file.
pub(crate) const CHUNK: usize = 64 << 10;
/// One peak, little endian: m/z, intensity, number of the scan (u32). Two kinds, kept in separate partitions: 64-bit values (20 B) and the 32-bit
/// values of an MS1 section of high resolution (12 B, already rounded as the section writes them). A scan only has one kind, so the order of the
/// scans is kept within each kind.
const REC: [usize; 2] = [20, 12];
const PER_CHUNK: [usize; 2] = [CHUNK / REC[0], CHUNK / REC[1]];
/// Partitions of the m/z axis (8 MB of write buffers).
const PARTS: usize = 64;

/// The peaks of pass 1 after the budget ran out, split by m/z (the bounds follow the peaks seen up to then, so the partitions are about as big as each other).
pub(crate) struct Parts {
    /// The first bucket of every partition (`PARTS + 1` values, the last is `NB`).
    first: Vec<usize>,
    of_bucket: Vec<u8>,
    /// Index `kind * PARTS + partition`.
    bufs: Vec<Vec<u8>>,
    /// The slots of the scratch file that hold each partition, in writing order.
    slots: Vec<Vec<u32>>,
    records: Vec<u64>,
    next_slot: u32,
    /// Whether 64-bit peaks of MS1 scans were written: an MS1 section of 32 bits may take one into the bucket above its own (`read_parts`).
    ms1_larghe: bool,
}

/// The first bucket of every partition for the peaks counted so far.
fn confini(counts: &[u64]) -> Vec<usize> {
    let total: u64 = counts.iter().sum();
    let mut first = vec![0usize; PARTS + 1];
    let (mut run, mut i) = (0u64, 1usize);
    for (b, &c) in counts.iter().enumerate().take(NB) {
        run += c;
        while i < PARTS && run * PARTS as u64 >= total * i as u64 {
            first[i] = b + 1;
            i += 1;
        }
    }
    while i < PARTS {
        first[i] = NB;
        i += 1;
    }
    first[PARTS] = NB;
    first
}

impl Parts {
    /// `counts`: the peaks seen so far in every 1-unit bucket of m/z.
    pub(crate) fn new(counts: &[u64]) -> Parts {
        let first = confini(counts);
        let mut of_bucket = vec![0u8; NB];
        for (p, w) in first.windows(2).enumerate() {
            if let Some(cells) = of_bucket.get_mut(w[0]..w[1]) {
                cells.fill(p as u8);
            }
        }
        Parts {
            first,
            of_bucket,
            bufs: (0..2 * PARTS).map(|_| Vec::new()).collect(),
            slots: vec![Vec::new(); 2 * PARTS],
            records: vec![0; 2 * PARTS],
            next_slot: 0,
            ms1_larghe: false,
        }
    }

    /// `p`: `kind * PARTS + partition`.
    fn flush(&mut self, sp: &mut dyn Spill, p: usize) -> Result<()> {
        let buf = &mut self.bufs[p];
        if buf.is_empty() {
            return Ok(());
        }
        sp.put(u64::from(self.next_slot) * CHUNK as u64, buf)?;
        self.slots[p].push(self.next_slot);
        self.next_slot += 1;
        buf.clear();
        Ok(())
    }

    fn buffer(&mut self, kind: usize, p: usize) -> Result<&mut Vec<u8>> {
        let buf = &mut self.bufs[kind * PARTS + p];
        if buf.capacity() == 0 {
            buf.try_reserve_exact(CHUNK)
                .map_err(|_| Error::memory_budget())?;
        }
        Ok(buf)
    }
}

/// One record (`m/z`, intensity, scan, little-endian) made on the stack and appended in one copy: pass 1 appends one per spilled peak.
#[allow(clippy::indexing_slicing)] // `R == 2 * W + 4`, the two record widths of `REC`
fn record<const R: usize, const W: usize>(mz: [u8; W], it: [u8; W], pos: u32) -> [u8; R] {
    let mut r = [0; R];
    r[..W].copy_from_slice(&mz);
    r[W..2 * W].copy_from_slice(&it);
    r[2 * W..].copy_from_slice(&pos.to_le_bytes());
    r
}

fn f64_at(r: &[u8], at: usize) -> f64 {
    r.get(at..at + 8)
        .and_then(|b| b.try_into().ok())
        .map_or(0.0, f64::from_le_bytes)
}

fn f32_at(r: &[u8], at: usize) -> f32 {
    r.get(at..at + 4)
        .and_then(|b| b.try_into().ok())
        .map_or(0.0, f32::from_le_bytes)
}

fn u32_at(r: &[u8], at: usize) -> u32 {
    r.get(at..at + 4)
        .and_then(|b| b.try_into().ok())
        .map_or(0, u32::from_le_bytes)
}

impl Parts {
    /// The `n` peaks of scan `pos` (`peak(j)`: m/z and intensity) kept in 64 bits; `ms1`: of an MS1 scan.
    pub(crate) fn push(
        &mut self,
        sp: &mut dyn Spill,
        (n, pos, ms1): (usize, u32, bool),
        peak: &impl Fn(usize) -> (f64, f64),
    ) -> Result<()> {
        self.ms1_larghe |= ms1 && n > 0;
        let record = |j: usize| {
            let (mz, it) = peak(j);
            record::<20, 8>(mz.to_le_bytes(), it.to_le_bytes(), pos)
        };
        self.runs(sp, (0, n), &|j| peak(j).0, &record)
    }

    /// The same for the peaks of an MS1 section kept in 32 bits: the partition is the one of the rounded m/z.
    pub(crate) fn push32(
        &mut self,
        sp: &mut dyn Spill,
        (n, pos): (usize, u32),
        peak: &impl Fn(usize) -> (f32, f32),
    ) -> Result<()> {
        let record = |j: usize| {
            let (mz, it) = peak(j);
            record::<12, 4>(mz.to_le_bytes(), it.to_le_bytes(), pos)
        };
        self.runs(sp, (1, n), &|j| f64::from(peak(j).0), &record)
    }

    /// `n` peaks written in order, the ones of the same partition that follow each other at once: `mz` gives the m/z
    /// that says the partition of a peak, `record` its bytes.
    fn runs<const R: usize>(
        &mut self,
        sp: &mut dyn Spill,
        (kind, n): (usize, usize),
        mz: &impl Fn(usize) -> f64,
        record: &impl Fn(usize) -> [u8; R],
    ) -> Result<()> {
        let mut at = 0;
        while at < n {
            let p = usize::from(self.of_bucket[bucket(mz(at))]);
            let (lo, hi) = (self.first[p] as f64, self.first[p + 1] as f64);
            // an m/z out of the axis is in no range: it goes alone
            let end = (at + 1..n).find(|&j| !(mz(j) >= lo && mz(j) < hi));
            let buf = self.buffer(kind, p)?;
            // a run longer than the room of the buffer goes on in the next slot
            let (len, room) = (buf.len(), PER_CHUNK[kind] - buf.len() / R);
            let run = (end.unwrap_or(n) - at).min(room);
            buf.resize(len + run * R, 0);
            for (r, j) in buf[len..].chunks_exact_mut(R).zip(at..) {
                r.copy_from_slice(&record(j));
            }
            self.records[kind * PARTS + p] += run as u64;
            if run == room {
                self.flush(sp, kind * PARTS + p)?;
            }
            at += run;
        }
        Ok(())
    }

    /// The end of pass 1: the partial slots go to the scratch file.
    pub(crate) fn fine(&mut self, sp: &mut dyn Spill) -> Result<()> {
        for p in 0..2 * PARTS {
            self.flush(sp, p)?;
            self.bufs[p] = Vec::new();
        }
        Ok(())
    }
}

/// With a scratch file (`parti`): `hi` lowered to the last partition boundary in `lo + 1..=hi` (none: `hi`), so that every partition is read by one round when the rounds can hold one;
/// `used` lowered by the `cost` of the buckets left out. At the end of the axis `hi` stays.
pub(crate) fn align(
    parts: Option<&Parts>,
    lo: usize,
    hi: usize,
    used: usize,
    cost: &dyn Fn(usize) -> usize,
) -> (usize, usize) {
    let Some(first) = parts.map(|p| &p.first) else {
        return (hi, used);
    };
    match first
        .partition_point(|&f| f <= hi)
        .checked_sub(1)
        .and_then(|i| first.get(i).copied())
    {
        Some(b) if hi < NB && b > lo => (b, used - (b..hi).map(cost).sum::<usize>()),
        _ => (hi, used),
    }
}

/// Peaks of one scan that follow each other in a partition, as the scratch file holds them.
pub(crate) struct Run<'a> {
    kind: usize,
    records: &'a [u8],
    pub(crate) pos: u32,
}

impl Run<'_> {
    pub(crate) fn len(&self) -> usize {
        self.records.len() / REC[self.kind]
    }

    /// m/z and intensity of peak `j`.
    #[inline]
    pub(crate) fn peak(&self, j: usize) -> (f64, f64) {
        let r = &self.records[j * REC[self.kind]..];
        match self.kind {
            0 => (f64_at(r, 0), f64_at(r, 8)),
            _ => (f64::from(f32_at(r, 0)), f64::from(f32_at(r, 4))),
        }
    }
}

/// Calls `f` for every run of peaks of the partitions that may hold buckets `lo..hi`, partition by partition, each in the order it was
/// written; `f` keeps the peaks whose bucket it wants.
pub(crate) fn read_parts(
    parts: &Parts,
    sp: &mut dyn Spill,
    lo: usize,
    hi: usize,
    f: &mut dyn FnMut(&Run),
) -> Result<()> {
    each_slot(parts, sp, lo, hi, &mut |kind, bytes| {
        runs_of(kind, bytes, f);
        Ok(())
    })
}

/// The runs of peaks of the records of a slot.
pub(crate) fn runs_of(kind: usize, bytes: &[u8], f: &mut dyn FnMut(&Run)) {
    let mut rest = bytes;
    while !rest.is_empty() {
        let scan = |r: &[u8]| u32_at(r, REC[kind] - 4);
        let pos = scan(rest);
        let same = rest.chunks_exact(REC[kind]).take_while(|r| scan(r) == pos);
        // a tail shorter than a record (never written) ends the slot
        let n = same.count().max(1) * REC[kind];
        let Some((records, after)) = rest.split_at_checked(n) else {
            return;
        };
        f(&Run { kind, records, pos });
        rest = after;
    }
}

/// The records (kind, bytes) of every slot of the partitions that may hold buckets `lo..hi`. The 32-bit peaks are split by the bucket their section takes; a 64-bit peak of an MS1 scan
/// rounded to 32 bits by its section can only go up one bucket (`f32` holds every integer m/z and rounding keeps the order), so bucket `lo - 1` is read too.
pub(crate) fn each_slot(
    parts: &Parts,
    sp: &mut dyn Spill,
    lo: usize,
    hi: usize,
    f: &mut dyn FnMut(usize, &[u8]) -> Result<()>,
) -> Result<()> {
    let lo0 = lo.saturating_sub(usize::from(parts.ms1_larghe));
    let mut buf = Vec::new();
    buf.try_reserve_exact(CHUNK)
        .map_err(|_| Error::memory_budget())?;
    buf.resize(CHUNK, 0);
    for p in 0..PARTS {
        if parts.first[p] >= parts.first[p + 1] || parts.first[p] >= hi {
            continue;
        }
        for kind in 0..2 {
            if parts.first[p + 1] <= [lo0, lo][kind] {
                continue;
            }
            let q = kind * PARTS + p;
            let mut left = parts.records[q];
            for &slot in &parts.slots[q] {
                let n = left.min(PER_CHUNK[kind] as u64) as usize;
                let bytes = &mut buf[..n * REC[kind]];
                sp.get(u64::from(slot) * CHUNK as u64, bytes)?;
                f(kind, bytes)?;
                left -= n as u64;
            }
        }
    }
    Ok(())
}

#[cfg(test)]
#[path = "mzidx_spill_tests.rs"]
mod tests;
