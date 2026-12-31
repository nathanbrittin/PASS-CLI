//! One section of the index (the scans of a level and polarity): its peaks sorted by m/z and written round by round, its sums and its place in the file.

use super::rounds;
use super::{bucket, get0, reserve, share, Group, Num, Output, Peak, BLOCK, NB};
use crate::error::Result;
use crate::mzidx_order::sort_buckets;
use crate::mzidx_spill::Run;
use crate::mzml::Spectrum;

/// The sums and base peaks of a section, taken from its peaks in table order.
pub(super) struct Totals {
    pub(super) acc: Vec<f64>,
    pub(super) bpm: Vec<f64>,
    pub(super) bpy: Vec<f64>,
    pub(super) have: Vec<bool>,
}

impl Totals {
    pub(super) fn new(n: usize) -> Self {
        Totals {
            acc: vec![0.0; n],
            bpm: vec![0.0; n],
            bpy: vec![0.0; n],
            have: vec![false; n],
        }
    }
    pub(super) fn add(&mut self, pos: usize, mz: f64, it: f64) {
        if let Some(a) = self.acc.get_mut(pos) {
            *a += it;
        }
        if let (Some(have), Some(bpy), Some(bpm)) = (
            self.have.get_mut(pos),
            self.bpy.get_mut(pos),
            self.bpm.get_mut(pos),
        ) && (!*have || it >= *bpy)
        {
            *bpm = mz;
            *bpy = it;
            *have = true;
        }
    }
}

pub(super) trait Sect: rounds::Lent {
    /// Adds what pass 1 counted for a group of scans of this section.
    fn assorbi(&mut self, g: &Group);
    /// Takes the kept peaks of the groups of this section (`rank`: the number of each scan of the file in this section) into the buckets of a round
    /// that spans all of them, ready for `flush`.
    fn load(&mut self, da: &[&Group], rank: &[u32]) -> Result<()>;
    /// Bytes per peak while a round holds it.
    fn cost(&self, b: usize) -> usize;
    fn begin_round(&mut self, lo: usize, hi: usize) -> Result<()>;
    /// The round is filled from the scratch file: its partitions come one after the other, so a peak whose bucket changed by the 32-bit rounding can
    /// come before the peaks of earlier scans; equal m/z are then ordered by scan, as a round filled in scan order has them.
    fn per_scan(&mut self);
    fn fill(&mut self, sp: &Spectrum, pos: u32);
    /// The same for a run of its peaks read back from the scratch file.
    fn fill_run(&mut self, run: &Run, pos: u32);
    /// Sorts what the section holds (the round `[lo, hi)`) and writes it.
    fn flush(&mut self, out: &mut dyn Output, off: &Offsets) -> Result<()>;
    fn finish(&mut self, out: &mut dyn Output, off: &Offsets) -> Result<()>;
    /// The section of the scans `own` takes its peaks from this one, of the scans `all`: `finish` writes what it needs for that (`share`).
    fn share(&mut self, all: &[usize], own: &[usize], off: Offsets);
    fn set_narrow(&mut self, narrow: [bool; 2]);
}

/// Writes the cells `b` of a column, `width` bytes each, from its peak `at` on. With `narrow` they are 64-bit ones that go to the file as 32.
pub(super) fn write_column(
    out: &mut dyn Output,
    off: u64,
    (at, width): (u64, usize),
    b: &mut [u8],
    narrow: bool,
) -> Result<()> {
    if !narrow {
        return out.write_at(off + at * width as u64, b);
    }
    let n = b.len() / 8;
    for i in 0..n {
        let x = b.get(i * 8..i * 8 + 8).map_or(0.0, f64::of_le);
        if let Some(to) = b.get_mut(i * 4..i * 4 + 4) {
            f32::from64(x).le(to);
        }
    }
    out.write_at(off + at * 4, b.get(..n * 4).unwrap_or_default())
}

#[derive(Clone, Default)]
pub(super) struct Offsets {
    pub(super) rt: u64,
    pub(super) tic: u64,
    pub(super) scan_ids: u64,
    pub(super) sumint: u64,
    pub(super) bp_mz: u64,
    pub(super) bp_inten: u64,
    pub(super) fence: u64,
    pub(super) mz: u64,
    pub(super) inten: u64,
    pub(super) pos: u64,
    /// Of a section that shares its peaks (`share`).
    pub(super) before: u64,
}

pub(super) struct Sec<T: Num> {
    /// The m/z, the intensities: written as 32 bits although the section holds 64 (every value is exactly one of 32).
    pub(super) narrow: [bool; 2],
    pub(super) counts: Vec<u32>,
    pub(super) before: Vec<u64>,
    /// Equal m/z are ordered by scan: the round holds peaks of more than one group (`carica`) or comes from the scratch file (`per_scansione`).
    pub(super) per_scansione: bool,
    // round state
    pub(super) lo: usize,
    pub(super) hi: usize,
    pub(super) round: Vec<Peak<T>>,
    pub(super) cursor: Vec<usize>,
    pub(super) base: Vec<usize>,
    pub(super) done: u64,
    pub(super) totals: Totals,
    pub(super) fence: Vec<T>,
    pub(super) bytes: Vec<u8>,
    pub(super) shared: Vec<share::Shared<T>>,
}

impl<T: Num> Sec<T> {
    pub(super) fn new(n_scans: usize) -> Self {
        Sec {
            narrow: [false; 2],
            counts: vec![0; NB],
            before: Vec::new(),
            per_scansione: false,
            lo: 0,
            hi: 0,
            round: Vec::new(),
            cursor: vec![0; NB],
            base: vec![0; NB],
            done: 0,
            totals: Totals::new(n_scans),
            fence: Vec::new(),
            bytes: Vec::new(),
            shared: Vec::new(),
        }
    }

    /// Writes `peaks` (sorted, following the ones already written) and updates the sums, base peaks and fence values; one column at a time into fixed-width cells (no length check or `match` per value: this loop was the biggest cost of the rounds on the site).
    pub(super) fn emit(
        &mut self,
        out: &mut dyn Output,
        off: &Offsets,
        peaks: &[Peak<T>],
    ) -> Result<()> {
        const CHUNK: usize = 1 << 16;
        let mut g = (BLOCK - self.done % BLOCK) % BLOCK;
        while let Some(p) = usize::try_from(g).ok().and_then(|i| peaks.get(i)) {
            self.fence.push(p.mz);
            g += BLOCK;
        }
        for chunk in peaks.chunks(CHUNK) {
            let (need, at) = (chunk.len() * T::SIZE, self.done);
            let more = need.saturating_sub(self.bytes.len());
            reserve(&mut self.bytes, more)?;
            self.bytes.resize(self.bytes.len().max(need), 0);
            let b = self.bytes.get_mut(..need).unwrap_or_default();
            for (c, p) in b.chunks_exact_mut(T::SIZE).zip(chunk) {
                p.mz.le(c);
            }
            write_column(out, off.mz, (at, T::SIZE), b, self.narrow[0])?;
            for (c, p) in b.chunks_exact_mut(T::SIZE).zip(chunk) {
                p.it.le(c);
            }
            write_column(out, off.inten, (at, T::SIZE), b, self.narrow[1])?;
            let b = self.bytes.get_mut(..chunk.len() * 4).unwrap_or_default();
            for (c, p) in b.chunks_exact_mut(4).zip(chunk) {
                c.copy_from_slice(&(p.pos as i32).to_le_bytes());
                self.totals.add(p.pos as usize, p.mz.to64(), p.it.to64());
            }
            out.write_at(off.pos + at * 4, b)?;
            for s in &mut self.shared {
                s.see(at, chunk.iter().map(|p| (p.mz, p.pos)));
            }
            self.done += chunk.len() as u64;
        }
        Ok(())
    }
}

impl<T: Num> Sect for Sec<T> {
    fn assorbi(&mut self, g: &Group) {
        let counts = if T::F32 { &g.counts32 } else { &g.counts };
        for (c, x) in self.counts.iter_mut().zip(counts) {
            *c += x;
        }
    }

    #[allow(clippy::indexing_slicing, clippy::cast_possible_truncation)] // the indexes come from the table, checked against `n_scans`
    fn load(&mut self, da: &[&Group], rank: &[u32]) -> Result<()> {
        self.begin_round(0, NB)?;
        for g in da {
            // a group keeps one of the two (`Gruppo::f32`); `f32 -> f64 -> f32` gives back the same bits
            let p64 = g.kept.iter().map(|p| (p.mz, p.it, p.pos));
            let p32 = g.kept32.iter().map(|p| (p.mz.to64(), p.it.to64(), p.pos));
            for (mz, it, pos) in p64.chain(p32) {
                let q = Peak {
                    mz: T::from64(mz),
                    it: T::from64(it),
                    pos: rank[pos as usize],
                };
                let b = bucket(q.mz.to64());
                self.round[self.cursor[b]] = q;
                self.cursor[b] += 1;
            }
        }
        self.per_scansione = da.len() > 1;
        Ok(())
    }

    fn cost(&self, b: usize) -> usize {
        get0(&self.counts, b) as usize * std::mem::size_of::<Peak<T>>()
    }

    fn begin_round(&mut self, lo: usize, hi: usize) -> Result<()> {
        if self.before.is_empty() {
            self.before = self
                .counts
                .iter()
                .scan(0u64, |a, &c| Some(std::mem::replace(a, *a + c as u64)))
                .collect();
        }
        self.lo = lo;
        self.hi = hi;
        let mut at = 0usize;
        for b in lo..hi {
            if let (Some(base), Some(cursor)) = (self.base.get_mut(b), self.cursor.get_mut(b)) {
                (*base, *cursor) = (at, at);
            }
            at += get0(&self.counts, b) as usize;
        }
        self.round = Vec::new();
        reserve(&mut self.round, at)?;
        self.round.resize(at, Peak::default());
        self.done = get0(&self.before, lo);
        Ok(())
    }

    fn per_scan(&mut self) {
        self.per_scansione = true;
    }

    #[allow(clippy::indexing_slicing)] // `place` asks for the peaks below the length it is given
    fn fill(&mut self, sp: &Spectrum, pos: u32) {
        self.place(sp.mz.len(), pos, &|j| (sp.mz[j], sp.intensity_f64(j)));
    }

    fn fill_run(&mut self, run: &Run, pos: u32) {
        self.place(run.len(), pos, &|j| run.peak(j));
    }

    fn flush(&mut self, out: &mut dyn Output, off: &Offsets) -> Result<()> {
        let mut round = std::mem::take(&mut self.round);
        // a round filled by passes is in scan order, so a stable sort keeps equal m/z so; `carica` joins groups, `pos` orders them
        let ends: Vec<usize> = (self.lo..self.hi)
            .map(|b| get0(&self.base, b) + get0(&self.counts, b) as usize)
            .collect();
        let first = get0(&self.base, self.lo);
        sort_buckets(&mut round, first, &ends, self.per_scansione)?;
        let r = self.emit(out, off, &round);
        self.round = Vec::new();
        r
    }

    fn finish(&mut self, out: &mut dyn Output, off: &Offsets) -> Result<()> {
        let mut b = vec![0; self.fence.len() * T::SIZE];
        b.chunks_exact_mut(T::SIZE)
            .zip(&self.fence)
            .for_each(|(c, v)| v.le(c));
        out.write_at(off.fence, &b)?;
        for (at, arr) in [
            (off.sumint, &self.totals.acc),
            (off.bp_mz, &self.totals.bpm),
            (off.bp_inten, &self.totals.bpy),
        ] {
            let mut bytes = Vec::with_capacity(arr.len() * 8);
            for v in arr.iter() {
                bytes.extend_from_slice(&v.to_le_bytes());
            }
            out.write_at(at, &bytes)?;
        }
        (self.shared.iter()).try_for_each(|s| s.finish(out, &self.totals))
    }

    fn set_narrow(&mut self, narrow: [bool; 2]) {
        self.narrow = narrow;
    }

    fn share(&mut self, all: &[usize], own: &[usize], off: Offsets) {
        self.shared.push(share::Shared::new(all, own, off));
    }
}

impl Info {
    /// The bytes of an m/z and of an intensity in the file.
    pub(super) fn stored_sizes(&self) -> [u64; 2] {
        self.narrow.map(|n| if n || self.f32 { 4 } else { 8 })
    }
}

pub(super) struct Info {
    pub(super) level: u8,
    /// The key that made the section: 0 `all`, 1 `+`, 2 `-` (`ammette`).
    pub(super) kind: u8,
    pub(super) ids: Vec<usize>,
    pub(super) f32: bool,
    /// The m/z, the intensities are stored in 32 bits and read as 64 (`idxshared/narrow.rs`).
    pub(super) narrow: [bool; 2],
    pub(super) n_peaks: u64,
    pub(super) off: Offsets,
    /// The section whose table has the peaks of this one (`share`).
    pub(super) table: Option<usize>,
}

/// Whether the scans of polarity `pol` belong to a section made by key `kind`.
pub(super) fn ammette(kind: u8, pol: i8) -> bool {
    match kind {
        0 => true,
        1 => pol == 1 || pol == 0,
        _ => pol == -1 || pol == 0,
    }
}
