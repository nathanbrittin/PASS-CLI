//! The rounds of the `.mzidx` builder ordered by other instances (the helper workers of the browser, `Spill::rounds`): `job` packs a round (the slots of
//! the scratch file that hold it, the counts of its buckets, the scans of each section), `round_job` orders it with the code of the serial round and
//! answers with the columns, `Lent::lent` writes them. The builder keeps the sums of the scans, which follow the order of the table. Same bytes.

use super::peaks::write_column;
use super::{get0, Info, Num, Sec, Sect, NB};
use crate::error::Result;
use crate::mzidx_order::sort_buckets;
use crate::mzidx_spill::{each_slot, read_parts, runs_of, Parts, Spill};
use crate::mzml::Corriere;
use std::collections::VecDeque;

/// The scans of a section are a bit each in a job.
fn bits(n_scans: usize) -> usize {
    n_scans.div_ceil(8)
}

/// The bytes of a peak in the answer.
fn width(f32: bool) -> usize {
    if f32 {
        12
    } else {
        20
    }
}

/// A number of a job; one over 32 bits makes a job that `round_job` refuses, so the builder does the round.
fn le(v: usize) -> [u8; 4] {
    u32::try_from(v).unwrap_or(u32::MAX).to_le_bytes()
}

/// The job of the round `lo..hi`, and the bytes of its answer.
fn job(
    (parts, sp): (&Parts, &mut dyn Spill),
    (lo, hi): (usize, usize),
    (infos, secs): (&[Info], &[Box<dyn Sect>]),
    n_scans: usize,
) -> Result<(Vec<u8>, usize)> {
    let mut j = Vec::new();
    for v in [lo, hi, n_scans, infos.len()] {
        j.extend_from_slice(&le(v));
    }
    let mut answer = 0;
    for (s, sec) in infos.iter().zip(secs) {
        j.push(u8::from(s.f32));
        for b in lo..hi {
            let c = get0(sec.counts(), b);
            answer += c as usize * width(s.f32);
            j.extend_from_slice(&c.to_le_bytes());
        }
        let at = j.len();
        j.resize(at + bits(n_scans), 0);
        // a section that shares its peaks (`share`) has none of its own: no scan for it
        for &i in s.ids.iter().filter(|_| s.table.is_none()) {
            if let Some(b) = j.get_mut(at + i / 8) {
                *b |= 1 << (i % 8);
            }
        }
    }
    each_slot(parts, sp, lo, hi, &mut |kind, bytes| {
        j.push(u8::from(kind == 1));
        j.extend_from_slice(&le(bytes.len()));
        j.extend_from_slice(bytes);
        Ok(())
    })?;
    Ok((j, answer))
}

/// The first `n` bytes of `b`, which goes on after them.
fn cut<'a>(b: &mut &'a [u8], n: usize) -> Option<&'a [u8]> {
    let (a, rest) = b.split_at_checked(n)?;
    *b = rest;
    Some(a)
}

fn word(b: &mut &[u8]) -> Option<u32> {
    Some(u32::from_le_bytes(cut(b, 4)?.try_into().ok()?))
}

/// The columns of a round: for each section its m/z, intensities and scan numbers, one after the other; `None`: not a job, or no memory for it (the builder then
/// does the round itself).
pub fn round_job(mut job: &[u8]) -> Option<Vec<u8>> {
    let j = &mut job;
    let [lo, hi, n_scans, n_secs] = [word(j)?, word(j)?, word(j)?, word(j)?].map(|v| v as usize);
    // the scans of a job are a bit each in it: no memory for more than it can name
    if lo >= hi || hi > NB || n_secs == 0 || n_secs.saturating_mul(bits(n_scans)) > j.len() {
        return None;
    }
    let mut secs: Vec<Box<dyn Sect>> = Vec::new();
    // the sections of every scan with its number there
    let mut member: Vec<Vec<(usize, u32)>> = vec![Vec::new(); n_scans];
    for si in 0..n_secs {
        let f32 = *cut(j, 1)?.first()? == 1;
        let counts = cut(j, (hi - lo) * 4)?;
        let ids = cut(j, bits(n_scans))?;
        let mut rank = 0;
        for (i, m) in member.iter_mut().enumerate() {
            if ids.get(i / 8)? >> (i % 8) & 1 == 1 {
                m.push((si, rank));
                rank += 1;
            }
        }
        let mut s: Box<dyn Sect> = if f32 {
            Box::new(Sec::<f32>::new(0))
        } else {
            Box::new(Sec::<f64>::new(0))
        };
        s.count(lo, counts);
        s.begin_round(lo, hi).ok()?;
        s.per_scan();
        secs.push(s);
    }
    while !j.is_empty() {
        let kind = usize::from(*cut(j, 1)?.first()?);
        let n = word(j)? as usize;
        if kind > 1 {
            return None;
        }
        runs_of(kind, cut(j, n)?, &mut |run| {
            let of = member.get(run.pos as usize).map_or(&[][..], Vec::as_slice);
            for &(si, q) in of {
                if let Some(s) = secs.get_mut(si) {
                    s.fill_run(run, q);
                }
            }
        });
    }
    let mut out = Vec::new();
    for s in &mut secs {
        s.columns(&mut out).ok()?;
    }
    Some(out)
}

/// The sections of a build and where the scans go in them.
pub(super) struct Place<'a> {
    pub(super) infos: &'a [Info],
    pub(super) member: &'a [Vec<(usize, u32)>],
}

impl Place<'_> {
    /// The peaks of the round `lo..hi` from the scratch file into its sections: no decoding.
    pub(super) fn fill(
        &self,
        (p, sp): (&Parts, &mut dyn Spill),
        (lo, hi): (usize, usize),
        secs: &mut [Box<dyn Sect>],
    ) -> Result<()> {
        secs.iter_mut().for_each(|s| s.per_scan());
        read_parts(p, sp, lo, hi, &mut |run| {
            let of = self
                .member
                .get(run.pos as usize)
                .map_or(&[][..], Vec::as_slice);
            for &(si, q) in of {
                if let Some(s) = secs.get_mut(si) {
                    s.fill_run(run, q);
                }
            }
        })
    }
}

/// The rounds given to other instances, the oldest first: number of the job (none: nobody took it) and buckets.
pub(super) struct Away {
    pub(super) window: usize,
    out: VecDeque<(Option<u64>, usize, usize)>,
    seq: u64,
}

type Files<'a> = (&'a Parts, &'a mut dyn Spill);
type Dest<'a> = (&'a mut [Box<dyn Sect>], &'a mut dyn super::Output);

impl Away {
    pub(super) fn new(helpers: Option<&mut dyn Corriere>) -> Self {
        let window = helpers.map(|c| c.window());
        Away {
            window: window.unwrap_or(0),
            out: VecDeque::new(),
            seq: 0,
        }
    }

    /// The cost of a round: smaller when several are out at once.
    pub(super) fn cap(&self, round_cap: usize) -> usize {
        if self.window > 0 {
            round_cap.min(super::dense::ROUND_LENT)
        } else {
            round_cap
        }
    }

    /// Gives the round `lo..hi` away; with the window full the oldest is taken back first.
    pub(super) fn give(
        &mut self,
        (p, sp): Files,
        (lo, hi): (usize, usize),
        place: &Place,
        (secs, out): Dest,
    ) -> Result<()> {
        if self.out.len() >= self.window {
            self.back((p, &mut *sp), place, (&mut *secs, out))?;
        }
        let (j, answer) = job(
            (p, &mut *sp),
            (lo, hi),
            (place.infos, secs),
            place.member.len(),
        )?;
        let sent = sp.rounds().is_some_and(|c| c.send(self.seq, &j, answer));
        self.out.push_back((sent.then_some(self.seq), lo, hi));
        self.seq += 1;
        Ok(())
    }

    /// Takes back the oldest round and writes it; one that did not come back is done here.
    fn back(&mut self, (p, sp): Files, place: &Place, (secs, out): Dest) -> Result<()> {
        let Some((seq, lo, hi)) = self.out.pop_front() else {
            return Ok(());
        };
        let got = seq.and_then(|s| sp.rounds().and_then(|c| c.take(s)));
        let all: usize = secs.iter().map(|s| s.lent_len(lo, hi)).sum();
        if let Some(cols) = got.filter(|g| g.len() == all) {
            let mut rest = cols.as_slice();
            for (s, sec) in place.infos.iter().zip(secs) {
                let mine = cut(&mut rest, sec.lent_len(lo, hi)).unwrap_or_default();
                sec.lent(mine, out, &s.off)?;
            }
            return Ok(());
        }
        for sec in secs.iter_mut() {
            sec.begin_round(lo, hi)?;
        }
        place.fill((p, sp), (lo, hi), secs)?;
        for (s, sec) in place.infos.iter().zip(secs) {
            sec.flush(out, &s.off)?;
        }
        Ok(())
    }

    /// Takes back every round still out.
    pub(super) fn finish(
        &mut self,
        (p, sp): Files,
        place: &Place,
        (secs, out): Dest,
    ) -> Result<()> {
        while !self.out.is_empty() {
            self.back((p, &mut *sp), place, (&mut *secs, &mut *out))?;
        }
        Ok(())
    }
}

/// What a section does for the rounds ordered by other instances.
pub(super) trait Lent {
    /// The peaks of every bucket.
    fn counts(&self) -> &[u32];
    /// The counts of the buckets from `lo` on, as a job carries them.
    fn count(&mut self, lo: usize, counts: &[u8]);
    /// The round ordered, one column after the other, at the end of `out`.
    fn columns(&mut self, out: &mut Vec<u8>) -> Result<()>;
    /// The bytes of the round `lo..hi` in those columns.
    fn lent_len(&self, lo: usize, hi: usize) -> usize;
    /// Writes the columns of the next round, ordered by a helper, and updates the sums, base peaks and fence values, as `emit`.
    fn lent(
        &mut self,
        cols: &[u8],
        out: &mut dyn super::Output,
        off: &super::Offsets,
    ) -> Result<()>;
}

impl<T: Num> Lent for Sec<T> {
    fn counts(&self) -> &[u32] {
        &self.counts
    }

    fn count(&mut self, lo: usize, counts: &[u8]) {
        for (c, b) in self.counts.iter_mut().skip(lo).zip(counts.chunks_exact(4)) {
            *c = b.try_into().map_or(0, u32::from_le_bytes);
        }
    }

    fn columns(&mut self, out: &mut Vec<u8>) -> Result<()> {
        let mut round = std::mem::take(&mut self.round);
        let ends: Vec<usize> = (self.lo..self.hi)
            .map(|b| get0(&self.base, b) + get0(&self.counts, b) as usize)
            .collect();
        sort_buckets(&mut round, get0(&self.base, self.lo), &ends, true)?;
        let (at, n) = (out.len(), round.len());
        super::reserve(out, n * (2 * T::SIZE + 4))?;
        out.resize(at + n * (2 * T::SIZE + 4), 0);
        let (mz, rest) = out
            .get_mut(at..)
            .unwrap_or_default()
            .split_at_mut(n * T::SIZE);
        let (it, pos) = rest.split_at_mut(n * T::SIZE);
        let cells = mz
            .chunks_exact_mut(T::SIZE)
            .zip(it.chunks_exact_mut(T::SIZE))
            .zip(pos.chunks_exact_mut(4));
        for (((m, i), q), p) in cells.zip(&round) {
            p.mz.le(m);
            p.it.le(i);
            q.copy_from_slice(&(p.pos as i32).to_le_bytes());
        }
        Ok(())
    }

    fn lent_len(&self, lo: usize, hi: usize) -> usize {
        let n: usize = (lo..hi).map(|b| get0(&self.counts, b) as usize).sum();
        n * (2 * T::SIZE + 4)
    }

    fn lent(
        &mut self,
        cols: &[u8],
        out: &mut dyn super::Output,
        off: &super::Offsets,
    ) -> Result<()> {
        let n = cols.len() / (2 * T::SIZE + 4);
        let (mz, rest) = cols.split_at(n * T::SIZE);
        let (it, pos) = rest.split_at(n * T::SIZE);
        let at = self.done;
        for (to, column, narrow) in [
            (off.mz, mz, self.narrow[0]),
            (off.inten, it, self.narrow[1]),
        ] {
            if narrow {
                let mut b = column.to_vec();
                write_column(out, to, (at, T::SIZE), &mut b, true)?;
            } else {
                out.write_at(to + at * T::SIZE as u64, column)?;
            }
        }
        out.write_at(off.pos + at * 4, pos)?;
        let size = |v: u64| usize::try_from(v).unwrap_or(usize::MAX);
        let first = size((super::BLOCK - at % super::BLOCK) % super::BLOCK);
        let starts = mz
            .chunks_exact(T::SIZE)
            .skip(first)
            .step_by(size(super::BLOCK));
        self.fence.extend(starts.map(T::of_le));
        let cells = mz.chunks_exact(T::SIZE).zip(it.chunks_exact(T::SIZE));
        let scan = |q: &[u8]| q.try_into().map_or(0, u32::from_le_bytes);
        for s in &mut self.shared {
            let peaks = mz.chunks_exact(T::SIZE).zip(pos.chunks_exact(4));
            s.see(at, peaks.map(|(m, q)| (T::of_le(m), scan(q))));
        }
        for ((m, i), q) in cells.zip(pos.chunks_exact(4)) {
            self.totals
                .add(scan(q) as usize, T::of_le(m).to64(), T::of_le(i).to64());
        }
        self.done += n as u64;
        Ok(())
    }
}
