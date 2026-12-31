//! The sections that read their peaks from the table of another one (docs/agenti/mzidx-shared.md): in a file with both polarities a section of one polarity is
//! the table of all the scans without the others. Its m/z, intensities and positions have a place past the end of the file, and `Index::bytes`, which every
//! read of the index goes through, makes the bytes asked for there from the table: whoever reads the section finds the arrays it would have had.

use std::sync::Arc;

mod narrow;
use narrow::Narrow;

use crate::error::{Error, Result};
use crate::idxcheck::sum;
use crate::idxread::{index_bytes, Index, ReadAt, Section, BLOCK};
use crate::idxsample::OUT;
use crate::json::Value;

/// Where the made arrays start: past the end of any file, before those of `centroids::joined`.
const MADE: u64 = 1 << 51;
/// Blocks of tables kept: a walk reads the three arrays of a stretch in turn.
const KEPT: usize = 24;

/// A section that shares the peaks of a table.
pub(crate) struct Shared {
    /// The section of the table.
    pub(crate) table: usize,
    /// Where the three arrays are in the file, and the bytes of an element of each.
    real: [u64; 3],
    width: [u64; 3],
    /// The peaks of the table.
    peaks: u64,
    /// The place in the section of each scan of the table, `OUT` for a scan of the table alone.
    pub(crate) place: Vec<u32>,
    /// The peaks of the section before each block of the table, and all of them.
    before: Vec<u64>,
    /// Where the made arrays start, and their end.
    at: [u64; 4],
}

/// The peaks of a block of the table that the section holds.
struct Block {
    of: (usize, usize),
    /// Their place in the block.
    peaks: Vec<u32>,
    /// The bytes of their positions in the section.
    pos: Vec<[u8; 4]>,
}

/// The sections of an index that share, and the last blocks read.
#[derive(Default)]
pub(crate) struct All {
    sections: Vec<Arc<Shared>>,
    kept: Vec<Block>,
    /// The arrays stored in 32 bits (`narrow`).
    pub(crate) narrow: Arc<[Narrow]>,
}

impl All {
    /// The same for another reader of the bytes.
    pub(crate) fn over(&self) -> All {
        All {
            sections: self.sections.clone(),
            kept: Vec::new(),
            narrow: self.narrow.clone(),
        }
    }

    #[cfg(test)]
    pub(crate) fn count(&self) -> usize {
        self.sections.len()
    }
}

fn bad() -> Error {
    Error::new("error.badIndex")
}

fn numbers(bytes: &[u8]) -> Vec<u64> {
    let (words, _) = bytes.as_chunks::<8>();
    words.iter().map(|w| u64::from_le_bytes(*w)).collect()
}

/// The place in `own` of each number of `all`; `None` when one of `own` is not there in its turn.
fn places(all: &[u64], own: &[u64]) -> Option<Vec<u32>> {
    let mut left = (0u32..).zip(own).peekable();
    let at = |i| left.next_if(|x| x.1 == i).map_or(OUT, |x| x.0);
    let place = all.iter().map(at).collect();
    left.next().is_none().then_some(place)
}

impl Shared {
    /// The section `own` that takes its peaks from the section `table`: the bytes of its counts and of the scan numbers of both.
    fn new(
        si: usize,
        table: &Section,
        own: &Section,
        counts: &[u8],
        (all, ids): (&[u8], &[u8]),
        start: u64,
    ) -> Option<Shared> {
        let mut before = numbers(counts);
        before.push(own.n_peaks);
        let grows = |w: &[u64]| w[1].checked_sub(w[0]).is_some_and(|n| n <= BLOCK);
        if before[0] != 0 || !before.windows(2).all(grows) {
            return None;
        }
        let w = if own.f4 { 4 } else { 8 };
        let mut at = [start; 4];
        for (i, width) in [w, w, 4].into_iter().enumerate() {
            at[i + 1] = at[i] + width * own.n_peaks;
        }
        Some(Shared {
            table: si,
            real: [table.off[7], table.off[8], table.off[9]],
            width: [w, w, 4],
            peaks: table.n_peaks,
            place: places(&numbers(all), &numbers(ids))?,
            before,
            at,
        })
    }

    /// `lut` of the scans of the section for those of the table.
    pub(crate) fn lut(&self, lut: &[u32]) -> Vec<u32> {
        let of = |k: &u32| lut.get(*k as usize).copied().unwrap_or(OUT);
        self.place.iter().map(of).collect()
    }
}

impl<R: ReadAt> Index<R> {
    /// The bytes at `off` of the index, those of a shared section made from its table.
    pub(crate) fn bytes(&mut self, off: u64, buf: &mut [u8]) -> Result<()> {
        let end = self.shared.sections.last().map_or(0, |s| s.at[3]);
        if (MADE..end).contains(&off) {
            return self.shared.made(&mut self.r, off, buf);
        }
        narrow::read(&mut self.r, &self.shared.narrow, off, buf)
    }

    /// How the section `si` shares the peaks of a table, if it does.
    pub(crate) fn shares(&self, si: usize) -> Option<Arc<Shared>> {
        let at = self.sections.get(si)?.off[7];
        let mut all = self.shared.sections.iter();
        all.find(|s| s.at[0] == at && s.at[3] > at).cloned()
    }

    /// Reads which sections share their peaks (`shared` of the meta), for an index just opened.
    pub(crate) fn find_shared(&mut self, meta: &Value, size: u64) -> Result<()> {
        // the narrowed arrays (`find_narrow`, before this) stay: a shared section reads them from its table
        self.shared.sections.clear();
        self.shared.kept.clear();
        for (si, s) in meta
            .get("sections")
            .ok_or_else(bad)?
            .arr()
            .iter()
            .enumerate()
        {
            let Some(s) = s.get("shared") else { continue };
            let n = |k: &str| s.get(k).and_then(Value::f64);
            let t = n("table").map(|t| t as usize).filter(|t| *t < si);
            let (t, at) = t.zip(n("before")).ok_or_else(bad)?;
            let (at, blocks) = (at as u64, self.sections[t].n_peaks.div_ceil(BLOCK));
            let (table, own) = (&self.sections[t], &self.sections[si]);
            if table.f4 != own.f4 || table.off[7] >= MADE || at.saturating_add(blocks * 8) > size {
                return Err(bad());
            }
            let crc = n("crc32").unwrap_or(f64::NAN);
            self.share((si, t, at), crc)?;
        }
        Ok(())
    }

    /// Makes the section `si` take its peaks from the table of `t`; its counts are at `at`, with the sum `crc` (NaN: none). Sections in turn.
    pub(crate) fn share(&mut self, (si, t, at): (usize, usize, u64), crc: f64) -> Result<()> {
        let blocks = self.sections[t].n_peaks.div_ceil(BLOCK);
        let mut counts = vec![0; blocks as usize * 8];
        index_bytes(&mut self.r, at, &mut counts)?;
        sum(&[crc], 0, 0, &counts)?;
        let ids = (self.read_bytes(t, 2)?, self.read_bytes(si, 2)?);
        let (table, own) = (&self.sections[t], &self.sections[si]);
        let start = self.shared.sections.last().map_or(MADE, |s| s.at[3]);
        let one = Shared::new(t, table, own, &counts, (&ids.0, &ids.1), start);
        let one = one.ok_or_else(bad)?;
        self.sections[si].off[7..].copy_from_slice(&one.at[..3]);
        self.shared.sections.push(Arc::new(one));
        Ok(())
    }
}

/// The reader is `dyn`: one compiled copy whatever reads the index.
impl All {
    /// The bytes at `off` of a made array.
    fn made(&mut self, r: &mut dyn ReadAt, off: u64, buf: &mut [u8]) -> Result<()> {
        let i = self.sections.partition_point(|s| s.at[3] <= off);
        let s = &*self.sections.get(i).cloned().ok_or_else(bad)?;
        let array = s.at[1..3].partition_point(|&at| at <= off);
        let w = s.width[array];
        let from = off - s.at[array];
        let len = buf.len() as u64;
        if off + len > s.at[array + 1] || !from.is_multiple_of(w) || !len.is_multiple_of(w) {
            return Err(bad());
        }
        let (mut peak, w) = (from / w, w as usize);
        let (mut rest, mut work) = (buf, Vec::new());
        while !rest.is_empty() {
            // the block that holds the peak: blocks without one have the same count before and after
            let k = s.before.partition_point(|&n| n <= peak) - 1;
            let skip = (peak - s.before[k]) as usize;
            let n = ((s.before[k + 1] - peak) as usize).min(rest.len() / w);
            let (now, later) = rest.split_at_mut(n * w);
            (rest, peak) = (later, peak + n as u64);
            let narrow = self.narrow.clone();
            let b = self.block(r, s, (i, k))?;
            if array == 2 {
                now.copy_from_slice(b.pos[skip..skip + n].as_flattened());
                continue;
            }
            // the table from the first to the last of them
            let peaks = &b.peaks[skip..skip + n];
            let first = peaks[0] as usize;
            work.resize((peaks[n - 1] as usize + 1 - first) * w, 0);
            let at = s.real[array] + (k as u64 * BLOCK + first as u64) * w as u64;
            narrow::read(r, &narrow, at, &mut work)?;
            if w == 4 {
                pick::<4>(now, &work, peaks);
            } else {
                pick::<8>(now, &work, peaks);
            }
        }
        Ok(())
    }

    /// Block `of.1` of the table of `s`, the shared section `of.0`: the last of those kept.
    fn block(&mut self, r: &mut dyn ReadAt, s: &Shared, of: (usize, usize)) -> Result<&Block> {
        if let Some(i) = self.kept.iter().position(|b| b.of == of) {
            self.kept[i..].rotate_left(1);
            return self.kept.last().ok_or_else(bad);
        }
        let first = of.1 as u64 * BLOCK;
        let mut bytes = vec![0; (s.peaks - first).min(BLOCK) as usize * 4];
        index_bytes(r, s.real[2] + first * 4, &mut bytes)?;
        let own = (s.before[of.1 + 1] - s.before[of.1]) as usize;
        // each peak is written at the next free place, which moves on only for one of the section: no branch to guess wrong (the polarities alternate)
        let (mut peaks, mut pos) = (vec![0; own + 1], vec![[0; 4]; own + 1]);
        let mut n = 0;
        for (i, p) in (0..).zip(bytes.as_chunks::<4>().0) {
            let place = s.place.get(u32::from_le_bytes(*p) as usize);
            let free = peaks.get_mut(n).zip(pos.get_mut(n));
            let (place, (peak, at)) = place.zip(free).ok_or_else(bad)?;
            (*peak, *at) = (i, place.to_le_bytes());
            n += usize::from(*place != OUT);
        }
        if n != own {
            return Err(bad());
        }
        let b = Block { of, peaks, pos };
        if self.kept.len() >= KEPT {
            self.kept.remove(0);
        }
        self.kept.push(b);
        self.kept.last().ok_or_else(bad)
    }
}

/// The elements of `table`, which starts at the first of `peaks`, that are at `peaks`.
fn pick<const W: usize>(to: &mut [u8], table: &[u8], peaks: &[u32]) {
    let (table, first) = (table.as_chunks::<W>().0, peaks[0]);
    for (to, p) in to.as_chunks_mut::<W>().0.iter_mut().zip(peaks) {
        *to = table[(p - first) as usize];
    }
}

#[cfg(test)]
#[path = "idxshared_tests.rs"]
mod tests;
