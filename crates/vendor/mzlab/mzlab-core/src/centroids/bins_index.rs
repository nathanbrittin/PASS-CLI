//! An index of the joined peaks of a file that keeps one point per bin of its detector (`bins`), read like any other: the peak arrays are made a block at a
//! time from those of the file when they are asked for, so nothing the size of the run is held. A first pass counts the peaks of each block; the count
//! stays with the index of the file for the next reading.

use std::sync::Arc;

use super::bins::{Near, Peak};
use crate::error::{Error, Result};
use crate::idxread::{Index, ReadAt, BLOCK};

/// Points of the table joined at a time.
const STEP: u64 = BLOCK;
/// Blocks kept: a walk reads the intensities, the m/z and the positions of a few of them in turn, the windows of a feature go back to near ones.
const KEPT: usize = 32;
/// Most blocks joined at once, each by a thread.
const AHEAD: usize = 8;
/// Where the made arrays start, past the end of any file.
const MADE: u64 = 1 << 52;

/// The joined peaks of a section of the file.
pub(crate) struct Joined {
    /// The section, and where its m/z start in the file (a view of it has the same).
    si: usize,
    mz: u64,
    /// The peaks before each block of `STEP` points, and all of them.
    before: Vec<u64>,
    /// The m/z of the first peak of each `BLOCK`.
    fence: Vec<f64>,
    /// Bytes of an m/z and of an intensity.
    width: u64,
    /// Where the made arrays start: fence, m/z, intensity, position, and their end.
    at: [u64; 5],
}

/// The peaks of the blocks from `k` of section `si`, one for each of `near`.
fn blocks<R: ReadAt>(index: &mut Index<R>, near: &mut [Near], si: usize, k: usize) -> Result<()> {
    let n = index.sections[si].n_peaks;
    for (near, k) in near.iter_mut().zip(k as u64..) {
        near.load(index, si, (k * STEP, ((k + 1) * STEP).min(n)))?;
    }
    #[cfg(not(target_family = "wasm"))]
    if near.len() > 1 {
        std::thread::scope(|s| near.iter_mut().for_each(|x| drop(s.spawn(|| x.join()))));
        return Ok(());
    }
    near.iter_mut().for_each(Near::join);
    Ok(())
}

/// What joins as many blocks as the threads of the machine, one in the browser.
fn nears(c: f64, n_scans: usize) -> Vec<Near> {
    let threads = if cfg!(target_family = "wasm") {
        1
    } else {
        std::thread::available_parallelism().map_or(1, |n| n.get().min(AHEAD))
    };
    (0..threads).map(|_| Near::new(c, n_scans)).collect()
}

fn counted<R: ReadAt>(index: &mut Index<R>, c: f64) -> Result<Vec<Joined>> {
    let mut out: Vec<Joined> = Vec::new();
    let mut start = MADE;
    for si in 0..index.sections.len() {
        let s = &index.sections[si];
        let (mz, width) = (s.off[7], if s.f4 { 4 } else { 8 });
        if s.view.is_some() || s.n_peaks == 0 || out.iter().any(|j| j.mz == mz) {
            continue;
        }
        let mut near = nears(c, s.n_scans);
        let (mut before, mut fence, mut n) = (vec![0], Vec::new(), 0);
        let all = s.n_peaks.div_ceil(STEP) as usize;
        for k in (0..all).step_by(near.len()) {
            let some = near.len().min(all - k);
            blocks(index, &mut near[..some], si, k)?;
            for x in &near[..some] {
                for p in &x.all {
                    if n % BLOCK == 0 {
                        fence.push(p.1);
                    }
                    n += 1;
                }
                before.push(n);
            }
        }
        let mut at = [start; 5];
        for (i, bytes) in [fence.len() as u64 * width, n * width, n * width, n * 4]
            .into_iter()
            .enumerate()
        {
            at[i + 1] = at[i] + bytes;
        }
        start = at[4];
        out.push(Joined {
            si,
            mz,
            before,
            fence,
            width,
            at,
        });
    }
    Ok(out)
}

/// `index` with the points of each peak joined (`bin_of` gives `c`): the same scans and sections, with the joined peaks in their tables.
/// The reader is boxed, as that of the other centroids of a file, so one compiled copy of what reads an index serves both.
pub fn joined<R: ReadAt>(index: &mut Index<R>, c: f64) -> Result<Index<Box<dyn ReadAt + '_>>> {
    let made = match &index.joined {
        Some(made) => made.clone(),
        None => {
            let made = Arc::new(counted(index, c)?);
            index.joined = Some(made.clone());
            made
        }
    };
    // the tables of the file first, as the reader then holds the index they are in
    let tables = index.over(Vec::new());
    let mut out = tables.over(Box::new(Peaks {
        file: index,
        made: made.clone(),
        c,
        kept: Vec::new(),
        near: ((0, 0), Vec::new()),
    }) as Box<dyn ReadAt + '_>);
    for si in 0..out.sections.len() {
        let s = &mut out.sections[si];
        let Some(j) = made.iter().find(|j| s.n_peaks > 0 && j.mz == s.off[7]) else {
            continue;
        };
        s.n_peaks = j.before.last().copied().unwrap_or(0);
        s.n_fence = j.fence.len();
        s.off[6..10].copy_from_slice(&j.at[..4]);
        // the sum of the fence of the file is not that of this one
        if let Some(sum) = out.crcs.get_mut(si * 10 + 6) {
            *sum = f64::NAN;
        }
    }
    // its scans are peak lists now
    out.bin = Some(None);
    Ok(out)
}

/// The bytes of an index of joined peaks: those of the file, and the made arrays.
struct Peaks<'a, R: ReadAt> {
    file: &'a mut Index<R>,
    made: Arc<Vec<Joined>>,
    c: f64,
    /// The last blocks: section (its place in `made`), block, and the bytes of its three arrays; the last used is the last.
    kept: Vec<(usize, usize, [Vec<u8>; 3])>,
    /// The block after the last one made, and what makes them.
    near: ((usize, usize), Vec<Near>),
}

fn number(v: f64, width: u64, out: &mut Vec<u8>) {
    if width == 4 {
        out.extend((v as f32).to_le_bytes());
    } else {
        out.extend(v.to_le_bytes());
    }
}

/// The three arrays of a block, as an index has them.
fn bytes_of(peaks: &[Peak], width: u64) -> [Vec<u8>; 3] {
    let room = |w| Vec::with_capacity(peaks.len() * w);
    let mut a = [room(width as usize), room(width as usize), room(4)];
    for &(pos, mz, y) in peaks {
        number(mz, width, &mut a[0]);
        number(y, width, &mut a[1]);
        a[2].extend(pos.to_le_bytes());
    }
    a
}

impl<R: ReadAt> Peaks<'_, R> {
    /// The three arrays of block `k` of `made[m]`, made now unless they are kept.
    fn arrays(&mut self, m: usize, k: usize) -> Result<&[Vec<u8>; 3]> {
        if let Some(i) = self.kept.iter().position(|x| (x.0, x.1) == (m, k)) {
            self.kept[i..].rotate_left(1);
        } else {
            let j = &self.made[m];
            let (si, width) = (j.si, j.width);
            // a walk asks for the block after the last one: the next ones are made with it
            let walks = self.near.0 == (m, k);
            if self.near.1.is_empty() || self.near.0 .0 != m {
                self.near.1 = nears(self.c, self.file.sections[si].n_scans);
            }
            let left = j.before.len() - 1 - k;
            let some = if walks {
                self.near.1.len().min(left)
            } else {
                1
            };
            blocks(self.file, &mut self.near.1[..some], si, k)?;
            self.near.0 = (m, k + some);
            // the one asked for last, so that it is the last used
            for i in (0..some).rev() {
                self.kept.retain(|x| (x.0, x.1) != (m, k + i));
                if self.kept.len() >= KEPT {
                    self.kept.remove(0);
                }
                let peaks = &self.near.1[i].all;
                self.kept.push((m, k + i, bytes_of(peaks, width)));
            }
        }
        Ok(&self.kept[self.kept.len() - 1].2)
    }

    /// The bytes `off..` of the made array `array` (0 the fence) of `made[m]`.
    fn fill(&mut self, m: usize, array: usize, off: u64, buf: &mut [u8]) -> Result<()> {
        let made = self.made.clone();
        let j = &made[m];
        if array == 0 {
            let mut fence = Vec::with_capacity(j.fence.len() * 8);
            j.fence.iter().for_each(|&v| number(v, j.width, &mut fence));
            return fence.read_at(off, buf);
        }
        let w = if array == 3 { 4 } else { j.width };
        let mut done = 0;
        while done < buf.len() {
            let at = off + done as u64;
            // the block that holds the peak: blocks without peaks have the same count before and after
            let k = j.before.partition_point(|&n| n * w <= at) - 1;
            let bytes = &self.arrays(m, k)?[array - 1];
            let from = (at - j.before[k] * w) as usize;
            let part = bytes.get(from..).filter(|p| !p.is_empty());
            let part = part.ok_or_else(|| Error::new("error.badIndex"))?;
            let n = part.len().min(buf.len() - done);
            buf[done..done + n].copy_from_slice(&part[..n]);
            done += n;
        }
        Ok(())
    }
}

impl<R: ReadAt> ReadAt for Peaks<'_, R> {
    fn read_at(&mut self, off: u64, buf: &mut [u8]) -> Result<()> {
        if off < MADE {
            return self.file.r.read_at(off, buf);
        }
        let end = off + buf.len() as u64;
        for m in 0..self.made.len() {
            let at = self.made[m].at;
            if let Some(i) = (0..4).find(|&i| at[i] <= off && off < at[i + 1] && end <= at[i + 1]) {
                return self.fill(m, i, off - at[i], buf);
            }
        }
        if buf.is_empty() {
            return Ok(());
        }
        Err(Error::new("error.badIndex"))
    }

    fn reader(&mut self) -> Option<(&mut dyn crate::readers::Reader, usize)> {
        self.file.r.reader()
    }
}
