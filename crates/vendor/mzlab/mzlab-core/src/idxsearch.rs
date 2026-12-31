//! Search in the m/z array of an index: the element at a position, the range of a section and `np.searchsorted`, through the fence and the block cache.

use crate::error::Result;
use crate::idxread::{Index, ReadAt, BLOCK};

/// One element of the m/z array as `f64`: 4 bytes are the `f32` of a high-resolution survey (widened exactly), else 8 bytes of `f64`.
fn widen(c: &[u8]) -> f64 {
    match *c {
        [a, b, c, d] => f64::from(f32::from_le_bytes([a, b, c, d])),
        _ => f64::from_le_bytes(c.try_into().unwrap_or_default()),
    }
}

impl<R: ReadAt> Index<R> {
    /// The bytes of block `blk` of the m/z array, read into the block cache when they are not there, marked as just used; with the width
    /// of an element. A run asks once per block, not once per element.
    fn mz_block(&mut self, si: usize, blk: u64) -> Result<(&[u8], usize)> {
        let s = &self.sections[si];
        let (w, off) = (if s.f4 { 4 } else { 8 }, s.off[7]);
        let n = s.n_peaks;
        let at = self
            .cache
            .iter()
            .position(|c| c.0 == si && c.1 == 7 && c.2 == blk);
        let at = match at {
            Some(p) => p,
            None => {
                let first = blk * BLOCK;
                let cnt = (n - first).min(BLOCK) as usize;
                let mut b = vec![0u8; cnt * w];
                self.bytes(off + first * w as u64, &mut b)?;
                if self.cache.len() >= 8 {
                    // the least recently used block, not the first read: the blocks of a search stay while a window is read
                    if let Some(old) = (0..self.cache.len()).min_by_key(|&k| self.cache[k].4) {
                        self.cache.remove(old);
                    }
                }
                self.cache.push((si, 7, blk, b, 0));
                self.cache.len() - 1
            }
        };
        Ok((self.touch_block(at), w))
    }

    /// Element `i` of the m/z array (as `f64`; the `f32` of a high-resolution survey is widened exactly), through the block cache.
    pub(crate) fn mz_at(&mut self, si: usize, i: u64) -> Result<f64> {
        let (b, w) = self.mz_block(si, i / BLOCK)?;
        let k = (i % BLOCK) as usize * w;
        Ok(widen(&b[k..k + w]))
    }

    /// The m/z of the peaks `a..b` appended to `out`, through the block cache: a slab copies each run while it searches it, so the run is not
    /// read again with the intensities.
    pub fn mz_into(&mut self, si: usize, a: u64, b: u64, out: &mut Vec<f64>) -> Result<()> {
        // steps of an eighth, not doubling: a slab holds about its peaks (wasm memory never shrinks)
        let need = (b.saturating_sub(a) as usize).max(out.len() / 8);
        out.try_reserve_exact(need)
            .map_err(|_| crate::error::Error::memory_budget())?;
        let mut i = a;
        while i < b {
            let blk = i / BLOCK;
            let end = b.min((blk + 1) * BLOCK);
            let (bytes, w) = self.mz_block(si, blk)?;
            let part = &bytes[(i % BLOCK) as usize * w..(end - blk * BLOCK) as usize * w];
            out.extend(part.chunks_exact(w).map(widen));
            i = end;
        }
        Ok(())
    }

    /// Lowest and highest m/z of a section (`mz[0]`, `mz[-1]` of its peak table), None when it has no peaks.
    pub fn mz_range(&mut self, si: usize) -> Result<Option<(f64, f64)>> {
        let n = self.sections[si].n_peaks;
        if n == 0 {
            return Ok(None);
        }
        Ok(Some((self.mz_at(si, 0)?, self.mz_at(si, n - 1)?)))
    }

    /// How many blocks start with an m/z for which `pred` holds, from the fence of the section; `None` when the section has no usable fence
    /// (no peaks, or a `n_fence` that is not the number of blocks: the caller then searches the whole array).
    fn fence_blocks(&mut self, si: usize, pred: impl Fn(f64) -> bool) -> Result<Option<usize>> {
        if self.fences[si].is_none() {
            let s = &self.sections[si];
            let (w, n_f) = (if s.f4 { 4 } else { 8 }, s.n_fence);
            let ok = s.n_peaks > 0 && n_f as u64 == s.n_peaks.div_ceil(BLOCK) && n_f <= 1 << 24;
            let mut fence = Vec::new();
            if ok {
                let mut b = vec![0u8; n_f * w];
                self.bytes(s.off[6], &mut b)?;
                crate::idxcheck::sum(&self.crcs, si, 6, &b)?;
                fence = b.chunks_exact(w).map(widen).collect();
            }
            self.fences[si] = Some(fence);
        }
        let f = self.fences[si].as_deref().unwrap_or_default();
        Ok((!f.is_empty()).then(|| f.partition_point(|&x| pred(x))))
    }

    /// `np.searchsorted(mz, v, side)` where `v` has the dtype of the array (a high-resolution survey compares in `f32`).
    pub fn search(&mut self, si: usize, v: f64, right: bool) -> Result<u64> {
        let v = if self.sections[si].f4 {
            v as f32 as f64
        } else {
            v
        };
        let n = self.sections[si].n_peaks;
        let pred = |x: f64| if right { x <= v } else { x < v };
        let (mut lo, mut hi) = (0u64, n);
        // the fence (first m/z of every block) says which one block holds the answer: one read instead of ~log2(n/16384)
        if let Some(k) = self.fence_blocks(si, pred)? {
            if k == 0 {
                return Ok(0);
            }
            (lo, hi) = ((k as u64 - 1) * BLOCK + 1, (k as u64 * BLOCK).min(n));
        }
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            let x = self.mz_at(si, mid)?;
            if pred(x) {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        Ok(lo)
    }

    /// Resolve every boundary in a non-decreasing slice `vals`, pinning each m/z block once.
    /// Produces the exact same indices as calling `self.search(si, v, right)` for each `v`.
    pub(crate) fn search_sorted(
        &mut self,
        si: usize,
        vals: &[f64],
        right: bool,
        out: &mut Vec<u64>,
    ) -> Result<()> {
        out.clear();
        out.reserve(vals.len());
        let f4 = self.sections[si].f4;
        let n = self.sections[si].n_peaks;
        if vals.is_empty() || n == 0 {
            out.resize(vals.len(), 0);
            return Ok(());
        }
        let _ = self.fence_blocks(si, |_| false)?;
        let n_fence = self.fences[si].as_deref().map_or(0, |f| f.len());
        let mut lo_hint = 0u64;
        let mut i = 0usize;
        while i < vals.len() {
            let v = if f4 { vals[i] as f32 as f64 } else { vals[i] };
            let (mut lo, mut hi) = (lo_hint, n);
            if n_fence > 0 {
                let k = self.fences[si]
                    .as_deref()
                    .unwrap_or_default()
                    .partition_point(|&x| if right { x <= v } else { x < v });
                if k == 0 {
                    out.push(0);
                    i += 1;
                    continue;
                }
                lo = ((k as u64 - 1) * BLOCK + 1).max(lo_hint);
                hi = (k as u64 * BLOCK).min(n);
            }
            if lo < hi && lo / BLOCK == (hi - 1) / BLOCK {
                let (next_i, next_lo) =
                    self.search_in_block(si, f4, right, &vals[i..], (lo, hi), out)?;
                i += next_i;
                lo_hint = next_lo;
            } else {
                while lo < hi {
                    let mid = lo + (hi - lo) / 2;
                    let x = self.mz_at(si, mid)?;
                    if if right { x <= v } else { x < v } {
                        lo = mid + 1;
                    } else {
                        hi = mid;
                    }
                }
                out.push(lo);
                lo_hint = lo;
                i += 1;
            }
        }
        Ok(())
    }

    fn search_in_block(
        &mut self,
        si: usize,
        f4: bool,
        right: bool,
        vals: &[f64],
        (lo, hi): (u64, u64),
        out: &mut Vec<u64>,
    ) -> Result<(usize, u64)> {
        let blk = lo / BLOCK;
        let blk_start = blk * BLOCK;
        let n = self.sections[si].n_peaks;
        let (bytes, w) = self.mz_block(si, blk)?;
        let mut cur_lo = (lo - blk_start) as usize;
        let max_pos = ((hi - blk_start) as usize).min(bytes.len() / w);
        let last = widen(&bytes[(max_pos - 1) * w..max_pos * w]);
        let pred = |x: f64, v: f64| if right { x <= v } else { x < v };
        let mut taken = 0usize;
        let mut lo_hint = lo;
        while taken < vals.len() {
            let v = if f4 {
                vals[taken] as f32 as f64
            } else {
                vals[taken]
            };
            if pred(last, v) {
                lo_hint = hi;
                if hi == n || hi < (blk + 1) * BLOCK {
                    out.push(hi);
                    taken += 1;
                    continue;
                }
                break;
            }
            let (mut a, mut b) = (cur_lo, max_pos);
            while a < b {
                let mid = a + (b - a) / 2;
                let x = widen(&bytes[mid * w..mid * w + w]);
                if pred(x, v) {
                    a = mid + 1;
                } else {
                    b = mid;
                }
            }
            let pos = blk_start + a as u64;
            out.push(pos);
            cur_lo = a;
            lo_hint = pos;
            taken += 1;
        }
        Ok((taken, lo_hint))
    }
}
