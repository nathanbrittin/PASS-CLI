//! Regions of interest and ion traces from the `.mzidx`: a port of `ionfamily.build_rois` and `ionfamily.extract_trace` of the Python engine
//! (the reference: same assignments, same running means, same sums in the same order). The peaks of the window are read from the index in
//! m/z order, put in order of scan by a stable counting sort (so inside a scan they stay in m/z order, like `np.argsort(kind="stable")`)
//! and walked scan after scan, as centWave does.

use crate::error::{Error, Result};
use crate::idxread::{Index, ReadAt};

/// Dense extraction of an RT window: `x` is `n_roi` rows of `n_scans` intensities.
#[derive(Debug, Clone, Default)]
pub struct Window {
    pub rt: Vec<f64>,
    pub mz: Vec<f64>,
    pub x: Vec<f64>,
    pub n_scans: usize,
    pub scan_lo: usize,
    pub mz_lo: Option<f64>,
    pub mz_hi: Option<f64>,
    pub n_peaks: u64,
}

impl Window {
    pub fn n_roi(&self) -> usize {
        self.mz.len()
    }
}

fn lower(a: &[f64], v: f64) -> usize {
    a.partition_point(|x| *x < v)
}
fn upper(a: &[f64], v: f64) -> usize {
    a.partition_point(|x| *x <= v)
}

/// The peaks of a run of scans, by scan: those of scan `s` are `off[s]..off[s + 1]`, in m/z order.
struct Peaks {
    off: Vec<usize>,
    mz: Vec<f64>,
    y: Vec<f64>,
}

fn zeros(n: usize) -> Result<Vec<f64>> {
    let mut v = Vec::new();
    v.try_reserve_exact(n).map_err(|_| Error::memory_budget())?;
    v.resize(n, 0.0);
    Ok(v)
}

/// The peaks of scans `lo..hi`, by scan (stable): two passes over the index, count and place.
fn peaks_of<R: ReadAt>(idx: &mut Index<R>, si: usize, lo: usize, hi: usize) -> Result<Peaks> {
    let all = idx.sections[si].n_peaks;
    let n = hi - lo;
    let mut off = vec![0usize; n + 1];
    idx.each_peak(si, 0, all, |p, _m, _y| {
        if p >= lo && p < hi {
            off[p - lo + 1] += 1;
        }
    })?;
    for i in 0..n {
        off[i + 1] += off[i];
    }
    let (mut mz, mut y) = (zeros(off[n])?, zeros(off[n])?);
    let mut fill = off.clone();
    idx.each_peak(si, 0, all, |p, m, it| {
        if p >= lo && p < hi {
            let k = fill[p - lo];
            mz[k] = m;
            y[k] = it;
            fill[p - lo] += 1;
        }
    })?;
    Ok(Peaks { off, mz, y })
}

/// A centroid given to a region.
struct Hit {
    roi: usize,
    scan: usize,
    y: f64,
    mz: f64,
}

/// The regions as they grow, scan after scan: running mean m/z, number of scans and last scan of each, and the centroids in the order they were given.
#[derive(Default)]
struct Rois {
    mz: Vec<f64>,
    count: Vec<i64>,
    last: Vec<i64>,
    hits: Vec<Hit>,
}

impl Rois {
    /// The centroids `pm`/`py` of scan `s`: each goes to the nearest active region within `tol`, or starts one. Only the strongest centroid of a
    /// region moves its mean.
    fn scan(&mut self, s: usize, pm: &[f64], py: &[f64], tol: f64, max_gap: i64) {
        let m = pm.len();
        let mut assigned = vec![0usize; m];
        let mut extra = vec![false; m];
        let mut near = vec![false; m];
        let n_roi = self.mz.len();
        let min_last = s as i64 - max_gap - 1;
        let mut act: Vec<usize> = (0..n_roi).filter(|&r| self.last[r] >= min_last).collect();
        if !act.is_empty() {
            crate::sortc::by(&mut act, |&p, &q| self.mz[p].total_cmp(&self.mz[q]));
            let am: Vec<f64> = act.iter().map(|&r| self.mz[r]).collect();
            let last = am.len() - 1;
            for i in 0..m {
                let j = lower(&am, pm[i]);
                let jl = j.saturating_sub(1).min(last);
                let jr = j.min(last);
                let (dl, dr) = ((pm[i] - am[jl]).abs(), (pm[i] - am[jr]).abs());
                assigned[i] = act[if dl <= dr { jl } else { jr }];
                near[i] = dl.min(dr) <= tol;
            }
            let mut order: Vec<usize> = (0..m).filter(|&i| near[i]).collect();
            // stable, strongest first: the first centroid of each region is the one that counts
            crate::sortc::by(&mut order, |&p, &q| py[q].total_cmp(&py[p]));
            let mut seen: Vec<usize> = Vec::new();
            for i in order {
                extra[i] = seen.contains(&assigned[i]);
                if !extra[i] {
                    seen.push(assigned[i]);
                }
            }
        }
        // a centroid within tol of an active region never starts a new one
        for i in (0..m).filter(|&i| !near[i]) {
            assigned[i] = self.mz.len();
            self.mz.push(pm[i]);
            self.count.push(0);
            self.last.push(-1_000_000_000);
        }
        for i in (0..m).filter(|&i| !extra[i]) {
            let r = assigned[i];
            let c = self.count[r] as f64;
            self.mz[r] = (self.mz[r] * c + pm[i]) / (c + 1.0);
            self.count[r] += 1;
        }
        for i in 0..m {
            self.last[assigned[i]] = s as i64;
            self.hits.push(Hit {
                roi: assigned[i],
                scan: s,
                y: py[i],
                mz: pm[i],
            });
        }
    }

    /// The regions with at least `min_scans` scans, by m/z: their centres and the dense rows of `n` scans.
    fn dense(&self, n: usize, min_scans: i64, f4: bool) -> Result<(Vec<f64>, Vec<f64>)> {
        let mut good = 0usize;
        let row_of: Vec<Option<usize>> = self
            .count
            .iter()
            .map(|&c| {
                (c >= min_scans).then(|| {
                    good += 1;
                    good - 1
                })
            })
            .collect();
        let mut x = zeros(good * n)?;
        let mut wsum = vec![0.0f64; good];
        for h in &self.hits {
            let Some(g) = row_of[h.roi] else { continue };
            x[g * n + h.scan] += h.y;
            // the weight of the centre is a product of two stored values: float32 for a float32 table
            wsum[g] += if f4 {
                ((h.mz as f32) * (h.y as f32)) as f64
            } else {
                h.mz * h.y
            };
        }
        let row = |g: usize| &x[g * n..(g + 1) * n];
        let centre: Vec<f64> = (0..good)
            .map(|g| wsum[g] / row(g).iter().sum::<f64>().max(1e-12))
            .collect();
        let mut ord: Vec<usize> = (0..good).collect();
        crate::sortc::by(&mut ord, |&p, &q| centre[p].total_cmp(&centre[q]));
        let mut xs = Vec::with_capacity(x.len());
        for &g in &ord {
            xs.extend_from_slice(row(g));
        }
        Ok((ord.iter().map(|&g| centre[g]).collect(), xs))
    }
}

/// `ionfamily.build_rois` on the section `si` of the index (the table of one level and polarity).
#[allow(clippy::too_many_arguments)]
pub fn build_rois<R: ReadAt>(
    idx: &mut Index<R>,
    si: usize,
    rt0: f64,
    rt1: f64,
    tol: f64,
    min_scans: i64,
    max_gap: i64,
    mz_range: Option<(f64, f64)>,
    min_int: f64,
) -> Result<Window> {
    let rt_all = idx.arrays(si)?.rt.clone();
    let f4 = idx.sections[si].f4;
    let lo = lower(&rt_all, rt0);
    let hi = upper(&rt_all, rt1).max(lo);
    let n = hi - lo;
    let empty = Window {
        rt: rt_all[lo..hi].to_vec(),
        n_scans: n,
        scan_lo: lo,
        ..Default::default()
    };
    if n == 0 || idx.sections[si].n_peaks == 0 {
        return Ok(empty);
    }
    let Peaks { off, mz, y } = peaks_of(idx, si, lo, hi)?;
    let (rlo, rhi) = match mz_range {
        // a Python float against a float32 array is read as float32
        Some((a, b)) if f4 => (Some(a as f32 as f64), Some(b as f32 as f64)),
        Some((a, b)) => (Some(a), Some(b)),
        None => (None, None),
    };
    let keep = |i: usize| {
        y[i] > min_int && rlo.is_none_or(|a| mz[i] >= a) && rhi.is_none_or(|b| mz[i] <= b)
    };
    let mut rois = Rois::default();
    for s in 0..n {
        let (pm, py): (Vec<f64>, Vec<f64>) = (off[s]..off[s + 1])
            .filter(|&i| keep(i))
            .map(|i| (mz[i], y[i]))
            .unzip();
        if !pm.is_empty() {
            rois.scan(s, &pm, &py, tol, max_gap);
        }
    }
    if rois.hits.is_empty() {
        return Ok(empty);
    }
    let (centre, x) = rois.dense(n, min_scans, f4)?;
    Ok(Window {
        mz: centre,
        x,
        mz_lo: Some(mz.iter().copied().fold(f64::INFINITY, f64::min)),
        mz_hi: Some(mz.iter().copied().fold(f64::NEG_INFINITY, f64::max)),
        n_peaks: rois.hits.len() as u64,
        ..empty
    })
}

/// `ionfamily.extract_trace`: `(rt, intensity)` of one ion, the sum of the centroids within `mz ± tol` per scan, in the window (all the run if `None`).
pub fn extract_trace<R: ReadAt>(
    idx: &mut Index<R>,
    si: usize,
    mz: f64,
    tol: f64,
    window: Option<(f64, f64)>,
) -> Result<(Vec<f64>, Vec<f64>)> {
    let a = idx.search(si, mz - tol, false)?;
    let b = idx.search(si, mz + tol, true)?;
    let n = idx.sections[si].n_scans;
    let y = if b <= a {
        vec![0.0; n]
    } else {
        idx.sum_window(si, a, b)?
    };
    let rt = idx.arrays(si)?.rt.clone();
    Ok(match window {
        None => (rt, y),
        Some((t0, t1)) => {
            let (i0, i1) = (lower(&rt, t0), upper(&rt, t1));
            (rt[i0..i1.max(i0)].to_vec(), y[i0..i1.max(i0)].to_vec())
        }
    })
}
