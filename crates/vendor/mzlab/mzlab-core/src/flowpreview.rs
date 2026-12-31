//! The Preview of Flow before Start (`flowpreview/1`, issue FLOW-PREVIEW-CHANGES): what differs between files, read from their indexes alone.
//! A file becomes sparse cells of 0.05 min × 5 ppm (unit resolution: 1 Da, `[n - 0.2; n + 0.8)`), each the maximum of its peaks. Two files are compared
//! cell by cell against the other one widened by ±0.10 min and ±5 ppm, on one scale and one noise floor; a change is a connected group of cells.
//! Numbers only: the page and the CLI write no verdict. The rules and their thresholds: `docs/agenti/flow-preview.md`.

use std::sync::Arc;

use crate::error::Result;
use crate::idxread::ReadAt;
use crate::routes::Routes;

/// The cell of an RT bin and an m/z bin in one key, RT first, so the keys sort by time.
const SH: u32 = 20;
const MASK: u64 = (1 << SH) - 1;
const RT_CELL: f64 = 0.05;
const PPM_CELL: f64 = 5e-6;
/// The lowest m/z of the log axis at high resolution; a peak below it, or past the 20 bits of the key, is not mapped.
const MZ_BASE: f64 = 50.0;
/// A change needs this many times the noise floor, and this ratio over the other file.
const FLOOR_TIMES: f32 = 10.0;
const RATIO: f32 = 10.0;
/// A group of cells is a change from this many RT cells and cells on.
const MIN_EXTENT: u64 = 3;
const MIN_CELLS: usize = 4;
/// The list of changes of an answer keeps this many of each sign, the tallest first; the counts are of all.
pub(crate) const KEEP: usize = 300;

/// The sparse map of a file: keys in order, the maximum of each cell.
#[derive(Debug, Default)]
pub struct Cells {
    pub hr: bool,
    keys: Vec<u64>,
    vals: Vec<f32>,
}

impl Cells {
    /// The cells of peaks `(rt in min, m/z, intensity)`; a later peak in the same cell only counts if it is taller.
    pub fn from_peaks(hr: bool, peaks: impl IntoIterator<Item = (f64, f64, f64)>) -> Cells {
        let mut acc = std::collections::HashMap::<u64, f32>::new();
        let step = libm::log1p(PPM_CELL);
        for (rt, mz, y) in peaks {
            let m = if hr {
                libm::floor(libm::log(mz / MZ_BASE) / step)
            } else {
                libm::floor(mz + 0.2)
            };
            if !(0.0..MASK as f64).contains(&m) || rt < 0.0 || y.is_nan() || y <= 0.0 {
                continue;
            }
            let key = ((libm::floor(rt / RT_CELL) as u64) << SH) | m as u64;
            let v = acc.entry(key).or_insert(0.0);
            *v = v.max(y as f32);
        }
        let mut cells: Vec<(u64, f32)> = acc.into_iter().collect();
        crate::sortc::slice_by_key(&mut cells, |c| c.0);
        Cells {
            hr,
            keys: cells.iter().map(|c| c.0).collect(),
            vals: cells.iter().map(|c| c.1).collect(),
        }
    }
    pub fn len(&self) -> usize {
        self.keys.len()
    }
    pub fn is_empty(&self) -> bool {
        self.keys.is_empty()
    }
}

/// The median of the non-zero cells: what a cell of noise reaches.
fn floor_of(v: &[f32]) -> f32 {
    let mut x: Vec<f32> = v.iter().copied().filter(|&y| y > 0.0).collect();
    if x.is_empty() {
        return 1.0;
    }
    let mid = x.len() / 2;
    *x.select_nth_unstable_by(mid, f32::total_cmp).1
}

/// For each key of `q` (sorted) the maximum of `b` within ±`dr` RT cells and ±`dm` m/z cells: one pass of two pointers for each shift.
fn widen_lookup(b: &Cells, q: &[u64], dr: i64, dm: i64) -> Vec<f32> {
    let mut out = vec![0.0f32; q.len()];
    for a in -dr..=dr {
        for m in -dm..=dm {
            let shift = (a << SH) + m;
            let mut j = 0;
            for (i, &k) in q.iter().enumerate() {
                let want = (k as i64 + shift) as u64;
                while j < b.keys.len() && b.keys[j] < want {
                    j += 1;
                }
                if j < b.keys.len() && b.keys[j] == want && b.vals[j] > out[i] {
                    out[i] = b.vals[j];
                }
            }
        }
    }
    out
}

/// A change: a group of cells that one file has and the other lacks.
#[derive(Clone, Debug)]
pub struct Blob {
    pub cells: usize,
    pub rt: f64,
    pub rt0: f64,
    pub rt1: f64,
    pub mz: f64,
    pub height: f64,
}

/// The 8-connected groups of the selected cells (`keys` sorted) that are wide enough in RT and big enough.
fn blobs(hr: bool, keys: &[u64], vals: &[f32]) -> Vec<Blob> {
    let n = keys.len();
    let mut parent: Vec<usize> = (0..n).collect();
    fn root(p: &mut [usize], mut i: usize) -> usize {
        while p[i] != i {
            p[i] = p[p[i]];
            i = p[i];
        }
        i
    }
    for (i, &k) in keys.iter().enumerate() {
        for (a, m) in [(0i64, 1i64), (1, -1), (1, 0), (1, 1)] {
            let want = (k as i64 + (a << SH) + m) as u64;
            if let Ok(j) = keys.binary_search(&want) {
                let (x, y) = (root(&mut parent, i), root(&mut parent, j));
                if x != y {
                    parent[x.max(y)] = x.min(y);
                }
            }
        }
    }
    let mut groups = std::collections::BTreeMap::<usize, Vec<usize>>::new();
    for i in 0..n {
        let r = root(&mut parent, i);
        groups.entry(r).or_default().push(i);
    }
    let step = libm::log1p(PPM_CELL);
    let mut out = Vec::new();
    for ix in groups.values() {
        let rts: Vec<u64> = ix.iter().map(|&i| keys[i] >> SH).collect();
        let (lo, hi) = (
            *rts.iter().min().unwrap_or(&0),
            *rts.iter().max().unwrap_or(&0),
        );
        if hi - lo + 1 < MIN_EXTENT || ix.len() < MIN_CELLS {
            continue;
        }
        let top = ix
            .iter()
            .copied()
            .reduce(|t, i| if vals[i] > vals[t] { i } else { t })
            .unwrap_or(ix[0]);
        let mb = (keys[top] & MASK) as f64;
        let mean = rts.iter().sum::<u64>() as f64 / rts.len() as f64;
        out.push(Blob {
            cells: ix.len(),
            rt: (mean + 0.5) * RT_CELL,
            rt0: lo as f64 * RT_CELL,
            rt1: (hi + 1) as f64 * RT_CELL,
            mz: if hr {
                MZ_BASE * libm::exp((mb + 0.5) * step)
            } else {
                mb
            },
            height: vals[top] as f64,
        });
    }
    // the tallest first; equal heights in time order
    crate::sortc::slice_by(&mut out, |a, b| {
        b.height.total_cmp(&a.height).then(a.rt.total_cmp(&b.rt))
    });
    out
}

/// What `b` has that `a` lacks and the other way, on one scale.
#[derive(Debug, Default)]
pub struct Changes {
    /// The factor that brings `b` to the scale of `a`: the median ratio of the cells strong in both, 1 below 200 of them.
    pub scale: f64,
    pub shared: usize,
    pub more: Vec<Blob>,
    pub less: Vec<Blob>,
}

/// The changes of `a` against `b`: `more` = in `a` and not in `b`, `less` = in `b` and not in `a`.
pub fn compare(a: &Cells, b: &Cells) -> Changes {
    if a.is_empty() || b.is_empty() {
        return Changes {
            scale: 1.0,
            ..Changes::default()
        };
    }
    let dm = if a.hr { 1 } else { 0 };
    let (fa, fb) = (floor_of(&a.vals), floor_of(&b.vals));
    let wb = widen_lookup(b, &a.keys, 2, dm);
    let strong: Vec<f32> = (0..a.len())
        .filter(|&i| a.vals[i] > 20.0 * fa && wb[i] > 20.0 * fb)
        .map(|i| a.vals[i] / wb[i])
        .collect();
    let shared = strong.len();
    let s = if shared >= 200 {
        let mut r = strong;
        let mid = r.len() / 2;
        (*r.select_nth_unstable_by(mid, f32::total_cmp).1).clamp(0.25, 4.0)
    } else {
        1.0
    };
    // one floor for both directions, the higher: what is under the noise of the noisier file is not a change
    let fc = fa.max(s * fb);
    let pick = |keys: &[u64], vals: &[f32], other: &[f32], gate: f32| -> (Vec<u64>, Vec<f32>) {
        let mut k = Vec::new();
        let mut v = Vec::new();
        for i in 0..keys.len() {
            if vals[i] >= FLOOR_TIMES * fc && vals[i] > RATIO * other[i].max(gate) {
                k.push(keys[i]);
                v.push(vals[i]);
            }
        }
        (k, v)
    };
    let (up_k, up_v) = pick(
        &a.keys,
        &a.vals,
        &wb.iter().map(|x| s * x).collect::<Vec<_>>(),
        s * fb,
    );
    let wa = widen_lookup(a, &b.keys, 2, dm);
    let scaled: Vec<f32> = b.vals.iter().map(|x| x * s).collect();
    let (dn_k, dn_v) = pick(&b.keys, &scaled, &wa, fa);
    Changes {
        scale: s as f64,
        shared,
        more: blobs(a.hr, &up_k, &up_v),
        less: blobs(a.hr, &dn_k, &dn_v),
    }
}

impl<R: ReadAt> Routes<R> {
    /// The cells of the MS1 scans of the file (cached for the next question); `None` when it has none.
    pub fn preview_cells(&mut self) -> Result<Option<Arc<Cells>>> {
        let hr = self.idx.hr1();
        if let Some((h, c)) = &self.preview
            && *h == hr
        {
            return Ok(Some(c.clone()));
        }
        let Some(si) = self.idx.section_of(1, self.pol) else {
            return Ok(None);
        };
        let n = self.idx.sections[si].n_peaks;
        if n == 0 || self.idx.sections[si].n_scans == 0 {
            return Ok(None);
        }
        let rt = self.idx.arrays(si)?.rt.clone();
        let mut peaks = Vec::new();
        self.idx
            .each_peak(si, 0, n, |p, mz, y| peaks.push((rt[p], mz, y)))?;
        let cells = Arc::new(Cells::from_peaks(hr, peaks));
        self.preview = Some((hr, cells.clone()));
        Ok(Some(cells))
    }

    /// The total signal of the MS1 scans (counts) and the number of scans.
    pub fn preview_signal(&mut self) -> Result<Option<(f64, usize)>> {
        let Some(si) = self.idx.section_of(1, self.pol) else {
            return Ok(None);
        };
        let a = self.idx.arrays(si)?;
        Ok(Some((a.sumint.iter().sum::<f64>(), a.rt.len())))
    }

    /// The trace of the ion `mz ± tol` of the MS1 scans: RT in min and counts.
    pub fn preview_trace(&mut self, mz: f64, tol: f64) -> Result<(Vec<f64>, Vec<f64>)> {
        self.xic_raw(mz, tol, 1)
    }
}

pub use crate::flowpreview_plan::{plan, route, Part, Plan};

#[cfg(test)]
#[path = "flowpreview_tests.rs"]
mod tests;
