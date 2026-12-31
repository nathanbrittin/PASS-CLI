//! Arithmetic of the ion map (RT × m/z) that needs no file: the grid of the session, the m/z cells of a region, the constant background,
//! the tolerant difference and the groups of marked points. Ports of `Session.grid`, `map_cells`, `subtract_constant`, `diff_tolerant`,
//! `rt_groups` of `mzlab/explore.py`, in the same order of operations (numpy float32 sums are pairwise).

/// The common RT × m/z grid of the maps of a session (`Session.grid`).
#[derive(Clone, Copy, Debug)]
pub struct Grid {
    pub rt0: f64,
    pub rt1: f64,
    pub nrt: usize,
    pub mz0: f64,
    pub dmz: f64,
    pub nmz: usize,
}

/// Python's `round()`: halves go to the even number.
pub fn py_round(x: f64) -> f64 {
    if (x - x.trunc()).abs() == 0.5 {
        2.0 * (x / 2.0).round()
    } else {
        x.round()
    }
}

/// `Session.grid` from the RT limits (min and max of every file) and the m/z limits of the tables; `hr` = some file is read as high resolution.
pub fn session_grid(rts: &[f64], mzs: &[f64], hr: bool) -> Grid {
    if rts.is_empty() || mzs.is_empty() {
        return Grid { rt0: 0.0, rt1: 1.0, nrt: 1, mz0: 0.0, dmz: 1.0, nmz: 1 };
    }
    let lo = |v: &[f64]| v.iter().copied().fold(f64::INFINITY, f64::min);
    let hi = |v: &[f64]| v.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let rt0 = lo(rts).floor();
    let rt1 = hi(rts).ceil().max(rt0 + 1.0); // scans of one whole minute, as the only one of a direct infusion at 0: an axis still needs a width
    let nrt = py_round((rt1 - rt0) / 0.04).clamp(50.0, 600.0) as usize;
    let mz0 = lo(mzs).floor() - if hr { 0.0 } else { 0.2 };
    let nmz = ((hi(mzs) - mz0) / 1.0 + 1e-9).ceil().max(1.0) as usize;
    Grid { rt0, rt1, nrt, mz0, dmz: 1.0, nmz }
}

/// `map_cells` for low resolution: when the cells are wider than 0.5 Da they are whole numbers of nominal masses `[n - 0.2; n + 0.8]`.
pub fn map_cells(mz0: f64, mz1: f64, nmz: usize) -> (f64, f64, usize) {
    let nmz = nmz.max(1);
    if (mz1 - mz0) / nmz as f64 >= 0.5 {
        let lo = (mz0 + 0.2).floor() - 0.2;
        let hi = (mz1 + 0.2).ceil() - 0.2;
        let w = ((hi - lo) / nmz as f64).ceil().max(1.0);
        let n = ((hi - lo) / w - 1e-9).ceil();
        return (lo, lo + w * n, n as usize);
    }
    (mz0, mz1, nmz)
}

/// `map_cells` for high resolution: never more cells than the instrument tells apart (cells of 3 ppm); returns the number of cells.
pub fn map_cells_hr(mz0: f64, mz1: f64, nmz: usize, log: bool) -> usize {
    let top = if log && mz0 > 0.0 { libm::log(mz1 / mz0) / libm::log1p(3e-6f64) } else { (mz1 - mz0) / (mz1 * 3e-6) };
    (top.ceil().max(1.0) as usize).min(nmz.max(1)).max(1)
}

/// `subtract_constant`: the background of each m/z column taken away from a map (rows = RT), what is below it stays 0.
pub fn subtract_constant(m: &[f32], nmz: usize, bg: &[f32]) -> Vec<f32> {
    m.iter().enumerate().map(|(i, &v)| (v - bg[i % nmz]).max(0.0)).collect()
}

/// `diff_tolerant` with scale factors `fa` and `fb` applied on the fly: `a * fa - widen(b * fb, w, wm)`.
/// Uses one full-size buffer plus a single-row scratch buffer instead of five full maps.
pub(crate) fn diff_tolerant_scaled(
    a: &[f32],
    fa: f32,
    b: &[f32],
    fb: f32,
    (nrt, nmz): (usize, usize),
    (w, wm): (usize, usize),
) -> Vec<f32> {
    if nrt == 0 || nmz == 0 {
        return Vec::new();
    }
    let mut out = vec![0.0f32; a.len()];
    // Pass 1: widen b * fb along RT into `out`.
    if w == 0 || nrt <= 1 {
        for (dst, &v) in out.iter_mut().zip(b) {
            *dst = v * fb;
        }
    } else {
        for j in 0..nmz {
            for r in 0..nrt {
                let (lo, hi) = (r.saturating_sub(w), (r + w).min(nrt - 1));
                let m = (lo..=hi)
                    .map(|k| b[k * nmz + j] * fb)
                    .fold(f32::NEG_INFINITY, f32::max);
                out[r * nmz + j] = m;
            }
        }
    }
    // Pass 2: widen along m/z one row at a time and subtract from `a * fa` in place.
    if wm == 0 || nmz <= 1 {
        for (dst, &av) in out.iter_mut().zip(a) {
            *dst = av * fa - *dst;
        }
    } else {
        let mut row_buf = vec![0.0f32; nmz];
        for r in 0..nrt {
            let start = r * nmz;
            let row = &mut out[start..start + nmz];
            row_buf.copy_from_slice(row);
            for (c, dst) in row.iter_mut().enumerate() {
                let (lo, hi) = (c.saturating_sub(wm), (c + wm).min(nmz - 1));
                let m = row_buf[lo..=hi]
                    .iter()
                    .copied()
                    .fold(f32::NEG_INFINITY, f32::max);
                *dst = a[start + c] * fa - m;
            }
        }
    }
    out
}

/// `diff_tolerant`: A − B where B is replaced by its local maximum over ±`w` rows (RT) and ±`wm` columns (m/z; high resolution only).
pub fn diff_tolerant(a: &[f32], b: &[f32], nrt: usize, nmz: usize, w: usize, wm: usize) -> Vec<f32> {
    diff_tolerant_scaled(a, 1.0, b, 1.0, (nrt, nmz), (w, wm))
}

/// Base64-encode little-endian `f32` values using a small stack buffer instead of a full-size byte copy.
pub(crate) fn f32_b64(a: &[f32]) -> String {
    use base64::Engine as _;
    // 768 f32s = 3072 bytes (exact multiple of 3 -> no mid-stream '=' padding).
    const CHUNK: usize = 768;
    let mut out = String::with_capacity((a.len() * 4).div_ceil(3) * 4);
    let mut buf = [0u8; CHUNK * 4];
    for chunk in a.chunks(CHUNK) {
        let n = chunk.len() * 4;
        for (dst, v) in buf[..n].chunks_exact_mut(4).zip(chunk) {
            dst.copy_from_slice(&v.to_le_bytes());
        }
        base64::engine::general_purpose::STANDARD.encode_string(&buf[..n], &mut out);
    }
    out
}

#[test]
fn f32_b64_matches_one_shot_encoding() {
    use base64::Engine as _;
    for n in [0usize, 1, 2, 3, 767, 768, 769, 1537] {
        let a: Vec<f32> = (0..n).map(|i| i as f32 * 0.25 - 10.0).collect();
        let bytes: Vec<u8> = a.iter().flat_map(|v| v.to_le_bytes()).collect();
        assert_eq!(f32_b64(&a), base64::engine::general_purpose::STANDARD.encode(&bytes), "n={n}");
    }
}

/// `ndarray.sum()` of a contiguous float32 array: pairwise in float32, blocks of 8 accumulators (as `stats::psum`, in single precision).
pub fn psum32(a: &[f32]) -> f32 {
    let n = a.len();
    if n < 8 {
        return a.iter().fold(0.0, |r, v| r + v);
    }
    if n <= 128 {
        let mut r: [f32; 8] = a[..8].try_into().unwrap();
        let mut i = 8;
        while i + 8 <= n - n % 8 {
            for k in 0..8 {
                r[k] += a[i + k];
            }
            i += 8;
        }
        let mut res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
        while i < n {
            res += a[i];
            i += 1;
        }
        return res;
    }
    let mut n2 = n / 2;
    n2 -= n2 % 8;
    psum32(&a[..n2]) + psum32(&a[n2..])
}

/// `np.median(full, axis=0)` of a row-major `rows × nmz` float32 matrix (the mean of the two middle values in single precision).
pub fn median_cols(full: &[f32], rows: usize, nmz: usize) -> Vec<f32> {
    let mut buf = Vec::with_capacity(rows);
    (0..nmz)
        .map(|j| median_of_buf((0..rows).map(|r| full[r * nmz + j]), &mut buf))
        .collect()
}

/// The median of one column using a reusable `f32` scratch buffer (order-preserving with `f64::total_cmp`).
pub(crate) fn median_of_buf(column: impl Iterator<Item = f32>, buf: &mut Vec<f32>) -> f32 {
    buf.clear();
    buf.extend(column);
    if buf.is_empty() {
        return 0.0;
    }
    let (rows, half) = (buf.len(), buf.len() / 2);
    let (low, mid, _) = buf.select_nth_unstable_by(half, f32::total_cmp);
    let mid = *mid;
    match low.iter().max_by(|a, b| a.total_cmp(b)) {
        Some(below) if rows.is_multiple_of(2) => (*below + mid) / 2.0,
        _ => mid,
    }
}

/// A marked point with its measures (`map_measure`) and, after `rt_groups`, its group and its m/z offset from the strongest one.
#[derive(Clone, Debug)]
pub struct Point {
    pub rt: f64,
    pub mz: f64,
    pub ia: f64,
    pub ib: Option<f64>,
    pub sn: Option<f64>,
    pub g: usize,
    pub dm: f64,
}

/// `rt_groups`: points whose apexes are within ±`tol` minutes chain into one group (1, 2, ... in RT order).
pub fn rt_groups(points: &mut [Point], tol: f64) {
    let rts: Vec<f64> = points.iter().map(|p| p.rt).collect();
    let order = crate::specpeaks::order_by_f64(&rts, false);
    let (mut g, mut last) = (0, None::<f64>);
    for &i in &order {
        if last.is_none_or(|l| points[i].rt - l > tol) {
            g += 1;
        }
        points[i].g = g;
        last = Some(points[i].rt);
    }
    for k in 1..=g {
        let mem: Vec<usize> = (0..points.len()).filter(|&i| points[i].g == k).collect();
        let top = mem.iter().fold(mem[0], |t, &i| if points[i].ia > points[t].ia { i } else { t });
        let tmz = points[top].mz;
        for &i in &mem {
            points[i].dm = points[i].mz - tmz;
        }
    }
}

#[cfg(test)]
#[path = "mapgrid_tests.rs"]
mod tests;
