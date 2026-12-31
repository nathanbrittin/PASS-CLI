//! TIC and XIC over parsed spectra, as `Item.total` / `PeakTable.xic` of the Python engine (the sums are done in `f64`).

use crate::mzml::Spectrum;

/// (RT in minutes, summed intensity) of the scans of one MS level; scans without peaks count 0.
pub fn tic<'a>(spectra: impl IntoIterator<Item = &'a Spectrum>, level: u8) -> (Vec<f64>, Vec<f64>) {
    spectra
        .into_iter()
        .filter(|s| s.level == level)
        .map(|s| (s.rt, s.intensity.iter().map(|&v| v as f64).sum::<f64>()))
        .unzip()
}

/// Sum of the intensities with `lo <= m/z <= hi` in every scan of one level (the peaks of a scan are sorted by m/z or not: both work).
pub fn xic<'a>(
    spectra: impl IntoIterator<Item = &'a Spectrum>,
    level: u8,
    lo: f64,
    hi: f64,
) -> (Vec<f64>, Vec<f64>) {
    spectra
        .into_iter()
        .filter(|s| s.level == level)
        .map(|s| {
            let y: f64 =
                s.mz.iter()
                    .zip(&s.intensity)
                    .filter(|(m, _)| **m >= lo && **m <= hi)
                    .map(|(_, &i)| i as f64)
                    .sum();
            (s.rt, y)
        })
        .unzip()
}

/// True when the Python engine reads the file with the "low" mass profile (unit resolution: m/z with 3 decimals, centroids binned by
/// 0.1 Da): no Orbitrap or time-of-flight component in the instrument and no Thermo filter string starting with FTMS, TOFMS or ASTMS.
/// (Python also calls "high resolution" an unknown analyzer whose scans declare a resolving power of 10000 or more; the reader does
/// not keep that number, so such a file is not recognised here.)
pub fn is_unit_resolution<'a>(
    analyzers: &[String],
    spectra: impl IntoIterator<Item = &'a Spectrum>,
) -> bool {
    let hr_part = analyzers.iter().any(|a| {
        a.contains("orbitrap")
            || a.contains("time-of-flight")
            || a.contains("time of flight")
            || a.contains("cyclotron")
    });
    let hr_filter = spectra.into_iter().any(|s| {
        let t = s.filter.split(' ').next().unwrap_or("").to_uppercase();
        t == "FTMS" || t == "TOFMS" || t == "ASTMS"
    });
    !hr_part && !hr_filter
}

/// The running sums of one cell of merged peaks. Its m/z is the intensity-weighted mean while the summed intensity is positive; with a
/// summed intensity of zero or below (zero-padded profile data, baseline-subtracted data) no weight is meaningful, so the m/z is the
/// plain mean of the m/z of the cell and always lies inside the cell.
#[derive(Clone, Copy, Default)]
pub(crate) struct Acc {
    pub sy: f64,
    smy: f64,
    sm: f64,
    n: f64,
}

impl Acc {
    pub(crate) fn add(&mut self, v: f64, m: f64) {
        self.sy += v;
        self.smy += v * m;
        self.sm += m;
        self.n += 1.0;
    }
    pub(crate) fn mz(&self) -> f64 {
        if self.sy > 0.0 {
            self.smy / self.sy
        } else {
            self.sm / self.n
        }
    }
}

/// Bins of `bin_da` Da, as `Item.scans` does for unit-resolution centroids: peaks with the same `floor(m/z / bin_da)` merge into one
/// (summed intensity, intensity-weighted m/z), in increasing cell order.
pub fn bin_centroids(mz: &[f64], inten: &[f32], bin_da: f64) -> (Vec<f64>, Vec<f64>) {
    use std::collections::BTreeMap;
    if let Some(out) = bin_ascending(mz, inten, bin_da) {
        return out;
    }
    let mut cells: BTreeMap<i64, Acc> = BTreeMap::new();
    for (&m, &i) in mz.iter().zip(inten) {
        cells
            .entry((m / bin_da).floor() as i64)
            .or_default()
            .add(i as f64, m);
    }
    cells.values().map(|a| (a.mz(), a.sy)).unzip()
}

/// The cells of `bin_centroids` when `mz` is ascending and `bin > 0` (else `None`): the cells come one after the other, each summed in the
/// order of its peaks, so the result is the map's to the bit without one. `hrscans` bins its scans with it too.
pub(crate) fn bin_ascending<T: Copy + Into<f64>>(
    mz: &[f64],
    y: &[T],
    bin: f64,
) -> Option<(Vec<f64>, Vec<f64>)> {
    if !(bin > 0.0 && mz.windows(2).all(|w| w[0] <= w[1])) {
        return None;
    }
    let key = |m: f64| (m / bin).floor() as i64;
    let mut out = (Vec::new(), Vec::new());
    let mut push = |a: Acc| {
        out.0.push(a.mz());
        out.1.push(a.sy);
    };
    let mut cur: Option<(i64, Acc)> = None;
    for (m, v) in mz.iter().zip(y) {
        let (k, v) = (key(*m), (*v).into());
        match &mut cur {
            Some((ck, e)) if *ck == k => e.add(v, *m),
            _ => {
                if let Some((_, e)) = cur.take() {
                    push(e);
                }
                let mut e = Acc::default();
                e.add(v, *m);
                cur = Some((k, e));
            }
        }
    }
    if let Some((_, e)) = cur {
        push(e);
    }
    Some(out)
}

/// At most two points per pixel column (the lowest and the highest y of the column, in x order) for drawing; `x` is increasing.
/// Returns the kept indices. With `px == 0` or few points everything is kept.
pub fn minmax_indices(x: &[f64], y: &[f64], px: usize) -> Vec<usize> {
    let n = x.len();
    if px == 0 || n <= 2 * px {
        return (0..n).collect();
    }
    let (x0, x1) = (x[0], x[n - 1]);
    let span = (x1 - x0).max(1e-300);
    let col = |v: f64| (((v - x0) / span * px as f64) as usize).min(px - 1);
    let mut out = Vec::with_capacity(2 * px);
    let mut i = 0;
    while i < n {
        let c = col(x[i]);
        let (mut lo, mut hi) = (i, i);
        let mut j = i;
        while j < n && col(x[j]) == c {
            if y[j] < y[lo] {
                lo = j;
            }
            if y[j] > y[hi] {
                hi = j;
            }
            j += 1;
        }
        let (a, b) = if lo <= hi { (lo, hi) } else { (hi, lo) };
        out.push(a);
        if b != a {
            out.push(b);
        }
        i = j;
    }
    out
}

#[cfg(test)]
#[path = "analysis_tests.rs"]
mod tests;
