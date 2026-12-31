//! The peak measures the page asks for a trace it already holds (`qualita.js`, `window.QUALITA`): quality, detection, one-click integration, edges,
//! labels, the tallest point, the flat window and the background (APP-ENGINE-WASM-GAP). One body for both halves: the site calls them through the
//! exports of `mzlab-wasm` (`peaks-worker.js`), the app through `rpc` op `peaks` (`crates/mzlab-desktop/src/rpc_peaks.rs`), so the numbers are one.
//! Each writes into `out` and returns how many values or records it wrote, as the `.wasm` exports always did.

use crate::{peak_labels, peakq, peaks};

/// Numbers per peak written by `detect_peaks`: apex, lo, hi (indices), area, height, S/N, points, gaussian, asymmetry (NaN), noise score.
pub const PEAK_FIELDS: usize = 10;
/// Numbers per label written by `label_peaks`: apex index, RT, height, S/N.
pub const LABEL_FIELDS: usize = 4;

fn put_peak(rt: &[f64], y: &[f64], noise: f64, p: &peaks::Peak, out: &mut [f64]) {
    let q = peakq::quality(rt, y, p.lo, p.hi, noise);
    out[..PEAK_FIELDS].copy_from_slice(&[
        p.apex_i as f64,
        p.lo as f64,
        p.hi as f64,
        p.area,
        p.height,
        p.snr,
        p.n_scans as f64,
        q.gaussian,
        q.asymmetry.unwrap_or(f64::NAN),
        q.noise_score,
    ]);
}

/// Peaks of a trace (RT in minutes, intensities) into `out` as records of `PEAK_FIELDS` numbers, highest first. `mode` 0 = CWT,
/// 1 = prominence + local minimum. Returns the number of peaks written (those that fit).
pub fn detect_peaks(rt: &[f64], y: &[f64], mode: u8, out: &mut [f64]) -> u32 {
    let n = rt.len().min(y.len());
    let (rt, y) = (&rt[..n], &y[..n]);
    let found = if mode == 1 {
        peakq::detect_prominence(
            rt,
            y,
            peakq::ProminenceParams {
                local_snr: 5.0,
                ..Default::default()
            },
        )
    } else {
        peaks::detect_peaks(rt, y, peaks::Params::default())
    };
    let noise = peaks::noise_level(y);
    let room = out.len() / PEAK_FIELDS;
    for (i, p) in found.iter().take(room).enumerate() {
        put_peak(rt, y, noise, p, &mut out[i * PEAK_FIELDS..]);
    }
    found.len().min(room) as u32
}

/// Every peak whose apex is between `x0` and `x1` (minutes), by RT, into `out` as `[lo, hi, baseline at lo, baseline at hi, area]` (indices,
/// counts, counts x s; counts x min when `area_unit` is 1, as `mzlab-cli peak auto --set area_unit=min`): the one-click integration of
/// high-resolution traces (`peakq_auto`). `smooth` = Savitzky-Golay window of the apex picking (points), `snr` = prominence over the noise
/// (`AutoParams::from_dialog`). Returns the number of peaks written.
#[allow(clippy::too_many_arguments)]
pub fn auto_integrate(
    rt: &[f64],
    y: &[f64],
    x0: f64,
    x1: f64,
    smooth: u32,
    snr: f64,
    area_unit: f64,
    out: &mut [f64],
) -> u32 {
    let p = crate::peakq_auto::AutoParams::from_dialog(smooth as usize, snr);
    let found = crate::peakq_auto::auto_integrate(rt, y, x0, x1, p);
    let room = out.len() / 5;
    let f = crate::area_unit::AreaUnit::from_number(Some(area_unit)).factor();
    for (i, k) in found.iter().take(room).enumerate() {
        out[5 * i..5 * i + 5].copy_from_slice(&[
            k.lo as f64,
            k.hi as f64,
            k.base_lo,
            k.base_hi,
            k.area * f,
        ]);
    }
    found.len().min(room) as u32
}

/// Limits (min) of the peak at time `at` on a low-resolution trace into `out[0..2]` (`peakq_lr`, the page's `autoEdges`): `params` = the 5 numbers
/// of `LrParams::from_dialog`. Returns 2, or 0 when the peak is under the S/N threshold or the arguments do not fit.
pub fn lr_edges(rt: &[f64], y: &[f64], at: f64, mrm: bool, params: &[f64], out: &mut [f64]) -> u32 {
    let Some(pk) = crate::peakq_lr::LrParams::from_dialog(params) else {
        return 0;
    };
    let n = rt.len().min(y.len());
    if out.len() < 2 || n == 0 {
        return 0;
    }
    match crate::peakq_lr::lr_edges(&rt[..n], &y[..n], at, 0.0, mrm, &pk) {
        Some((a, b)) => {
            out[0] = a;
            out[1] = b;
            2
        }
        None => 0,
    }
}

/// Quality of the peak between the indices `lo` and `hi` of a trace: `[gaussian, asymmetry (NaN = not measurable), noise score]` into `out`;
/// the noise of the whole trace is worked out here. Returns 3, or 0 if the arguments do not fit.
pub fn peak_quality(rt: &[f64], y: &[f64], lo: u32, hi: u32, out: &mut [f64]) -> u32 {
    let n = rt.len().min(y.len());
    if out.len() < 3 || lo as usize >= hi as usize || hi as usize >= n {
        return 0;
    }
    let q = peakq::quality(
        &rt[..n],
        &y[..n],
        lo as usize,
        hi as usize,
        peaks::noise_level(&y[..n]),
    );
    out[..3].copy_from_slice(&[q.gaussian, q.asymmetry.unwrap_or(f64::NAN), q.noise_score]);
    3
}

/// The peaks of a trace that deserve a label (`peak_labels::select`): records of `LABEL_FIELDS` numbers by increasing RT; returns how many fit in `out`.
/// `skip_ends`: chromatograms (RT in minutes) leave out the solvent front and the end of the run; false for a spectrum.
pub fn label_peaks(
    rt: &[f64],
    y: &[f64],
    max_n: u32,
    rel_min: f64,
    snr_min: f64,
    skip_ends: bool,
    out: &mut [f64],
) -> u32 {
    let found = peak_labels::select(rt, y, max_n as usize, rel_min, snr_min, skip_ends);
    let room = out.len() / LABEL_FIELDS;
    for (i, l) in found.iter().take(room).enumerate() {
        out[i * LABEL_FIELDS..(i + 1) * LABEL_FIELDS].copy_from_slice(&[
            l.apex_i as f64,
            l.rt,
            l.height,
            l.snr,
        ]);
    }
    found.len().min(room) as u32
}

/// The steadiest flat window of a trace (`chrom_background::flat_window`): `[first index, end index (exclusive), median]` into `out`.
/// `win_frac` = window width as a fraction of the run (0 = the default), `min_pts` = smallest window (0 = the default). Returns 3, or 0 when the trace is too short.
pub fn flat_window(y: &[f64], win_frac: f64, min_pts: u32, out: &mut [f64]) -> u32 {
    let mut p = crate::chrom_background::BackgroundParams::default();
    if win_frac > 0.0 {
        p.win_frac = win_frac;
    }
    if min_pts > 0 {
        p.min_pts = min_pts as usize;
    }
    match (
        crate::chrom_background::flat_window(y, &p),
        out.get_mut(..3),
    ) {
        (Some((s, e, m)), Some(o)) => {
            o.copy_from_slice(&[s as f64, e as f64, m]);
            3
        }
        _ => 0,
    }
}

/// Background correction of a chromatogram trace (`trace_fondo::apply`): `params` = `[mode, w, zd (NaN = default), a0, a1, b0, b1]` (mode 1 auto, 2 mean, 3 median, 4 line; mode 5 polynomial reads `[5, order, percent below, tolerance]`, mode 6 arPLS `[6, lam, ratio]`).
/// `out` = 8 header values, then the corrected `y` (never clipped): `[has levels, level, level 2 (NaN), has baseline, baseline min, baseline max, zone end (NaN), 0]`.
/// Returns 1, or 0 when no background applies (mode none, trace too short, `out` too small).
pub fn trace_fondo(x: &[f64], y: &[f64], params: &[f64], out: &mut [f64]) -> u32 {
    use crate::{trace_fondo::apply, trace_fondo_spec::from_slice};
    let Some(c) = from_slice(params).and_then(|f| apply(x, y, &f)) else {
        return 0;
    };
    let Some((head, body)) = out
        .split_at_mut_checked(8)
        .filter(|(_, b)| b.len() >= c.y.len())
    else {
        return 0;
    };
    let l = c.levels;
    let b = c.baseline;
    head.copy_from_slice(&[
        l.is_some() as u8 as f64,
        l.map_or(f64::NAN, |l| l.0),
        l.and_then(|l| l.1).unwrap_or(f64::NAN),
        b.is_some() as u8 as f64,
        b.map_or(f64::NAN, |b| b.0),
        b.map_or(f64::NAN, |b| b.1),
        c.zone_end.unwrap_or(f64::NAN),
        0.0,
    ]);
    body[..c.y.len()].copy_from_slice(&c.y);
    1
}

/// End (min from the first scan) of the solvent front of a trace (`trace_fondo::front`), NaN when there is none.
pub fn fondo_front(x: &[f64], y: &[f64]) -> f64 {
    crate::trace_fondo::front(x, y).unwrap_or(f64::NAN)
}
