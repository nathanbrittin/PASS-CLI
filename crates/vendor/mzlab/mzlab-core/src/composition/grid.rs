//! The grid of `compose`: the ranges of the elements other than C and H, narrowed to the parent formula and to the ion mass, then counted
//! against the limit, which gives the number of rows; then the walk over the rows that finds the C and H counts closing the mass. The mass cut,
//! the rows skipped as too heavy and the carbon runs drop only what could never be a hit, so they change no answer (`tests/composition_cut.rs`).

use super::{sym_mass, Ranges, MAX_GRID};
use crate::elements::Formula;
use crate::error::{Error, Result};

/// Narrows `els` to the parent and, with `limit` (ion mass + tolerance), to the mass, and gives the number of rows; a grid still over `MAX_GRID` is an error with its size and the limit.
pub(super) fn narrow(
    els: &mut Ranges,
    parent: Option<&Formula>,
    limit: Option<f64>,
) -> Result<u64> {
    if let Some(p) = parent {
        for (sym, r) in els.iter_mut() {
            let hi = p
                .iter()
                .find(|(e, _)| e == sym)
                .map_or(0, |(_, n)| *n as i64);
            *r = (r.0.min(hi), r.1.min(hi));
        }
        els.retain(|(_, r)| r.1 >= r.0);
    }
    let others = els.iter_mut().filter(|(s, _)| s != "C" && s != "H");
    let mut size: u64 = 1;
    for (sym, r) in others {
        // a row is a hit only if the ion mass minus its mass is at least -tolerance, and C and H only add mass: one atom more is kept for rounding
        let (m, top) = (
            sym_mass(sym),
            limit.map_or(f64::INFINITY, |l| (l / sym_mass(sym)).floor() + 1.0),
        );
        if m > 0.0 && top < r.1 as f64 {
            r.1 = (top as i64).max(r.0);
        }
        size = size.saturating_mul((r.1 - r.0 + 1) as u64);
    }
    if size > MAX_GRID {
        return Err(Error::new("err.comp.many")
            .with("n", size)
            .with("max", MAX_GRID));
    }
    Ok(size)
}

/// What the walk over the grid needs: the ion mass `t` and the tolerance in Da, the hydrogen mass, the C and H ranges, and the range and mass of
/// every other element in grid order.
pub(super) struct Walk<'a> {
    pub t: f64,
    pub tol_da: f64,
    pub mh: f64,
    pub c: (i64, i64),
    pub h: (i64, i64),
    pub ranges: &'a [(i64, i64)],
    pub masses: &'a [f64],
}

#[inline]
fn inner_bounds(
    base: f64,
    r_top: f64,
    tol_da: f64,
    inv_last: f64,
    inner: (i64, i64),
    fast: bool,
) -> (i64, i64) {
    if !fast || inv_last <= 0.0 {
        return inner;
    }
    let lo = (ceil_f((base - r_top) * inv_last) as i64)
        .saturating_sub(1)
        .max(inner.0);
    let hi = (floor_f((base + tol_da) * inv_last) as i64)
        .saturating_add(1)
        .min(inner.1);
    (lo, hi)
}

#[inline]
fn step_outer(
    w: &Walk,
    cur: &mut [i64],
    pre: &mut [f64],
    (low, hi): (&[f64], &[f64]),
    r_top: f64,
    fast: bool,
) -> bool {
    let last = w.ranges.len().saturating_sub(1);
    let mut d = last;
    while d > 0 {
        d -= 1;
        while cur[d] < w.ranges[d].1 {
            cur[d] += 1;
            for k in d..last {
                pre[k + 1] = pre[k] + cur[k] as f64 * w.masses[k];
            }
            if !fast {
                return true;
            }
            let rem = w.t - pre[d + 1];
            // Too heavy: every larger value of cur[d] is heavier still (1e-6 Da covers sum order).
            if rem - low[d + 1] < -w.tol_da - 1e-6 {
                break;
            }
            // Too light: keep advancing cur[d] (never reset it) until the subtree can reach r_top.
            if rem - hi[d + 1] <= r_top + 1e-6 {
                return true;
            }
        }
        cur[d] = w.ranges[d].0;
    }
    false
}

/// Streams hits `(carbons, hydrogens, mass error, other-element counts)` to `on_hit` in grid order with the last element stepping fastest.
/// With `fast`, out-of-range rows and subtrees (above `r_top` or below `-tol_da`) are skipped and only the carbon runs of `carbon_runs_with`
/// are tested; without it every row and every carbon count is tested, the reference of `tests/composition_cut.rs`.
pub(super) fn hits_each(w: &Walk, fast: bool, mut on_hit: impl FnMut(i64, i64, f64, &[i64])) {
    let (no, mh, tol_da) = (w.ranges.len(), w.mh, w.tol_da);
    let (inv_mh, inv_12) = (1.0 / mh, 1.0 / 12.0);
    let q = 12.0 * (mh - 1.0) * inv_mh;
    let cc = (q, 1.0 / q, tol_da * inv_mh + 1e-6, inv_mh);
    let (mut runs, last) = (Vec::new(), no.saturating_sub(1));
    let mut cur: Vec<i64> = w.ranges.iter().map(|r| r.0).collect();
    let mut pre = vec![0.0f64; no.max(1)];
    for k in 0..last {
        pre[k + 1] = pre[k] + cur[k] as f64 * w.masses[k];
    }
    let (mut low, mut hi) = (vec![0.0f64; no + 1], vec![0.0f64; no + 1]);
    for k in (0..no).rev() {
        low[k] = low[k + 1] + w.ranges[k].0 as f64 * w.masses[k];
        hi[k] = hi[k + 1] + w.ranges[k].1 as f64 * w.masses[k];
    }
    let (h_lo_m, h_hi_m) = (mh * w.h.0 as f64, mh * w.h.1 as f64);
    let (c_lo_f, c_hi_f) = (w.c.0 as f64, w.c.1 as f64);
    let r_top = h_hi_m + 12.0 * c_hi_f + tol_da;
    let inner = if no == 0 { (0, 0) } else { w.ranges[last] };
    let inv_last = if no > 0 && w.masses[last] > 0.0 {
        1.0 / w.masses[last]
    } else {
        0.0
    };
    let fast_runs = fast && tol_da < 0.25;
    loop {
        let base = w.t - pre[last];
        let (n_lo, n_hi) = inner_bounds(base, r_top, tol_da, inv_last, inner, fast && no > 0);
        for n in n_lo..=n_hi {
            let r = if no == 0 {
                w.t
            } else {
                cur[last] = n;
                w.t - (pre[last] + n as f64 * w.masses[last])
            };
            if r < -tol_da && fast {
                break;
            }
            if r >= -tol_da && r <= r_top {
                let clo = c_lo_f.max(ceil_f((r - h_hi_m - tol_da) * inv_12));
                let chi = c_hi_f.min(floor_f((r + tol_da - h_lo_m) * inv_12));
                carbon_runs_with(r, (clo, chi), cc, fast_runs, &mut runs);
                for cm in runs.iter().flat_map(|&(a, b)| a..=b) {
                    let rem = r - 12.0 * cm as f64;
                    let h_mid = even_f(rem * inv_mh) as i64;
                    for d in [-1i64, 0, 1] {
                        let h = h_mid + d;
                        let err = rem - h as f64 * mh;
                        if err.abs() <= tol_da && h >= w.h.0 && h <= w.h.1 {
                            on_hit(cm, h, err, &cur);
                        }
                    }
                }
            }
        }
        if !step_outer(w, &mut cur, &mut pre, (&low, &hi), r_top, fast) {
            return;
        }
    }
}

/// The carbon counts of one grid row worth the hydrogen test, as rising runs, using precomputed `(q, 1/q, w, 1/m_H)` constants.
/// The margin keeps the runs a superset of the hits of the full loop, and the runs never overlap, so the hits come in the same order
/// (`Opts::uncut` runs the full loop; `tests/composition_cut.rs`).
#[inline]
fn carbon_runs_with(
    r: f64,
    (clo, chi): (f64, f64),
    (q, iq, w, inv_mh): (f64, f64, f64, f64),
    fast_runs: bool,
    out: &mut Vec<(i64, i64)>,
) {
    out.clear();
    if clo > chi {
        return;
    }
    if !fast_runs {
        out.push((clo as i64, chi as i64));
        return;
    }
    let g0 = r * inv_mh;
    // the margin `w` covers every rounding here (the products by 1 / m_H and 1 / q included); the divisions by constants leave the row loop
    let (mut j, jhi) = (ceil_f(g0 + q * clo - w), floor_f(g0 + q * chi + w));
    while j <= jhi {
        let a = ceil_f((j - g0 - w) * iq).max(clo);
        let b = floor_f((j - g0 + w) * iq).min(chi);
        if a <= b {
            out.push((a as i64, b as i64));
        }
        j += 1.0;
    }
}

/// 1.5 * 2^52: adding and taking it away again rounds a float of magnitude under 2^51 to the nearest whole number, ties to even.
const MAGIC: f64 = 6_755_399_441_055_744.0;

/// `x.round_ties_even()` without the library call (x86-64 has no rounding instruction before SSE4.1, and the grid rounds per row): the same
/// value for every `x` (a zero may come out as +0), through `MAGIC` under 2^51 and the library above it.
fn even_f(x: f64) -> f64 {
    if x.abs() < 2_251_799_813_685_248.0 {
        (x + MAGIC) - MAGIC
    } else {
        x.round_ties_even()
    }
}

/// `x.ceil()`, as `even_f`.
fn ceil_f(x: f64) -> f64 {
    let y = even_f(x);
    if y < x {
        y + 1.0
    } else {
        y
    }
}

/// `x.floor()`, as `even_f`.
fn floor_f(x: f64) -> f64 {
    let y = even_f(x);
    if y > x {
        y - 1.0
    } else {
        y
    }
}

#[cfg(test)]
#[path = "grid_tests.rs"]
mod tests;
