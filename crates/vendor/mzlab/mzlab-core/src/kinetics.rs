//! Behaviour of an ion across samples at different treatment times, compared with the parent: a port of `ionfamily.kinetics`
//! (rank correlations, first-order decay, formation-decay A -> B -> C, residual bootstrap, AICc). Few points: every number comes
//! with its uncertainty and a warning.

use crate::json::Value;
use crate::jsonb::{floats, int, msg, Obj};
use crate::rng::Pcg64;
use crate::stats::{kendall_tau, perm_pvalue, psum, theil_sen, wspearman, Stat};
use crate::tracestat::{argmin, geomspace, percentile};

pub mod probe;
pub mod tmax;

fn sum_sq(a: impl Iterator<Item = f64>) -> f64 {
    psum(&a.map(|v| v * v).collect::<Vec<_>>())
}

/// What the grid searches of one fit write over and over (a bootstrap runs tens of thousands of them): the profile of a constant, the
/// terms of a sum, and the scale and sse of every constant of the grid in hand.
#[derive(Default)]
struct Work {
    e: Vec<f64>,
    w: Vec<f64>,
    scale: Vec<f64>,
    sse: Vec<f64>,
}

/// `psum` of the terms, laid out in `w` first (the pairwise sum reads them all).
fn psum_of(w: &mut Vec<f64>, terms: impl Iterator<Item = f64>) -> f64 {
    w.clear();
    w.extend(terms);
    psum(w)
}

/// The closed-form scale and the sse of the profile `e` whose sum of squares is `ee`.
fn row(e: &[f64], ee: f64, yy: &[f64], clamp0: bool, w: &mut Vec<f64>) -> (f64, f64) {
    let mut a = psum_of(w, e.iter().zip(yy).map(|(a, b)| a * b)) / ee.max(1e-300);
    if clamp0 {
        a = a.max(0.0);
    }
    (a, psum_of(w, yy.iter().zip(e).map(|(y, v)| y - a * v).map(|r| r * r)))
}

/// `row` of the profile `shape(k)`, left in `wk.e`.
fn row_at(k: f64, yy: &[f64], shape: Shape, clamp0: bool, wk: &mut Work) -> (f64, f64) {
    shape(k, &mut wk.e);
    let ee = psum_of(&mut wk.w, wk.e.iter().map(|v| v * v));
    row(&wk.e, ee, yy, clamp0, &mut wk.w)
}

/// Writes a profile over the buffer.
type Shape<'a> = &'a dyn Fn(f64, &mut Vec<f64>);
/// Writes the derivative of a profile with its constant over the buffer; the profile is given.
type Slope<'a> = &'a dyn Fn(f64, &[f64], &mut Vec<f64>);

/// The constants worked on together: the compiler turns a loop over them into vector instructions, of any width.
const LANES: usize = 8;
type Lanes = [f64; LANES];

/// `psum` of `n` terms for `LANES` profiles at once: every lane adds its terms in the order of `psum`, so it ends with the same bits.
/// Up to 128 terms, as one block of `psum`.
#[inline(always)]
fn psum_lanes(n: usize, term: impl Fn(usize) -> Lanes) -> Lanes {
    let add = |r: &mut Lanes, v: Lanes| r.iter_mut().zip(v).for_each(|(r, v)| *r += v);
    if n < 8 {
        let mut r = [0.0; LANES];
        (0..n).for_each(|i| add(&mut r, term(i)));
        return r;
    }
    let mut r: [Lanes; 8] = std::array::from_fn(&term);
    let whole = n - n % 8;
    (8..whole).for_each(|i| add(&mut r[i % 8], term(i)));
    let mut res = std::array::from_fn(|l| {
        ((r[0][l] + r[1][l]) + (r[2][l] + r[3][l])) + ((r[4][l] + r[5][l]) + (r[6][l] + r[7][l]))
    });
    (whole..n).for_each(|i| add(&mut res, term(i)));
    res
}

/// The constants of a grid with their profiles and the sums of squares of these: they depend on the times only, so a fit and its bootstrap share them.
/// The profiles lie in blocks of `LANES` constants, one row of a block per time; the last block repeats the last constant.
struct Grid {
    ks: Vec<f64>,
    e: Vec<Vec<Lanes>>,
    ee: Vec<f64>,
}

impl Grid {
    fn new(ks: Vec<f64>, shape: Shape) -> Self {
        let (mut w, mut e, mut ee) = (Vec::new(), Vec::new(), Vec::new());
        let blocks = ks.chunks(LANES).map(|ks| {
            let mut block: Vec<Lanes> = Vec::new();
            for l in 0..LANES {
                if let Some(&k) = ks.get(l) {
                    shape(k, &mut e);
                    ee.push(psum_of(&mut w, e.iter().map(|v| v * v)));
                }
                block.resize(e.len(), [0.0; LANES]);
                block.iter_mut().zip(&e).for_each(|(b, v)| b[l] = *v);
            }
            block
        });
        let blocks = blocks.collect();
        Self { ks, e: blocks, ee }
    }

    /// `row` of every constant of the grid, into `scale` and `sse`.
    fn rows(&self, yy: &[f64], clamp0: bool, wk: &mut Work) {
        wk.scale.clear();
        wk.sse.clear();
        for (e, ee) in self.e.iter().zip(self.ee.chunks(LANES)) {
            let (a, sse) = if yy.len() <= 128 {
                let mut a = psum_lanes(yy.len(), |i| e[i].map(|v| v * yy[i]));
                for (a, ee) in a.iter_mut().zip(ee) {
                    *a /= ee.max(1e-300);
                    if clamp0 {
                        *a = a.max(0.0);
                    }
                }
                let sse = psum_lanes(yy.len(), |i| {
                    std::array::from_fn(|l| {
                        let r = yy[i] - a[l] * e[i][l];
                        r * r
                    })
                });
                (a, sse)
            } else {
                let mut out = ([0.0; LANES], [0.0; LANES]);
                for (l, ee) in ee.iter().enumerate() {
                    wk.e.clear();
                    wk.e.extend(e.iter().map(|v| v[l]));
                    (out.0[l], out.1[l]) = row(&wk.e, *ee, yy, clamp0, &mut wk.w);
                }
                out
            };
            wk.scale.extend_from_slice(&a[..ee.len()]);
            wk.sse.extend_from_slice(&sse[..ee.len()]);
        }
    }
}

/// Best `(scale, constant, sse)` for the profiles `shape(k)` with the closed-form scale per k: the best of the grid, then the zero of the
/// slope of the sse between its two neighbours (`slope` is the derivative of the profile with k). A grid alone gives k in steps, and a bootstrap
/// of small residuals then falls on one point: an interval of zero width (#6943).
fn solve(grid: &Grid, yy: &[f64], shape: Shape, slope: Slope, clamp0: bool, wk: &mut Work) -> (f64, f64, f64) {
    grid.rows(yy, clamp0, wk);
    let (i, ks) = (argmin(&wk.sse), &grid.ks);
    let best = (wk.scale[i], ks[i], wk.sse[i]);
    let (mut lo, mut hi) = (ks[i.saturating_sub(1)], ks[(i + 1).min(ks.len() - 1)]);
    let mut d = Vec::new();
    // half the derivative of the sse: rising after the minimum
    let mut rise = |k: f64, wk: &mut Work| {
        let (a, _) = row_at(k, yy, shape, clamp0, wk);
        slope(k, &wk.e, &mut d);
        let (e, w) = (&wk.e, &mut wk.w);
        psum_of(w, yy.iter().zip(e).zip(&d).map(|((y, v), d)| -a * (y - a * v) * d))
    };
    if !(rise(lo, wk) < 0.0 && rise(hi, wk) > 0.0) {
        return best;
    }
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if hi - lo <= 1e-13 * hi {
            break;
        }
        if rise(mid, wk) < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let k = 0.5 * (lo + hi);
    let (a, sse) = row_at(k, yy, shape, clamp0, wk);
    if sse <= best.2 {
        (a, k, sse)
    } else {
        best
    }
}

/// The precision of a solved constant that the intervals allow for, as a share of it: exact data have residuals of rounding only.
const SOLVED: f64 = 1e-9;

/// The 95 % interval of the constants of a bootstrap.
fn interval(ks: &[f64]) -> Value {
    floats(&[percentile(ks, 2.5) * (1.0 - SOLVED), percentile(ks, 97.5) * (1.0 + SOLVED)])
}

/// `k span` of the slowest constant the grids hold: a product with it does not decay within the series.
const SLOWEST: f64 = 1e-3;

/// Does the constant `k` of a fit on the times `t` sit at the slow end of the grid? The time of the maximum then follows the grid, not the data.
pub fn at_slowest(t: &[f64], k: f64) -> bool {
    let last = t.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    k * (last - earliest(t)) <= SLOWEST * (1.0 + 1e-6)
}

/// The falls `k dt` over the shortest interval between two times that the grids must reach: under 1 % is left after it.
const FASTEST: f64 = 5.0;

/// `n` constants from `SLOWEST / span` to `50 / span`, continued with the same ratio up to `FASTEST` over the shortest interval: with uneven times
/// (minutes and then one day) a constant read from the first points is far above `50 / span`.
fn rate_grid(t: &[f64], n: usize) -> Vec<f64> {
    let mut s = t.to_vec();
    crate::sortc::by(&mut s, f64::total_cmp);
    let span = s.last().zip(s.first()).map_or(0.0, |(b, a)| b - a).max(1e-9);
    let step = s.windows(2).map(|w| w[1] - w[0]).filter(|d| *d > 1e-6 * span).fold(span, f64::min);
    let mut ks = geomspace(SLOWEST / span, 50.0 / span, n);
    let ratio = ks[n - 1] / ks[n - 2];
    let mut k = ks[n - 1];
    while k < FASTEST / step {
        k *= ratio;
        ks.push(k);
    }
    ks
}

fn decay_shape(t: &[f64], k: f64, e: &mut Vec<f64>) {
    e.clear();
    e.extend(t.iter().map(|x| libm::exp(-k * x)));
}

fn decay_grid(t: &[f64]) -> Grid {
    let mut ks = vec![0.0];
    ks.extend(rate_grid(t, 160));
    Grid::new(ks, &|k, e| decay_shape(t, k, e))
}

fn solve_decay(t: &[f64], yy: &[f64], first: &Grid, wk: &mut Work) -> (f64, f64, f64) {
    let slope = |_: f64, e: &[f64], d: &mut Vec<f64>| {
        d.clear();
        d.extend(t.iter().zip(e).map(|(x, e)| -x * e));
    };
    solve(first, yy, &|k, e| decay_shape(t, k, e), &slope, false, wk)
}

/// Residual bootstrap: what `solve` returns for `n_boot` resamples of the residuals of `fit` against `y` (one copy for every model).
fn bootstrap(y: &[f64], fit: &[f64], n_boot: usize, seed: u32, solve: &mut dyn FnMut(&[f64]) -> f64) -> Vec<f64> {
    let res: Vec<f64> = y.iter().zip(fit).map(|(a, b)| a - b).collect();
    let mut rng = Pcg64::new(seed);
    (0..n_boot)
        .map(|_| {
            let yb: Vec<f64> = rng.choice_replace(res.len(), res.len()).iter().zip(fit).map(|(&i, f)| f + res[i]).collect();
            solve(&yb)
        })
        .collect()
}

/// `k t` of the first time from which time 0 cannot be the start of the reaction: ln(1e10), a parent already ten decades down at its first point.
const LATE: f64 = 23.025850929940457;

/// The time the curve of a series counts from: 0, or the first time `start` when `k start` passes `LATE` (what was there at 0 has no meaning then, and
/// overflows a double at last). A fit that does not count from 0 says so in `t_zero`.
fn zero_of(start: f64, k: f64) -> f64 {
    if k * start > LATE {
        start
    } else {
        0.0
    }
}

fn earliest(t: &[f64]) -> f64 {
    t.iter().copied().fold(f64::INFINITY, f64::min)
}

/// `o` with `t_zero` when the curve does not count from 0.
fn with_zero(o: Obj, zero: f64) -> Obj {
    if zero > 0.0 {
        o.n("t_zero", zero)
    } else {
        o
    }
}

/// First-order decay `y = A exp(-k t)`, `k >= 0`, with residual-bootstrap 95% interval of `k`.
/// The curve is solved from the first time on (`exp(-k t)` of a series that starts late is 0 in a double) and `A` is taken back to time 0, or given at
/// the first time (`t_zero`, see `zero_of`).
pub fn fit_decay(t: &[f64], y: &[f64], n_boot: usize, seed: u32) -> Value {
    let start = earliest(t);
    let from_start: Vec<f64> = t.iter().map(|x| x - start).collect();
    let t = from_start.as_slice();
    let (first, mut wk) = (decay_grid(t), Work::default());
    let (a, k, sse) = solve_decay(t, y, &first, &mut wk);
    let fit: Vec<f64> = t.iter().map(|x| a * libm::exp(-k * x)).collect();
    let ks = bootstrap(y, &fit, n_boot, seed, &mut |yb| solve_decay(t, yb, &first, &mut wk).1);
    let zero = zero_of(start, k);
    let o = Obj::new()
        .n("A", a * libm::exp(k * (start - zero)))
        .n("k", k)
        .n("sse", sse)
        .n("half_life", if k > 0.0 { std::f64::consts::LN_2 / k } else { f64::INFINITY })
        .i("n", t.len() as i64)
        .b("reliable", t.len() >= 5)
        .put("k_ci", interval(&ks));
    with_zero(o, zero).done()
}

/// `k1 / (k2 - k1) (e^{-k1 t} - e^{-k2 t})` (`k1 t e^{-k1 t}` when `k2 = k1`), written over `e`; the difference goes through `expm1`, so it keeps
/// its digits when the two constants are close.
fn consecutive_shape(t: &[f64], k1: f64, k2: f64, e: &mut Vec<f64>) {
    let d = k2 - k1;
    e.clear();
    if d == 0.0 {
        e.extend(t.iter().map(|x| k1 * x * libm::exp(-k1 * x)));
    } else {
        let slow = k1.min(k2);
        e.extend(t.iter().map(|x| -k1 / d.abs() * libm::exp(-slow * x) * libm::expm1(-d.abs() * x)));
    }
}

/// The derivative of `consecutive_shape` with `k2`: `k1 t^2 e^{-k1 t} g(u)` with `u = (k2 - k1) t` and `g(u) = (e^{-u} (1 + u) - 1) / u^2`, a series near 0.
fn consecutive_slope(t: &[f64], k1: f64, k2: f64, d: &mut Vec<f64>) {
    d.clear();
    d.extend(t.iter().map(|x| {
        let u = (k2 - k1) * x;
        let end = libm::exp(-k1 * x);
        if u.abs() < 1e-3 {
            k1 * x * x * end * (-0.5 + u / 3.0 - u * u / 8.0)
        } else {
            k1 * x * x * (libm::exp(-k2 * x) * (1.0 + u) - end) / (u * u)
        }
    }));
}

fn solve_consecutive(t: &[f64], k1: f64, k2s: &Grid, yy: &[f64], wk: &mut Work) -> (f64, f64, f64) {
    solve(k2s, yy, &|k2, e| consecutive_shape(t, k1, k2, e), &|k2, _, d| consecutive_slope(t, k1, k2, d), true, wk)
}

/// Formation-decay of an intermediate B in A -> B -> C with `k1` known (the decay of the parent), scale and `k2` free.
/// A series that starts too late for `k1` counts from its first time (`t_zero`, see `zero_of`): from 0 every `exp(-k1 t)` is 0 or noise.
pub fn fit_consecutive(t: &[f64], y: &[f64], k1: f64, n_boot: usize, seed: u32) -> (Obj, f64) {
    let zero = zero_of(earliest(t), k1);
    let from_zero: Vec<f64> = t.iter().map(|x| x - zero).collect();
    let t = from_zero.as_slice();
    let k2s = Grid::new(rate_grid(t, 500), &|k2, e| consecutive_shape(t, k1, k2, e));
    let mut wk = Work::default();
    let (s, k2, sse) = solve_consecutive(t, k1, &k2s, y, &mut wk);
    let mut fit = Vec::new();
    consecutive_shape(t, k1, k2, &mut fit);
    fit.iter_mut().for_each(|v| *v *= s);
    let kk = bootstrap(y, &fit, n_boot, seed, &mut |yb| solve_consecutive(t, k1, &k2s, yb, &mut wk).1);
    let t_max = if k2 > 0.0 && (k2 - k1).abs() > 1e-9 { libm::log(k2 / k1) / (k2 - k1) } else { 1.0 / k1 };
    let o = Obj::new()
        .n("s", s)
        .n("k2", k2)
        .n("sse", sse)
        .put("k2_ci", interval(&kk))
        .i("n", t.len() as i64)
        .n("t_max", zero + t_max);
    (with_zero(o, zero), sse)
}

fn aicc(sse: f64, n: usize, k: usize) -> f64 {
    if (n as i64) - (k as i64) - 1 <= 0 || sse <= 0.0 {
        return f64::NAN;
    }
    let (n, k) = (n as f64, k as f64);
    n * libm::log(sse / n) + 2.0 * k + 2.0 * k * (k + 1.0) / (n - k - 1.0)
}

fn get(v: &Value, k: &str) -> f64 {
    v.get(k).and_then(|x| x.f64()).unwrap_or(f64::NAN)
}

/// Kinetics of an ion against the parent: areas `parent_area` and `ion_area` at treatment `times` (any order, sorted here).
pub fn kinetics(times: &[f64], parent_area: &[f64], ion_area: &[f64]) -> Value {
    let mut o: Vec<usize> = (0..times.len()).collect();
    crate::sortc::slice_by(&mut o, |&a, &b| times[a].total_cmp(&times[b]));
    let t: Vec<f64> = o.iter().map(|&i| times[i]).collect();
    let p: Vec<f64> = o.iter().map(|&i| parent_area[i]).collect();
    let x: Vec<f64> = o.iter().map(|&i| ion_area[i]).collect();
    let n = t.len();
    let mut warnings = Vec::new();
    let mut out = Obj::new().i("n", n as i64);
    if n < 3 {
        warnings.push(msg("of.warn.fewSamples3", &[]));
        return out.put("warnings", Value::Arr(warnings)).done();
    }
    if n < 5 {
        warnings.push(msg("of.warn.fewSamplesCi", &[("n", int(n as i64))]));
    }
    let mx = |v: &[f64]| v.iter().copied().fold(f64::MIN, f64::max).max(1e-12);
    let (pn, xn): (Vec<f64>, Vec<f64>) = (p.iter().map(|v| v / mx(&p)).collect(), x.iter().map(|v| v / mx(&x)).collect());
    let ratio: Vec<f64> = p.iter().zip(&x).map(|(a, b)| if *a > 0.0 { b / a } else { f64::NAN }).collect();
    out = out
        .put("times", floats(&t))
        .put("parent_norm", floats(&pn))
        .put("ion_norm", floats(&xn))
        .put("ratio", floats(&ratio))
        .n("spearman_parent", wspearman(&x, &p, None))
        .n("kendall_parent", kendall_tau(&x, &p))
        .n("p_spearman_parent", perm_pvalue(Stat::Spearman, &x, &p, 4000, 0))
        .n("spearman_time", wspearman(&t, &x, None))
        .n("kendall_time", kendall_tau(&t, &x));
    let (sl, _) = theil_sen(&t, &xn, 80);
    out = out.n("slope_norm_per_min", sl).i("slope_sign", if sl.is_finite() { sl.signum() as i64 * (sl != 0.0) as i64 } else { 0 });
    let dp = fit_decay(&t, &pn, 120, 0);
    let k1 = get(&dp, "k");
    out = out.put("parent_decay", dp);
    let c = psum(&x.iter().zip(&p).map(|(a, b)| a * b).collect::<Vec<_>>()) / psum(&p.iter().map(|v| v * v).collect::<Vec<_>>()).max(1e-300);
    let sse = sum_sq(x.iter().zip(&p).map(|(a, b)| a - c * b));
    let mut models = Obj::new().put("tracks_parent", Obj::new().n("c", c).n("sse", sse).i("n_par", 1).n("aicc", aicc(sse, n, 1)).done());
    let de = fit_decay(&t, &x, 120, 0);
    let decay = Obj::new()
            .n("A", get(&de, "A"))
            .n("k", get(&de, "k"))
            .put("k_ci", de.get("k_ci").cloned().unwrap_or(Value::Null))
            .n("sse", get(&de, "sse"))
            .i("n_par", 2)
            .n("aicc", aicc(get(&de, "sse"), n, 2));
    let zero = de.get("t_zero").and_then(Value::f64).unwrap_or(0.0);
    models = models.put("decay", with_zero(decay, zero).done());
    if k1 > 0.0 {
        let (fc, sse) = fit_consecutive(&t, &x, k1, 300, 0);
        models = models.put("formation_decay", fc.i("n_par", 2).n("aicc", aicc(sse, n, 2)).done());
    }
    out.put("models", models.done()).put("warnings", Value::Arr(warnings)).done()
}

#[cfg(test)]
#[path = "kinetics_tests.rs"]
mod tests;
