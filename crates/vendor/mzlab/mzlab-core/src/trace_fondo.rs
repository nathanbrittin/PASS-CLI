//! Background correction of a chromatogram trace (TIC / XIC / MRM), the arithmetic the page ran in `fondo.js` before it moved here:
//! automatic SNIP baseline centred on the noise, level of a chosen stretch (mean, median or line), end of the solvent front.
//! `ln` and `exp` come from the `libm` crate, so the site (wasm) and the app / CLI (native) give the same bytes.
//! Pure functions on (time in min, intensity); nothing is clipped: the corrected values may be negative. The page and the CLI only send the parameters.

/// Default length (min) of the initial zone counted from the first scan: the solvent front, where the baseline means nothing.
pub const ZONE_MIN: f64 = 0.5;

/// How the level of a chosen stretch is taken.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Stat {
    Mean,
    Median,
    Line,
}

/// The background the user asks for (`p.fondo` of the page).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Fondo {
    /// SNIP baseline of half-width `w` min, outside the initial zone `zd` min (`None` = `ZONE_MIN`).
    Auto { w: f64, zd: Option<f64> },
    /// Polynomial of `order` pulled under the peaks, `below` percent of the points under the curve, refits until the change is under `tol`.
    Poly { order: u8, below: f64, tol: f64 },
    /// arPLS curve of stiffness `lam` (for 1000 points), refits until the weights change less than `ratio`.
    Arpls { lam: f64, ratio: f64 },
    /// Level of the stretch `a` (min); `Line` joins the levels of the stretches `a` and `b`.
    Tract {
        stat: Stat,
        a: (f64, f64),
        b: Option<(f64, f64)>,
    },
}

/// The corrected trace and what the page shows in its chip.
#[derive(Clone, Debug, PartialEq)]
pub struct Corrected {
    /// `y - background`, same length as the input, never clipped.
    pub y: Vec<f64>,
    /// Level of the stretch (and of the second stretch of a line); `None` for the automatic baseline.
    pub levels: Option<(f64, Option<f64>)>,
    /// Lowest and highest value of the automatic baseline.
    pub baseline: Option<(f64, f64)>,
    /// End time (min) of the initial zone (automatic baseline only, else `None`).
    pub zone_end: Option<f64>,
}

fn cmp_f64(p: &f64, q: &f64) -> std::cmp::Ordering {
    p.partial_cmp(q).unwrap_or(std::cmp::Ordering::Equal)
}

fn med_mut(s: &mut [f64]) -> f64 {
    let n = s.len();
    if n == 0 {
        return f64::NAN;
    }
    let (lower, mid, _) = s.select_nth_unstable_by(n / 2, cmp_f64);
    if n % 2 == 1 {
        *mid
    } else {
        let below = lower.iter().copied().max_by(cmp_f64).unwrap_or(f64::NAN);
        (below + *mid) / 2.0
    }
}

/// SNIP (Morhac 1997; Ryan 1988) with the LLS transform: the baseline is clipped iteratively by the mean of its two neighbours, `w` times.
pub fn snip_baseline(y: &[f64], w: usize) -> Vec<f64> {
    let n = y.len();
    if n < 2 * w + 3 {
        return vec![0.0; n];
    }
    let mut v: Vec<f64> = y
        .iter()
        .map(|a| libm::log(libm::log((a.max(0.0) + 1.0).sqrt() + 1.0) + 1.0))
        .collect();
    // two buffers that change places, and whole slices the compiler can do several points at a time on: a window of a minute is thousands of rounds on a long run
    let mut t = v.clone();
    for m in 1..=w {
        let (left, right) = (&v[..n - 2 * m], &v[2 * m..]);
        for (((o, l), r), c) in t[m..n - m]
            .iter_mut()
            .zip(left)
            .zip(right)
            .zip(&v[m..n - m])
        {
            let a = (l + r) / 2.0;
            *o = if a < *c { a } else { *c };
        }
        // Earlier boundary indices already match in both buffers after prior swaps: O(w) total instead of O(w^2).
        t[m - 1] = v[m - 1];
        t[n - m] = v[n - m];
        std::mem::swap(&mut v, &mut t);
    }
    v.iter()
        .map(|a| {
            let e = libm::exp(libm::exp(*a) - 1.0) - 1.0;
            e * e - 1.0
        })
        .collect()
}

/// Mean of the residuals `y - bl` of the background points (those not above median + 3 robust sigma), so that the noise is centred on 0.
fn lift(y: &[f64], bl: &[f64]) -> f64 {
    let r: Vec<f64> = y.iter().zip(bl).map(|(v, b)| v - b).collect();
    let mut buf = r.clone();
    let m = med_mut(&mut buf);
    for (dst, &v) in buf.iter_mut().zip(&r) {
        *dst = (v - m).abs();
    }
    let mad = med_mut(&mut buf) * 1.4826;
    let cut = m + 3.0 * mad;
    let (mut sum, mut n) = (0.0, 0usize);
    for &v in &r {
        if v <= cut {
            sum += v;
            n += 1;
        }
    }
    if n > 0 {
        sum / n as f64
    } else {
        m
    }
}

/// Median step of the time axis (min); 0.01 when it is 0.
pub fn dt_of(x: &[f64]) -> f64 {
    if x.len() < 2 {
        return 0.01;
    }
    let mut d: Vec<f64> = x.windows(2).map(|w| w[1] - w[0]).collect();
    let mid = d.len() / 2;
    let (_, &mut v, _) = d.select_nth_unstable_by(mid, cmp_f64);
    if v != 0.0 {
        v
    } else {
        0.01
    }
}

/// Shortest run (points) of one exact value that counts as a gap of the signal (valve to waste, empty scan range).
const GAP_MIN_PTS: usize = 5;

/// Points of the leading and of the trailing run of one exact value, each 0 when shorter than `GAP_MIN_PTS` or when the whole trace is one value.
pub(crate) fn gap_runs(y: &[f64]) -> (usize, usize) {
    let n = y.len();
    let (Some(&first), Some(&last)) = (y.first(), y.last()) else {
        return (0, 0);
    };
    let lead = y.iter().take_while(|&&v| v == first).count();
    if lead == n {
        return (0, 0);
    }
    let trail = y.iter().rev().take_while(|&&v| v == last).count();
    let keep = |r: usize| if r >= GAP_MIN_PTS { r } else { 0 };
    (keep(lead), keep(trail))
}

/// End time (min) of the initial zone of a trace.
pub fn zone_end(x: &[f64], zd: Option<f64>) -> f64 {
    x.first().copied().unwrap_or(0.0) + zd.filter(|z| *z >= 0.0).unwrap_or(ZONE_MIN)
}

/// The initial zone of a trace: the chosen length, or the end of the leading constant run (valve to waste) when that is longer.
pub fn zone_end_of(x: &[f64], y: &[f64], zd: Option<f64>) -> f64 {
    let z = zone_end(x, zd);
    match gap_runs(y).0 {
        0 => z,
        r => x.get(r).map_or(z, |&t| z.max(t)),
    }
}

/// Automatic baseline: SNIP of window `w` min, centred, computed outside the initial zone and outside a trailing constant run
/// (valve to waste); there the baseline is the value a window in from the live part.
/// `None` when the trace is too short.
pub fn auto(x: &[f64], y: &[f64], w: f64, zd: Option<f64>) -> Option<Vec<f64>> {
    let z = zone_end_of(x, y, zd);
    let k = x.iter().take_while(|&&t| t < z).count();
    let tail = gap_runs(y).1.min(x.len().saturating_sub(k + 6));
    let e = x.len() - tail;
    if e - k <= 5 {
        return None;
    }
    let (xs, ys) = (&x[k..e], &y[k..e]);
    let w = if w != 0.0 { w } else { 1.0 };
    let h = ((w / dt_of(xs) / 2.0).round()).max(2.0) as usize;
    let bl = snip_baseline(ys, h);
    let up = lift(ys, &bl);
    let b: Vec<f64> = bl.iter().map(|v| v + up).collect();
    let mut out = vec![b[h.min(b.len() - 1)]; k];
    let end = b[b.len() - 1 - h.min(b.len() - 1)];
    out.extend(b);
    out.resize(x.len(), end);
    Some(out)
}

/// End of the solvent front (min from the first scan, 2 decimals): the first point after the highest one of the first quarter of the run
/// that is back to the noise of the second half (median + 3 robust sigma). `None` when there is no clear front.
pub fn front(x: &[f64], y: &[f64]) -> Option<f64> {
    let n = x.len().min(y.len());
    if n < 20 {
        return None;
    }
    let mut late = y[n / 2..n].to_vec();
    let m = med_mut(&mut late);
    for v in &mut late {
        *v = (*v - m).abs();
    }
    let mad = med_mut(&mut late) * 1.4826;
    let cut = m + 3.0 * mad;
    let mut im = 0;
    for i in 1..n >> 2 {
        if y[i] > y[im] {
            im = i;
        }
    }
    if y[im] <= m + 8.0 * mad {
        return None;
    }
    let mut i = im;
    while i < n && y[i] > cut {
        i += 1;
    }
    (i < n).then(|| ((x[i] - x[0]) * 100.0 + 0.5).floor() / 100.0)
}

/// Mean or median of the points with `t` in `r` (0 when none).
fn stat(x: &[f64], y: &[f64], r: (f64, f64), median: bool) -> f64 {
    let mut v: Vec<f64> = x
        .iter()
        .zip(y)
        .filter(|(t, _)| **t >= r.0 && **t <= r.1)
        .map(|(_, v)| *v)
        .collect();
    if v.is_empty() {
        0.0
    } else if median {
        med_mut(&mut v)
    } else {
        v.iter().sum::<f64>() / v.len() as f64
    }
}

/// The trace minus a baseline curve, with the lowest and highest value of the curve.
fn minus(y: &[f64], bl: &[f64], zone_end: Option<f64>) -> Corrected {
    let lo = bl.iter().copied().fold(f64::INFINITY, f64::min);
    let hi = bl.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    Corrected {
        y: y.iter().zip(bl).map(|(v, b)| v - b).collect(),
        levels: None,
        baseline: Some((lo, hi)),
        zone_end,
    }
}

/// The background of a trace, or `None` when it does not apply (too short for the automatic one, a line without its second stretch is a constant).
pub fn apply(x: &[f64], y: &[f64], fo: &Fondo) -> Option<Corrected> {
    if x.len() != y.len() {
        return None;
    }
    match *fo {
        Fondo::Auto { w, zd } => {
            let bl = auto(x, y, w, zd)?;
            Some(minus(y, &bl, Some(zone_end_of(x, y, zd))))
        }
        Fondo::Poly { order, below, tol } => {
            let bl = crate::trace_fondo_poly::poly_baseline(x, y, order as usize, below, tol)?;
            Some(minus(y, &bl, None))
        }
        Fondo::Arpls { lam, ratio } => {
            let bl = crate::trace_fondo_arpls::arpls_background(y, lam, ratio)?;
            Some(minus(y, &bl, None))
        }
        Fondo::Tract {
            stat: Stat::Line,
            a,
            b: Some(b),
        } => {
            let (xa, xb) = ((a.0 + a.1) / 2.0, (b.0 + b.1) / 2.0);
            let (ya, yb) = (stat(x, y, a, false), stat(x, y, b, false));
            let d = xb - xa;
            let m = (yb - ya) / if d != 0.0 { d } else { 1.0 };
            Some(Corrected {
                y: x.iter()
                    .zip(y)
                    .map(|(t, v)| v - (ya + m * (t - xa)))
                    .collect(),
                levels: Some((ya, Some(yb))),
                baseline: None,
                zone_end: None,
            })
        }
        Fondo::Tract { stat: s, a, .. } => {
            let l = stat(x, y, a, s == Stat::Median);
            Some(Corrected {
                y: y.iter().map(|v| v - l).collect(),
                levels: Some((l, None)),
                baseline: None,
                zone_end: None,
            })
        }
    }
}
