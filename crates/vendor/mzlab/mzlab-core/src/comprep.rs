//! What the elemental-composition panel did to a spectrum before asking the engine, now done here from parameters: parabolic centroiding
//! (`cent=max`), the S/N cut (`sn`), the observed M+1/M and M+2/M, the isotope window handed to the score and the minimum-fit filter
//! (`minfit`). The page, the app and the CLI send the raw spectrum (`spec`, `ms2`) and get the same list; the answer says what was applied (`prep`).

use crate::composition::{parse_elements, DEFAULT_ELEMENTS};
use crate::elements::{mass_of, C13_STEP};
use crate::error::{Error, Result};
use crate::isoscore::isotopes_of;
use crate::routes::Query;

/// Keys that switch the preparation on; none of them present = the query goes to the engine untouched.
const KEYS: [&str; 7] = ["spec", "ms2", "cent", "sn", "minfit", "otol", "isoc"];

type Peaks = Vec<(f64, f64)>;

/// `mz intensity` per line (or `mz:intensity;...`): pairs with both numbers positive; any separator of space, `;`, `,`, `:` or tab.
fn parse_peaks(text: &str) -> Peaks {
    let mut out = Vec::new();
    for l in text.lines() {
        let mut f = l
            .split(|c: char| c.is_whitespace() || matches!(c, ';' | ',' | ':'))
            .filter(|t| !t.is_empty())
            .map(|t| t.parse::<f64>().unwrap_or(f64::NAN));
        if let (Some(a), Some(b)) = (f.next(), f.next())
            && a > 0.0
            && b > 0.0
        {
            out.push((a, b));
        }
    }
    out
}

/// Are these the points of a profile? The highest one then has a neighbour on its own slope; the peaks of a list stand alone.
fn is_profile(p: &[(f64, f64)]) -> bool {
    let Some(i) = (0..p.len()).max_by(|&a, &b| p[a].1.total_cmp(&p[b].1)) else {
        return false;
    };
    let slope = |q: &(f64, f64)| (q.0 - p[i].0).abs() < 0.3 && q.1 >= 0.2 * p[i].1;
    i.checked_sub(1).and_then(|j| p.get(j)).is_some_and(slope) || p.get(i + 1).is_some_and(slope)
}

/// The vertex of the parabola through the three points of every local maximum of a profile; the end points stay when they are maxima. A list of peaks
/// stays as it is: its M+1, lower than M and M+2 of a chloride, is a peak and not a valley.
fn centroid_max(p: &[(f64, f64)]) -> Peaks {
    if !is_profile(p) {
        return p.to_vec();
    }
    let (mut out, n) = (Vec::new(), p.len());
    for i in 0..n {
        let b = p[i].1;
        let a = if i > 0 { p[i - 1].1 } else { f64::NAN };
        let c = if i + 1 < n { p[i + 1].1 } else { f64::NAN };
        if i > 0 && i + 1 < n && b > a && b >= c {
            let den = a - 2.0 * b + c;
            let sh = if den != 0.0 { 0.5 * (a - c) / den } else { 0.0 };
            let step = if sh >= 0.0 {
                p[i + 1].0 - p[i].0
            } else {
                p[i].0 - p[i - 1].0
            };
            out.push((p[i].0 + sh * step, b - 0.25 * (a - c) * sh));
        } else if (i == 0 || i + 1 == n) && b > 0.0 && (if i == 0 { b >= c } else { b > a }) {
            out.push(p[i]);
        }
    }
    out
}

/// The median of the positive intensities: the noise level of a spectrum.
fn noise(p: &[(f64, f64)]) -> Option<f64> {
    let mut s: Vec<f64> = p.iter().map(|q| q.1).filter(|v| *v > 0.0).collect();
    Some(crate::signal::median_or_in(&mut s, f64::NAN)).filter(|v| !v.is_nan())
}

/// `x` rounded to 6 significant digits (`toPrecision(6)`), by scaling with powers of ten (no `log10`/`pow`).
fn sig6(x: f64) -> f64 {
    let mut k = 1.0;
    if x >= 1e6 {
        while x / k >= 1e6 {
            k *= 10.0;
        }
        return (x / k + 0.5).floor() * k;
    }
    while x * k < 1e5 {
        k *= 10.0;
    }
    (x * k + 0.5).floor() / k
}

/// Peaks under `sn` times the noise are dropped; returns the peaks and the noise level (None when `sn` is 0 or nothing is positive).
fn sn_keep(mut p: Peaks, sn: f64) -> (Peaks, Option<f64>) {
    let Some(nz) = noise(&p).filter(|_| sn > 0.0) else {
        return (p, None);
    };
    p.retain(|q| q.1 >= sn * nz);
    (p, Some(nz))
}

/// Where the isotopologues of M+1 (15N .. 13C) and M+2 (34S .. 13C2) lie above M, Da: 37Cl, 81Br and 34S sit 9 to 11 mDa below two 13C.
const STEPS: [(f64, f64); 2] = [(0.99703, C13_STEP), (1.99580, 2.0 * C13_STEP)];

/// M+1/M and M+2/M of an ion of charge `z`: the sum of the peaks of each nominal step (as `isotope_ratios` sums them), within `tol` Da of its ends,
/// over the strongest peak at `mz`; None when a peak is missing.
fn observed(p: &Peaks, mz: f64, z: f64, tol: f64) -> (Option<f64>, Option<f64>) {
    let i0 = p
        .iter()
        .filter(|q| (q.0 - mz).abs() <= tol)
        .fold(0.0_f64, |b, q| b.max(q.1));
    if i0 == 0.0 {
        return (None, None);
    }
    // the points on the slopes of a profile (`cent=file`) are not peaks
    let raw = is_profile(p);
    let peak = |i: usize| {
        !raw || (i == 0 || p[i].1 > p[i - 1].1) && p.get(i + 1).is_none_or(|n| p[i].1 >= n.1)
    };
    let r = |(a, b): (f64, f64)| {
        let (lo, hi) = (mz + a / z - tol, mz + b / z + tol);
        let sum = p
            .iter()
            .enumerate()
            .filter(|(i, q)| q.0 >= lo && q.0 <= hi && peak(*i))
            .fold(0.0, |s, (_, q)| s + q.1);
        Some(sum / i0).filter(|v| *v > 0.0)
    };
    (r(STEPS[0]), r(STEPS[1]))
}

/// How far below and above the ion the isotope peaks of the formulas asked may lie, Da: 0.5 and 6.5 for CHNO, more with the elements whose heavy (Cl, Br)
/// or light (Se) isotopes reach further, each at its highest count.
fn reach(q: &Query, mass: f64) -> (f64, f64) {
    let ranges = match q.some("elements").map(parse_elements) {
        Some(Ok(r)) => r,
        _ => DEFAULT_ELEMENTS
            .iter()
            .map(|(s, a, b)| (s.to_string(), (*a, *b)))
            .collect(),
    };
    let (mut below, mut above) = (0.5, 6.5);
    for (el, (_, top)) in &ranges {
        let (Some(iso), Some(main)) = (isotopes_of(el), mass_of(el)) else {
            continue;
        };
        let n = (*top as f64).min((mass / main).floor());
        let far = |s: f64| {
            iso.iter()
                .filter(|i| i.1 >= 0.005 && s * (i.0 - main) >= 1.5)
                .fold(0.0, |b: f64, i| b.max(s * (i.0 - main)))
        };
        // 18O stays inside the 6.5 Da of CHNO, as in `pattern_span`
        below += n * far(-1.0);
        above += n * far(1.0);
    }
    (below, above)
}

fn num(v: Option<f64>) -> String {
    v.map_or("null".into(), |x| x.to_string())
}

fn number(q: &Query, k: &str, d: f64) -> Result<f64> {
    q.some(k).map_or(Ok(d), |s| {
        s.trim().parse().map_err(|_| Error::new("err.comp.query"))
    })
}

/// What the preparation of the main spectrum did, for `prep`.
#[derive(Default)]
struct Spec {
    n_raw: usize,
    n_cent: usize,
    n_kept: usize,
    n_obs: usize,
    level: Option<f64>,
    m12: (Option<f64>, Option<f64>),
}

/// Sets `key` in the engine query, replacing an earlier value.
fn set(pairs: &mut Vec<(String, String)>, key: &str, val: String) {
    pairs.retain(|(k, _)| k != key);
    pairs.push((key.into(), val));
}

/// `mz:intensity;...` of the peaks with `lo <= mz <= hi`, each pair written by `fmt`.
#[inline(never)]
fn peak_text(p: &Peaks, (lo, hi): (f64, f64), fmt: fn(f64, f64) -> String) -> (String, usize) {
    let t: Vec<String> = p
        .iter()
        .filter(|q| q.0 >= lo && q.0 <= hi)
        .map(|q| fmt(q.0, q.1))
        .collect();
    (t.join(";"), t.len())
}

/// Centroid, cut and read the raw spectrum; the isotope window becomes `obs` of the engine query.
fn prepare_spec(
    raw: Peaks,
    (max, sn, otol): (bool, f64, f64),
    mz: Option<f64>,
    q: &Query,
    pairs: &mut Vec<(String, String)>,
) -> Spec {
    let mut r = Spec {
        n_raw: raw.len(),
        ..Spec::default()
    };
    let c = if max { centroid_max(&raw) } else { raw };
    r.n_cent = c.len();
    let (p, nz) = sn_keep(c, sn);
    (r.n_kept, r.level) = (p.len(), nz);
    if let Some(m) = mz {
        let z = q.some("z").and_then(|t| t.trim().parse::<f64>().ok());
        let z = z.map_or(1.0, f64::abs).max(1.0);
        let (below, above) = reach(q, m * z);
        let (text, n) = peak_text(&p, (m - below / z, m + above / z), |x, v| {
            format!("{}:{}", crate::jsonround::round(x, 5), sig6(v))
        });
        r.n_obs = n;
        set(pairs, "obs", text);
        r.m12 = observed(&p, m, z, otol);
    }
    r
}

/// The MS2 text cut at `sn`; what is left becomes `frags`. Returns the counts before and after and the noise.
fn prepare_ms2(
    q: &Query,
    sn: f64,
    pairs: &mut Vec<(String, String)>,
) -> (usize, usize, Option<f64>) {
    let raw = q.some("ms2").map(parse_peaks);
    let n_ms2 = raw.as_ref().map_or(0, |p| p.len());
    let ms2 = raw.map(|p| sn_keep(p, sn));
    let (kept, noise) = ms2.as_ref().map_or((0, None), |(p, nz)| (p.len(), *nz));
    if let Some((p, _)) = ms2.filter(|(p, _)| !p.is_empty()) {
        set(
            pairs,
            "frags",
            peak_text(&p, (0.0, f64::INFINITY), |m, v| format!("{m}:{v}")).0,
        );
    }
    (n_ms2, kept, noise)
}

/// The composition route with the spectrum prepared: `engine` answers on a query that carries `obs`, `frags`, `m1`, `m2` ready.
pub fn route(q: &Query, engine: fn(&Query) -> Result<String>) -> Result<String> {
    if !KEYS.iter().any(|k| q.some(k).is_some()) {
        return engine(q);
    }
    let bad = || Error::new("err.comp.query");
    let cent = q.some("cent").unwrap_or("file");
    if !matches!(cent, "file" | "max") {
        return Err(bad());
    }
    let (sn, minfit, otol) = (
        number(q, "sn", 0.0)?,
        number(q, "minfit", 0.0)?,
        number(q, "otol", 0.006)?,
    );
    let mz: Option<f64> = q.get("mz").and_then(|s| s.trim().parse().ok());
    let mut pairs: Vec<(String, String)> =
        q.0.iter()
            .filter(|(k, _)| k == "minfit" || !KEYS.contains(&k.as_str()))
            .cloned()
            .collect();
    let spec = q.some("spec").map(parse_peaks).filter(|p| !p.is_empty());
    let sp = spec.map_or_else(Spec::default, |raw| {
        prepare_spec(raw, (cent == "max", sn, otol), mz, q, &mut pairs)
    });
    let (n_raw, n_cent, n_kept, n_obs, level, m12) =
        (sp.n_raw, sp.n_cent, sp.n_kept, sp.n_obs, sp.level, sp.m12);
    let (n_ms2, n_ms2_kept, ms2_noise) = prepare_ms2(q, sn, &mut pairs);
    let iso_check = q.some("isoc").is_some_and(|v| v != "0");
    if iso_check {
        for (k, v) in [("m1", m12.0), ("m2", m12.1)] {
            if let (None, Some(x)) = (q.some(k), v) {
                set(&mut pairs, k, x.to_string());
            }
        }
    }
    let out = engine(&Query(pairs))?;
    let prep = format!(
        ",\"prep\":{{\"cent\":\"{cent}\",\"sn\":{sn},\"noise\":{},\"minfit\":{minfit},\"otol\":{otol},\"n_raw\":{n_raw},\"n_centroid\":{n_cent},\"n_kept\":{n_kept},\"n_obs\":{n_obs},\"m1\":{},\"m2\":{},\"iso_check\":{iso_check},\"n_ms2\":{n_ms2},\"n_ms2_kept\":{n_ms2_kept},\"ms2_noise\":{}}}",
        num(level), num(m12.0), num(m12.1), num(ms2_noise)
    );
    Ok(format!("{}{prep}}}", out.strip_suffix('}').unwrap_or(&out)))
}
