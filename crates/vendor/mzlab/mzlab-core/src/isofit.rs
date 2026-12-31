//! `iso-fit/1`: the theoretical isotope pattern of a formula against ONE measured spectrum, stick by stick, at unit resolution (the groups of
//! `ionpattern`) or at high resolution (the fine structure of `isoscore`, merged at the width of the instrument). Site (`.wasm` `isofit`), app and
//! `mzlab-cli ion fit` call `fit_text` with the same request text, so the three answer the same bytes. Request and answer: `isofit_json.rs`.

use crate::error::Result;
use crate::ionpattern::ion_counts;
use crate::isofit_peaks::{observed, Obs, Seen};
use crate::isoscore::{fine_pattern_cut, resolve};
use crate::pysum::pysum;
use std::collections::BTreeMap;

pub use crate::isofit_json::fit_text;

/// How wide a peak of the instrument is at an m/z: the sticks closer than that are one stick.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Width {
    /// The whole fine structure.
    None,
    /// Resolving power at m/z 200, falling with the square root of m/z (Orbitrap).
    R200(f64),
    Da(f64),
    Ppm(f64),
}

impl Width {
    pub fn at(self, mz: f64) -> Option<f64> {
        match self {
            Width::None => None,
            Width::R200(r) => Some(mz / (r * (200.0 / mz).sqrt())),
            Width::Da(v) => Some(v),
            Width::Ppm(v) => Some(mz * v * 1e-6),
        }
    }
}

/// The parameters of a comparison; `isofit_json::read` fills them and remembers which ones the caller gave.
#[derive(Clone, Debug)]
pub struct Params {
    pub hr: bool,
    pub width: Width,
    /// `Some(true)` profile, `Some(false)` centroid, `None` decided from the spacing of the points.
    pub profile: Option<bool>,
    /// Lowest theoretical stick compared and lowest unexplained peak listed, % of the highest stick.
    pub min_rel: f64,
    pub tol_da: f64,
    pub tol_ppm: f64,
    /// Scale on the monoisotopic stick alone instead of the least-squares fit over the found sticks.
    pub scale_mono: bool,
    pub margin: f64,
    pub sigma_da: f64,
    pub sigma_ppm: f64,
    pub sigma_int: f64,
    /// Observed intensity at or above which a detector is taken as saturated: those sticks are flagged and left out of the scale and of the intensity score.
    pub saturation: Option<f64>,
}

impl Params {
    pub fn defaults(hr: bool) -> Self {
        Params {
            hr,
            width: Width::None,
            profile: None,
            min_rel: 1.0,
            tol_da: 0.5,
            tol_ppm: 5.0,
            scale_mono: false,
            margin: if hr { 0.5 } else { 1.5 },
            sigma_da: 0.2,
            sigma_ppm: 3.0,
            sigma_int: 0.1,
            saturation: None,
        }
    }
}

/// One theoretical stick and the observed peak it took, if any.
#[derive(Clone, Debug)]
pub struct Stick {
    pub off: i32,
    pub mz: f64,
    pub rel: f64,
    pub obs: Option<Obs>,
    pub t_mass: f64,
    pub t_int: f64,
    /// The observed peak is at or above `saturation`: its intensity is not compared.
    pub saturated: bool,
}

/// How the observed intensities were put on the scale of the pattern (100 = its highest stick).
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum How {
    Fit,
    Mono,
    /// Nothing was found: the highest observed point of the window stands for 100.
    WindowTop,
}

#[derive(Debug)]
pub struct Fit {
    pub n: BTreeMap<String, i64>,
    pub z: i32,
    pub profile: bool,
    /// Median distance between two points of the window, Da (the evidence of `profile` when it was not given).
    pub step: Option<f64>,
    /// Full width at half height of the highest paired profile peak that is not saturated, Da (none on centroids).
    pub fwhm: Option<f64>,
    pub sticks: Vec<Stick>,
    pub unexplained: Vec<Obs>,
    /// Counts per 1 % of the pattern.
    pub factor: f64,
    pub how: How,
    pub window: (f64, f64, f64),
    pub score: f64,
    pub mono_missing: bool,
}

/// The limit of the unit pattern of `ionpattern` (`ion pattern`), so both routes show the same sticks.
const UNIT_MIN_REL: f64 = 0.05;

/// The sticks of the ion at the resolution asked, sorted by m/z, the highest = 100, those under `min_rel` left out.
fn sticks(n: &BTreeMap<String, i64>, z: i32, p: &Params) -> Result<Vec<Stick>> {
    let blank = |off, mz, rel| Stick {
        off,
        mz,
        rel,
        obs: None,
        t_mass: 0.0,
        t_int: 0.0,
        saturated: false,
    };
    let counts: Vec<(String, i64)> = n.iter().map(|(e, k)| (e.clone(), *k)).collect();
    let zf = f64::from(z.abs());
    // unit resolution: every isotopologue (down to the floor of the convolution), one stick per nominal mass below;
    // high resolution: the isotopologues of 0.001 % or more, as peaks of the width asked
    let fine = fine_pattern_cut(&counts, z, if p.hr { 0.001 } else { 0.0 }, f64::INFINITY)?;
    let lightest = fine.first().map_or(0.0, |r| r.mz);
    let nominal = |mz: f64| ((mz - lightest) * zf).round();
    let mut groups: Vec<[f64; 3]> = Vec::new();
    if p.hr {
        // what the instrument resolves of the fine structure
        let seen = match p.width {
            Width::None => fine,
            w => resolve(&fine, |mz| w.at(mz).unwrap_or(0.0)),
        };
        groups = seen.iter().map(|r| [r.mz * r.rel, r.rel, r.mz]).collect();
    } else {
        // the sum of the isotopologues of one nominal mass at their mean m/z (what a unit-resolution analyser sees)
        for r in &fine {
            match groups.last_mut() {
                Some(g) if nominal(g[2]) == nominal(r.mz) => {
                    g[0] += r.mz * r.rel;
                    g[1] += r.rel;
                    g[2] = r.mz;
                }
                _ => groups.push([r.mz * r.rel, r.rel, r.mz]),
            }
        }
    }
    let top = groups.iter().map(|g| g[1]).fold(f64::MIN, f64::max);
    let m0 = groups.first().map_or(0.0, |g| g[0] / g[1]);
    // a unit pattern keeps what `ion pattern` keeps: 0.05 % or more
    let least = if p.hr {
        p.min_rel
    } else {
        p.min_rel.max(UNIT_MIN_REL)
    };
    Ok(groups
        .iter()
        .map(|g| (g[0] / g[1], 100.0 * g[1] / top))
        .filter(|(_, rel)| *rel >= least)
        .map(|(mz, rel)| blank(((mz - m0) * zf).round() as i32, mz, rel))
        .collect())
}

/// The observed peak of each stick: the highest sticks choose first and a peak is taken once. Unit resolution takes the most intense peak within
/// the tolerance (the mass scale of a quadrupole may sit off by tenths), high resolution the closest one (15N sits a few mDa from 13C).
fn pair(sticks: &mut [Stick], obs: &[Obs], z: i32, p: &Params) -> Vec<bool> {
    let mut used = vec![false; obs.len()];
    let mut order: Vec<usize> = (0..sticks.len()).collect();
    crate::sortc::slice_by(&mut order, |a, b| sticks[*b].rel.total_cmp(&sticks[*a].rel));
    for i in order {
        let s = &mut sticks[i];
        let tol = if p.hr {
            s.mz * p.tol_ppm * 1e-6
        } else {
            p.tol_da / f64::from(z.abs())
        };
        let mut best: Option<usize> = None;
        for (j, o) in obs.iter().enumerate() {
            let d = (o.mz - s.mz).abs();
            if used[j] || d > tol {
                continue;
            }
            let better = best.is_none_or(|b| {
                let db = (obs[b].mz - s.mz).abs();
                if p.hr {
                    d < db || (d == db && o.y > obs[b].y)
                } else {
                    o.y > obs[b].y || (o.y == obs[b].y && d < db)
                }
            });
            if better {
                best = Some(j);
            }
        }
        if let Some(b) = best {
            used[b] = true;
            s.obs = Some(obs[b]);
        }
    }
    used
}

/// The element counts and charge of the ion: a catalogue adduct, or a multiply (de)protonated ion `[M+zH]z+` / `[M-zH]z-` (z from 2 up) that no
/// catalogue entry names, as the charge distribution of the Bench form builds them.
pub fn ion_of(formula: &str, adduct: &str) -> Result<(BTreeMap<String, i64>, i32)> {
    match ion_counts(formula, adduct) {
        Err(e) if e.key == "err.adduct.unknown" => {
            let Some((sign, z)) = protonated(adduct) else {
                return Err(e);
            };
            let (mut n, _) = ion_counts(formula, if sign > 0 { "[M]+" } else { "[M]-" })?;
            *n.entry("H".to_string()).or_insert(0) += i64::from(sign * z);
            if n.get("H").is_some_and(|h| *h < 0) {
                return Err(crate::error::Error::new("err.iso.adductTooMany"));
            }
            if n.get("H") == Some(&0) {
                n.remove("H");
            }
            Ok((n, sign * z))
        }
        r => r,
    }
}

/// `(sign, z)` of `[M+zH]z+` or `[M-zH]z-` with the same z twice, z from 2 to 999.
fn protonated(a: &str) -> Option<(i32, i32)> {
    let body = a.strip_prefix("[M")?;
    let sign = match body.as_bytes().first()? {
        b'+' => 1,
        b'-' => -1,
        _ => return None,
    };
    let (z1, rest) = body[1..].split_once("H]")?;
    let z2 = rest.strip_suffix(if sign > 0 { '+' } else { '-' })?;
    let z: i32 = z1.parse().ok()?;
    (z1 == z2 && (2..1000).contains(&z) && z.to_string() == z1).then_some((sign, z))
}

/// The mass and intensity terms of each stick paired with a peak, `rel` = observed intensity in % of the pattern.
fn judge(st: &mut [Stick], p: &Params, zf: f64, rel: impl Fn(f64) -> f64) {
    for s in st.iter_mut() {
        let Some(o) = s.obs else { continue };
        let d = o.mz - s.mz;
        s.t_mass = if p.hr {
            libm::exp(-0.5 * (d / s.mz * 1e6 / p.sigma_ppm).powi(2))
        } else {
            libm::exp(-0.5 * (d * zf / p.sigma_da).powi(2))
        };
        let r = rel(o.y);
        // a saturated stick is judged on its mass alone
        s.t_int = if s.saturated {
            1.0
        } else if r > 0.0 {
            libm::exp(-0.5 * (libm::log(r / s.rel) / p.sigma_int).powi(2))
        } else {
            0.0
        };
    }
}

/// Full width at half height of the highest paired peak that is not saturated, as `observed` measured it (none on centroids).
fn width_of(st: &[Stick], seen: &Seen) -> Option<f64> {
    let o = st
        .iter()
        .filter(|s| !s.saturated)
        .filter_map(|s| s.obs)
        .max_by(|a, b| a.y.total_cmp(&b.y))?;
    let i = seen.peaks.iter().position(|q| *q == o)?;
    seen.widths[i]
}

/// The comparison of `formula` + `adduct` with the points `(mz, y)` of one spectrum.
pub fn fit(mz: &[f64], y: &[f64], formula: &str, adduct: &str, p: &Params) -> Result<Fit> {
    let (n, z) = ion_of(formula, adduct)?;
    let mut st = sticks(&n, z, p)?;
    let (first, last) = (st[0].mz, st[st.len() - 1].mz);
    let (mz0, mz1) = (first - p.margin, last + p.margin);
    let zf = f64::from(z.abs());
    // half the distance under which two points belong to one profile peak
    let half = if p.hr {
        p.width.at(first).map(|w| w / 2.0)
    } else {
        Some(0.25 / zf)
    };
    let seen = observed(mz, y, (mz0, mz1), half, p.profile);
    let used = pair(&mut st, &seen.peaks, z, p);
    if let Some(cap) = p.saturation {
        for s in st.iter_mut() {
            s.saturated = s.obs.is_some_and(|o| o.y >= cap);
        }
    }
    // a saturated peak says nothing about the ratio: it stays out of the scale
    let found: Vec<(f64, f64)> = st
        .iter()
        .filter(|s| !s.saturated)
        .filter_map(|s| s.obs.map(|o| (s.rel, o.y)))
        .collect();
    let mono_missing = st[0].obs.is_none();
    let fit_factor = || {
        let den = pysum(found.iter().map(|(t, _)| t * t));
        (den > 0.0).then(|| pysum(found.iter().map(|(t, o)| t * o)) / den)
    };
    let (factor, how) = match (p.scale_mono, st[0].obs, fit_factor()) {
        (true, Some(o), _) if !st[0].saturated => (o.y / st[0].rel, How::Mono),
        (_, _, Some(f)) if f > 0.0 => (f, How::Fit),
        _ => (seen.top / 100.0, How::WindowTop),
    };
    let rel = |v: f64| if factor > 0.0 { v / factor } else { 0.0 };
    judge(&mut st, p, zf, rel);
    let tol = if p.hr {
        last * p.tol_ppm * 1e-6
    } else {
        p.tol_da / zf
    };
    let unexplained: Vec<Obs> = seen
        .peaks
        .iter()
        .zip(&used)
        .filter(|(o, u)| !**u && o.mz >= first - tol && o.mz <= last + tol && rel(o.y) >= p.min_rel)
        .map(|(o, _)| *o)
        .collect();
    let parts = (st.len() + unexplained.len()) as f64;
    let fwhm = width_of(&st, &seen);
    let score = pysum(st.iter().map(|s| s.t_mass * s.t_int)) / parts;
    Ok(Fit {
        n,
        z,
        profile: seen.profile,
        step: seen.step,
        fwhm,
        window: (mz0, mz1, seen.top.max(factor * 100.0)),
        sticks: st,
        unexplained,
        factor,
        how,
        score,
        mono_missing,
    })
}

#[cfg(test)]
#[path = "isofit_tests.rs"]
mod tests;
