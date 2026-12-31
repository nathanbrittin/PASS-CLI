//! The lock mass correction of a folder. The acquisition stores its centroid scans already corrected (bit 0x40 of the index mark), and the reference
//! function keeps the peak as measured; a continuum scan stored as measured (`Row::measured_profile`) carries the error of the instrument, and mzLab
//! measures it on the reference and takes it out, as MassLynx does when it processes such a run. A stored scan that is already corrected is never touched.

use super::dat::decode;
use super::folder::Folder;
use super::idx;
use super::inf::Extern;
use super::load::Fun;
use crate::lockratio::{ppm, Ratios};
use mzlab_core::error::Result;

/// How far from the reference its peak is looked for, m/z.
const WINDOW: f64 = 0.5;
/// Scans of the reference summed for one measure.
const TOGETHER: usize = 3;
/// A measure this far (ppm) from the median of them all is noise, not the reference.
const OUTLIER: f64 = 100.0;
/// Leucine enkephalin [M+H]+ and [M-H]-, Glu-fibrinopeptide B [M+2H]2+.
const LEUCINE: [f64; 2] = [556.2766, 554.2620];
const FIBRINOPEPTIDE: f64 = 785.8421;

pub(super) struct Lock {
    pub(super) ratios: Ratios,
    /// The m/z of the reference and the function that sprays it.
    pub(super) reference: f64,
    pub(super) function: u32,
    median: f64,
}

impl Lock {
    /// The median of the measures in ppm, for what says it.
    pub(super) fn median_ppm(&self) -> f64 {
        ppm(self.median)
    }
}

pub(super) enum State {
    /// Nothing to correct: no reference, or no scan stored as measured.
    None,
    Applies(Box<Lock>),
    /// Why the scans stored as measured are left as they are.
    Left(String),
}

/// What an m/z of `funs` needs.
pub(super) fn of(c: &mut Folder, funs: &[Fun], ext: &Extern) -> Result<State> {
    let Some(reference) = funs.iter().find(|f| f.f.riferimento() && f.cod.is_some()) else {
        return Ok(State::None);
    };
    let wanted = |f: &Fun| {
        !f.f.riferimento()
            && f.cod.is_some()
            && f.righe.iter().any(|r| r.count > 0 && r.measured_profile())
    };
    if !funs.iter().any(wanted) {
        return Ok(State::None);
    }
    let stated = |key: &'static str| {
        ext.voci
            .iter()
            .filter(move |v| v.key.trim_end_matches(':').trim() == key)
    };
    if stated("LockSprayType").any(|v| v.valore.contains("Do not apply")) {
        return Ok(State::Left(
            "the method asks for no lock mass correction".into(),
        ));
    }
    let negative = reference.polarita < 0;
    let own =
        stated("Lock Mass").find_map(|v| v.valore.trim().parse::<f64>().ok().filter(|&m| m > 0.0));
    let mut targets: Vec<f64> = own.into_iter().collect();
    targets.push(LEUCINE[usize::from(negative)]);
    if !negative {
        targets.push(FIBRINOPEPTIDE);
    }
    let scans = near(c, reference, &targets)?;
    // the method's own value first, then the compound whose peak is the strongest in at least half the scans
    let found: Vec<(f64, Vec<Peak>)> = targets
        .iter()
        .enumerate()
        .map(|(t, &m)| (m, scans.iter().filter_map(|s| s[t]).collect::<Vec<_>>()))
        .filter(|(_, p)| !p.is_empty() && 2 * p.len() >= scans.len())
        .collect();
    let strength = |p: &[Peak]| middle(p.iter().map(|x| x.height).collect());
    let best = match own.and_then(|m| found.iter().find(|f| f.0 == m)) {
        Some(f) => Some(f),
        None => found
            .iter()
            .max_by(|a, b| strength(&a.1).total_cmp(&strength(&b.1))),
    };
    let none = || {
        State::Left(format!(
            "no reference peak in function {}, lock mass not corrected",
            reference.f.indice
        ))
    };
    let Some((target, peaks)) = best else {
        return Ok(none());
    };
    let floor = 0.05 * strength(peaks);
    let strong: Vec<&Peak> = peaks.iter().filter(|p| p.height >= floor).collect();
    let rows: Vec<(f64, f64)> = strong
        .chunks(TOGETHER)
        .map(|g| {
            let all: f64 = g.iter().map(|p| p.area).sum();
            let mz: f64 = g.iter().map(|p| p.mz * p.area).sum::<f64>() / all;
            let rt = g.iter().map(|p| p.rt).sum::<f64>() / g.len() as f64;
            (rt, target / mz)
        })
        .collect();
    let median = middle(rows.iter().map(|r| r.1).collect());
    let rows = rows
        .into_iter()
        .filter(|r| (r.1 / median - 1.0).abs() * 1e6 <= OUTLIER);
    Ok(match Ratios::new(rows.collect()) {
        Some(ratios) => State::Applies(Box::new(Lock {
            ratios,
            median,
            reference: *target,
            function: reference.f.indice,
        })),
        None => none(),
    })
}

#[derive(Clone, Copy)]
struct Peak {
    rt: f64,
    mz: f64,
    height: f64,
    area: f64,
}

/// The middle of the values (the upper one of an even number); `v` is not empty.
fn middle(mut v: Vec<f64>) -> f64 {
    mzlab_core::sortc::slice_by(&mut v, f64::total_cmp);
    v.get(v.len() / 2).copied().unwrap_or(0.0)
}

/// The peak near each of `targets` in every scan of the reference stored as measured.
fn near(c: &mut Folder, f: &Fun, targets: &[f64]) -> Result<Vec<Vec<Option<Peak>>>> {
    let (Some(cod), Some(dat)) = (f.cod, f.dat) else {
        return Ok(Vec::new());
    };
    let mut out = Vec::new();
    for (r, row) in f.righe.iter().enumerate() {
        if row.count == 0 || row.calibrated() {
            continue;
        }
        // a damaged scan gives no measure; `ready` counts it
        let Ok((off, len)) = idx::extension(&f.righe, r, cod.width() as u64, f.dat_len) else {
            continue;
        };
        let Ok((mz, it)) = decode(cod, &c.read_from(dat, off, len)?, &f.tar.for_row(row)) else {
            continue;
        };
        out.push(
            targets
                .iter()
                .map(|&t| {
                    peak(&mz, &it, t).map(|p| Peak {
                        rt: f64::from(row.rt),
                        ..p
                    })
                })
                .collect(),
        );
    }
    Ok(out)
}

/// The reference is one of the main ions of its scan: a smaller peak at its m/z is noise or another compound (a phosphate cluster spray, say).
const SHARE: f32 = 0.1;

/// The highest point within `WINDOW` of `target` and the centroid of its whole peak: the points around it above 2% of its height (a cut at half
/// height follows the steps of the sampling and moved the centroid by some ppm on real runs).
fn peak(mz: &[f64], it: &[f32], target: f64) -> Option<Peak> {
    let from = mz.partition_point(|&m| m < target - WINDOW);
    let to = mz.partition_point(|&m| m <= target + WINDOW);
    let top = (from..to).max_by(|&a, &b| it[a].total_cmp(&it[b]))?;
    if it[top] < SHARE * it.iter().copied().fold(0.0, f32::max) {
        return None;
    }
    let foot = it[top] / 50.0;
    let mut a = top;
    while a > from && it[a - 1] >= foot && mz[a] - mz[a - 1] < 0.05 {
        a -= 1;
    }
    let mut b = top + 1;
    while b < to && it[b] >= foot && mz[b] - mz[b - 1] < 0.05 {
        b += 1;
    }
    let area: f64 = it[a..b].iter().map(|&y| f64::from(y)).sum();
    let moment: f64 = (a..b).map(|i| (mz[i] - mz[top]) * f64::from(it[i])).sum();
    (area > 0.0).then(|| Peak {
        rt: 0.0,
        mz: mz[top] + moment / area,
        height: f64::from(it[top]),
        area,
    })
}
