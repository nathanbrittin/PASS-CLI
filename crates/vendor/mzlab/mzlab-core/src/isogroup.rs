//! Isotopologues among a list of peaks (m/z, time, intensity or area): 13C and the +2 steps (13C2, 34S, 37Cl, 81Br), charge 1 to `max_charge`. The rule
//! of the feature table (`mzlab_feat::isotopes::group`) and of the charge deconvolution of one spectrum (`specdeconv`): one code, so a spectrum and a
//! table group alike. A peak is the isotopologue of a lighter one when it lies one step above it divided by the charge within the tolerance, at the
//! same time (within `rt_tol`) and with a ratio natural abundance allows for an averagine of that neutral mass (`isoscore::fine_pattern`).
//! The 13C2 step owes nothing to halogens: its ratio is bound by the averagine alone. A +2 step at charge 2 or more needs the M+1 peak at one 13C over
//! the charge, since 13C2 at charge 2 is the same distance as one 13C at charge 1 (a 13C-labelled ion above its M-1).

use crate::isoscore::fine_pattern;

pub const ELECTRON_PROTON: f64 = crate::elements::PROTON_6DP;
pub const D_13C: f64 = crate::elements::C13_STEP;
/// +2 steps: 13C2, 34S, 37Cl, 81Br.
pub const D_PLUS2: [f64; 4] = [2.006_710, 1.995_796, 1.997_050, 1.997_954];
const AVERAGINE_DA: f64 = 111.1254;
const MASS_BIN: f64 = 25.0;

/// The rule: highest charge, time tolerance (minutes), m/z tolerance (ppm if positive, Da if negative: unit resolution looks only for +1 and +2) and
/// the old rule of the +2 steps (a cap of 1.2 on M+2/M, no proof of the charge) in place of the bounds of today.
#[derive(Clone, Copy, Debug)]
pub struct Rule {
    pub max_charge: i32,
    pub rt_tol: f64,
    pub tol: f64,
    pub legacy_plus2_cap: bool,
    /// negative ions: the neutral mass of the abundance check adds H+ (the feature table is positive)
    pub neg: bool,
}

/// The peaks: m/z (any order; sorted is walked faster), time and the intensity the ratios use.
pub struct Peaks<'a> {
    pub mz: &'a [f64],
    pub rt: &'a [f32],
    pub area: &'a [f64],
}

/// Half window of m/z around `mz` for the tolerance `tol` (ppm if positive, Da if negative).
fn half(mz: f64, tol: f64) -> f64 {
    if tol < 0.0 {
        -tol
    } else {
        mz * tol * 1e-6
    }
}

/// Expected (M+1 / M, M+2 / M) of an averagine of the neutral mass, memoised per bin of 25 Da.
struct Expect {
    cache: Vec<Option<(f64, f64)>>,
}

impl Expect {
    fn new() -> Self {
        Expect { cache: Vec::new() }
    }

    fn ratios(&mut self, mass: f64) -> (f64, f64) {
        let bin = (mass / MASS_BIN).max(0.0) as usize;
        if self.cache.len() <= bin {
            self.cache.resize(bin + 1, None);
        }
        if let Some(r) = self.cache[bin] {
            return r;
        }
        let r = averagine_ratios((bin as f64 + 0.5) * MASS_BIN);
        self.cache[bin] = Some(r);
        r
    }
}

/// (M+1 / M, M+2 / M) of an averagine of neutral `mass`.
pub fn averagine_ratios(mass: f64) -> (f64, f64) {
    let n = averagine_nominal(mass, 3);
    if n.len() < 3 {
        return if n.is_empty() {
            (0.0107 * mass * 0.0444, 0.01)
        } else {
            (0.0, 0.0)
        };
    }
    if n[0] <= 0.0 {
        return (0.0, 0.0);
    }
    (n[1] / n[0], n[2] / n[0])
}

/// The abundance of the averagine of neutral `mass` per nominal step M, M+1, ... (the first `len`), as `isoscore::fine_pattern` gives it; empty when
/// the pattern cannot be made, `[0]` when it has no peak.
pub fn averagine_nominal(mass: f64, len: usize) -> Vec<f64> {
    let u = mass / AVERAGINE_DA;
    let n = |x: f64| ((x * u).round() as i64).max(0);
    let counts = vec![
        ("C".to_string(), n(4.9384).max(1)),
        ("H".to_string(), n(7.7583)),
        ("N".to_string(), n(1.3577)),
        ("O".to_string(), n(1.4773)),
        ("S".to_string(), n(0.0417)),
    ];
    let Ok(pat) = fine_pattern(&counts, 1, 0.001) else {
        return Vec::new();
    };
    let Some(first) = pat.first() else {
        return vec![0.0];
    };
    let mut nominal = vec![0.0f64; len.max(1)];
    for p in &pat {
        let k = (p.mz - first.mz).round() as usize;
        if k < nominal.len() {
            nominal[k] += p.rel;
        }
    }
    nominal
}

/// The largest M+2/M of a compound of neutral `mass`: the averagine value plus the M+2 of the most halogens the mass holds (81Br/79Br 0.9727 each,
/// 37Cl/35Cl 0.3199 each; Br2 1.95, Br3 2.92, Cl4 1.28, Cl6 1.92), never below the old cap of 1.2 (Meija et al., Pure Appl. Chem. 2016, 88, 293).
pub fn plus2_cap(mass: f64, averagine: f64) -> f64 {
    let room = (mass - 12.0).max(0.0);
    let br = (room / 78.918).floor() * 0.9727;
    let cl = (room / 34.969).floor() * 0.3199;
    (br.max(cl) + averagine).max(1.2)
}

/// Whether the area ratio `r` (isotopologue over its parent of neutral `mass`) is one natural abundance allows for the step `(k, d)`.
fn plausible(r: f64, (k, d): (u8, f64), expect: (f64, f64), mass: f64, legacy: bool) -> bool {
    if k == 1 {
        r >= 0.25 * expect.0 - 0.005 && r <= 2.5 * expect.0 + 0.05
    } else if d == D_PLUS2[0] && !legacy {
        r >= 0.2 * expect.1 && r <= 2.5 * expect.1 + 0.05
    } else {
        r >= 0.2 * expect.1
            && r <= if legacy {
                1.2
            } else {
                plus2_cap(mass, expect.1)
            }
    }
}

/// The steps `(k, delta)` looked for below a feature. At unit resolution a +1 step is only registered (it may be another ion) and the +2
/// steps are one (37Cl, 81Br: the ratio decides).
fn steps(unit: bool) -> Vec<(u8, f64)> {
    let mut v = vec![(1u8, D_13C)];
    if unit {
        v.push((2, D_PLUS2[2]));
        return v;
    }
    v.extend(D_PLUS2.iter().map(|&d| (2u8, d)));
    v
}

/// Where the window of m/z of a (charge, step) began for the last feature: the next feature looks near it instead of from the start of the table.
type Cursors = Vec<(usize, usize)>;

/// `partition_point(|m| keep(m))` of the sorted `mz`, found by moving `at` (the result for a neighbouring feature) instead of by bisection.
pub fn near(mz: &[f64], mut at: usize, keep: impl Fn(f64) -> bool) -> usize {
    while at > 0 && !keep(mz[at - 1]) {
        at -= 1;
    }
    while at < mz.len() && keep(mz[at]) {
        at += 1;
    }
    at
}

/// Whether the M+1 of feature `i` read at charge `z` (neutral `mass`) is among the peaks: the proof of a charge above 1 for a +2 step.
fn has_m1(f: &Peaks, i: usize, z: i32, mass: f64, expect: (f64, f64), p: &Rule) -> bool {
    let want = f.mz[i] + D_13C / z as f64;
    let tol = half(want, p.tol) + 3e-4;
    let a = f.mz.partition_point(|&m| m < want - tol);
    (a..f.mz.len())
        .take_while(|&m| f.mz[m] <= want + tol)
        .any(|m| {
            (f.rt[m] - f.rt[i]).abs() as f64 <= p.rt_tol
                && plausible(
                    f.area[m] / f.area[i].max(1e-300),
                    (1, D_13C),
                    expect,
                    mass,
                    p.legacy_plus2_cap,
                )
        })
}

/// Best lighter parent of feature `j`: `(parent, charge)` with the smallest error in ppm (ties: lower charge, lower index).
/// `cur`: the cursors of the walk over a table sorted by m/z (`group`), empty to bisect.
fn parent_of(
    f: &Peaks,
    j: usize,
    charge: &[i8],
    ex: &mut Expect,
    p: &Rule,
    st: &[(u8, f64)],
    cur: &mut Cursors,
) -> Option<(usize, i32)> {
    let mut best: Option<(f64, i32, usize)> = None;
    let mut slot = 0;
    let tol = half(f.mz[j], p.tol) + 3e-4;
    for z in 1..=p.max_charge {
        for &(k, d) in st {
            let want = f.mz[j] - d / z as f64;
            let (lo, hi) = (want - tol, want + tol);
            let (a, b) = if cur.is_empty() {
                (
                    f.mz.partition_point(|&m| m < lo),
                    f.mz.partition_point(|&m| m <= hi),
                )
            } else {
                let c = &mut cur[slot];
                *c = (near(f.mz, c.0, |m| m < lo), near(f.mz, c.1, |m| m <= hi));
                *c
            };
            slot += 1;
            #[allow(clippy::needless_range_loop)]
            for i in a..b.min(j) {
                // a parent is strictly lighter: a wide window (Da tolerance) can reach a peak of the same m/z, which is no isotopologue of it
                if f.mz[i] >= f.mz[j]
                    || (f.rt[i] - f.rt[j]).abs() as f64 > p.rt_tol
                    || (charge[i] != 0 && charge[i] as i32 != z)
                {
                    continue;
                }
                let ep = if p.neg {
                    -ELECTRON_PROTON
                } else {
                    ELECTRON_PROTON
                };
                let mass = (f.mz[i] - ep) * z as f64;
                let r = f.area[j] / f.area[i].max(1e-300);
                let expect = ex.ratios(mass);
                if !plausible(r, (k, d), expect, mass, p.legacy_plus2_cap)
                    || (k == 2 && z > 1 && !p.legacy_plus2_cap && !has_m1(f, i, z, mass, expect, p))
                {
                    continue;
                }
                let err = ((f.mz[i] + d / z as f64 - f.mz[j]) / f.mz[j]).abs() * 1e6;
                if best.is_none_or(|(e, bz, _)| err < e || (err == e && z < bz)) {
                    best = Some((err, z, i));
                }
            }
        }
    }
    best.map(|(_, z, i)| (i, z))
}

/// The groups of the peaks: per peak its group (position + 1 of the lightest member, 0 = alone), its charge (0 = alone) and whether it has a lighter
/// parent (an isotopologue, not the monoisotopic peak).
pub struct Groups {
    pub gid: Vec<u32>,
    pub charge: Vec<i8>,
    pub child: Vec<bool>,
}

/// Group the isotopologues among `f`: each peak takes its best lighter parent (smallest error in ppm; ties: lower charge, lower index), in order.
pub fn group(f: &Peaks, p: &Rule) -> Groups {
    let n = f.mz.len();
    let mut ex = Expect::new();
    let st = steps(p.tol < 0.0);
    let (mut charge, mut gid, mut child) = (vec![0i8; n], vec![0u32; n], vec![false; n]);
    // a list sorted by m/z is walked with cursors (the windows of neighbouring peaks are neighbours); any other order bisects
    let sorted = f.mz.windows(2).all(|w| w[0] <= w[1]);
    let mut cur: Cursors = if sorted {
        vec![(0, 0); p.max_charge.max(0) as usize * st.len()]
    } else {
        Vec::new()
    };
    for j in 0..n {
        let Some((i, z)) = parent_of(f, j, &charge, &mut ex, p, &st, &mut cur) else {
            continue;
        };
        let g = if gid[i] != 0 { gid[i] } else { i as u32 + 1 };
        gid[i] = g;
        gid[j] = g;
        charge[i] = z as i8;
        charge[j] = z as i8;
        child[j] = true;
    }
    Groups { gid, charge, child }
}
