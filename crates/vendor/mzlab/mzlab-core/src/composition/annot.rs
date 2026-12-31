//! Formulas of the peaks of an MS2 spectrum (`ms2-annot/1`): every fragment is a sub-formula of the precursor ion (its elements and counts, so a
//! fragment never uses an atom the precursor lacks), found per peak by a bounded search (no full grid, no combination limit). Constraints keep noise
//! and nonsense out (element ranges, DBE, electron parity, S/N, relative intensity). Losses are taken against a reference: the precursor or any peak.
//! Candidates and evidence only; the chemist decides. The query and the JSON are in `composition::annot_route`.

use crate::elements::{fmt, parse_formula, Formula, ELECTRON};
use crate::error::{Error, Result};
use crate::formula_any::mono_any;

/// Candidates kept while searching one peak (a low-resolution window on a big formula can fit thousands); past it `Peak::truncated` is set.
const SEARCH_CAP: usize = 5000;
/// Search calls allowed per peak: a hard bound on the work of one request.
const WORK_CAP: u64 = 2_000_000;
/// Search calls allowed for the whole request: the per-peak cap alone lets thousands of peaks hold the worker or the engine lock for minutes.
/// Peaks reached after it is spent come back truncated, with no candidates.
const REQUEST_CAP: u64 = 100_000_000;
/// Da added to both sides of the search window against rounding of the bounds.
const WINDOW_SLACK: f64 = 1e-6;

/// Electron parity wanted for the fragments.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Parity {
    All,
    Even,
    Odd,
}

/// Search settings. `tol` is in ppm (`ppm`) or mDa of the m/z.
#[derive(Clone, Debug)]
pub struct Opts {
    pub tol: f64,
    pub ppm: bool,
    pub dbe: (f64, f64),
    pub parity: Parity,
    /// `(element, min, max)`; a missing element is 0 to its count in the precursor.
    pub limits: Vec<(String, u64, u64)>,
    pub sn: f64,
    pub minrel: f64,
    pub max: usize,
}

/// A precursor ion: element counts (heaviest first, hydrogens last) and signed charge.
#[derive(Clone, Debug)]
pub struct Ion {
    pub counts: Formula,
    pub z: i32,
    /// The neutral formula and the adduct as read (Hill order, `[M+H]+` when none was given).
    pub neutral: String,
    pub adduct: String,
}

#[derive(Clone, Debug)]
pub struct Cand {
    pub counts: Formula,
    pub mz: f64,
    pub err_mda: f64,
    pub err_ppm: f64,
    pub dbe: Option<f64>,
    pub ee: bool,
}

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Status {
    Ok,
    Noise,
    Unassigned,
}

#[derive(Clone, Debug)]
pub struct Peak {
    pub mz: f64,
    pub y: f64,
    pub status: Status,
    pub cands: Vec<Cand>,
    pub truncated: bool,
}

/// Valence of the elements the DBE is defined for; an isotope (`13C`) has the one of its element.
fn valence(e: &str) -> Option<i64> {
    Some(match e.trim_start_matches(|c: char| c.is_ascii_digit()) {
        "C" | "Si" => 4,
        "N" | "P" | "B" => 3,
        "O" | "S" | "Se" | "Zn" | "Mn" => 2,
        "H" | "D" | "F" | "Cl" | "Br" | "I" | "Na" | "K" => 1,
        _ => return None,
    })
}

/// Twice the DBE (`2 + sum n (v - 2)`), or None when an element has no valence here.
pub fn twice_dbe(f: &Formula) -> Option<i64> {
    f.iter().try_fold(2i64, |a, (e, n)| {
        a.checked_add(i64::try_from(*n).ok()?.checked_mul(valence(e)? - 2)?)
    })
}

/// Even-electron ion of charge `z`: the DBE is a half-integer for an odd charge and an integer for an even one. None without a DBE.
pub fn even_electron(f: &Formula, z: i32) -> Option<bool> {
    twice_dbe(f).and_then(|t| Some(t.checked_add(i64::from(z.abs()))? % 2 == 0))
}

fn mass_of_counts(f: &Formula) -> f64 {
    f.iter()
        .map(|(e, n)| mono_any(e).unwrap_or(0.0) * *n as f64)
        .sum()
}

/// The ion `formula` + `adduct` ("[M+H]+" when empty; "C13H21NO3 [M+H]+" in the formula text is read too).
pub fn read_ion(formula: &str, adduct: &str) -> Result<Ion> {
    let bad = || Error::new("err.ms2annot.query");
    let (mut f, mut a) = (formula.trim(), adduct.trim());
    if let Some((x, y)) = f.split_once(char::is_whitespace) {
        (f, a) = (x, if a.is_empty() { y.trim() } else { a });
    }
    if f.is_empty() {
        return Err(bad());
    }
    let a = if a.is_empty() { "[M+H]+" } else { a };
    // The adduct reader works on bytes: text beyond ASCII (explicit or inline) is not an adduct; the formula may hold a middle dot.
    if !a.is_ascii() {
        return Err(bad());
    }
    let neutral = fmt(&crate::formula_any::parse_formula_any(f)?);
    let (n, z) = crate::isofit::ion_of(f, a)?;
    let mut counts: Formula = n
        .into_iter()
        .filter(|(_, k)| *k > 0)
        .map(|(e, k)| (e, k as u64))
        .collect();
    if counts.is_empty() || z == 0 {
        return Err(bad());
    }
    crate::sortc::slice_by(&mut counts, |a, b| {
        (a.0 == "H").cmp(&(b.0 == "H")).then_with(|| {
            mono_any(&b.0)
                .unwrap_or(0.0)
                .total_cmp(&mono_any(&a.0).unwrap_or(0.0))
        })
    });
    Ok(Ion {
        counts,
        z,
        neutral,
        adduct: a.to_string(),
    })
}

impl Ion {
    pub fn mz(&self) -> f64 {
        (mass_of_counts(&self.counts) - f64::from(self.z) * ELECTRON) / f64::from(self.z.abs())
    }
    pub fn text(&self) -> String {
        fmt(&self.counts)
    }
}

/// `C:1-20,N:0-2,Cl:0` into `(element, min, max)`; `El:n` is exactly n, `El:a-b` a range.
pub fn parse_limits(text: &str) -> Result<Vec<(String, u64, u64)>> {
    let bad = || Error::new("err.ms2annot.query");
    let mut out = Vec::new();
    for part in text.split(',').map(str::trim).filter(|p| !p.is_empty()) {
        let (e, r) = part.split_once(':').ok_or_else(bad)?;
        let (lo, hi) = match r.split_once('-') {
            Some((a, b)) => (
                a.trim().parse().map_err(|_| bad())?,
                if b.trim().is_empty() {
                    u64::MAX
                } else {
                    b.trim().parse().map_err(|_| bad())?
                },
            ),
            None => {
                let n: u64 = r.trim().parse().map_err(|_| bad())?;
                (n, n)
            }
        };
        if lo > hi || mono_any(e.trim()).is_none() {
            return Err(bad());
        }
        out.push((e.trim().to_string(), lo, hi));
    }
    Ok(out)
}

struct El {
    name: String,
    mass: f64,
    lo: u64,
    hi: u64,
}

struct Search {
    els: Vec<El>,
    h: El,
    lo: Vec<f64>,
    hi: Vec<f64>,
    win: (f64, f64),
    found: Vec<(Vec<u64>, u64)>,
    cap: bool,
    /// Calls left before the search gives up (the answer is then marked truncated).
    work: u64,
}

impl Search {
    /// The search of the window; None when a requested minimum is more than the precursor holds.
    fn new(ion: &Ion, o: &Opts, win: (f64, f64), work: u64) -> Option<Search> {
        let short = o
            .limits
            .iter()
            .any(|l| l.1 > ion.counts.iter().find(|c| c.0 == l.0).map_or(0, |c| c.1));
        if short {
            return None;
        }
        let (els, h) = elements_for(ion, o);
        let n = els.len();
        let (mut lo, mut hi) = (
            vec![h.lo as f64 * h.mass; n + 1],
            vec![h.hi as f64 * h.mass; n + 1],
        );
        for i in (0..n).rev() {
            lo[i] = lo[i + 1] + els[i].lo as f64 * els[i].mass;
            hi[i] = hi[i + 1] + els[i].hi as f64 * els[i].mass;
        }
        Some(Search {
            els,
            h,
            lo,
            hi,
            win,
            found: Vec::new(),
            cap: false,
            work,
        })
    }

    fn run(&mut self, i: usize, acc: f64, cur: &mut Vec<u64>) {
        if self.cap || acc + self.lo[i] > self.win.1 || acc + self.hi[i] < self.win.0 {
            return;
        }
        if self.work == 0 {
            self.cap = true;
            return;
        }
        self.work -= 1;
        if i == self.els.len() {
            let m = self.h.mass;
            let a = (((self.win.0 - acc) / m).ceil().max(self.h.lo as f64)) as u64;
            let b = ((self.win.1 - acc) / m).floor().min(self.h.hi as f64);
            let mut h = a;
            while (h as f64) <= b {
                if self.found.len() >= SEARCH_CAP {
                    self.cap = true;
                    return;
                }
                self.found.push((cur.clone(), h));
                h += 1;
            }
            return;
        }
        let (m, mut lo, mut hi) = (self.els[i].mass, self.els[i].lo, self.els[i].hi);
        if m > 0.0 {
            // Only counts that can still land in the window.
            let (rl, rh) = (self.lo[i + 1], self.hi[i + 1]);
            lo = lo.max(((self.win.0 - acc - rh) / m).ceil().max(0.0) as u64);
            hi = hi.min(((self.win.1 - acc - rl) / m).floor().max(0.0) as u64);
        }
        for n in lo..=hi {
            if self.cap {
                return;
            }
            cur.push(n);
            self.run(i + 1, acc + n as f64 * m, cur);
            cur.pop();
        }
    }
}

fn elements_for(ion: &Ion, o: &Opts) -> (Vec<El>, El) {
    let mk = |(e, n): &(String, u64)| {
        let (lo, hi) = o
            .limits
            .iter()
            .find(|l| l.0 == *e)
            .map_or((0, *n), |l| (l.1, l.2.min(*n)));
        El {
            name: e.clone(),
            mass: mono_any(e).unwrap_or(0.0),
            lo,
            hi,
        }
    };
    let h = ion
        .counts
        .iter()
        .find(|c| c.0 == "H")
        .map(mk)
        .unwrap_or(El {
            name: "H".into(),
            mass: 1.00782503223,
            lo: 0,
            hi: 0,
        });
    (
        ion.counts.iter().filter(|c| c.0 != "H").map(mk).collect(),
        h,
    )
}

/// The candidates of one m/z, sorted by error (ties: even-electron first, then the formula text).
pub fn candidates(ion: &Ion, mz: f64, o: &Opts) -> (Vec<Cand>, bool) {
    candidates_within(ion, mz, o, &mut REQUEST_CAP.clone())
}

/// `candidates` that draws its search calls from `budget` (at most `WORK_CAP` for this peak): a spent budget gives no candidates and `truncated`.
fn candidates_within(ion: &Ion, mz: f64, o: &Opts, budget: &mut u64) -> (Vec<Cand>, bool) {
    let zz = f64::from(ion.z.abs());
    let tol_mz = if o.ppm {
        mz * o.tol * 1e-6
    } else {
        o.tol * 1e-3
    };
    let target = mz * zz + f64::from(ion.z) * ELECTRON;
    // A little slack keeps a formula at the edge of the window from being cut by rounding; the error is checked again below.
    let (a, b) = (
        target - tol_mz * zz - WINDOW_SLACK,
        target + tol_mz * zz + WINDOW_SLACK,
    );
    let grant = (*budget).min(WORK_CAP);
    let Some(mut s) = Search::new(ion, o, (a, b), grant) else {
        return (Vec::new(), false);
    };
    s.run(0, 0.0, &mut Vec::new());
    *budget -= grant - s.work;
    let mut out: Vec<Cand> = Vec::new();
    for (c, hn) in &s.found {
        let mut f: Formula = s
            .els
            .iter()
            .zip(c)
            .filter(|(_, k)| **k > 0)
            .map(|(e, k)| (e.name.clone(), *k))
            .collect();
        if *hn > 0 {
            f.push(("H".into(), *hn));
        }
        if f.is_empty() {
            continue;
        }
        let dbe = twice_dbe(&f);
        let known = even_electron(&f, ion.z);
        let ee = known.unwrap_or(true);
        let ok = dbe.is_none_or(|t| t as f64 / 2.0 >= o.dbe.0 && t as f64 / 2.0 <= o.dbe.1)
            && match o.parity {
                Parity::All => true,
                Parity::Even => known.is_none_or(|e| e),
                Parity::Odd => known.is_none_or(|e| !e),
            };
        if !ok {
            continue;
        }
        let m = (mass_of_counts(&f) - f64::from(ion.z) * ELECTRON) / zz;
        if (mz - m).abs() > tol_mz * (1.0 + 1e-12) + 1e-9 / zz {
            continue;
        }
        out.push(Cand {
            counts: f,
            mz: m,
            err_mda: (mz - m) * 1e3,
            err_ppm: (mz - m) / m * 1e6,
            dbe: dbe.map(|t| t as f64 / 2.0),
            ee,
        });
    }
    crate::sortc::slice_by(&mut out, |a, b| {
        a.err_mda
            .abs()
            .total_cmp(&b.err_mda.abs())
            .then(b.ee.cmp(&a.ee))
            .then_with(|| fmt(&a.counts).cmp(&fmt(&b.counts)))
    });
    out.truncate(o.max.max(1));
    (out, s.cap)
}

/// Every peak of `peaks` (m/z, intensity): noise by the cuts, then its candidates.
pub fn annotate(ion: &Ion, peaks: &[(f64, f64)], o: &Opts) -> Vec<Peak> {
    annotate_within(ion, peaks, o, REQUEST_CAP)
}

/// `annotate` with `budget` search calls for the whole request (`REQUEST_CAP` in the routes).
pub fn annotate_within(ion: &Ion, peaks: &[(f64, f64)], o: &Opts, budget: u64) -> Vec<Peak> {
    let mut ys: Vec<f64> = peaks.iter().map(|p| p.1).filter(|y| *y > 0.0).collect();
    let med = crate::sortc::select_median(&mut ys).unwrap_or(0.0);
    let base = peaks.iter().map(|p| p.1).fold(0.0, f64::max);
    let mut budget = budget;
    peaks
        .iter()
        .map(|&(mz, y)| {
            let noise = y < o.sn * med || y < base * o.minrel / 100.0;
            if noise {
                return Peak {
                    mz,
                    y,
                    status: Status::Noise,
                    cands: Vec::new(),
                    truncated: false,
                };
            }
            let (cands, truncated) = candidates_within(ion, mz, o, &mut budget);
            let status = if cands.is_empty() {
                Status::Unassigned
            } else {
                Status::Ok
            };
            Peak {
                mz,
                y,
                status,
                cands,
                truncated,
            }
        })
        .collect()
}

/// `a - b` when `b` is a sub-formula of `a`.
pub fn minus(a: &Formula, b: &Formula) -> Option<Formula> {
    for (e, n) in b {
        if a.iter().find(|x| x.0 == *e).is_none_or(|x| x.1 < *n) {
            return None;
        }
    }
    Some(
        a.iter()
            .filter_map(|(e, n)| {
                let k = n - b.iter().find(|x| x.0 == *e).map_or(0, |x| x.1);
                (k > 0).then(|| (e.clone(), k))
            })
            .collect(),
    )
}

/// Neutral losses that a chemist reads at a glance; matched by formula, never by name.
const KNOWN: [&str; 30] = [
    "H2", "H2O", "NH3", "CO", "CO2", "CH4", "CH2O", "CH4O", "HCN", "C2H4", "C2H2O", "CH2O2",
    "C2H4O2", "HF", "HCl", "HBr", "H2S", "O2S", "O3S", "H3O4P", "HO3P", "NO", "NO2", "HNO3", "CH3",
    "C2H5", "HO", "C2H3N", "CHNO", "C3H6",
];

pub fn is_known_loss(f: &Formula) -> bool {
    let t = fmt(f);
    KNOWN
        .iter()
        .any(|k| parse_formula(k).is_ok_and(|p| fmt(&p) == t))
}

/// The common loss closest to `da` within `tol` Da.
pub fn nearest_known(da: f64, tol: f64) -> Option<String> {
    KNOWN
        .iter()
        .filter_map(|k| {
            parse_formula(k)
                .ok()
                .map(|p| (fmt(&p), (mass_of_counts(&p) - da).abs()))
        })
        .filter(|(_, d)| *d <= tol)
        .min_by(|a, b| a.1.total_cmp(&b.1))
        .map(|x| x.0)
}

/// The mass of a formula (monoisotopic, no charge).
pub fn mass_of_formula(f: &Formula) -> f64 {
    mass_of_counts(f)
}
