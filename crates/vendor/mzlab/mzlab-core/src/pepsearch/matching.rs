//! The best peptide of one spectrum.
//! Score: -ln(P) + 10 ln(1 + I). P is the probability to find as many ions by chance (binomial, as the PTM score of Olsen et al. 2006,
//! 10.1016/j.cell.2006.09.026), I the share of the used intensity that the ions explain. P knows how crowded the spectrum is and how wide the
//! tolerance: one score works at high and at low resolution.

use super::database::{Candidate, Database, Parts};
use super::masses::{Ends, Masses, ISOTOPE};
use super::place::{placements, Spot};
use super::settings::{Settings, Tolerance};
use crate::error::Result;

/// One MS2 spectrum.
#[derive(Debug, Clone, Default)]
pub struct Spectrum {
    pub precursor_mz: f64,
    /// None or 0 when the file does not say it.
    pub charge: Option<i32>,
    /// Broken by electrons (ETD, EThcD, ECD): c and z ions, which keep a glycan.
    pub electrons: bool,
    pub mz: Vec<f64>,
    pub intensity: Vec<f64>,
}

/// The best match of a spectrum, a target or a decoy.
#[derive(Debug, Clone, PartialEq)]
pub struct Hit {
    /// Index of the spectrum in the list searched.
    pub spectrum: usize,
    /// Index in the `Database`; the decoy has the index of its peptide.
    pub peptide: usize,
    pub decoy: bool,
    pub charge: i32,
    /// How many 13C the selected peak has.
    pub isotope: u8,
    /// Its variable modifications. The spectrum may not tell their sites apart: see `Database::site_chances`.
    pub spots: Vec<Spot>,
    pub score: f64,
    /// The best score of another peptide, 0 when no other one has enough ions.
    pub next: f64,
    /// Other peptides, or decoys, with the very same score: the spectrum does not choose between them.
    pub ties: Vec<(usize, bool)>,
    /// Ions found, and ions looked for.
    pub ions: (usize, usize),
    /// Measured minus computed mass of the precursor, ppm.
    pub error_ppm: f64,
}

/// The sum of the used intensities after the scaling: whole numbers, so that sums do not depend on their order.
pub(super) const TOTAL: f64 = 1e6;

/// Weight of the explained intensity beside the probability.
const SHARE: f64 = 10.0;
/// The first and the last peak are not exactly the ends of the scan.
const EDGE: f64 = 1.0;

/// The peaks that are used, by m/z.
pub(super) struct Peaks {
    pub mz: Vec<f64>,
    pub intensity: Vec<u64>,
    /// For each whole m/z, the first peak at or above it.
    index: Vec<u32>,
    tolerance: Tolerance,
}

impl Peaks {
    pub fn new(mut points: Vec<(f64, f64)>, tolerance: Tolerance) -> Peaks {
        crate::sortc::by(&mut points, |a, b| a.0.total_cmp(&b.0));
        let sum: f64 = points.iter().map(|p| p.1).sum();
        let last = points.last().map_or(0.0, |p| p.0);
        let mut index = vec![0u32; last as usize + 2];
        let mut k = 0;
        for (whole, first) in index.iter_mut().enumerate() {
            while k < points.len() && points[k].0 < whole as f64 {
                k += 1;
            }
            *first = k as u32;
        }
        Peaks {
            mz: points.iter().map(|p| p.0).collect(),
            intensity: points
                .iter()
                .map(|p| (p.1 / sum * TOTAL).round() as u64)
                .collect(),
            index,
            tolerance,
        }
    }

    /// Whether the spectrum was measured at `mz`.
    pub fn reaches(&self, mz: f64) -> bool {
        let ends = self.mz.first().zip(self.mz.last());
        ends.is_some_and(|(a, b)| (a - EDGE..=b + EDGE).contains(&mz))
    }

    /// The part of the measured m/z that the tolerances of the peaks cover.
    pub fn chance(&self) -> f64 {
        let n = self.mz.len() as f64;
        let mean = self.mz.iter().sum::<f64>() / n;
        let span = self.mz.last().unwrap_or(&0.0) - self.mz.first().unwrap_or(&0.0);
        (n * 2.0 * self.tolerance.at(mean) / span.max(1.0)).clamp(1e-4, 0.7)
    }

    /// The tallest peak within the tolerance of `mz`.
    pub fn find(&self, mz: f64) -> Option<usize> {
        let t = self.tolerance.at(mz);
        let from = (mz - t).max(0.0);
        let mut k = *self.index.get(from as usize)? as usize;
        while k < self.mz.len() && self.mz[k] < from {
            k += 1;
        }
        let mut best: Option<usize> = None;
        while k < self.mz.len() && self.mz[k] <= mz + t {
            if best.is_none_or(|b| self.intensity[k] > self.intensity[b]) {
                best = Some(k);
            }
            k += 1;
        }
        best
    }
}

/// The good points of a spectrum, the tallest first.
pub(super) fn tallest(s: &Spectrum) -> Vec<(f64, f64)> {
    let mut points: Vec<(f64, f64)> =
        s.mz.iter()
            .zip(&s.intensity)
            .map(|(m, i)| (*m, *i))
            .filter(|(m, i)| m.is_finite() && *m > 0.0 && *m < 1e5 && i.is_finite() && *i > 0.0)
            .collect();
    crate::sortc::by(&mut points, |a, b| {
        b.1.total_cmp(&a.1).then(a.0.total_cmp(&b.0))
    });
    points
}

/// m/z of the window whose tallest peaks are kept.
pub(super) const WINDOW: f64 = 100.0;

/// ln of the probability to find `k` or more of `n` ions when each is found with probability `p`.
pub(crate) fn ln_tail(n: usize, k: usize, p: f64, factorials: &[f64]) -> f64 {
    if k == 0 {
        return 0.0;
    }
    let term = |i: usize| {
        factorials[n] - factorials[i] - factorials[n - i]
            + i as f64 * libm::log(p)
            + (n - i) as f64 * libm::log1p(-p)
    };
    let top = (k..=n).map(term).fold(f64::NEG_INFINITY, f64::max);
    let sum: f64 = (k..=n).map(|i| libm::exp(term(i) - top)).sum();
    (top + libm::log(sum)).min(0.0)
}

/// The `depth` tallest peaks of each window. `points` come from the tallest.
pub(super) fn thinned(points: &[(f64, f64)], depth: usize) -> Vec<(f64, f64)> {
    let mut used = std::collections::BTreeMap::new();
    let mut keep = |mz: f64| {
        let n = used.entry((mz / WINDOW) as u32).or_insert(0usize);
        *n += 1;
        *n <= depth
    };
    points.iter().copied().filter(|p| keep(p.0)).collect()
}

/// Every ion of a chain: which side and series, how many residues, and its m/z at each charge.
pub(crate) fn ions(
    m: &Masses,
    (chain, letters): (&Parts, &[u8]),
    max_charge: i32,
    mut each: impl FnMut(&Ends, usize, &mut dyn Iterator<Item = f64>),
) {
    let n = chain.residues.len();
    let whole: f64 = chain.residues.iter().sum();
    let mut before = 0.0;
    for (cut, next) in letters.iter().enumerate().skip(1) {
        before += chain.residues[cut - 1];
        for e in &m.ends {
            if e.not_before_proline && *next == b'P' {
                continue;
            }
            let (side, number) = match e.first {
                true => (chain.first + before, cut),
                false => (chain.last + whole - before, n - cut),
            };
            let mass = side + e.mass;
            let mut mz = (1..=max_charge).map(|z| mass / f64::from(z) + m.proton);
            each(e, number, &mut mz);
        }
    }
}

/// Fragments keep up to one charge less than the precursor, and not more than this.
const MAX_FRAGMENT_CHARGE: i32 = 2;

pub(crate) fn fragment_charge(precursor: i32) -> i32 {
    (precursor - 1).clamp(1, MAX_FRAGMENT_CHARGE)
}

/// ln(n!), for every count a chain can give.
pub(crate) fn ln_factorials(most: usize) -> Vec<f64> {
    let mut out = vec![0.0; most + 1];
    for n in 2..=most {
        out[n] = out[n - 1] + libm::log(n as f64);
    }
    out
}

/// The search of one spectrum.
struct Search<'a> {
    /// The probability that an ion meets a peak by chance.
    chance: f64,
    db: &'a Database,
    settings: &'a Settings,
    peaks: Peaks,
    factorials: &'a [f64],
    loads: &'a [f64],
    best: Option<Hit>,
}

impl Search<'_> {
    /// The score, the ions found and the ions looked for: the ones between the first and the last peak, where the spectrum was measured.
    fn score(&self, chain: &Parts, letters: &[u8], charge: i32) -> (f64, usize, usize) {
        let (mut found, mut all, mut sum) = (0, 0, 0u64);
        let z = fragment_charge(charge);
        ions(&self.db.masses, (chain, letters), z, |_, _, mz| {
            let (mut here, mut inside) = (false, false);
            for mz in mz {
                inside |= self.peaks.reaches(mz);
                if let Some(k) = self.peaks.find(mz) {
                    here = true;
                    sum += self.peaks.intensity[k];
                }
            }
            found += usize::from(here);
            all += usize::from(inside || here);
        });
        let share = sum as f64 / TOTAL;
        let rare = -ln_tail(all, found, self.chance, self.factorials);
        (rare + SHARE * libm::log1p(share), found, all)
    }

    /// Keep a match when it is better. At the same score a decoy wins, so that no error is hidden; then the simpler reading.
    fn offer(&mut self, hit: Hit) {
        let Some(best) = &mut self.best else {
            self.best = Some(hit);
            return;
        };
        let same = (best.peptide, best.decoy) == (hit.peptide, hit.decoy);
        if hit.score < best.score {
            if !same {
                best.next = best.next.max(hit.score);
            }
            return;
        }
        let key = |h: &Hit| (!h.decoy, h.isotope, h.spots.len(), h.peptide, h.charge);
        let tie = hit.score == best.score;
        let wins = !tie || key(&hit) < key(best);
        let mut ties = if tie {
            std::mem::take(&mut best.ties)
        } else {
            vec![]
        };
        let next = match (same, tie) {
            (true, _) => best.next,
            (false, _) => best.score,
        };
        let (mut kept, other) = if wins {
            (hit, (best.peptide, best.decoy))
        } else {
            (best.clone(), (hit.peptide, hit.decoy))
        };
        if tie && !same && !ties.contains(&other) {
            ties.push(other);
        }
        let own = (kept.peptide, kept.decoy);
        ties.retain(|t| *t != own);
        kept.ties = ties;
        kept.next = next;
        self.best = Some(kept);
    }

    /// Every peptide whose mass fits, at one charge and one isotope of the precursor.
    fn at(&mut self, k: usize, precursor: f64, charge: i32, isotope: u8) {
        let mass = (precursor - self.db.masses.proton) * f64::from(charge);
        let first = mass - f64::from(isotope) * ISOTOPE;
        let t = self.settings.precursor.at(first);
        for load in &self.db.loads {
            let range = self
                .db
                .between(first - load.mass - t, first - load.mass + t);
            for peptide in range {
                let Some(sites) = self.db.sites_for(peptide, load) else {
                    continue;
                };
                let c = self.db.candidate(peptide);
                let error_ppm = (first - c.mass - load.mass) / first * 1e6;
                placements(&load.rules, &sites, |spots| {
                    for decoy in [false, true] {
                        if let Some(mut hit) = self.one(&c, spots, charge, decoy) {
                            hit.spectrum = k;
                            hit.peptide = peptide;
                            hit.isotope = isotope;
                            hit.error_ppm = error_ppm;
                            self.offer(hit);
                        }
                    }
                });
            }
        }
    }

    fn one(&self, c: &Candidate<'_>, spots: &[Spot], charge: i32, decoy: bool) -> Option<Hit> {
        let (chain, letters) = c.chain(spots, self.loads, decoy);
        let (score, found, all) = self.score(&chain, &letters, charge);
        (found >= self.settings.min_ions).then(|| Hit {
            spectrum: 0,
            peptide: 0,
            decoy,
            charge,
            isotope: 0,
            spots: if decoy {
                c.turned(spots)
            } else {
                spots.to_vec()
            },
            score,
            next: 0.0,
            ties: vec![],
            ions: (found, all),
            error_ppm: 0.0,
        })
    }
}

/// What `one` gives for each of `n` spectra, in their order, worked by `threads` together (1 in the browser).
pub(super) fn shared<T: Send>(
    n: usize,
    threads: usize,
    one: impl Fn(usize) -> Option<T> + Sync,
) -> Result<Vec<T>> {
    let part = |from: usize, step: usize| -> Vec<(usize, T)> {
        let mine = (from..n).step_by(step);
        mine.filter_map(|k| one(k).map(|t| (k, t))).collect()
    };
    let threads = threads.clamp(1, n.max(1));
    if threads == 1 {
        return Ok(part(0, 1).into_iter().map(|p| p.1).collect());
    }
    let part = &part;
    let mut out: Vec<(usize, T)> = std::thread::scope(|sc| {
        let work: Vec<_> = (0..threads)
            .map(|t| sc.spawn(move || part(t, threads)))
            .collect();
        work.into_iter()
            .map(|w| {
                w.join()
                    .map_err(|_| crate::Error::work_stopped("peptide search"))
            })
            .collect::<Result<Vec<_>>>()
    })?
    .into_iter()
    .flatten()
    .collect();
    crate::sortc::slice_by_key(&mut out, |p| p.0);
    Ok(out.into_iter().map(|p| p.1).collect())
}

impl Database {
    /// The mass each variable modification adds.
    pub(crate) fn added(&self) -> Vec<f64> {
        let v = self.settings().variable.iter();
        v.map(|r| r.modification.atoms.mass()).collect()
    }

    fn factorials(&self) -> Vec<f64> {
        ln_factorials(self.settings().length.1 * self.settings().series.len())
    }

    /// The best match of each spectrum that has one, in the order of the spectra. `threads` is how many work together (1 in the browser).
    pub fn search(&self, spectra: &[Spectrum], threads: usize) -> Result<Vec<Hit>> {
        let (factorials, loads) = (self.factorials(), self.added());
        shared(spectra.len(), threads, |k| {
            self.search_one(k, &spectra[k], &factorials, &loads)
        })
    }

    fn search_one(&self, k: usize, s: &Spectrum, factorials: &[f64], loads: &[f64]) -> Option<Hit> {
        let settings = self.settings();
        let points = thinned(&tallest(s), settings.depth);
        if points.len() < settings.min_ions || !s.precursor_mz.is_finite() {
            return None;
        }
        let peaks = Peaks::new(points, settings.fragment);
        let mut search = Search {
            chance: peaks.chance(),
            db: self,
            settings,
            peaks,
            factorials,
            loads,
            best: None,
        };
        let known = s.charge.filter(|z| *z > 0).map(|z| (z, z));
        let (low, high) = known.unwrap_or(settings.charges);
        for charge in low..=high {
            for isotope in 0..=settings.isotopes {
                search.at(k, s.precursor_mz, charge, isotope);
            }
        }
        search.best
    }
}
