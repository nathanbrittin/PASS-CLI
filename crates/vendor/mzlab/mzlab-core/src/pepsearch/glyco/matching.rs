//! The best glycopeptide of one spectrum.

use super::composition::{Glycan, Glycans};
use super::site::placed;
use crate::error::Result;
use crate::glycan::{NEUAC, NEUGC};
use crate::pepsearch::database::{Candidate, Database, Parts};
use crate::pepsearch::masses::ISOTOPE;
use crate::pepsearch::matching::{
    fragment_charge, ions, ln_factorials, ln_tail, tallest, thinned, Peaks, Spectrum,
};
use crate::pepsearch::place::{placements, Spot};
use crate::pepsearch::Tolerance;

/// The match of a spectrum. The peptide and the composition can each be a decoy.
#[derive(Debug, Clone, PartialEq)]
pub struct GlycoHit {
    pub spectrum: usize,
    pub peptide: usize,
    pub decoy: bool,
    /// Index in the `Glycans`.
    pub glycan: usize,
    pub glycan_decoy: bool,
    pub charge: i32,
    pub isotope: u8,
    pub spots: Vec<Spot>,
    /// By the ions of the chain alone, and by the ions of the glycan alone.
    pub peptide_score: f64,
    pub glycan_score: f64,
    /// The best sum of another peptide, 0 when there is none.
    pub next: f64,
    /// Ions found and looked for, of the chain and of the glycan.
    pub ions: (usize, usize),
    pub kept: (usize, usize),
    pub error_ppm: f64,
    /// Other readings of the glycan on the same peptide, the best first.
    pub rivals: Vec<Rival>,
}

impl GlycoHit {
    pub fn score(&self) -> f64 {
        self.peptide_score + self.glycan_score
    }
}

/// The same peptide with another composition, or with other modifications.
#[derive(Debug, Clone, PartialEq)]
pub struct Rival {
    pub glycan: usize,
    pub spots: Vec<Spot>,
    pub isotope: u8,
    /// How much its two scores together are below the ones of the match.
    pub behind: f64,
}

/// m/z of the singly charged marker ions: HexNAc (and what it loses), NeuAc, NeuGc.
const HEXNAC_IONS: [f64; 4] = [138.0550, 168.0655, 186.0761, 204.0867];
const NEUAC_IONS: [f64; 2] = [274.0921, 292.1027];
const NEUGC_IONS: [f64; 2] = [290.0870, 308.0976];
const OTHER_IONS: [f64; 5] = [126.0550, 144.0655, 366.1395, 512.1974, 657.2349];

/// A marker of an acid under this part of the HexNAc ones is noise; over the second one the acid is there.
const SEEN: f64 = 0.02;
const SURE: f64 = 0.15;
/// Marker ions of HexNAc a spectrum needs to be searched.
const MARKERS: usize = 2;
/// Core ions a composition needs before a peptide is looked for.
const CORE: usize = 2;
const SHARE: f64 = 10.0;
/// Half width at m/z 1000 up to which the peaks of an isotope pattern are apart, m/z.
const SHARP: f64 = 0.05;
/// Charges of a Y ion, at most.
const MOST_CHARGE: i32 = 4;

pub(super) struct Seen {
    pub peaks: Peaks,
    pub chance: f64,
    /// The tallest marker of NeuAc and of NeuGc, over the tallest one of HexNAc.
    acids: [f64; 2],
    electrons: bool,
}

/// The peaks with one for each isotope pattern, its first one, that has the intensity of all: a Y ion of 4 kDa would fill its window alone. Only at high
/// resolution. `points` come from the tallest, and so do the ones given back.
fn single(mut points: Vec<(f64, f64)>, t: Tolerance) -> Vec<(f64, f64)> {
    if t.at(1000.0) > SHARP {
        return points;
    }
    crate::sortc::by(&mut points, |a, b| a.0.total_cmp(&b.0));
    // the pattern of each peak: its first peak, and its charge
    let mut of: Vec<(usize, i32)> = (0..points.len()).map(|i| (i, 0)).collect();
    for i in 0..points.len() {
        let (mz, y) = points[i];
        for z in 1..=MOST_CHARGE {
            let before = mz - ISOTOPE / f64::from(z);
            let w = t.at(mz);
            let from = points[..i].partition_point(|p| p.0 < before - w);
            let mut near = (from..i).take_while(|k| points[*k].0 <= before + w);
            // a heavy ion has more 13C: the second peak can be the taller one
            let most = 0.5 + mz * f64::from(z) / 1200.0;
            let own = |k: &usize| (of[*k].1 == 0 || of[*k].1 == z) && y <= most * points[*k].1;
            if let Some(k) = near.find(own) {
                of[i] = (of[k].0, z);
                of[k].1 = z;
                break;
            }
        }
    }
    let mut out = points.clone();
    for (i, (first, _)) in of.iter().enumerate() {
        if *first != i {
            out[*first].1 += points[i].1;
            out[i].1 = 0.0;
        }
    }
    out.retain(|p| p.1 > 0.0);
    crate::sortc::by(&mut out, |a, b| {
        b.1.total_cmp(&a.1).then(a.0.total_cmp(&b.0))
    });
    out
}

/// The spectrum as the glycopeptides need it; none when it shows no glycan. The markers are set aside: they say nothing of the peptide.
pub(super) fn look(s: &Spectrum, settings: &crate::pepsearch::Settings) -> Option<Seen> {
    let all = tallest(s);
    let whole = Peaks::new(all.clone(), settings.fragment);
    let met = |ions: &[f64]| ions.iter().filter(|mz| whole.find(**mz).is_some()).count();
    if met(&HEXNAC_IONS) < MARKERS {
        return None;
    }
    let top = |ions: &[f64]| {
        let each = ions.iter().filter_map(|mz| whole.find(*mz));
        each.map(|k| whole.intensity[k] as f64).fold(0.0, f64::max)
    };
    let hexnac = top(&HEXNAC_IONS).max(1.0);
    let markers = HEXNAC_IONS.iter().chain(&NEUAC_IONS);
    let markers: Vec<f64> = markers
        .chain(&NEUGC_IONS)
        .chain(&OTHER_IONS)
        .copied()
        .collect();
    let marks = |mz: f64| {
        let mut each = markers.iter();
        each.any(|m| (m - mz).abs() <= settings.fragment.at(*m))
    };
    let rest: Vec<(f64, f64)> = all.into_iter().filter(|p| !marks(p.0)).collect();
    let points = thinned(&single(rest, settings.fragment), settings.depth);
    if points.len() < settings.min_ions || !s.precursor_mz.is_finite() {
        return None;
    }
    let peaks = Peaks::new(points, settings.fragment);
    Some(Seen {
        chance: peaks.chance(),
        acids: [top(&NEUAC_IONS) / hexnac, top(&NEUGC_IONS) / hexnac],
        peaks,
        electrons: s.electrons,
    })
}

impl Seen {
    /// An acid leaves its marker, and a tall marker is not there without its acid. A small one can come from another ion in the window.
    fn allows(&self, g: &Glycan) -> bool {
        let fits = |n: u8, marker: f64| if n > 0 { marker >= SEEN } else { marker < SURE };
        fits(g.counts[NEUAC], self.acids[0]) && fits(g.counts[NEUGC], self.acids[1])
    }
}

struct Work<'a> {
    db: &'a Database,
    glycans: &'a Glycans,
    factorials: &'a [f64],
    loads: &'a [f64],
    seen: Seen,
    found: Vec<GlycoHit>,
}

/// One reading of the precursor.
#[derive(Clone, Copy)]
struct Reading {
    charge: i32,
    isotope: u8,
    /// Of the first isotope, neutral.
    mass: f64,
    /// Of the glycan.
    whole: f64,
    glycan: usize,
    glycan_decoy: bool,
    glycan_score: f64,
    kept: (usize, usize),
}

impl Work<'_> {
    fn rare(&self, all: usize, found: usize, sum: u64) -> f64 {
        let share = sum as f64 / crate::pepsearch::matching::TOTAL;
        SHARE * libm::log1p(share) - ln_tail(all, found, self.seen.chance, self.factorials)
    }

    /// Peaks of the core on a peptide of mass `peptide`: each charge of an ion counts.
    fn core(&self, peptide: f64, kept: &[f64], charge: i32) -> usize {
        let charges = 1..=(charge - 1).clamp(1, MOST_CHARGE);
        let mz = |part: &f64, z: i32| (peptide + part) / f64::from(z) + self.db.masses.proton;
        let met = |part: &f64| {
            charges
                .clone()
                .filter(|z| self.seen.peaks.find(mz(part, *z)).is_some())
                .count()
        };
        kept.iter().map(met).sum()
    }

    /// Of the Y ions `kept` on a peptide of mass `peptide`: score, found, looked for.
    fn glycan(&self, peptide: f64, kept: &[f64], charge: i32) -> (f64, usize, usize) {
        let (mut found, mut all, mut sum) = (0, 0, 0u64);
        for part in kept {
            let (mut here, mut inside) = (false, false);
            for z in 1..=(charge - 1).clamp(1, MOST_CHARGE) {
                let mz = (peptide + part) / f64::from(z) + self.db.masses.proton;
                inside |= self.seen.peaks.reaches(mz);
                if let Some(k) = self.seen.peaks.find(mz) {
                    here = true;
                    sum += self.seen.peaks.intensity[k];
                }
            }
            found += usize::from(here);
            all += usize::from(inside || here);
        }
        (self.rare(all, found, sum), found, all)
    }

    /// The compositions that leave a core on the mass that remains, at one charge and one isotope.
    fn read(&mut self, precursor: f64, charge: i32, isotope: u8) {
        let whole = (precursor - self.db.masses.proton) * f64::from(charge);
        let mass = whole - f64::from(isotope) * ISOTOPE;
        for (glycan, g) in self.glycans.all.iter().enumerate() {
            if !self.seen.allows(g) {
                continue;
            }
            for (glycan_decoy, whole, kept) in
                [(false, g.mass, &g.kept), (true, g.decoy_mass, &g.shifted)]
            {
                let peptide = mass - whole;
                if peptide < LIGHTEST || self.core(peptide, &kept[..g.core], charge) < CORE {
                    continue;
                }
                let (glycan_score, found, all) = self.glycan(peptide, kept, charge);
                self.peptides(Reading {
                    charge,
                    isotope,
                    mass,
                    whole,
                    glycan,
                    glycan_decoy,
                    glycan_score,
                    kept: (found, all),
                });
            }
        }
    }

    fn peptides(&mut self, r: Reading) {
        let rest = r.mass - r.whole;
        let t = self.db.settings().precursor.at(r.mass);
        for load in &self.db.loads {
            for peptide in self.db.between(rest - load.mass - t, rest - load.mass + t) {
                let Some(sites) = self.db.sites_for(peptide, load) else {
                    continue;
                };
                let c = self.db.candidate(peptide);
                let error_ppm = (rest - c.mass - load.mass) / r.mass * 1e6;
                placements(&load.rules, &sites, |spots| {
                    for decoy in [false, true] {
                        let one = self.one(&c, spots, r, (peptide, decoy));
                        self.found.extend(one.map(|h| GlycoHit { error_ppm, ..h }));
                    }
                });
            }
        }
    }

    fn one(
        &self,
        c: &Candidate<'_>,
        spots: &[Spot],
        r: Reading,
        (peptide, decoy): (usize, bool),
    ) -> Option<GlycoHit> {
        let (chain, letters) = c.chain(spots, self.loads, decoy);
        // b and y ions are the same wherever the glycan is
        let sites = match self.seen.electrons {
            true => self.db.glycan_sites(peptide, decoy),
            false => vec![0],
        };
        let scores = sites
            .iter()
            .map(|site| self.chain(&chain, &letters, r.charge, (*site, r.whole)));
        let (peptide_score, found, all) = scores.max_by(|a, b| a.0.total_cmp(&b.0))?;
        (found >= self.db.settings().min_ions).then(|| GlycoHit {
            spectrum: 0,
            peptide,
            decoy,
            glycan: r.glycan,
            glycan_decoy: r.glycan_decoy,
            charge: r.charge,
            isotope: r.isotope,
            spots: if decoy {
                c.turned(spots)
            } else {
                spots.to_vec()
            },
            peptide_score,
            glycan_score: r.glycan_score,
            next: 0.0,
            ions: (found, all),
            kept: r.kept,
            error_ppm: 0.0,
            rivals: vec![],
        })
    }

    /// The ions of the chain with a glycan of mass `whole` on `site`: b and y ions have lost it, c and z ions have it.
    fn chain(
        &self,
        chain: &Parts,
        letters: &[u8],
        charge: i32,
        (site, whole): (usize, f64),
    ) -> (f64, usize, usize) {
        let (mut found, mut all, mut sum) = (0, 0, 0u64);
        let z = fragment_charge(charge);
        let peaks = &self.seen.peaks;
        ions(&self.db.masses, (chain, letters), z, |e, number, mz| {
            if e.keeps && !self.seen.electrons {
                return;
            }
            let more = match e.keeps && placed(e.first, number, letters.len(), site) {
                true => whole,
                false => 0.0,
            };
            let (mut here, mut inside) = (false, false);
            for (i, mz) in mz.enumerate() {
                let mz = mz + more / (i + 1) as f64;
                inside |= peaks.reaches(mz);
                if let Some(k) = peaks.find(mz) {
                    here = true;
                    sum += peaks.intensity[k];
                }
            }
            found += usize::from(here);
            all += usize::from(inside || here);
        });
        (self.rare(all, found, sum), found, all)
    }
}

/// No peptide is lighter, Da.
const LIGHTEST: f64 = 400.0;
/// Readings kept of each spectrum: how far behind the best one, and how many.
const BEHIND: f64 = 30.0;
const KEPT: usize = 60;

/// The readings of one spectrum, the best first. At the same score a decoy comes first; then fewer 13C, fewer modifications, the order of the lists.
fn ranked(found: &mut Vec<GlycoHit>) {
    crate::sortc::any_by(found, |a, b| {
        let key = |h: &GlycoHit| {
            (
                !h.decoy,
                !h.glycan_decoy,
                h.isotope,
                h.spots.len(),
                h.peptide,
                h.glycan,
                h.charge,
            )
        };
        let score = b.score().total_cmp(&a.score());
        score.then_with(|| key(a).cmp(&key(b)))
    });
}

/// The best of the readings, with the ones it won over.
pub(super) fn chosen(mut found: Vec<GlycoHit>) -> Option<GlycoHit> {
    ranked(&mut found);
    let mut each = found.into_iter();
    let mut best = each.next()?;
    for h in each {
        if (h.peptide, h.decoy) != (best.peptide, best.decoy) {
            best.next = best.next.max(h.score());
            continue;
        }
        let same = |r: &Rival| r.glycan == h.glycan;
        let known = h.glycan == best.glycan || best.rivals.iter().any(same);
        if !h.glycan_decoy && !known {
            best.rivals.push(Rival {
                glycan: h.glycan,
                behind: best.score() - h.score(),
                spots: h.spots,
                isotope: h.isotope,
            });
        }
    }
    Some(best)
}

impl Database {
    /// The readings of each spectrum that shows a glycan, in the order of the spectra: `settled` chooses.
    pub fn glycopeptides(
        &self,
        spectra: &[Spectrum],
        glycans: &Glycans,
        threads: usize,
    ) -> Result<Vec<Vec<GlycoHit>>> {
        let s = self.settings();
        let longest = glycans.all.iter().map(|g| g.kept.len()).max().unwrap_or(0);
        let factorials = ln_factorials((s.length.1 * s.series.len()).max(longest));
        let loads = self.added();
        crate::pepsearch::matching::shared(spectra.len(), threads, |k| {
            self.glycopeptide(k, &spectra[k], glycans, (&factorials, &loads))
        })
    }

    fn glycopeptide(
        &self,
        k: usize,
        s: &Spectrum,
        glycans: &Glycans,
        (factorials, loads): (&[f64], &[f64]),
    ) -> Option<Vec<GlycoHit>> {
        let settings = self.settings();
        let mut work = Work {
            seen: look(s, settings)?,
            db: self,
            glycans,
            factorials,
            loads,
            found: vec![],
        };
        let known = s.charge.filter(|z| *z > 0).map(|z| (z, z));
        let (low, high) = known.unwrap_or(settings.charges);
        for charge in low..=high {
            for isotope in 0..=settings.isotopes {
                work.read(s.precursor_mz, charge, isotope);
            }
        }
        let mut found = work.found;
        ranked(&mut found);
        let least = found.first()?.score() - BEHIND;
        found.retain(|h| h.score() >= least);
        found.truncate(KEPT);
        found.iter_mut().for_each(|h| h.spectrum = k);
        Some(found)
    }
}
