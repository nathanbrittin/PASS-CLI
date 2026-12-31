//! How sure the site of each variable modification is.
//! Every way to put the same modifications on the same peptide is compared with the spectrum. The probability to find as many ions by chance is
//! binomial, with the `depth` tallest peaks of each 100 m/z window; its inverse, over the sum of all the ways, is the chance of a way (Olsen et al. 2006,
//! 10.1016/j.cell.2006.09.026; Taus et al. 2011, 10.1021/pr200611n). One ion met by chance is enough for a chance of 0.999, so a way that the
//! spectrum does not separate from the best one gets the same chance (`separated`).

use super::database::Database;
use super::matching::{
    fragment_charge, ions, ln_factorials, ln_tail, tallest, thinned, Hit, Peaks, Spectrum, WINDOW,
};
use super::place::{placements, Spot};
use crate::peptide::Site;

/// One modification on one site it can have.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SiteChance {
    /// Index in `Settings::variable`.
    pub rule: usize,
    pub site: Site,
    /// From 0 to 1. The chances of the sites of one modification add up to its copies. Sites that the spectrum does not tell apart have the same.
    pub chance: f64,
}

/// Ions that must speak for the best way against another.
const SEPARATING: usize = 3;

/// Two ions closer than this are the same ion.
const SAME_MASS: f64 = 1e-6;

const DEPTHS: std::ops::RangeInclusive<usize> = 1..=10;

impl Database {
    /// The chance of each site of the variable modifications of a target match. Empty for a decoy and for a match without them.
    pub fn site_chances(&self, spectrum: &Spectrum, hit: &Hit) -> Vec<SiteChance> {
        if hit.decoy || hit.spots.is_empty() {
            return vec![];
        }
        let rules: Vec<usize> = hit.spots.iter().map(|s| s.rule).collect();
        let Some(load) = self.loads.iter().find(|l| l.rules == rules) else {
            return vec![];
        };
        let Some(sites) = self.sites_for(hit.peptide, load) else {
            return vec![];
        };
        let mut ways: Vec<Vec<Spot>> = vec![];
        placements(&rules, &sites, |s| ways.push(s.to_vec()));
        let chances = self.way_chances(spectrum, hit, &ways);
        let mut out: Vec<SiteChance> = vec![];
        for (rule, sites) in sites.iter().enumerate() {
            out.extend(sites.iter().map(|site| {
                let spot = Spot { rule, site: *site };
                let holds = ways.iter().zip(&chances).filter(|(w, _)| w.contains(&spot));
                SiteChance {
                    rule,
                    site: *site,
                    chance: holds.map(|(_, c)| c).sum::<f64>().min(1.0),
                }
            }));
        }
        out
    }

    fn way_chances(&self, spectrum: &Spectrum, hit: &Hit, ways: &[Vec<Spot>]) -> Vec<f64> {
        if ways.len() == 1 {
            return vec![1.0];
        }
        let c = self.candidate(hit.peptide);
        let added = self.added();
        let z = fragment_charge(hit.charge);
        let mut mzs: Vec<Vec<f64>> = Vec::with_capacity(ways.len());
        for w in ways {
            let (chain, letters) = c.chain(w, &added, false);
            let mut all = vec![];
            ions(&self.masses, (&chain, &letters), z, |_, _, mz| {
                all.extend(mz)
            });
            mzs.push(all);
        }
        let points = tallest(spectrum);
        let top = points.iter().map(|p| p.0).fold(0.0, f64::max);
        let factorials = ln_factorials(mzs[0].len());
        // the depth that separates the best way most
        let mut chosen: (f64, Vec<f64>) = (f64::NEG_INFINITY, vec![]);
        for depth in DEPTHS {
            let peaks = Peaks::new(thinned(&points, depth), self.settings().fragment);
            let width = 2.0 * self.settings().fragment.at(top / 2.0);
            let p = (depth as f64 * width / WINDOW).clamp(1e-6, 0.5);
            let lns: Vec<f64> = mzs
                .iter()
                .map(|m| {
                    let k = m.iter().filter(|mz| peaks.find(**mz).is_some()).count();
                    -ln_tail(m.len(), k, p, &factorials)
                })
                .collect();
            let best = lns.iter().copied().fold(0.0, f64::max);
            if best > chosen.0 {
                chosen = (best, lns);
            }
        }
        let (best, lns) = chosen;
        let weights: Vec<f64> = lns.iter().map(|l| libm::exp(l - best)).collect();
        let sum: f64 = weights.iter().sum();
        let mut out: Vec<f64> = weights.iter().map(|w| w / sum).collect();
        let Some(first) = lns.iter().position(|l| *l == best) else {
            return out;
        };
        let peaks = Peaks::new(
            thinned(&points, self.settings().depth),
            self.settings().fragment,
        );
        let same: Vec<usize> = (0..ways.len())
            .filter(|w| *w == first || !separated(&peaks, &mzs[first], &mzs[*w], z as usize))
            .collect();
        let share = same.iter().map(|w| out[*w]).sum::<f64>() / same.len() as f64;
        for w in same {
            out[w] = share;
        }
        out
    }
}

/// Whether the spectrum tells `best` from `other`, by the ions that differ: `SEPARATING` for the best way, one of them the heavier of the two, plus
/// one for each heavier ion of the other. The lighter ions alone are no proof: an ion that lost its modification has the same mass (a phosphate
/// leaves as HPO3). Two sites side by side differ by one bond, two ions, so they always stay together.
/// Both lists have the same ions in the same order, each at `charges` charges.
fn separated(peaks: &Peaks, best: &[f64], other: &[f64], charges: usize) -> bool {
    let met = |ion: &[f64]| usize::from(ion.iter().any(|mz| peaks.find(*mz).is_some()));
    let (mut heavier, mut lighter, mut against) = (0, 0, 0);
    for (a, b) in best.chunks(charges).zip(other.chunks(charges)) {
        let more = a[0] - b[0];
        if more > SAME_MASS {
            heavier += met(a);
        } else if more < -SAME_MASS {
            lighter += met(a);
            against += met(b);
        }
    }
    heavier > 0 && heavier + lighter >= SEPARATING + against
}
