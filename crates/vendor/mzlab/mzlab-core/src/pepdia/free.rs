//! Without a library: every peptide of a FASTA file is looked for in every scan of its window by counting b and y ions, and its best places in time
//! are judged as those of a library are. The fragments are the ones the run shows, for a peptide and for its decoy alike.

use super::assay::{Assay, Ion};
use super::candidates::{Asked, Candidate, Place, Scale, Work};
use super::choose::{climb, Chosen};
use super::counts::{count, worth, Table};
use crate::pepsearch::{
    fragment_charge, ions, ln_factorials, ln_tail, placements, Database, Hit, Spot,
};

/// Shorter fragments are in too many peptides.
const SHORTEST: usize = 3;
/// Pairs looked at closely, and the ones that go on to the score, in all the windows together. More of them bring in chance and find fewer peptides.
const WORTH: usize = 450_000;
const LAST: usize = 60_000;

/// A peptide form at a charge.
struct Form {
    peptide: u32,
    charge: i32,
    spots: Vec<Spot>,
}

/// Where the peptides of a window are looked for.
struct At<'a> {
    place: &'a Place<'a>,
    scale: &'a Scale,
    /// The measured m/z.
    range: (f64, f64),
}

/// What was found for one side of a pair.
pub(super) struct Seen {
    pub assay: Assay,
    pub candidate: Candidate,
    rough: f64,
}

/// The forms of a window whose peptide or decoy was seen.
pub(super) type Pairs = Vec<[Option<Seen>; 2]>;

pub(super) struct Free<'a> {
    pub db: &'a Database,
    windows: usize,
    loads: Vec<f64>,
    factorials: Vec<f64>,
}

impl<'a> Free<'a> {
    pub fn new(db: &'a Database, windows: usize) -> Free<'a> {
        let most = db.settings().length.1 * 4 + 200;
        Free {
            db,
            windows: windows.max(1),
            loads: db.added(),
            factorials: ln_factorials(most),
        }
    }

    fn forms(&self, inside: impl Fn(f64) -> bool, (low, high): (f64, f64)) -> Vec<Form> {
        let (db, proton) = (self.db, self.db.masses.proton);
        let mut out = vec![];
        for charge in db.settings().charges.0..=db.settings().charges.1 {
            let z = f64::from(charge);
            for load in &db.loads {
                let mass = |mz: f64| (mz - proton) * z - load.mass;
                for k in db.between(mass(low), mass(high)) {
                    let mz = (db.candidate(k).mass + load.mass) / z + proton;
                    if !inside(mz) {
                        continue;
                    }
                    let Some(sites) = db.sites_for(k, load) else {
                        continue;
                    };
                    placements(&load.rules, &sites, |spots| {
                        out.push(Form {
                            peptide: k as u32,
                            charge,
                            spots: spots.to_vec(),
                        });
                    });
                }
            }
        }
        out
    }

    /// Every ion of a form or of its decoy inside the measured range.
    fn ions(&self, f: &Form, decoy: bool, (low, high): (f64, f64)) -> Vec<Ion> {
        let c = self.db.candidate(f.peptide as usize);
        let (chain, letters) = c.chain(&f.spots, &self.loads, decoy);
        let mut out = vec![];
        let most = fragment_charge(f.charge);
        ions(
            &self.db.masses,
            (&chain, &letters),
            most,
            |e, number, mz| {
                for (z, mz) in mz.enumerate() {
                    if number >= SHORTEST && mz >= low && mz <= high {
                        out.push(Ion {
                            mz,
                            decoy: mz,
                            share: 0.0,
                            first: e.first,
                            number: number as u8,
                            charge: z as u8 + 1,
                        });
                    }
                }
            },
        );
        out
    }

    /// The peptides of one window. `inside` says whether a precursor is read in this window.
    pub fn window(
        &self,
        place: &Place,
        s: &Scale,
        edges: (f64, f64),
        inside: impl Fn(f64) -> bool,
    ) -> Pairs {
        let forms = self.forms(inside, edges);
        let (Some(low), Some(high)) = (place.peaks.mz.first(), place.peaks.mz.last()) else {
            return vec![];
        };
        let range = (f64::from(*low), f64::from(*high));
        let mut all = vec![];
        for (k, f) in forms.iter().enumerate() {
            for side in 0..2u32 {
                let own = self.ions(f, side == 1, range);
                all.extend(
                    own.iter()
                        .map(|i| (i.mz as f32, 2 * k as u32 + side, i.first)),
                );
            }
        }
        let table = Table::of(all);
        let tops = count(place, s, &table, 2 * forms.len(), &self.factorials);
        drop(table);
        let at = At {
            place,
            scale: s,
            range,
        };
        let mut work = Work::default();
        let mut out = vec![];
        for k in worth(&tops, WORTH.div_ceil(self.windows)) {
            let f = &forms[k];
            let mut side = |decoy: bool| {
                let tops = tops[2 * k + usize::from(decoy)].places();
                self.judge(&at, f, decoy, tops, &mut work)
            };
            let pair = [side(false), side(true)];
            if pair.iter().any(Option::is_some) {
                out.push(pair);
            }
        }
        let last = LAST.div_ceil(self.windows);
        let rough =
            |p: &[Option<Seen>; 2]| p.iter().flatten().fold(f64::MIN, |m, s| m.max(s.rough));
        if out.len() > last {
            let mut all: Vec<f64> = out.iter().map(rough).collect();
            crate::sortc::by(&mut all, |a, b| b.total_cmp(a));
            let least = all[last];
            out.retain(|p| rough(p) > least);
        }
        out
    }

    /// The best of the places of one side.
    fn judge(
        &self,
        at: &At,
        f: &Form,
        decoy: bool,
        tops: &[(f32, u32)],
        w: &mut Work,
    ) -> Option<Seen> {
        if tops.is_empty() {
            return None;
        }
        let all = self.ions(f, decoy, at.range);
        let c = self.db.candidate(f.peptide as usize);
        let added: f64 = f.spots.iter().map(|x| self.loads[x.rule]).sum();
        let mz = (c.mass + added) / f64::from(f.charge) + self.db.masses.proton;
        let mut found: Vec<Seen> = vec![];
        for (_, turn) in tops {
            if let Some(chosen) = climb(at.place, at.scale, &all, *turn as usize)
                && !(found.iter()).any(|f| f.candidate.turn as usize == chosen.turn)
            {
                found.push(self.seen(at, (f.charge, mz), all.len(), chosen, w));
            }
        }
        crate::sortc::slice_by(&mut found, |a, b| {
            b.rough
                .total_cmp(&a.rough)
                .then(a.candidate.turn.cmp(&b.candidate.turn))
        });
        let next = found.get(1).map_or(0.0, |f| f.rough);
        let mut best = found.into_iter().next()?;
        best.candidate.features[13] = (best.rough - next) as f32;
        let hit = self.hit(f, decoy, &c);
        best.assay.peptide = self.db.text(&hit);
        best.assay.sequence = self.db.sequence(hit.peptide, decoy);
        // a decoy counts against the proteins of its peptide
        for (p, _) in self.db.proteins(hit.peptide) {
            if best.assay.proteins.last() != Some(&p.accession) {
                best.assay.proteins.push(p.accession.clone());
            }
        }
        Some(best)
    }

    /// The evidence at one place. `of`: how many ions the peptide has in the measured range.
    fn seen(&self, at: &At, (charge, mz): (i32, f64), of: usize, c: Chosen, w: &mut Work) -> Seen {
        let (place, s) = (at.place, at.scale);
        let assay = Assay {
            peptide: String::new(),
            sequence: String::new(),
            charge,
            mz,
            rt: None,
            proteins: vec![],
            ions: c.ions,
        };
        let from = c.turn - s.half;
        let asked = Asked {
            assay: &assay,
            decoy: false,
            rt: None,
        };
        place.load(&asked, s, (from, c.turn + s.half + 1), w);
        let (rough, mut candidate) = place.evidence(&asked, s, w, s.half, from);
        // ions met by chance: a peak in each tolerance, as crowded as this scan is
        let (crowd, sum) = place.peaks.crowd(c.turn, s.fragment.0 * 2e-6);
        let crowd = crowd.clamp(1e-4, 0.5);
        let rare = -ln_tail(of.min(150), c.follow.min(150), crowd, &self.factorials) / 10.0;
        let own = w.traces[..assay.ions.len()].iter();
        let own: f64 = own.map(|t| f64::from(t[s.half])).sum();
        let f = &mut candidate.features;
        f[3] = rare as f32;
        f[11] = (c.follow as f64 / of as f64) as f32;
        f[16] = libm::log10((own / sum.max(1e-9)).clamp(1e-4, 1.0)) as f32;
        Seen {
            assay,
            candidate,
            rough: rough + rare,
        }
    }

    /// As a match of the search, which knows how to write itself.
    fn hit(&self, f: &Form, decoy: bool, c: &crate::pepsearch::Candidate) -> Hit {
        Hit {
            spectrum: 0,
            peptide: f.peptide as usize,
            decoy,
            charge: f.charge,
            isotope: 0,
            spots: if decoy {
                c.turned(&f.spots)
            } else {
                f.spots.clone()
            },
            score: 0.0,
            next: 0.0,
            ties: vec![],
            ions: (0, 0),
            error_ppm: 0.0,
        }
    }
}
