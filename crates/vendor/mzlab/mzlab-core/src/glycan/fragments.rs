//! What the MS2 peaks say about one composition: glycosidic fragments (every smaller composition with and without the reducing end) and the marker ions
//! of a residue class. Counts support for the numbers of residues; no order, branch or linkage is read from it.
//!
//! Known limit: a fragment cut twice (internal) keeps one more free group after derivatization and is not looked for there.

use super::residues::{
    add, carried, mass, Atoms, Chem, Counts, Deriv, DHEX, HEX, HEXA, HEXNAC, KDN, N, NEUAC, NEUGC,
    PHOS, RESIDUES, SULF, WATER,
};
use crate::elements::{mass_of, ELECTRON};

/// One explanation of a peak.
#[derive(Clone, Debug)]
pub struct Match {
    pub peak: usize,
    /// `B`, `Y`, `C`, `Z`, `B/Z` and `C/Y` when a free native end makes the two the same formula, or `marker`.
    pub ion: &'static str,
    pub part: Counts,
    /// A marker's neutral loss (`-H2O`), else empty.
    pub loss: &'static str,
    pub z: i32,
    pub mz: f64,
    pub err_ppm: f64,
    /// Other compositions that explain the same peak.
    pub others: usize,
}

/// The peaks to explain: sorted by m/z, noise and the precursor already out.
pub struct Peaks {
    pub at: Vec<(f64, f64)>,
    pub total: f64,
    pub tol: f64,
    pub ppm: bool,
}

impl Peaks {
    fn window(&self, mz: f64) -> f64 {
        if self.ppm {
            mz * self.tol * 1e-6
        } else {
            self.tol * 1e-3
        }
    }
    /// The windows are wider than what tells two residues apart: a marker then proves nothing alone.
    pub fn nominal(&self) -> bool {
        self.window(300.0) > 0.03
    }
    fn hits(&self, mz: f64) -> impl Iterator<Item = usize> + '_ {
        let w = self.window(mz);
        let i = self.at.partition_point(|p| p.0 < mz - w);
        (i..self.at.len()).take_while(move |&k| self.at[k].0 <= mz + w)
    }
}

const NONE: Atoms = [0; 6];
/// Water, methanol, acetic acid: what a B ion of each chemistry loses first.
const LOSSES: [(&str, Atoms); 3] = [
    ("-H2O", WATER),
    ("-CH3OH", [1, 4, 0, 1, 0, 0]),
    ("-C2H4O2", [2, 4, 0, 2, 0, 0]),
];

/// A marker ion of residue `k`: loss from its B ion, label, m/z.
type Marker = (&'static str, f64);

/// The marker ions of a residue: its B ion and the B ion after the usual loss; for sulfate and phosphate the small anions.
pub fn markers(chem: &Chem, k: usize, sign: i32) -> Vec<Marker> {
    let h = mass_of("H").unwrap_or(0.0) - ELECTRON;
    let Some(r) = chem.residue(k) else {
        return Vec::new();
    };
    if !RESIDUES[k].sugar {
        if sign > 0 || (k != SULF && k != PHOS) {
            return Vec::new();
        }
        // HSO4- and H2PO4-; SO3-. and PO3-
        let bare: Atoms = if k == SULF {
            [0, 0, 0, 3, 1, 0]
        } else {
            [0, 1, 0, 3, 0, 1]
        };
        let anion = mass(&add(&bare, &WATER, 1)) - h;
        let small = if k == SULF {
            mass(&bare) + ELECTRON
        } else {
            mass(&bare) - h
        };
        return vec![("", anion), ("-H2O", small)];
    }
    if sign < 0 {
        // only the acids give a B anion that is theirs alone
        return if matches!(k, NEUAC | NEUGC) {
            vec![("", mass(&add(r, &chem.cap, 1)) - h)]
        } else {
            Vec::new()
        };
    }
    if !matches!(k, HEX | HEXNAC | DHEX | NEUAC | NEUGC) {
        return Vec::new();
    }
    let b = add(r, &chem.cap, 1);
    let (label, loss) = LOSSES[match chem.deriv {
        Deriv::Native => 0,
        Deriv::Permethylated => 1,
        Deriv::Peracetylated => 2,
    }];
    let mut v = vec![("", mass(&b) + h), (label, mass(&add(&b, &loss, -1)) + h)];
    // N-acetylneuraminic acid without its pyruvate part is a HexNAc ion: seen in 3'-sialyllactose, which has no HexNAc
    let from = add(&b, &[3, 4, 0, 3, 0, 0], if k == NEUAC { -1 } else { 0 });
    if matches!(k, HEXNAC | NEUAC) && chem.deriv == Deriv::Native {
        let of = |hexnac, neuac| if k == HEXNAC { hexnac } else { neuac };
        if k == NEUAC {
            v.push(("-C3H4O3", mass(&from) + h));
            v.push(("-C3H6O4", mass(&add(&from, &WATER, -1)) + h));
        }
        v.push((of("-2H2O", "-C3H8O5"), mass(&add(&from, &WATER, -2)) + h));
        v.push((
            of("-CH6O3", "-C4H10O6"),
            mass(&add(&from, &[1, 6, 0, 3, 0, 0], -1)) + h,
        ));
    }
    v
}

/// The metal atoms of an adduct (`[M+2Na-H]+`: two sodium).
#[derive(Clone, Copy, Debug, Default)]
pub struct Metals {
    sodium: i32,
    potassium: i32,
}

impl Metals {
    pub fn of(adduct: &str) -> Metals {
        let count = |el: &str| {
            let Some((head, _)) = adduct.split_once(el) else {
                return 0;
            };
            let from = head.rfind('+').map_or(head.len(), |i| i + 1);
            head[from..]
                .parse()
                .unwrap_or(i32::from(from == head.len()))
        };
        Metals {
            sodium: count("Na").clamp(0, 4),
            potassium: count("K").clamp(0, 4),
        }
    }
}

/// One way to charge a fragment: the charges, the mass added, and the acid groups it needs (a metal that takes the place of a proton).
struct Carrier {
    n: i32,
    add: f64,
    acids: i32,
}

/// Protons and any part of the metals of the precursor, up to its charge.
fn carriers(z: i32, m: Metals) -> Vec<Carrier> {
    let e = |el: &str| mass_of(el).unwrap_or(0.0) - ELECTRON;
    let (h, na, k) = (e("H"), e("Na"), e("K"));
    let mut v = Vec::new();
    for n in 1..=z.abs().min(4) {
        for a in 0..=m.sodium {
            for b in 0..=m.potassium {
                let protons = n * z.signum() - a - b;
                v.push(Carrier {
                    n,
                    add: f64::from(protons) * h + f64::from(a) * na + f64::from(b) * k,
                    acids: if z > 0 { (-protons).max(0) } else { a + b },
                });
            }
        }
    }
    v
}

/// Residues that hold an acid group.
fn acids(c: &Counts) -> i32 {
    [NEUAC, NEUGC, HEXA, KDN, SULF, PHOS]
        .iter()
        .map(|&k| i32::from(c[k]))
        .sum()
}

/// Every explanation of every peak by a part of any of the compositions `list` (all of one adduct): worked out once, then `evidence` keeps the parts
/// that fit in each composition. Sharing them is what makes hundreds of candidates cheap.
pub fn explain(chem: &Chem, list: &[&Counts], z: i32, metals: Metals, p: &Peaks) -> Vec<Match> {
    let Some(top) = p.at.last() else {
        return Vec::new();
    };
    let sign = z.signum();
    let carry = carriers(z, metals);
    let same = chem.deriv == Deriv::Native && chem.end.name == "free";
    let base = |a: &Atoms, k: i64| mass(&add(a, &chem.cap, k));
    let unit: [f64; N] = std::array::from_fn(|i| chem.residue(i).map_or(0.0, mass));
    let water = mass(&WATER);
    let (b, y) = (base(&NONE, 1), base(&chem.end_atoms, -1));
    // the box that holds every composition, and the heaviest part that can still be a peak
    let most: Counts = std::array::from_fn(|i| list.iter().map(|c| c[i]).max().unwrap_or(0));
    let heavy = (top.0 + 1.0) * f64::from(z.abs()) + 100.0;
    let mut out = Vec::new();
    let mut c: Counts = [0; N];
    let mut m = 0.0;
    loop {
        // the next part, like an odometer; a part too heavy skips the rest of its row
        let from = if m > heavy {
            (0..N).find(|&i| c[i] > 0).map_or(0, |i| i + 1)
        } else {
            0
        };
        let Some(i) = (from..N).find(|&i| c[i] < most[i]) else {
            break;
        };
        c[..i].fill(0);
        c[i] += 1;
        m = c.iter().zip(&unit).map(|(&n, u)| f64::from(n) * u).sum();
        if m > heavy || !carried(&c) {
            continue;
        }
        let kinds = [
            (if same { "B/Z" } else { "B" }, m + b),
            (if same { "C/Y" } else { "C" }, m + b + water),
            ("Y", m + y),
            ("Z", m + y - water),
        ];
        let acid = acids(&c);
        let mut fits = None;
        for &(ion, neutral) in &kinds[..if same { 2 } else { 4 }] {
            for q in carry.iter().filter(|q| q.acids <= acid) {
                let mz = (neutral + q.add) / f64::from(q.n);
                for peak in p.hits(mz) {
                    let fits = *fits.get_or_insert_with(|| list.iter().any(|w| within(&c, w)));
                    if fits {
                        out.push(matched(p, peak, mz, (ion, "", q.n * sign), c));
                    }
                }
            }
        }
    }
    for k in (0..N).filter(|&k| most[k] > 0) {
        for (loss, mz) in markers(chem, k, sign) {
            for peak in p.hits(mz) {
                let mut part = [0; N];
                part[k] = 1;
                out.push(matched(p, peak, mz, ("marker", loss, sign), part));
            }
        }
    }
    out
}

fn within(part: &Counts, whole: &Counts) -> bool {
    part.iter().zip(whole).all(|(a, b)| a <= b)
}

fn matched(
    p: &Peaks,
    peak: usize,
    mz: f64,
    (ion, loss, z): (&'static str, &'static str, i32),
    part: Counts,
) -> Match {
    Match {
        peak,
        ion,
        part,
        loss,
        z,
        mz,
        err_ppm: (p.at[peak].0 - mz) / mz * 1e6,
        others: 0,
    }
}

/// The evidence for one composition.
#[derive(Clone, Debug, Default)]
pub struct Evidence {
    /// The best explanation of each explained peak, by falling intensity.
    pub matches: Vec<Match>,
    pub share: f64,
    /// Residue classes of the composition that a peak shows (every explanation of that peak holds the class).
    pub shown: Vec<usize>,
    /// Marker ions of a class the composition does not have.
    pub against: Vec<(usize, f64)>,
    /// Fragments that hold the reducing end and only the N-glycan core, of the 5 of the core.
    pub core: usize,
    pub core_fucose: bool,
}

/// `all` from `explain`; `marked`: the marker peaks of the spectrum, `(class, peak)`.
pub fn evidence(whole: &Counts, all: &[Match], p: &Peaks, marked: &[(usize, usize)]) -> Evidence {
    let mut by: Vec<Vec<&Match>> = vec![Vec::new(); p.at.len()];
    // the whole composition with an end is the precursor, not a fragment
    for m in all.iter().filter(|m| {
        within(&m.part, whole) && (m.part != *whole || matches!(m.ion, "B" | "B/Z" | "marker"))
    }) {
        by[m.peak].push(m);
    }
    let mut e = Evidence::default();
    let mut shown = [false; N];
    let mut core = [false; 5];
    let mut sum = 0.0;
    for (i, list) in by.iter().enumerate() {
        let Some(best) = list
            .iter()
            .min_by(|a, b| a.err_ppm.abs().total_cmp(&b.err_ppm.abs()))
        else {
            continue;
        };
        sum += p.at[i].1;
        for (k, s) in shown.iter_mut().enumerate() {
            *s |= list.iter().all(|m| m.part[k] > 0);
        }
        let mut parts: Vec<&Counts> = list.iter().map(|m| &m.part).collect();
        parts.dedup();
        let others = parts.iter().filter(|c| ***c != best.part).count();
        if best.ion == "Y" && others == 0 {
            let c = &best.part;
            let rest: u8 = c[3..].iter().sum();
            let at = match (c[HEX], c[HEXNAC]) {
                (0, 1) => Some(0),
                (h @ 0..=3, 2) => Some(1 + usize::from(h)),
                _ => None,
            };
            if let Some(at) = at.filter(|_| rest == 0 && c[DHEX] <= 1) {
                core[at] = true;
                e.core_fucose |= c[DHEX] == 1 && c[HEX] == 0;
            }
        }
        e.matches.push(Match {
            others,
            ..(*best).clone()
        });
    }
    for &(k, i) in marked.iter().filter(|m| strong(marked, m.0)) {
        if whole[k] == 0
            && by[i].is_empty()
            && !e.against.iter().any(|a| a.0 == k || a.1 == p.at[i].0)
        {
            e.against.push((k, p.at[i].0));
        }
    }
    crate::sortc::slice_by(&mut e.matches, |a, b| {
        p.at[b.peak].1.total_cmp(&p.at[a.peak].1)
    });
    e.share = if p.total > 0.0 { sum / p.total } else { 0.0 };
    e.shown = (0..N).filter(|&k| whole[k] > 0 && shown[k]).collect();
    e.core = core.iter().filter(|x| **x).count();
    e
}

/// The marker peaks of the spectrum. A peak can mark two classes (NeuAc also gives the ions of HexNAc).
pub fn marked(chem: &Chem, sign: i32, p: &Peaks) -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    for k in 0..N {
        for (_, mz) in markers(chem, k, sign) {
            for i in p.hits(mz) {
                out.push((k, i));
            }
        }
    }
    out
}

/// One marker peak can be another ion of the same mass (a label, an adduct): only two different ones speak against a composition
/// (so a sialic acid, with one marker as an anion, never does there).
fn strong(marks: &[(usize, usize)], k: usize) -> bool {
    let mut of = marks.iter().filter(|m| m.0 == k).map(|m| m.1);
    let first = of.next();
    first.is_some() && of.any(|i| Some(i) != first)
}

/// The classes that a marker shows without a second reading.
pub fn sure(marks: &[(usize, usize)]) -> Vec<usize> {
    let mut out = Vec::new();
    for &(k, i) in marks {
        if !out.contains(&k) && !marks.iter().any(|b| b.1 == i && b.0 != k) {
            out.push(k);
        }
    }
    out
}
