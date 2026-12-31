//! The building blocks: residue formulas (monosaccharide minus water), what permethylation and peracetylation add to a residue inside a chain, and the
//! reducing ends. Counts of free groups are those of a residue with one outgoing and one incoming bond; the two chain ends are part of `End::formula`.
//! A branch point has one free group less and its extra terminal residue one more, so the sum holds for every branching.

use crate::elements::mass_of;

/// Atoms of C, H, N, O, S, P.
pub type Atoms = [i64; 6];
const EL: [&str; 6] = ["C", "H", "N", "O", "S", "P"];
pub const N: usize = 11;
/// How many of each residue, in the order of `RESIDUES`.
pub type Counts = [u8; N];

pub struct Residue {
    pub name: &'static str,
    atoms: Atoms,
    /// Methyl groups added by permethylation, acetyl groups added by peracetylation; None = the product is not one defined formula.
    methyl: Option<i64>,
    acetyl: Option<i64>,
    /// Sulfate and phosphate sit on a sugar, they are not a unit of the chain.
    pub sugar: bool,
}

const fn r(
    name: &'static str,
    atoms: Atoms,
    methyl: Option<i64>,
    acetyl: Option<i64>,
    sugar: bool,
) -> Residue {
    Residue {
        name,
        atoms,
        methyl,
        acetyl,
        sugar,
    }
}

pub const HEX: usize = 0;
pub const HEXNAC: usize = 1;
pub const DHEX: usize = 2;
pub const NEUAC: usize = 3;
pub const NEUGC: usize = 4;
pub const HEXA: usize = 6;
pub const KDN: usize = 7;
pub const SULF: usize = 9;
pub const PHOS: usize = 10;

/// A sulfate takes the place of one methyl or acetyl group. HexN (a free amine) and phosphate give several products when derivatized.
pub const RESIDUES: [Residue; N] = [
    r("Hex", [6, 10, 0, 5, 0, 0], Some(3), Some(3), true),
    r("HexNAc", [8, 13, 1, 5, 0, 0], Some(3), Some(2), true),
    r("dHex", [6, 10, 0, 4, 0, 0], Some(2), Some(2), true),
    r("NeuAc", [11, 17, 1, 8, 0, 0], Some(5), Some(3), true),
    r("NeuGc", [11, 17, 1, 9, 0, 0], Some(6), Some(4), true),
    r("Pent", [5, 8, 0, 4, 0, 0], Some(2), Some(2), true),
    r("HexA", [6, 8, 0, 6, 0, 0], Some(3), Some(2), true),
    r("Kdn", [9, 14, 0, 8, 0, 0], Some(5), Some(4), true),
    r("HexN", [6, 11, 1, 4, 0, 0], None, None, true),
    r("Sulf", [0, 0, 0, 3, 1, 0], Some(-1), Some(-1), false),
    r("Phos", [0, 1, 0, 3, 0, 1], None, None, false),
];

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Deriv {
    Native,
    Permethylated,
    Peracetylated,
}

pub const DERIVS: [(&str, Deriv); 3] = [
    ("native", Deriv::Native),
    ("permethylated", Deriv::Permethylated),
    ("peracetylated", Deriv::Peracetylated),
];

/// The reducing end: `H2O` of a free glycan, two more H after reduction, or the glycan-label product minus the glycan.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct End {
    pub name: &'static str,
    atoms: Atoms,
    /// Free OH groups of the two chain ends (they are methylated or acetylated too); None = a label that is used on native glycans only.
    groups: Option<i64>,
}

pub const ENDS: [End; 7] = [
    end("free", [0, 2, 0, 1, 0, 0], Some(2)),
    end("reduced", [0, 4, 0, 1, 0, 0], Some(3)),
    end("2-AB", [7, 10, 2, 1, 0, 0], None),
    end("2-AA", [7, 9, 1, 2, 0, 0], None),
    end("PA", [5, 8, 2, 1, 0, 0], None),
    end("procainamide", [13, 23, 3, 2, 0, 0], None),
    end("RFMS", [17, 23, 5, 2, 0, 0], None),
];

const fn end(name: &'static str, atoms: Atoms, groups: Option<i64>) -> End {
    End {
        name,
        atoms,
        groups,
    }
}

const CH2: Atoms = [1, 2, 0, 0, 0, 0];
const C2H2O: Atoms = [2, 2, 0, 1, 0, 0];
pub const WATER: Atoms = [0, 2, 0, 1, 0, 0];

#[inline(never)]
pub fn add(a: &Atoms, b: &Atoms, k: i64) -> Atoms {
    std::array::from_fn(|i| a[i] + k * b[i])
}

#[inline(never)]
pub fn mass(a: &Atoms) -> f64 {
    a.iter()
        .zip(EL)
        .map(|(&n, e)| n as f64 * mass_of(e).unwrap_or(0.0))
        .sum()
}

/// Hill order for what holds carbon (every glycan does).
pub fn text(a: &Atoms) -> String {
    let mut out = String::new();
    for (&n, e) in a.iter().zip(EL) {
        if n > 0 {
            out.push_str(e);
        }
        if n > 1 {
            out.push_str(&n.to_string());
        }
    }
    out
}

/// One chemistry: residues and ends as they are after the derivatization.
pub struct Chem {
    pub deriv: Deriv,
    pub end: End,
    /// The added group: nothing, CH2 or C2H2O.
    pub cap: Atoms,
    res: [Option<Atoms>; N],
    pub end_atoms: Atoms,
}

impl Chem {
    /// None when the label is not used on a derivatized glycan.
    pub fn new(deriv: Deriv, end: End) -> Option<Chem> {
        let cap = match deriv {
            Deriv::Native => [0; 6],
            Deriv::Permethylated => CH2,
            Deriv::Peracetylated => C2H2O,
        };
        let groups = if deriv == Deriv::Native {
            0
        } else {
            end.groups?
        };
        let mut res = [None; N];
        for (to, r) in res.iter_mut().zip(&RESIDUES) {
            let n = match deriv {
                Deriv::Native => Some(0),
                Deriv::Permethylated => r.methyl,
                Deriv::Peracetylated => r.acetyl,
            };
            if let Some(n) = n {
                *to = Some(add(&r.atoms, &cap, n));
            }
        }
        Some(Chem {
            deriv,
            end,
            cap,
            res,
            end_atoms: add(&end.atoms, &cap, groups),
        })
    }

    pub fn residue(&self, i: usize) -> Option<&Atoms> {
        self.res[i].as_ref()
    }

    /// The residues of a composition, without ends.
    pub fn chain(&self, c: &Counts) -> Atoms {
        let mut out = [0; 6];
        for (&n, r) in c.iter().zip(&self.res) {
            if let Some(r) = r.as_ref().filter(|_| n > 0) {
                out = add(&out, r, i64::from(n));
            }
        }
        out
    }
}

/// `Hex5HexNAc4NeuAc2`; `brackets` writes `Hex(5)HexNAc(4)NeuAc(2)`.
pub fn name(c: &Counts, brackets: bool) -> String {
    let mut out = String::new();
    for (&n, r) in c.iter().zip(&RESIDUES) {
        if n > 0 {
            out.push_str(r.name);
            out.push_str(if brackets { "(" } else { "" });
            out.push_str(&i64::from(n).to_string());
            out.push_str(if brackets { ")" } else { "" });
        }
    }
    out
}

pub fn sugars(c: &Counts) -> u32 {
    c.iter()
        .zip(&RESIDUES)
        .filter(|(_, r)| r.sugar)
        .map(|(&n, _)| u32::from(n))
        .sum()
}

/// A sulfate or phosphate needs a sugar to sit on.
pub fn carried(c: &Counts) -> bool {
    let s = sugars(c);
    s > 0 && u32::from(c[SULF]) + u32::from(c[PHOS]) <= s
}
