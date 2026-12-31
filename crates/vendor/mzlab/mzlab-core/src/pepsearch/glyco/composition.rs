//! The compositions that are looked for: a list the user gives, or a set made by rule, each with the masses the peptide keeps when the glycan breaks (Y ions).

use crate::error::{Error, Result};
use crate::glycan::{
    mass, name, Chem, Counts, Deriv, DHEX, ENDS, HEX, HEXNAC, NEUAC, NEUGC, RESIDUES,
};

/// Compositions of one list.
const MOST: usize = 5000;
/// Of one residue in a composition.
const MOST_OF_ONE: u8 = 30;
/// The first ions of `Glycan::kept`: the bare peptide and the core.
const CORE_HEX: u8 = 3;

#[derive(Debug, Clone, PartialEq)]
pub struct Glycan {
    pub counts: Counts,
    /// Added to the peptide, Da.
    pub mass: f64,
    /// What a Y ion keeps of it, Da: nothing first, then the core, then the rest. The whole glycan is not one: it is the precursor.
    pub(super) kept: Vec<f64>,
    /// How many of `kept` are the bare peptide and the core.
    pub(super) core: usize,
    /// The decoy: the same core with a rest no composition explains. Its mass, and its ions beyond the core, are 1 to 30 Da more.
    pub(super) decoy_mass: f64,
    pub(super) shifted: Vec<f64>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Glycans {
    pub all: Vec<Glycan>,
    /// Mass of one HexNAc.
    pub(super) hexnac: f64,
}

fn chem() -> Result<Chem> {
    Chem::new(Deriv::Native, ENDS[0]).ok_or_else(|| Error::new("err.glycan.query"))
}

/// splitmix64 as a number from 0 to 1.
fn unit(seed: u64) -> f64 {
    let mut z = seed.wrapping_add(0x9e37_79b9_7f4a_7c15);
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
}

/// The parts of a composition that stay on the peptide, the core first. An arm grows on the three hexoses of the core; an acid needs a hexose of an arm.
fn parts(c: &Counts) -> (Vec<Counts>, usize) {
    let mut out: Vec<Counts> = vec![];
    let part = |hexnac: u8, hex: u8, dhex: u8| {
        let mut p = [0; RESIDUES.len()];
        (p[HEXNAC], p[HEX], p[DHEX]) = (hexnac, hex, dhex);
        p
    };
    let fucose = c[DHEX].min(1);
    out.push(part(0, 0, 0));
    for hexnac in 1..=c[HEXNAC].min(2) {
        let hexoses = if hexnac == 2 { c[HEX].min(CORE_HEX) } else { 0 };
        for hex in 0..=hexoses {
            out.extend((0..=fucose).map(|f| part(hexnac, hex, f)));
        }
    }
    let core = out.len();
    if c[HEXNAC] >= 2 && c[HEX] >= CORE_HEX {
        grown(c, &mut out);
    }
    out.retain(|p| p != c);
    let core = core.min(out.len());
    (out, core)
}

/// Every part beyond the core.
fn grown(c: &Counts, out: &mut Vec<Counts>) {
    let others: Vec<usize> = (0..c.len())
        .filter(|i| !matches!(*i, HEX | HEXNAC) && c[*i] > 0)
        .collect();
    for hexnac in 2..=c[HEXNAC] {
        for hex in CORE_HEX..=c[HEX] {
            let mut some: Vec<Counts> = vec![[0; RESIDUES.len()]];
            for k in &others {
                let from = std::mem::take(&mut some);
                for p in from {
                    some.extend((0..=c[*k]).map(|n| {
                        let mut q = p;
                        q[*k] = n;
                        q
                    }));
                }
            }
            for mut p in some {
                (p[HEXNAC], p[HEX]) = (hexnac, hex);
                let in_core = hexnac == 2 && hex == CORE_HEX && p[DHEX] <= 1;
                let plain = others.iter().all(|k| *k == DHEX || p[*k] == 0);
                if p[NEUAC] + p[NEUGC] <= hex - CORE_HEX && !(in_core && plain) {
                    out.push(p);
                }
            }
        }
    }
}

impl Glycan {
    fn new(chem: &Chem, counts: Counts) -> Glycan {
        let of = |c: &Counts| mass(&chem.chain(c));
        let (parts, core) = parts(&counts);
        let kept: Vec<f64> = parts.iter().map(of).collect();
        let seed = counts
            .iter()
            .fold(0u64, |h, n| h.wrapping_mul(31).wrapping_add(u64::from(*n)));
        // the shifts of the decoys of pGlyco 2 (10.1038/s41467-017-00535-2); there the core moves too, and a wrong composition on the right peptide goes unseen
        let more = |i: usize| 1.0 + 29.0 * unit(seed.wrapping_mul(1009).wrapping_add(i as u64));
        let shifted = kept.iter().enumerate();
        let shifted = shifted.map(|(i, m)| if i < core { *m } else { m + more(i) });
        Glycan {
            counts,
            mass: of(&counts),
            decoy_mass: of(&counts) + more(0),
            shifted: shifted.collect(),
            kept,
            core,
        }
    }

    /// `Hex5HexNAc4NeuAc2`.
    pub fn name(&self) -> String {
        name(&self.counts, false)
    }
}

/// One composition: `Hex5HexNAc4NeuAc2`, `HexNAc(4)Hex(5)NeuAc(2)`. Fuc is dHex.
fn read_one(text: &str) -> Option<Counts> {
    let mut rest = text;
    let mut out: Counts = [0; RESIDUES.len()];
    while !rest.is_empty() {
        let end = rest.find(|c: char| c == '(' || c.is_ascii_digit())?;
        let (word, after) = rest.split_at(end);
        let word = match word.trim() {
            w if w.eq_ignore_ascii_case("fuc") => "dHex",
            w => w,
        };
        let i = RESIDUES
            .iter()
            .position(|r| r.name.eq_ignore_ascii_case(word))?;
        let after = after.strip_prefix('(').unwrap_or(after);
        let digits = after.len() - after.trim_start_matches(|c: char| c.is_ascii_digit()).len();
        let n: u8 = after[..digits].parse().ok()?;
        out[i] = out[i].checked_add(n).filter(|n| *n <= MOST_OF_ONE)?;
        let after = &after[digits..];
        rest = after.strip_prefix(')').unwrap_or(after).trim_start();
    }
    (out.iter().any(|n| *n > 0)).then_some(out)
}

/// The N-glycans a mammal can make, by rule: high mannose, hybrid and complex, up to five arms. `neugc`: with the acid that humans do not make.
fn made(neugc: bool) -> Vec<Counts> {
    let mut out = vec![];
    let mut add = |hexnac: u8, hex: u8, dhex: u8, neuac: u8, neugc: u8| {
        let mut c = [0; RESIDUES.len()];
        (c[HEXNAC], c[HEX], c[DHEX]) = (hexnac, hex, dhex);
        (c[NEUAC], c[NEUGC]) = (neuac, neugc);
        out.push(c);
    };
    for dhex in 0..=1 {
        add(1, 0, dhex, 0, 0);
        for hex in 0..=if dhex == 0 { 12 } else { 5 } {
            add(2, hex, dhex, 0, 0);
        }
    }
    for hexnac in 3..=7u8 {
        let arms = hexnac - 2;
        for hex in 3..=(hexnac + 1).max(6) {
            for dhex in 0..=(arms + 1).min(4) {
                let acids = arms.min(hex - 3).min(4);
                for all in 0..=acids {
                    for gc in 0..=if neugc { all } else { 0 } {
                        add(hexnac, hex, dhex, all - gc, gc);
                    }
                }
            }
        }
    }
    out
}

impl Glycans {
    /// `human`, `mammal`, or `given` for a list of the user.
    pub(super) fn set(&self, text: &str) -> String {
        let made = ["human", "mammal"].contains(&text.trim());
        (if made { text.trim() } else { "given" }).to_string()
    }

    /// Of the names, one for each line: two files with the same compositions have the same one.
    pub(super) fn sha256(&self) -> String {
        let names: Vec<String> = self.all.iter().map(Glycan::name).collect();
        crate::budget::sha256_hex(names.join("\n").as_bytes())
    }

    /// `human` and `mammal` are sets made by rule; anything else is a list, one composition for each line or between commas.
    pub fn read(text: &str) -> Result<Glycans> {
        let chem = chem()?;
        let mut counts: Vec<Counts> = match text.trim() {
            "human" => made(false),
            "mammal" => made(true),
            list => {
                // `%` opens a mass or a comment in the lists of other programs
                let lines = list.lines().filter(|l| !l.starts_with('#'));
                let lines = lines.filter_map(|l| l.split('%').next());
                let each = lines.flat_map(|l| l.split([',', ';'])).map(str::trim);
                let written = each.filter(|t| !t.is_empty());
                let bad = |t: &str| Error::new("err.pepsearch.glycan").with("text", t);
                written
                    .map(|t| read_one(t).ok_or_else(|| bad(t)))
                    .collect::<Result<_>>()?
            }
        };
        crate::sortc::slice_ord(&mut counts);
        counts.dedup();
        if counts.is_empty() || counts.len() > MOST {
            let n = counts.len().to_string();
            return Err(Error::new("err.pepsearch.glycan").with("text", n));
        }
        let mut one = [0; RESIDUES.len()];
        one[HEXNAC] = 1;
        Ok(Glycans {
            all: counts.into_iter().map(|c| Glycan::new(&chem, c)).collect(),
            hexnac: mass(&chem.chain(&one)),
        })
    }
}
