//! What one modification is: the short table of names, and the reading of the text between the brackets.

use super::atoms::Atoms;
use super::bracket::parse_targets;
use super::read::unsupported;
use super::Target;
use crate::error::{Error, Result};

/// A modification of the table. `id` and `name` are the Unimod ones; `sites` are its usual sites, a part of the ones Unimod lists.
#[derive(Debug, PartialEq)]
pub struct Known {
    pub id: u32,
    pub name: &'static str,
    /// What the residue gains, without the hydrogen it loses.
    pub formula: &'static str,
    pub sites: &'static str,
    /// Neutral losses seen in fragments: the residues, the formula lost.
    pub losses: &'static [(&'static str, &'static str)],
}

const fn row(id: u32, name: &'static str, formula: &'static str, sites: &'static str) -> Known {
    Known {
        id,
        name,
        formula,
        sites,
        losses: &[],
    }
}

const fn losing(k: Known, losses: &'static [(&'static str, &'static str)]) -> Known {
    Known { losses, ..k }
}

/// `tools/peptide_reference.py` checks every row against Unimod.
pub static KNOWN: [Known; 42] = [
    row(1, "Acetyl", "C2H2O", "K,N-term"),
    row(2, "Amidated", "HNO-1", "C-term"),
    row(4, "Carbamidomethyl", "C2H3NO", "C"),
    row(5, "Carbamyl", "CHNO", "K,N-term"),
    row(6, "Carboxymethyl", "C2H2O2", "C"),
    row(7, "Deamidated", "H-1N-1O", "N,Q"),
    losing(row(21, "Phospho", "HO3P", "S,T,Y"), &[("ST", "H3O4P")]),
    row(23, "Dehydrated", "H-2O-1", "S,T,D"),
    row(24, "Propionamide", "C3H5NO", "C"),
    row(27, "Glu->pyro-Glu", "H-2O-1", "N-term:E"),
    row(28, "Gln->pyro-Glu", "H-3N-1", "N-term:Q"),
    row(30, "Cation:Na", "H-1Na", "D,E,C-term"),
    row(34, "Methyl", "CH2", "K,R"),
    losing(row(35, "Oxidation", "O", "M,W,H"), &[("M", "CH4OS")]),
    row(36, "Dimethyl", "C2H4", "K,R,N-term"),
    row(37, "Trimethyl", "C3H6", "K"),
    row(39, "Methylthio", "CH2S", "C"),
    losing(row(40, "Sulfo", "O3S", "S,T,Y"), &[("STY", "O3S")]),
    row(41, "Hex", "C6H10O5", "S,T,K,N"),
    row(43, "HexNAc", "C8H13NO5", "N,S,T"),
    row(44, "Farnesyl", "C15H24", "C"),
    row(47, "Palmitoyl", "C16H30O", "C"),
    row(58, "Propionyl", "C3H4O", "K,N-term"),
    row(64, "Succinyl", "C4H4O3", "K"),
    row(108, "Nethylmaleimide", "C6H7NO2", "C"),
    row(121, "GG", "C4H6N2O2", "K"),
    row(122, "Formyl", "CO", "K,N-term"),
    row(188, "Label:13C(6)", "C-6[13C6]", "K,R"),
    row(214, "iTRAQ4plex", "C4H12[13C3]N[15N1]O", "K,N-term"),
    row(259, "Label:13C(6)15N(2)", "C-6[13C6]N-2[15N2]", "K"),
    row(267, "Label:13C(6)15N(4)", "C-6[13C6]N-4[15N4]", "R"),
    row(299, "Carboxy", "CO2", "D,E"),
    row(354, "Nitro", "H-1NO2", "Y"),
    row(374, "Dehydro", "H-1", "C"),
    row(425, "Dioxidation", "O2", "M,W"),
    row(481, "Label:2H(4)", "H-4[2H4]", "K"),
    row(730, "iTRAQ8plex", "C7H24[13C7]N3[15N1]O3", "K,N-term"),
    row(737, "TMT6plex", "C8H20[13C4]N[15N1]O2", "K,N-term"),
    row(747, "Malonyl", "C3H2O3", "K"),
    row(1289, "Butyryl", "C4H6O", "K"),
    row(1363, "Crotonyl", "C4H4O", "K"),
    row(2016, "TMTpro", "C8H25[13C7]N[15N2]O3", "K,N-term"),
];

/// A written mass further than this from the formula beside it is another modification, not a rounding.
const SAME_MASS: f64 = 0.02;
const MAX_MASS: f64 = 1e6;

/// The text between two brackets, and what it adds.
#[derive(Debug, Clone, PartialEq)]
pub struct Modification {
    /// The descriptors as they were written, in order (`Phospho`, `Obs:+79.978`, `INFO:...`).
    pub tags: Vec<String>,
    pub atoms: Atoms,
    pub known: Option<&'static Known>,
    /// The sites of a `Position:` descriptor.
    pub positions: Option<Vec<Target>>,
}

/// What one descriptor says.
enum Said {
    Known(&'static Known),
    Formula(Atoms),
    Mass(f64),
    /// A mass someone measured: never preferred to a computed one.
    Observed(f64),
    Positions(Vec<Target>),
    Info,
    /// A name or an accession of a list that is not here.
    Foreign,
}

impl Modification {
    pub(super) fn new(tags: Vec<String>) -> Result<Self> {
        let mut out = Modification {
            tags,
            atoms: Atoms::default(),
            known: None,
            positions: None,
        };
        let (mut formula, mut mass, mut observed): (Option<Atoms>, Option<f64>, Option<f64>) =
            (None, None, None);
        let mut foreign = None;
        for tag in &out.tags {
            let atoms = match said(tag)? {
                Said::Known(k) => {
                    out.known = Some(k);
                    Atoms::table(k.formula)
                }
                Said::Formula(a) => a,
                Said::Mass(m) => {
                    if mass.is_some_and(|x| (x - m).abs() > SAME_MASS) {
                        return Err(differ(&out.tags));
                    }
                    mass = mass.or(Some(m));
                    continue;
                }
                Said::Observed(m) => {
                    observed = observed.or(Some(m));
                    continue;
                }
                Said::Positions(t) => {
                    out.positions = Some(t);
                    continue;
                }
                Said::Info => continue,
                Said::Foreign => {
                    foreign = foreign.or(Some(tag));
                    continue;
                }
            };
            if formula.as_ref().is_some_and(|f| *f != atoms) {
                return Err(differ(&out.tags));
            }
            formula = Some(atoms);
        }
        out.atoms = match (formula, mass.or(observed)) {
            (Some(f), _) if mass.is_some_and(|m| (f.mass() - m).abs() > SAME_MASS) => {
                return Err(differ(&out.tags));
            }
            (Some(f), _) => f,
            (None, Some(gap)) => Atoms {
                gap,
                ..Atoms::default()
            },
            (None, None) => match foreign {
                Some(tag) => return Err(unknown(tag)),
                None => Atoms::default(),
            },
        };
        Ok(out)
    }

    /// Only a comment: it adds nothing and takes no site.
    pub fn is_note(&self) -> bool {
        self.atoms.is_zero() && self.known.is_none()
    }

    pub(super) fn text(&self) -> String {
        self.tags.join("|")
    }
}

fn differ(tags: &[String]) -> Error {
    Error::new("err.peptide.differ").with("text", tags.join("|"))
}

fn unknown(tag: &str) -> Error {
    Error::new("err.peptide.modification").with("name", tag)
}

/// `text` without `prefix`, whatever its capitals.
fn after<'a>(text: &'a str, prefix: &str) -> Option<&'a str> {
    let head = text.get(..prefix.len())?;
    head.eq_ignore_ascii_case(prefix)
        .then(|| &text[prefix.len()..])
}

fn named(name: &str) -> Option<&'static Known> {
    KNOWN
        .iter()
        .find(|k| k.name == name)
        .or_else(|| KNOWN.iter().find(|k| k.name.eq_ignore_ascii_case(name)))
}

/// `+15.9949`; none when the text is not a signed number.
fn shift(text: &str) -> Option<f64> {
    let digits = text.strip_prefix(['+', '-'])?;
    let (whole, part) = digits.split_once('.').unwrap_or((digits, "0"));
    let all = |s: &str| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit());
    let v = (all(whole) && all(part)).then(|| text.parse::<f64>().ok())??;
    (v.abs() <= MAX_MASS).then_some(v)
}

fn said(tag: &str) -> Result<Said> {
    if after(tag, "INFO:").is_some() {
        return Ok(Said::Info);
    }
    if let Some(list) = after(tag, "Position:") {
        return match parse_targets(list) {
            Some(t) => Ok(Said::Positions(t)),
            None => Err(unknown(tag)),
        };
    }
    for rule in ["Limit:", "CoMKP", "CoMUP", "Colocalise"] {
        if after(tag, rule).is_some() {
            return Err(unsupported("placement"));
        }
    }
    if let Some(f) = after(tag, "Formula:") {
        if f.contains(':') {
            return Err(unsupported("chargedFormula"));
        }
        return Atoms::parse(f).map(Said::Formula);
    }
    if let Some(id) = after(tag, "UNIMOD:") {
        let id: u32 = id.parse().map_err(|_| unknown(tag))?;
        let k = KNOWN.iter().find(|k| k.id == id);
        return Ok(k.map_or(Said::Foreign, Said::Known));
    }
    if tag.starts_with(['+', '-']) {
        return shift(tag).map(Said::Mass).ok_or_else(|| unknown(tag));
    }
    if let Some(m) = after(tag, "Obs:") {
        return shift(m).map(Said::Observed).ok_or_else(|| unknown(tag));
    }
    for prefix in ["U:", "M:", "R:", "X:", "G:", "C:"] {
        let Some(rest) = after(tag, prefix) else {
            continue;
        };
        if let Some(m) = shift(rest) {
            return Ok(Said::Mass(m));
        }
        let k = (prefix == "U:").then(|| named(rest)).flatten();
        return Ok(k.map_or(Said::Foreign, Said::Known));
    }
    Ok(named(tag).map_or(Said::Foreign, Said::Known))
}
