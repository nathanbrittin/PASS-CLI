//! A spectral library as a table of transitions: the column names of OpenSWATH, DIA-NN, Spectronaut and PeakView.

use std::collections::{BTreeMap, HashMap, HashSet};

use super::assay::{Assay, Chain, Ion};
use crate::error::{Error, Result};
use crate::pepsearch::{Masses, Settings, SHUFFLES};

/// The columns, with the names each program gives them. Read without case, dots, underscores and spaces.
const COLUMNS: [(&str, &[&str]); 12] = [
    (
        "peptide",
        &[
            "fullunimodpeptidename",
            "modifiedpeptide",
            "modifiedpeptidesequence",
            "modifiedsequence",
            "modificationsequence",
            "intmodifiedpeptide",
        ],
    ),
    ("charge", &["precursorcharge", "precz"]),
    ("mz", &["precursormz", "q1"]),
    ("product", &["productmz", "fragmentmz", "q3"]),
    (
        "intensity",
        &[
            "libraryintensity",
            "relativeintensity",
            "relativefragmentintensity",
            "relativefragmentionintensity",
        ],
    ),
    (
        "rt",
        &[
            "trrecalibrated",
            "irt",
            "normalizedretentiontime",
            "rtdetected",
            "retentiontime",
            "averageexperimentalretentiontime",
            "rt",
        ],
    ),
    (
        "protein",
        &[
            "uniprotid",
            "uniprotids",
            "proteinids",
            "proteinid",
            "proteinname",
            "proteingroup",
            "proteingroups",
        ],
    ),
    ("type", &["fragmenttype", "frgtype"]),
    (
        "number",
        &["fragmentseriesnumber", "fragmentnumber", "frgnr", "frgnum"],
    ),
    ("fcharge", &["fragmentcharge", "frgz", "frgcharge"]),
    ("loss", &["fragmentlosstype"]),
    ("decoy", &["decoy"]),
];

/// A library m/z this far from the computed one belongs to another fragment.
const FAR: f64 = 0.02;
/// Shorter fragments are the same in too many peptides, and y1 is that of the decoy too.
const SHORTEST: usize = 3;
/// Fragments kept for each precursor, the tallest.
pub(super) const MOST: usize = 12;
/// A precursor needs this many.
pub(super) const LEAST: usize = 4;

#[derive(Debug, Clone, Default, PartialEq)]
pub struct Library {
    pub assays: Vec<Assay>,
    /// Precursors left out, by reason: `modification`, `fragments`, `noDecoy`, `mass`.
    pub left: BTreeMap<&'static str, usize>,
    /// Rows of decoys of another program.
    pub decoys: usize,
}

fn plain(name: &str) -> String {
    let keep = |c: &char| !matches!(c, '.' | '_' | ' ' | '"' | '\u{feff}' | '\r');
    name.chars()
        .filter(keep)
        .collect::<String>()
        .to_ascii_lowercase()
}

/// The masses some programs round, as names.
const ROUND: [(&str, &str); 6] = [
    ("+57", "Carbamidomethyl"),
    ("+16", "Oxidation"),
    ("+42", "Acetyl"),
    ("+80", "Phospho"),
    ("+1", "Deamidated"),
    ("+0.98", "Deamidated"),
];

/// `_AC(UniMod:4)DEK_` or `_AC[Carbamidomethyl (C)]DEK_` in the notation of `peptide`.
fn notation(text: &str) -> String {
    let text = text.trim_matches(|c| matches!(c, '_' | '.' | '"' | ' '));
    let mut out = String::with_capacity(text.len() + 8);
    let mut rest = text;
    while let Some(c) = rest.chars().next() {
        if c != '(' && c != '[' {
            // a `-` after a bracket at the start is there already
            if c != '_' && c != '.' && !(c == '-' && out.ends_with('-')) {
                out.push(c);
            }
            rest = &rest[c.len_utf8()..];
            continue;
        }
        // to the bracket that closes this one: names hold brackets too
        let mut depth = 0;
        let end = rest.char_indices().find_map(|(i, c)| {
            depth += i32::from(matches!(c, '(' | '[')) - i32::from(matches!(c, ')' | ']'));
            (depth == 0).then_some(i)
        });
        let end = end.unwrap_or(rest.len() - 1);
        let name = rest[1..end].trim();
        let name = name.split_once(" (").map_or(name, |(n, _)| n);
        let round = ROUND.iter().find(|r| r.0 == name || r.0[1..] == *name);
        let name = round.map_or(name, |r| r.1);
        let first = out.is_empty();
        out.push('[');
        match name.get(..7).filter(|p| p.eq_ignore_ascii_case("unimod:")) {
            Some(_) => {
                out.push_str("UNIMOD:");
                out.push_str(&name[7..]);
            }
            None => out.push_str(name),
        }
        out.push(']');
        if first {
            out.push('-');
        }
        rest = &rest[(end + 1).min(rest.len())..];
    }
    out
}

/// `2/sp|A|A_X/sp|B|B_X`, `A;B` or one accession.
fn accessions(text: &str) -> Vec<String> {
    let text = text.trim_matches(|c| c == '"' || c == ' ');
    let counted = text
        .split_once('/')
        .filter(|(n, _)| n.parse::<u32>().is_ok());
    let parts: Vec<&str> = match counted {
        Some((_, rest)) => rest.split('/').collect(),
        None => text.split(';').collect(),
    };
    let mut out: Vec<String> = vec![];
    for p in parts.iter().map(|p| p.trim()).filter(|p| !p.is_empty()) {
        if !out.iter().any(|o| o == p) {
            out.push(p.to_string());
        }
    }
    out
}

#[derive(Default)]
pub(super) struct Row {
    pub peptide: String,
    pub charge: i32,
    pub rt: Option<f64>,
    pub proteins: String,
    /// Product m/z, intensity, side, number, charge.
    pub ions: Vec<(f64, f64, bool, usize, u8)>,
}

impl Library {
    pub fn read(bytes: &[u8]) -> Result<Library> {
        let text = String::from_utf8_lossy(bytes);
        let mut lines = text.lines();
        let head = lines.next().unwrap_or("");
        let tab = if head.contains('\t') { '\t' } else { ',' };
        let names: Vec<String> = head.split(tab).map(plain).collect();
        let mut at = HashMap::new();
        for (key, known) in COLUMNS {
            let k = known.iter().find_map(|n| names.iter().position(|c| c == n));
            if let Some(k) = k {
                at.insert(key, k);
            }
        }
        for key in [
            "peptide",
            "charge",
            "product",
            "intensity",
            "type",
            "number",
        ] {
            if !at.contains_key(key) {
                return Err(Error::new("err.pepdia.column").with("column", key));
            }
        }
        let mut out = Library::default();
        let mut place: HashMap<(String, i32), usize> = HashMap::new();
        let mut rows: Vec<Row> = vec![];
        for line in lines {
            let cells: Vec<&str> = line.split(tab).collect();
            let cell = |key: &str| -> &str {
                let c = at.get(key).and_then(|k| cells.get(*k));
                c.map_or("", |c| c.trim_matches(|c| matches!(c, '"' | ' ' | '\r')))
            };
            if matches!(cell("decoy"), "1" | "true" | "True" | "TRUE") {
                out.decoys += 1;
                continue;
            }
            let charge = cell("charge").parse::<f64>().unwrap_or(0.0) as i32;
            if charge < 1 || cell("peptide").is_empty() {
                continue;
            }
            let key = (cell("peptide").to_string(), charge);
            let k = *place.entry(key).or_insert_with(|| {
                rows.push(Row {
                    peptide: cell("peptide").to_string(),
                    charge,
                    rt: cell("rt").parse().ok().filter(|v: &f64| v.is_finite()),
                    proteins: cell("protein").to_string(),
                    ions: vec![],
                });
                rows.len() - 1
            });
            let first = match cell("type") {
                "b" | "B" => true,
                "y" | "Y" => false,
                _ => continue,
            };
            if !matches!(cell("loss"), "" | "noloss" | "None" | "none") {
                continue;
            }
            let number = |key: &str| cell(key).parse::<f64>().ok().filter(|v| v.is_finite());
            if let (Some(mz), Some(y), Some(n)) =
                (number("product"), number("intensity"), number("number"))
            {
                let z = number("fcharge").unwrap_or(1.0) as u8;
                if y > 0.0 {
                    rows[k].ions.push((mz, y, first, n as usize, z));
                }
            }
        }
        out.build(rows)?;
        if out.assays.is_empty() {
            return Err(Error::new("err.pepdia.empty"));
        }
        Ok(out)
    }

    fn drop(&mut self, why: &'static str) {
        *self.left.entry(why).or_default() += 1;
    }

    pub(super) fn build(&mut self, rows: Vec<Row>) -> Result<()> {
        let masses = Masses::new(&Settings::standard()?)?;
        let mut chains = vec![];
        for r in &rows {
            chains.push(Chain::read(&notation(&r.peptide), &masses).ok());
        }
        let folded = |c: &Chain| -> Vec<u8> {
            let one = |b: &u8| if matches!(b, b'I' | b'J') { b'L' } else { *b };
            c.letters.iter().map(one).collect()
        };
        let targets: HashSet<Vec<u8>> = chains.iter().flatten().map(folded).collect();
        for (r, chain) in rows.into_iter().zip(chains) {
            let Some(chain) = chain else {
                self.drop("modification");
                continue;
            };
            // the precursors of one sequence get the same decoy
            let free = (0..=SHUFFLES).find(|k| !targets.contains(&folded(&chain.turned(*k))));
            let Some(decoy) = free.map(|k| chain.turned(k)) else {
                self.drop("noDecoy");
                continue;
            };
            let mut ions: Vec<Ion> = vec![];
            for (mz, y, first, number, charge) in r.ions {
                let own = chain.ion(&masses, first, number, charge);
                let own = own.filter(|m| (m - mz).abs() <= FAR && number >= SHORTEST);
                if let (Some(mz), Some(d)) = (own, decoy.ion(&masses, first, number, charge)) {
                    let ion = Ion {
                        mz,
                        decoy: d,
                        share: y as f32,
                        first,
                        number: number as u8,
                        charge,
                    };
                    let same =
                        |i: &Ion| (i.first, i.number, i.charge) == (first, ion.number, charge);
                    if !ions.iter().any(same) {
                        ions.push(ion);
                    }
                }
            }
            crate::sortc::by(&mut ions, |a, b| {
                b.share.total_cmp(&a.share).then(a.mz.total_cmp(&b.mz))
            });
            ions.truncate(MOST);
            if ions.len() < LEAST {
                self.drop("fragments");
                continue;
            }
            let top = ions[0].share;
            ions.iter_mut().for_each(|i| i.share /= top);
            self.assays.push(Assay {
                mz: chain.mass(&masses) / f64::from(r.charge) + masses.proton,
                sequence: String::from_utf8_lossy(&chain.letters).into_owned(),
                peptide: notation(&r.peptide),
                charge: r.charge,
                rt: r.rt,
                proteins: accessions(&r.proteins),
                ions,
            });
        }
        Ok(())
    }
}

#[cfg(test)]
#[path = "library_tests.rs"]
mod tests;
