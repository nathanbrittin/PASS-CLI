//! The panel list: a CSV (`,`, `;` or tab, header first, `#` and empty lines skipped) with one transition for each row. `peptide` (ProForma), `charge` and
//! `ion` (`y7`, `y7^2`, `y7-H3PO4`) are needed; `rt` and `window` (min, whole width), `quantifier`, `amount` (of a labelled standard), `q1` and `q3` are not.
//! The masses are computed from the peptide. A written `q1` or `q3` replaces the computed one only to find the trace: some methods use a shifted value.
//! Peptides that differ only by isotopes are one group, from the least labelled to the most.

use std::collections::{BTreeMap, BTreeSet};

use crate::error::{Error, Result};
use crate::peptide::{Atoms, Form, FragmentOpts, Peptide, Place, Series, Site, Target};
use crate::reflist::{separator, split};

/// One ion of a precursor.
#[derive(Debug, Clone, PartialEq)]
pub struct Transition {
    /// Q1 and Q3 the trace is looked for at.
    pub q1: f64,
    pub q3: f64,
    /// Q3 computed from the peptide.
    pub mz: f64,
    pub quantifier: bool,
    /// The line of the list, from 1.
    pub line: usize,
}

/// One labelled (or unlabelled) version of a peptide.
#[derive(Debug, Clone, PartialEq)]
pub struct Channel {
    pub peptide: String,
    /// Atoms written as a heavy isotope.
    pub heavy: i64,
    pub mz: f64,
    pub amount: Option<f64>,
    /// One place for each ion of the group, empty when this version has no such row.
    pub transitions: Vec<Option<Transition>>,
}

/// A peptide at one charge, with all its versions.
#[derive(Debug, Clone, PartialEq)]
pub struct Group {
    pub charge: u8,
    /// Expected retention time and whole width of the window, min.
    pub rt: Option<f64>,
    pub window: Option<f64>,
    pub ions: Vec<String>,
    /// From the least labelled to the most: with two or more, the last is the standard.
    pub channels: Vec<Channel>,
}

impl Group {
    /// The place of the labelled standard in `channels`.
    pub fn standard(&self) -> Option<usize> {
        (self.channels.len() > 1).then(|| self.channels.len() - 1)
    }

    /// Whether an ion enters the ratio: the quantifiers do, or all when the list names none.
    pub fn counts(&self, ion: usize) -> bool {
        let quantifier = |i: usize| {
            let of = |c: &Channel| c.transitions[i].as_ref().is_some_and(|t| t.quantifier);
            self.channels.iter().any(of)
        };
        quantifier(ion) || !(0..self.ions.len()).any(quantifier)
    }

    /// The times a peak may have its top at.
    pub fn times(&self) -> (f64, f64) {
        match (self.rt, self.window) {
            (Some(rt), Some(w)) => (rt - w / 2.0, rt + w / 2.0),
            _ => (f64::NEG_INFINITY, f64::INFINITY),
        }
    }
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct Panel {
    pub groups: Vec<Group>,
}

fn bad(line: usize, detail: &str) -> Error {
    Error::new("err.peptidePanel.row")
        .with("row", line)
        .with("detail", detail)
}

/// What makes two peptides versions of one: the residues, what each site carries with every isotope read as its element, and the charge.
type Key = (Vec<u8>, BTreeSet<(Site, String)>, u8);

/// The element of `13C` or `C`.
fn element(key: &str) -> &str {
    key.trim_start_matches(|c: char| c.is_ascii_digit())
}

/// The composition with the isotopes read as elements, empty for a pure label. A mass without a formula stays as it was written.
fn unlabelled(a: &Atoms) -> String {
    let mut net: BTreeMap<&str, i64> = BTreeMap::new();
    for (k, n) in &a.counts {
        *net.entry(element(k)).or_insert(0) += n;
    }
    let mut out: String = (net.iter().filter(|(_, n)| **n != 0))
        .map(|(el, n)| format!("{el}{n}"))
        .collect();
    if a.gap != 0.0 {
        out.push_str(&format!("{:+.4}", a.gap));
    }
    out
}

/// The sites a rule reaches.
fn sites(target: Target, residues: &[u8]) -> Vec<Site> {
    let is = |want: Option<u8>, r: Option<&u8>| want.is_none() || want == r.copied();
    match target {
        Target::Residue(c) => (residues.iter().enumerate())
            .filter(|(_, r)| **r == c)
            .map(|(i, _)| Site::Residue(i))
            .collect(),
        Target::NTerm(c) if is(c, residues.first()) => vec![Site::NTerm],
        Target::CTerm(c) if is(c, residues.last()) => vec![Site::CTerm],
        _ => vec![],
    }
}

fn key(p: &Peptide, form: &Form, charge: u8) -> Key {
    let fixed = p.placed.iter().filter_map(|m| match m.place {
        Place::Fixed(site) => Some((site, unlabelled(&m.modification.atoms))),
        _ => None,
    });
    let ruled = p.rules.iter().flat_map(|r| {
        let text = unlabelled(&r.modification.atoms);
        (r.targets.iter())
            .flat_map(|t| sites(*t, &form.residues))
            .map(move |s| (s, text.clone()))
    });
    let carried = fixed.chain(ruled).filter(|(_, t)| !t.is_empty()).collect();
    (form.residues.clone(), carried, charge)
}

/// An ion as it is written in the list: series, number, charge, formula lost.
fn ion_of(text: &str) -> Option<(Series, usize, u8, Option<&str>)> {
    let (body, charge) = match text.split_once('^') {
        Some((b, z)) => (b, z.parse().ok().filter(|z| *z > 0)?),
        None => {
            let b = text.trim_end_matches('+');
            (b, u8::try_from((text.len() - b.len()).max(1)).ok()?)
        }
    };
    let (body, loss) = match body.split_once('-') {
        Some((b, l)) => (b, Some(l)),
        None => (body, None),
    };
    // the longest name that fits: `z.` before `z`
    let series = (Series::ALL.into_iter())
        .filter(|s| body.starts_with(s.name()))
        .max_by_key(|s| s.name().len())?;
    let number = body[series.name().len()..].parse().ok()?;
    Some((series, number, charge, loss))
}

fn number(text: &str) -> std::result::Result<Option<f64>, ()> {
    match text {
        "" => Ok(None),
        t => t
            .parse()
            .ok()
            .filter(|v: &f64| v.is_finite())
            .map(Some)
            .ok_or(()),
    }
}

/// Column names, the first one is the documented one.
const COLUMNS: [&[&str]; 9] = [
    &["peptide", "sequence"],
    &["charge", "precursor_charge"],
    &["ion", "product"],
    &["rt"],
    &["window"],
    &["quantifier"],
    &["amount"],
    &["q1"],
    &["q3"],
];

struct Row {
    peptide: String,
    charge: u8,
    ion: String,
    rt: Option<f64>,
    window: Option<f64>,
    quantifier: bool,
    amount: Option<f64>,
    q1: Option<f64>,
    q3: Option<f64>,
    line: usize,
}

impl Row {
    fn of(cells: &[String; 9], comma: bool, line: usize) -> Result<Row> {
        let num = |k: usize| {
            // `;` or tab: the comma of a number is the decimal one
            let t = if comma {
                cells[k].clone()
            } else {
                cells[k].replace(',', ".")
            };
            let v = number(&t).map_err(|()| bad(line, COLUMNS[k][0]))?;
            match v {
                Some(v) if v < 0.0 || (v == 0.0 && k != 3) => Err(bad(line, COLUMNS[k][0])),
                v => Ok(v),
            }
        };
        let charge = cells[1].trim_end_matches('+').parse().ok();
        let quantifier = match cells[5].to_lowercase().as_str() {
            "" | "0" | "no" | "false" => false,
            "1" | "yes" | "true" | "x" => true,
            _ => return Err(bad(line, COLUMNS[5][0])),
        };
        Ok(Row {
            peptide: cells[0].clone(),
            charge: charge
                .filter(|z| *z > 0)
                .ok_or_else(|| bad(line, COLUMNS[1][0]))?,
            ion: cells[2].clone(),
            rt: num(3)?,
            window: num(4)?,
            quantifier,
            amount: num(6)?,
            q1: num(7)?,
            q3: num(8)?,
            line,
        })
    }
}

fn rows(text: &str) -> Result<Vec<Row>> {
    let text = crate::csv_safe::past_sep(text.trim_start_matches('\u{feff}'));
    let mut lines = crate::csv_safe::records(text)
        .filter(|(_, l)| !l.trim().is_empty() && !l.trim_start().starts_with('#'));
    let (at, header) = lines
        .next()
        .ok_or_else(|| Error::new("err.peptidePanel.empty"))?;
    let header = header.trim_end_matches(['\r', '\n']);
    let sep = separator(header);
    let names: Vec<String> = split(header, sep)
        .iter()
        .map(|h| h.to_lowercase())
        .collect();
    let places = COLUMNS.map(|c| names.iter().position(|n| c.contains(&n.as_str())));
    if let Some(k) = (0..3).find(|k| places[*k].is_none()) {
        return Err(bad(at, COLUMNS[k][0]));
    }
    lines
        .map(|(line, l)| {
            let cells = split(l.trim_end_matches(['\r', '\n']), sep);
            let cell = |p: Option<usize>| p.and_then(|i| cells.get(i)).cloned().unwrap_or_default();
            Row::of(&places.map(cell), sep == ',', line)
        })
        .collect()
}

/// A peptide of the list, read once for all its rows.
struct Known {
    peptide: Peptide,
    forms: Vec<Form>,
    atoms: Atoms,
}

impl Known {
    fn read(text: &str, line: usize) -> Result<Known> {
        let peptide = Peptide::parse(text)?;
        let forms = peptide.forms()?;
        // a transition belongs to one molecule: a site left open gives several
        let [form] = forms.as_slice() else {
            return Err(bad(line, "open_site"));
        };
        let atoms = peptide.atoms(form)?;
        Ok(Known {
            peptide,
            forms,
            atoms,
        })
    }

    fn heavy(&self) -> i64 {
        let isotopes = (self.atoms.counts.iter()).filter(|(k, _)| element(k) != k.as_str());
        isotopes.map(|(_, n)| n).sum()
    }

    fn product(&self, row: &Row) -> Result<f64> {
        let (series, number, charge, loss) =
            ion_of(&row.ion).ok_or_else(|| bad(row.line, COLUMNS[2][0]))?;
        let o = FragmentOpts {
            series: vec![series],
            max_charge: charge,
            losses: loss.is_some(),
        };
        // `H3PO4` and `H3O4P` are the same loss
        let lost = |text: Option<&str>| text.map(|t| Atoms::parse(t).map(|a| a.counts)).transpose();
        let wanted = lost(loss).map_err(|_| bad(row.line, COLUMNS[2][0]))?;
        let all = self.peptide.fragments(&self.forms, &o)?;
        all.iter()
            .filter(|f| (f.number, f.charge) == (number, charge))
            .find(|f| lost(f.loss).is_ok_and(|l| l == wanted))
            .map(|f| f.mz)
            .ok_or_else(|| bad(row.line, "no_such_ion"))
    }
}

/// `new` beside what the group already says: the first value stays, another one is an error.
fn agree(old: &mut Option<f64>, new: Option<f64>, line: usize, name: &str) -> Result<()> {
    match (*old, new) {
        (Some(a), Some(b)) if a != b => Err(bad(line, name)),
        (None, Some(_)) => {
            *old = new;
            Ok(())
        }
        _ => Ok(()),
    }
}

impl Group {
    fn put(&mut self, row: &Row, known: &Known) -> Result<()> {
        agree(&mut self.rt, row.rt, row.line, "rt")?;
        agree(&mut self.window, row.window, row.line, "window")?;
        let mz = known.atoms.mz(i32::from(row.charge));
        let ion = (self.ions.iter().position(|i| *i == row.ion)).unwrap_or_else(|| {
            self.ions.push(row.ion.clone());
            self.channels
                .iter_mut()
                .for_each(|c| c.transitions.push(None));
            self.ions.len() - 1
        });
        let at =
            (self.channels.iter().position(|c| c.peptide == row.peptide)).unwrap_or_else(|| {
                self.channels.push(Channel {
                    peptide: row.peptide.clone(),
                    heavy: known.heavy(),
                    mz,
                    amount: None,
                    transitions: vec![None; self.ions.len()],
                });
                self.channels.len() - 1
            });
        let channel = &mut self.channels[at];
        agree(&mut channel.amount, row.amount, row.line, "amount")?;
        let product = known.product(row)?;
        let place = &mut channel.transitions[ion];
        if place.is_some() {
            return Err(bad(row.line, "repeated"));
        }
        *place = Some(Transition {
            q1: row.q1.unwrap_or(mz),
            q3: row.q3.unwrap_or(product),
            mz: product,
            quantifier: row.quantifier,
            line: row.line,
        });
        Ok(())
    }
}

impl Panel {
    pub fn parse(text: &str) -> Result<Panel> {
        let mut known: BTreeMap<String, Known> = BTreeMap::new();
        let mut places: BTreeMap<Key, usize> = BTreeMap::new();
        let mut out = Panel::default();
        for row in rows(text)? {
            if !known.contains_key(&row.peptide) {
                known.insert(row.peptide.clone(), Known::read(&row.peptide, row.line)?);
            }
            let Some(k) = known.get(&row.peptide) else {
                continue;
            };
            let [form] = k.forms.as_slice() else {
                continue;
            };
            let at = *places
                .entry(key(&k.peptide, form, row.charge))
                .or_insert_with(|| {
                    out.groups.push(Group {
                        charge: row.charge,
                        rt: None,
                        window: None,
                        ions: vec![],
                        channels: vec![],
                    });
                    out.groups.len() - 1
                });
            out.groups[at].put(&row, k)?;
        }
        if out.groups.is_empty() {
            return Err(Error::new("err.peptidePanel.empty"));
        }
        for g in &mut out.groups {
            crate::sortc::slice_by_key(&mut g.channels, |c| c.heavy);
            // two texts of one molecule would be each other's standard
            if let Some(w) = g.channels.windows(2).find(|w| w[0].heavy == w[1].heavy) {
                let line = w[1].transitions.iter().flatten().map(|t| t.line).min();
                return Err(bad(line.unwrap_or(0), "same_label"));
            }
        }
        Ok(out)
    }

    /// Whether some peptide has a labelled version: one that has none is then worth a flag.
    pub fn labelled(&self) -> bool {
        self.groups.iter().any(|g| g.channels.len() > 1)
    }
}
