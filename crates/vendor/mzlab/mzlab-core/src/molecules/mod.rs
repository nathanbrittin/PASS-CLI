//! The molecules database, `molecules/1` (`docs/schemi/molecules-1.json`): one record per molecule (names, formula, SMILES, InChIKey, classes, properties),
//! shared by the tools of the app. The mass is always computed here from formula and charge. `csv.rs` and `json.rs` read and write the two forms (an error
//! for every wrong row, canonical JSON), `levels.rs` joins catalogue < imported < user, `search.rs` is the one search, `routes.rs` the bindings.

mod assignments;
mod csv;
mod fold;
mod ion;
mod json;
mod levels;
mod names;
mod routes;
pub mod search;

pub use csv::{delimiter, from_csv, table, to_csv};
pub use fold::fold;
pub use ion::ion_of;
pub use json::{digest, errors_json, from_json, hits_json, record_json, to_json};
pub use levels::merge;
pub use names::{search as search_names, ListEntry, Names};
pub use routes::route;
pub use search::{search, search_wide};

use crate::budget::sha256_hex;
use crate::elements::{fmt, mass, ELECTRON};
use crate::formula_any::parse_formula_any;
use crate::json::round;

pub const SCHEMA: &str = "molecules/1";
/// Levels of a record, from the lowest: a later one replaces the same `id` of an earlier one.
pub const LEVELS: [&str; 3] = ["catalog", "imported", "user"];
/// Largest difference (Da) between the control mass of a CSV row and the computed one.
pub const MASS_TOL: f64 = 0.0005;

/// An experimental or calculated datum of a molecule; unit (`1` when it has none) and source are always there.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Property {
    pub key: String,
    pub value: f64,
    pub unit: String,
    pub provenance: String,
    pub conditions: String,
}

/// Where a record comes from; `catalog` only for the catalogue, `file` for an imported file, the dates are ISO.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Origin {
    pub kind: String,
    pub catalog: Vec<String>,
    pub file: Option<String>,
    pub created: Option<String>,
    pub modified: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct Molecule {
    pub id: String,
    pub name: String,
    pub synonyms: Vec<String>,
    /// Hill order, no sign.
    pub formula: String,
    pub load: i32,
    /// Monoisotopic, Da, 6 decimals: computed by `finalize`, never read.
    pub mass: f64,
    pub smiles: Option<String>,
    pub inchikey: Option<String>,
    pub adducts: Vec<String>,
    pub collections: Vec<String>,
    pub classes: Vec<String>,
    pub cas: Option<String>,
    pub pubchem_cid: Option<String>,
    pub properties: Vec<Property>,
    pub notes: String,
    pub origin: Origin,
}

/// A wrong row (CSV: the 1-based line; JSON: the 1-based position of the record), an `error.molecules.*` key and the text that explains it.
#[derive(Debug, Clone, PartialEq)]
pub struct RowError {
    pub line: usize,
    pub key: &'static str,
    pub detail: String,
}

type Bad = (&'static str, String);

fn text_or_none(s: Option<String>) -> Option<String> {
    s.map(|t| t.trim().to_string()).filter(|t| !t.is_empty())
}

/// Trimmed, no empty items, no repeated item (case ignored, the first spelling stays); sorted when `sorted`.
fn tidy(v: &mut Vec<String>, sorted: bool, skip: &str) -> Result<(), Bad> {
    let mut out: Vec<String> = Vec::new();
    for s in v.iter().map(|s| s.trim()).filter(|s| !s.is_empty()) {
        if s.contains('|') {
            return Err(("error.molecules.badList", s.to_string()));
        }
        let low = s.to_lowercase();
        if low != skip && !out.iter().any(|o| o.to_lowercase() == low) {
            out.push(s.to_string());
        }
    }
    if sorted {
        crate::sortc::slice_by_key(&mut out, |s| (s.to_lowercase(), s.clone()));
    }
    *v = out;
    Ok(())
}

/// A valid InChIKey: 14 + 10 capitals and a final one, separated by hyphens.
pub fn is_inchikey(s: &str) -> bool {
    let p: Vec<&str> = s.split('-').collect();
    p.len() == 3
        && [14, 10, 1]
            .iter()
            .zip(&p)
            .all(|(n, x)| x.len() == *n && x.bytes().all(|b| b.is_ascii_uppercase()))
}

fn id_ok(id: &str) -> bool {
    match id.split_once(':') {
        Some(("ik", k)) => is_inchikey(k),
        Some(("u", h)) => {
            h.len() == 12
                && h.bytes()
                    .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
        }
        _ => false,
    }
}

fn properties(m: &mut Molecule) -> Result<(), Bad> {
    for p in &mut m.properties {
        for s in [
            &mut p.key,
            &mut p.unit,
            &mut p.provenance,
            &mut p.conditions,
        ] {
            *s = s.trim().to_string();
        }
        if p.key.is_empty() || p.unit.is_empty() || p.provenance.is_empty() || !p.value.is_finite()
        {
            return Err(("error.molecules.badProperty", p.key.clone()));
        }
    }
    crate::sortc::slice_by(&mut m.properties, |a, b| {
        (&a.key, &a.unit).cmp(&(&b.key, &b.unit))
    });
    match m.properties.windows(2).find(|w| w[0].key == w[1].key) {
        Some(w) => Err(("error.molecules.dupProperty", w[0].key.clone())),
        None => Ok(()),
    }
}

/// Puts a record in its one form: trimmed text, lists tidy, formula in Hill order, mass computed from formula and charge (and checked against `control`
/// when the file had one), the InChIKey valid, the `id` assigned when empty (never changed after). A record without a formula is a mass-only entry: its
/// mass is `control` (a positive number), taken as it is.
pub fn finalize(m: &mut Molecule, control: Option<f64>) -> Result<(), Bad> {
    m.name = m.name.trim().to_string();
    if m.name.is_empty() {
        return Err(("error.molecules.noName", String::new()));
    }
    m.formula = m.formula.trim().to_string();
    match control.filter(|c| m.formula.is_empty() && *c > 0.0) {
        Some(c) => m.mass = round(c, 6),
        None => {
            let f = parse_formula_any(&m.formula)
                .map_err(|_| ("error.molecules.badFormula", m.formula.clone()))?;
            m.formula = fmt(&f);
            m.mass = round(mass(&f) - f64::from(m.load) * ELECTRON, 6);
            if let Some(c) = control.filter(|c| (c - m.mass).abs() > MASS_TOL) {
                return Err(("error.molecules.massMismatch", format!("{c} / {}", m.mass)));
            }
        }
    }
    m.inchikey = text_or_none(m.inchikey.take()).map(|k| k.to_uppercase());
    if let Some(k) = m.inchikey.as_deref().filter(|k| !is_inchikey(k)) {
        return Err(("error.molecules.badInchikey", k.to_string()));
    }
    let name = m.name.to_lowercase();
    tidy(&mut m.synonyms, true, &name)?;
    tidy(&mut m.adducts, false, "")?;
    tidy(&mut m.collections, true, "")?;
    tidy(&mut m.classes, true, "")?;
    tidy(&mut m.origin.catalog, false, "")?;
    m.smiles = text_or_none(m.smiles.take());
    m.cas = text_or_none(m.cas.take());
    m.pubchem_cid = text_or_none(m.pubchem_cid.take());
    m.notes = m.notes.trim().to_string();
    properties(m)?;
    if m.origin.kind.is_empty() {
        m.origin.kind = "user".into();
    }
    if !LEVELS.contains(&m.origin.kind.as_str()) {
        return Err(("error.molecules.badOrigin", m.origin.kind.clone()));
    }
    if m.id.is_empty() {
        m.id = match &m.inchikey {
            Some(k) => format!("ik:{k}"),
            None => format!("u:{}", &sha256_hex(record_json(m).as_bytes())[..12]),
        };
    }
    id_ok(&m.id)
        .then_some(())
        .ok_or(("error.molecules.badId", m.id.clone()))
}

/// Adds to `errors` (as `error.molecules.dupId`, at its line or position) every record whose `id` an earlier one already has, and puts the errors in the order
/// of the lines.
pub fn repeated(found: &[(usize, Molecule)], errors: &mut Vec<RowError>) {
    let mut seen = std::collections::HashSet::new();
    for (line, m) in found {
        if !seen.insert(m.id.as_str()) {
            errors.push(RowError {
                line: *line,
                key: "error.molecules.dupId",
                detail: m.id.clone(),
            });
        }
    }
    crate::sortc::slice_by_key(errors, |e| e.line);
}
