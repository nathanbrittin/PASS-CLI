//! The nominal mass-difference table of companion ions, one table for `features.companions` (AU-10, `mzlab-feat` `companions/list.rs`) and
//! `raw companions` (AU-16, `rawcomp`): isotopes, adducts relative to [M+H]+ (or [M-H]-), dimers and in-source losses. A relation is
//! `companion = k x M + c`; a user list (`liste/1`, kind `transformations`) replaces the adducts and losses, never the isotopes or dimers.

use crate::error::{Error, Result};
use crate::json::parse;

/// The adducts of [M+H]+ (Da) and their names; `features.companions` reads them as its default `adducts` list.
pub const ADDUCTS: &str = "17,22,38,41,63";
/// The in-source neutral losses (Da) and their names; `features.companions` reads them as its default `losses` list.
pub const LOSSES: &str = "17,18,28,42,44,46";
pub const ADDUCT_NAMES: &[(i64, &str)] = &[
    (17, "adduct_nh4"),
    (22, "adduct_na"),
    (38, "adduct_k"),
    (41, "adduct_acn_h"),
    (63, "adduct_na_acn"),
];
pub const LOSS_NAMES: &[(i64, &str)] = &[
    (17, "loss_nh3"),
    (18, "loss_h2o"),
    (28, "loss_co"),
    (42, "loss_c2h2o"),
    (44, "loss_co2"),
    (46, "loss_hcooh"),
];
/// ESI-: adducts of [M-H]- (Cl, formate, acetate).
const NEG_ADDUCT_NAMES: &[(i64, &str)] = &[
    (36, "adduct_cl"),
    (46, "adduct_formate"),
    (60, "adduct_acetate"),
];

/// One relation: the companion sits at `k x M + c` (nominal Da) from the ion M.
#[derive(Clone, Debug, PartialEq)]
pub struct Rel {
    pub name: String,
    pub k: i64,
    pub c: i64,
}

impl Rel {
    fn new(name: &str, k: i64, c: i64) -> Rel {
        Rel {
            name: name.to_string(),
            k,
            c,
        }
    }

    /// Whether the whole mass `bin` is this relation's companion of the whole mass `m`.
    pub fn fits(&self, m: i64, bin: i64) -> bool {
        self.k * m + self.c == bin
    }
}

/// The ions of a file, which decide the relations that can exist between them.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Ions {
    /// ESI+: M is `[M+H]+`.
    Pos,
    /// ESI-: M is `[M-H]-`.
    Neg,
    /// Electron ionization (GC-MS): M is a radical cation or a fragment, and the source makes no adducts and no dimers.
    Ei,
}

/// The isotopes and dimers of `ions`: physics, kept whatever list is given.
pub fn fixed(ions: Ions) -> Vec<Rel> {
    let mut v = vec![Rel::new("isotope_m1", 1, 1), Rel::new("isotope_m2", 1, 2)];
    match ions {
        // [2M-H]- from [M-H]-: 2(M+1) - 1 = 2M + 1
        Ions::Neg => v.push(Rel::new("dimer_2m_h", 2, 1)),
        // [2M+H]+ from [M+H]+: 2(M-1) + 1 = 2M - 1; [2M+Na]+ = 2(M-1) + 23 = 2M + 21
        Ions::Pos => {
            v.push(Rel::new("dimer_2m_h", 2, -1));
            v.push(Rel::new("dimer_2m_na", 2, 21));
        }
        Ions::Ei => {}
    }
    v
}

/// The default adducts and losses of `ions`.
pub fn shifts(ions: Ions) -> Vec<Rel> {
    let adducts = match ions {
        Ions::Pos => ADDUCT_NAMES,
        Ions::Neg => NEG_ADDUCT_NAMES,
        Ions::Ei => &[],
    };
    adducts
        .iter()
        .map(|(d, n)| Rel::new(n, 1, *d))
        .chain(LOSS_NAMES.iter().map(|(d, n)| Rel::new(n, 1, -*d)))
        .collect()
}

fn bad_list(item: &str) -> Error {
    Error::new("err.raw.companions.list").with("item", item.to_string())
}

/// `NAME:DA,NAME:DA,...` (the route's `rel=`): the adducts and losses that replace the defaults, a signed whole Da each (a loss is negative).
pub fn parse_rel(text: &str) -> Result<Vec<Rel>> {
    let mut out = Vec::new();
    for item in text.split(',').map(str::trim).filter(|s| !s.is_empty()) {
        let (name, d) = item.rsplit_once(':').ok_or_else(|| bad_list(item))?;
        let c: i64 = d.trim().parse().map_err(|_| bad_list(item))?;
        if name.trim().is_empty() || c == 0 || name.contains(['&', '=']) {
            return Err(bad_list(item));
        }
        out.push(Rel::new(name.trim(), 1, c));
    }
    if out.is_empty() {
        return Err(bad_list(text));
    }
    Ok(out)
}

/// The `rel=` text of a list of shifts (the inverse of `parse_rel`).
pub fn rel_text(v: &[Rel]) -> String {
    v.iter()
        .map(|r| format!("{}:{}", r.name, r.c))
        .collect::<Vec<_>>()
        .join(",")
}

/// A `liste/1` document of kind `transformations` (each item: its name and `delta`, element -> signed count) as shifts: the nominal mass of each change of formula, in Da
/// (a negative change is a loss). Another kind, a change of 0 Da or a bad document is `err.raw.companions.list`.
pub fn from_liste(text: &str) -> Result<Vec<Rel>> {
    let v = parse(text.as_bytes()).map_err(|_| bad_list("liste/1"))?;
    if v.get("schema").and_then(|s| s.str()) != Some("liste/1") {
        return Err(bad_list("schema"));
    }
    if v.get("tipo").and_then(|s| s.str()) != Some("transformations") {
        return Err(bad_list(
            v.get("tipo").and_then(|s| s.str()).unwrap_or("tipo"),
        ));
    }
    let mut out = Vec::new();
    for e in v.get("elementi").map(|e| e.arr()).unwrap_or_default() {
        let name = e.get("nome").and_then(|n| n.str()).unwrap_or("");
        let mut c = 0.0;
        for (el, n) in e.get("delta").map(|d| d.entries()).unwrap_or_default() {
            let n = n.f64().ok_or_else(|| bad_list(name))?;
            c += crate::nominal::nominal_mass(&vec![(el.clone(), 1)]) * n;
        }
        let c = c.round() as i64;
        if name.is_empty() || c == 0 {
            return Err(bad_list(name));
        }
        out.push(Rel::new(name, 1, c));
    }
    if out.is_empty() {
        return Err(bad_list("elementi"));
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]
    use super::*;

    #[test]
    fn the_default_table_fits_the_study() {
        let s = shifts(Ions::Pos);
        let names = |bin: i64| -> Vec<String> {
            s.iter()
                .chain(&fixed(Ions::Pos))
                .filter(|r| r.fits(200, bin))
                .map(|r| r.name.clone())
                .collect()
        };
        assert_eq!(names(222), vec!["adduct_na"]);
        assert_eq!(names(217), vec!["adduct_nh4"]);
        assert_eq!(names(183), vec!["loss_nh3"]);
        assert_eq!(names(201), vec!["isotope_m1"]);
        assert_eq!(names(399), vec!["dimer_2m_h"]);
        assert_eq!(names(421), vec!["dimer_2m_na"]);
        assert!(names(205).is_empty());
    }

    #[test]
    fn a_liste_and_the_route_text_give_the_same_shifts() {
        let l = r#"{"elementi":[{"commento":"","delta":{"H":-1,"Na":1},"nome":"na","ripetizioni_max":null},{"commento":"","delta":{"H":-2,"O":-1},"nome":"water","ripetizioni_max":null}],"schema":"liste/1","tipo":"transformations"}"#;
        let v = from_liste(l).unwrap();
        assert_eq!(rel_text(&v), "na:22,water:-18");
        assert_eq!(parse_rel(&rel_text(&v)).unwrap(), v);
        for bad in ["", "x", "x:0", "x:a", ":3"] {
            assert_eq!(
                parse_rel(bad).unwrap_err().key,
                "err.raw.companions.list",
                "{bad}"
            );
        }
        let adducts = l.replace("transformations", "adducts");
        assert_eq!(
            from_liste(&adducts).unwrap_err().key,
            "err.raw.companions.list"
        );
    }
}
