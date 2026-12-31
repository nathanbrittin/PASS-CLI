//! Saturated alkylamine ethoxylates. Family model based on Lestido-Cardama et al.
//! (2023), Table 2, https://doi.org/10.3390/polym15122656 (CC BY 4.0).
//! The two reference compounds anchor the series. Other combinations are
//! calculated candidates, not claims of occurrence or of a particular isomer.
use super::{Hit, Kind};
use crate::elements::mass_of;
use crate::jsonb::{text, Obj};

const ADDUCT: &str = "[M+H]+";

pub(super) struct Member {
    chain: u8,
    units: u8,
}

impl Member {
    fn formula(&self) -> String {
        // A primary alkylamine plus n ethylene oxide units, without loss of water.
        let c = self.chain + 2 * self.units;
        format!("C{c}H{}NO{}", 2 * c + 3, self.units)
    }

    pub(super) fn describe(&self, o: Obj) -> Obj {
        let cas = match (self.chain, self.units) {
            (12, 2) => Some("1541-67-9"),
            (18, 2) => Some("10213-78-2"),
            _ => None,
        };
        let o = o
            .put("formula", text(&self.formula()))
            .put("adduct", text(ADDUCT))
            .put("use", text("Antistatic agent"))
            .put(
                "family_source",
                text("https://doi.org/10.3390/polym15122656"),
            )
            .put("evidence", text("mass compatibility only"));
        if let Some(id) = cas {
            o.put("cas", text(id))
        } else {
            o.b("predicted", true)
        }
    }
}

pub(super) fn candidates(observed: f64, tolerance: f64, hits: &mut Vec<Hit>) {
    let (_, proton, _) = crate::adduct_table::ion_terms(ADDUCT).unwrap();
    let h = mass_of("H").unwrap();
    let methylene = mass_of("C").unwrap() + 2.0 * h;
    let head = mass_of("N").unwrap() + 3.0 * h + proton;
    let unit = 2.0 * methylene + mass_of("O").unwrap();
    for chain in 8..=18 {
        for units in 2..=4 {
            let member = Member { chain, units };
            let reference = head + f64::from(chain) * methylene + f64::from(units) * unit;
            let delta = observed - reference;
            if delta.abs() <= tolerance {
                hits.push(Hit {
                    kind: Kind::Contaminant,
                    id: format!("Alkylamine C{chain} EO{units}"),
                    reference,
                    delta,
                    formula: None,
                    antistatic: Some(member),
                });
            }
        }
    }
}

#[cfg(test)]
fn lookup(formula: &str, settings: &str) -> Vec<crate::json::Value> {
    use crate::elements::{mass, ELECTRON};
    use crate::formula_any::parse_formula_any;
    use crate::json::parse;
    use crate::search::match_number;
    let ion = mass(&parse_formula_any(&format!("{formula}H")).unwrap()) - ELECTRON;
    let req = format!(r#"{{"x":{ion},"hr":true,"tol_ppm":1{settings}}}"#);
    let answer = match_number(&req).unwrap();
    let data = parse(answer.as_bytes()).unwrap();
    data.get("hits")
        .unwrap()
        .arr()
        .iter()
        .filter(|h| h.get("kind").unwrap().str() == Some("contaminant"))
        .cloned()
        .collect()
}

#[test]
fn all_homologues_are_mass_candidates_only() {
    use crate::json::Value;
    for chain in 8..=18 {
        for units in 2..=4 {
            let formula = format!(
                "C{}H{}NO{units}",
                chain + 2 * units,
                2 * chain + 3 + 4 * units
            );
            let hits = lookup(&formula, r#","pol":"+""#);
            assert_eq!(hits.len(), 1);
            let hit = &hits[0];
            let field = |key| hit.get(key).and_then(Value::str);
            assert_eq!(field("formula"), Some(formula.as_str()));
            assert_eq!(field("evidence"), Some("mass compatibility only"));
            assert_eq!(
                field("family_source"),
                Some("https://doi.org/10.3390/polym15122656")
            );
            match (chain, units) {
                (12, 2) => assert_eq!(field("cas"), Some("1541-67-9")),
                (18, 2) => assert_eq!(field("cas"), Some("10213-78-2")),
                _ => {
                    assert!(hit.get("cas").is_none());
                    assert_eq!(hit.get("predicted").and_then(Value::bool), Some(true));
                }
            }
        }
    }
}

#[test]
fn respect_polarity_charge_and_explicit_tables() {
    for settings in [
        r#","pol":"-""#,
        r#","z":2"#,
        r#","z":0"#,
        r#","losses":[],"adducts":[],"contam":[]"#,
    ] {
        assert!(lookup("C16H35NO2", settings).is_empty());
    }
}
