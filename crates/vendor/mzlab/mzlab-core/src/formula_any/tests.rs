use super::*;
use crate::elements::{mass, parse_formula};

#[test]
fn a_metal_and_nested_groups_are_read() {
    let f = parse_formula_any("zn(hcoo)(ch3cn)2").unwrap();
    assert_eq!(f[0], ("Zn".to_string(), 1));
    assert!(parse_formula_any("Xx2").is_err() && parse_formula_any("(").is_err());
    // a group left open while typing is closed at the end
    assert_eq!(
        parse_formula_any("Zn(HCOO").unwrap(),
        parse_formula_any("Zn(HCOO)").unwrap()
    );
    assert_eq!(
        parse_formula_any("(ZnO").unwrap(),
        parse_formula_any("ZnO").unwrap()
    );
    assert_eq!(
        parse_formula("C(OH").unwrap(),
        parse_formula("C(OH)").unwrap()
    );
    assert!((mass(&f) - 190.9799).abs() < 1e-3);
    // the strict reading (the Python one) is unchanged for the elements outside its table; Zn and Mn joined it (metal complexes of the catalogue)
    assert!(parse_formula("Fe").is_err());
    assert_eq!(parse_formula("Zn").unwrap()[0], ("Zn".to_string(), 1));
    // a real symbol outside its table is refused, never read as other elements: `Co` as C + O gave a wrong mass with no error
    for f in ["Co", "C10H10Ni", "C12H28Sn", "CdCl2", "C63H88CoN14O14P"] {
        assert_eq!(
            parse_formula(f).unwrap_err().key,
            "err.formula.element",
            "{f}"
        );
    }
    assert_eq!(parse_formula("co").unwrap(), parse_formula("CO").unwrap());
}

#[test]
fn metals_whose_first_letter_is_an_element_are_read() {
    for (t, el) in [
        ("Fe", "Fe"),
        ("Co", "Co"),
        ("Cu", "Cu"),
        ("Ni", "Ni"),
        ("Ca", "Ca"),
        ("Cd", "Cd"),
        ("Hg", "Hg"),
    ] {
        let f = parse_formula_any(&format!("{t}Cl2")).unwrap();
        assert_eq!(f[0], (el.to_string(), 1), "{t}");
        assert!(mono_any(el).unwrap() > 39.0);
    }
    let f = parse_formula_any("Fe(C5H5)2").unwrap();
    assert_eq!(
        f,
        vec![("Fe".into(), 1), ("C".into(), 10), ("H".into(), 10)]
    );
}

#[test]
fn uppercase_pairs_and_lower_case_spellings_read_as_before() {
    for t in [
        "CO", "CH3OH", "HCN", "NO", "CO2", "co", "NO2", "CH3CN", "(CH3)2CO",
    ] {
        assert_eq!(
            parse_formula_any(t).unwrap(),
            parse_formula(t).unwrap(),
            "{t}"
        );
    }
    assert_eq!(
        parse_formula_any("CO").unwrap(),
        vec![("C".into(), 1), ("O".into(), 1)]
    );
}

#[test]
fn one_letter_elements_are_read_in_a_formula_and_not_in_a_name() {
    for (t, el, mono) in [
        ("C6H7BO2", "B", 122.0539),
        ("B(OH)3", "B", 62.0175),
        ("VO5C10H14", "V", 265.0281),
        ("WF6", "W", 297.9414),
        ("UO2", "U", 270.0406),
        ("YCl3", "Y", 193.8124),
    ] {
        let f = parse_formula_any(t).unwrap();
        assert!(f.iter().any(|(e, _)| e == el), "{t}");
        let m: f64 = f
            .iter()
            .map(|(e, n)| mono_any(e).unwrap() * *n as f64)
            .sum();
        assert!((m - mono).abs() < 1e-3, "{t}: {m}");
        // the strict reading, the Python one, is unchanged
        assert_eq!(parse_formula(t).unwrap_err().key, "err.formula.element");
    }
    for t in ["PCB153", "UV328", "BP3", "PVC", "PFBS", "HHCB", "B12", "U"] {
        assert_eq!(
            parse_formula_any(t).unwrap_err().key,
            "err.formula.element",
            "{t}"
        );
    }
}

#[test]
fn ac_is_acetyl_and_actinium_only_as_an_isotope() {
    for (t, same) in [
        ("Zn(OAc)2", "ZnC4H6O4"),
        ("AcOH", "C2H4O2"),
        ("Ac2O", "C4H6O3"),
        ("NaOAc", "C2H3NaO2"),
        ("C6H5OAc", "C8H8O2"),
    ] {
        let sorted = |t| {
            let mut f = parse_formula_any(t).unwrap();
            f.sort();
            f
        };
        assert_eq!(sorted(t), sorted(same), "{t}");
        assert!(parse_formula(t).is_err(), "{t}");
    }
    let f = parse_formula_any("[227Ac]Cl3").unwrap();
    assert!(f.iter().any(|(e, _)| e == "227Ac"), "{f:?}");
}
