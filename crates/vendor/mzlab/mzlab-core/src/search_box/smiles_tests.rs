//! A SMILES typed in the search box and a free adduct written after a formula: invented and public compounds.
use super::smiles::formula_of;
use super::*;

fn ask(text: &str) -> Value {
    let body = format!(
        r#"{{"text":{},"contam":[],"scans":true,"pol":1}}"#,
        quote(text)
    );
    parse(route(&body).unwrap().as_bytes()).unwrap()
}
fn rows(v: &Value) -> Vec<&Value> {
    v.get("groups")
        .unwrap()
        .arr()
        .iter()
        .flat_map(|g| g.get("rows").unwrap().arr())
        .collect()
}

#[test]
fn the_formula_of_a_smiles() {
    for (t, f) in [
        ("CC(=O)Oc1ccccc1C(=O)O", "C9H8O4"),
        ("CN1C=NC2=C1C(=O)N(C(=O)N2C)C", "C8H10N4O2"),
        ("c1ccccc1", "C6H6"),
        ("C1=CC=CC=C1O", "C6H6O"),
        ("CC(C)Cc1ccc(cc1)C(C)C(=O)O", "C13H18O2"),
        ("c1ccncc1", "C5H5N"),
        ("c1cc[nH]c1", "C4H5N"),
        ("c1ccoc1", "C4H4O"),
        ("C#N", "CHN"),
        ("ClC(Cl)(Cl)Cl", "CCl4"),
        ("C=C", "C2H4"),
        ("[13CH4]", "H4[13C]"),
        ("OC(=O)C(F)(F)F", "C2HF3O2"),
        ("CCOC(=O)C", "C4H8O2"),
        ("C1CCCCC1", "C6H12"),
        ("CS(=O)(=O)C", "C2H6O2S"),
        ("C[N+](=O)[O-]", "CH3NO2"),
        ("[O-][N+](=O)c1ccccc1", "C6H5NO2"),
        ("C[N+](C)(C)[O-]", "C3H9NO"),
        ("[NH3+]CC(=O)[O-]", "C2H5NO2"),
    ] {
        assert_eq!(smiles::formula_of(t).as_deref(), Some(f), "{t}");
    }
    for t in [
        "C1CC",
        "C(C",
        "CC)",
        "CX",
        "[NH4+]",
        "[Fe+2]",
        "[Fe++]",
        "C[N+](C)(C)C",
        "CC(=O)[O-]",
        "[C+-]",
        "C%1",
        "(C)",
    ] {
        assert!(smiles::formula_of(t).is_none(), "{t}");
    }
}

#[test]
fn a_smiles_gives_the_rows_of_its_formula_with_a_from_smiles_row_first() {
    let v = ask("CC(=O)Oc1ccccc1C(=O)O");
    let r = rows(&v);
    assert_eq!(
        r[0].get("label_key").and_then(Value::str),
        Some("pal.smiles.from")
    );
    assert!(
        r.iter()
            .any(|x| x.get("kind").and_then(Value::str) == Some("ion")),
        "common ions of the formula"
    );
    // a word and a plain capital text keep their old readings
    assert!(!rows(&ask("cats"))
        .iter()
        .any(|x| x.get("label_key").and_then(Value::str) == Some("pal.smiles.from")));
    assert!(!rows(&ask("CCO"))
        .iter()
        .any(|x| x.get("label_key").and_then(Value::str) == Some("pal.smiles.from")));
}

#[test]
fn a_free_adduct_after_a_formula_is_an_ion_row() {
    for (t, ad, mz) in [
        ("C9H8O4 [2M+Na]+", "[2M+Na]+", "383.0737"),
        ("C9H8O4[M+2H]2+", "[M+2H]2+", "91.0284"),
        ("C9H8O4 [M+3H]3+", "[M+3H]3+", "61.0214"),
        ("C9H8O4 [M6C13+H]+", "[M6C13+H]+", "187.0697"),
    ] {
        let v = ask(t);
        let r = rows(&v);
        let ion = r
            .iter()
            .find(|x| x.get("kind").and_then(Value::str) == Some("ion"))
            .unwrap_or_else(|| panic!("{t}"));
        let vals = ion.get("values").unwrap();
        assert_eq!(vals.get("adduct").and_then(Value::str), Some(ad), "{t}");
        assert_eq!(vals.get("mz").and_then(Value::str), Some(mz), "{t}");
    }
}

#[test]
fn bonds_hydrogens_and_dispatch_follow_the_reader() {
    assert!(formula_of("C(=O)=").is_none());
    assert_eq!(formula_of("CC(=O)n1cccc1").as_deref(), Some("C6H7NO"));
    assert_eq!(formula_of("c1ccncc1").as_deref(), Some("C5H5N"));
    assert_eq!(formula_of("C4CCCCC4").as_deref(), Some("C6H12"));
    assert_eq!(formula_of("C-C").as_deref(), Some("C2H6"));
    for t in ["C6H12O6", "CuSO4", "H2O"] {
        assert!(formula_of(t).is_none(), "{t}");
    }
}
