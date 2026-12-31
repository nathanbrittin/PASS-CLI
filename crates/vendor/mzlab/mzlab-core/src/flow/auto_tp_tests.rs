//! How the typed molecule is read: names, formulas and structures of public or invented compounds.
use super::*;

fn read(query: &str) -> Parent {
    resolve(&TpRequest {
        query: query.into(),
        ..TpRequest::default()
    })
}

#[test]
fn a_typed_smiles_gives_the_structure() {
    for (t, f) in [
        ("CC(C)Cc1ccc(cc1)C(C)C(=O)O", "C13H18O2"),
        (" Sc1ccccc1 ", "C6H6S"),
        ("CC(C)N", "C3H9N"),
        ("C1CCCCC1", "C6H12"),
        ("C=C", "C2H4"),
        ("CC(=O)c1ccccc1[N+](=O)[O-]", "C8H7NO3"),
    ] {
        let Parent::Found(c) = read(t) else {
            panic!("{t}: {:?}", read(t));
        };
        assert_eq!(
            (c.formula.as_str(), c.smiles.as_str()),
            (f, t.trim()),
            "{t}"
        );
        assert_eq!(c.name, "");
    }
}

#[test]
fn a_formula_stays_a_formula_and_an_acronym_a_name() {
    for t in ["C6Cl6", "C13H18O2", "C8H10N4O2", "C2F6", "CO2"] {
        assert!(matches!(read(t), Parent::Formula(_)), "{t}: {:?}", read(t));
    }
    // a salt written as SMILES: which part to search is not guessed
    for t in ["PFOS", "NNN", "BPS", "no such name", "CC(=O)O.CCN"] {
        assert_eq!(read(t), Parent::Unknown, "{t}");
    }
}

#[test]
fn a_record_of_the_catalogue_comes_first() {
    let c = Candidate {
        id: "1".into(),
        name: "C1CCCCC1".into(),
        formula: "C6H12".into(),
        ..Candidate::default()
    };
    let r = TpRequest {
        query: c.name.clone(),
        candidates: vec![c.clone()],
        ..TpRequest::default()
    };
    assert_eq!(resolve(&r), Parent::Found(c));
}
