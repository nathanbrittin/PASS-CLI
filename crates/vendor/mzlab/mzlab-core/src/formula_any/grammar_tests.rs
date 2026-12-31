//! The grammar of typed formulas: invented compounds, reference masses worked out by hand from the element table.
use super::*;
use crate::elements::{fmt, formula_mz_ext as formula_mz, ion_text_mz, mass, parse_formula};

fn near(a: f64, b: f64) {
    assert!((a - b).abs() < 5e-5, "{a} vs {b}");
}
const H: f64 = 1.00782503223;
const O: f64 = 15.99491461957;
const C: f64 = 12.0;
const E: f64 = ELECTRON;

#[test]
fn hydrates_are_the_sum_of_their_parts() {
    for t in ["CuSO4·5H2O", "CuSO4.5H2O", "CuSO4*5H2O", "CuSO4 · 5 H2O"] {
        let f = parse_formula_any(t).unwrap();
        assert_eq!(fmt(&f), "H10CuO9S", "{t}");
    }
    assert_eq!(
        fmt(&parse_formula_any("Na2CO3·10H2O").unwrap()),
        "CH20Na2O13"
    );
    assert_eq!(fmt(&parse_formula_any("MgSO4.7H2O").unwrap()), "H14MgO11S");
    assert_eq!(fmt(&parse_formula_any("CaCl2·2H2O").unwrap()), "H4CaCl2O2");
    assert_eq!(fmt(&parse_formula_any("C6H12O6·H2O").unwrap()), "C6H14O7");
    near(
        mass(&parse_formula_any("C6H12O6.H2O").unwrap()),
        6.0 * C + 14.0 * H + 7.0 * O,
    );
}

#[test]
fn a_dangling_dot_is_still_an_error() {
    for t in ["C6H12O6.", ".H2O", "C6H12O6·", "C6H12O6..H2O"] {
        assert!(parse_formula_any(t).is_err(), "{t}");
    }
}

#[test]
fn isotopes_in_brackets_and_deuterium() {
    let f = parse_formula_any("[13C]6H12O6").unwrap();
    assert_eq!(f[0], ("13C".to_string(), 6));
    near(mass(&f), 6.0 * 13.00335483507 + 12.0 * H + 6.0 * O);
    let f = parse_formula_any("C2[2H]3N").unwrap();
    near(mass(&f), 2.0 * C + 3.0 * 2.01410177812 + 14.00307400443);
    near(
        mass(&parse_formula_any("CD3OH").unwrap()),
        C + 3.0 * 2.01410177812 + O + H,
    );
    near(
        mass(&parse_formula_any("[13C]C5H12O6").unwrap()),
        C * 5.0 + 13.00335483507 + 12.0 * H + 6.0 * O,
    );
    // a mass number the nuclide table does not list is no isotope
    assert!(parse_formula_any("[99C]").is_err());
    assert!(parse_formula_any("[13]C").is_err());
}

#[test]
fn the_charge_in_brackets() {
    let (mz, pol) = ion_text_mz("[C8H11N4O2]+").unwrap();
    near(mz, 8.0 * C + 11.0 * H + 4.0 * 14.00307400443 + 2.0 * O - E);
    assert_eq!(pol, 1);
    let (mz, pol) = ion_text_mz("[C7H5O2]-").unwrap();
    near(mz, 7.0 * C + 5.0 * H + 2.0 * O + E);
    assert_eq!(pol, -1);
    // two charges: both electrons leave, the m/z is the half
    let (mz, _) = ion_text_mz("[C8H12N4O2]2+").unwrap();
    near(
        mz,
        (8.0 * C + 12.0 * H + 4.0 * 14.00307400443 + 2.0 * O - 2.0 * E) / 2.0,
    );
    // the old reading is untouched
    let (mz, pol) = ion_text_mz("C8H11N4O2+").unwrap();
    near(mz, 8.0 * C + 11.0 * H + 4.0 * 14.00307400443 + 2.0 * O - E);
    assert_eq!(pol, 1);
}

#[test]
fn free_adducts_with_multimers_and_charges() {
    let m = mass(&parse_formula("C9H8O4").unwrap());
    let na = 22.989769282;
    let k = 38.9637064;
    for (t, want, pol) in [
        ("C9H8O4 [2M+Na]+", 2.0 * m + na - E, 1),
        ("C9H8O4[2M+K]+", 2.0 * m + k - E, 1),
        ("C9H8O4 [M+2H]2+", (m + 2.0 * H - 2.0 * E) / 2.0, 1),
        ("C9H8O4 [M+3H]3+", (m + 3.0 * H - 3.0 * E) / 3.0, 1),
        ("C9H8O4 [M+H-H2O]+", m + H - (2.0 * H + O) - E, 1),
        ("C9H8O4 [M+2Na-H]+", m + 2.0 * na - H - E, 1),
        ("C9H8O4 [M]2+", (m - 2.0 * E) / 2.0, 1),
        ("C9H8O4 [M]+", m - E, 1),
        ("C9H8O4 [3M+H]+", 3.0 * m + H - E, 1),
        ("C9H8O4 [2M-H]-", 2.0 * m - H + E, -1),
        ("C9H8O4 [M-2H]2-", (m - 2.0 * H + 2.0 * E) / 2.0, -1),
        ("C9H8O4 [M+Cl+H2O]-", m + 34.968852682 + 2.0 * H + O + E, -1),
    ] {
        let (mz, p) = ion_text_mz(t).unwrap_or_else(|e| panic!("{t}: {e:?}"));
        near(mz, want);
        assert_eq!(p, pol, "{t}");
    }
}

#[test]
fn skyline_labels_inside_the_adduct() {
    let m = mass(&parse_formula("C6H12O6").unwrap());
    let d = 6.0 * (13.00335483507 - C);
    let (mz, _) = ion_text_mz("C6H12O6 [M6C13+H]+").unwrap();
    near(mz, m + d + H - E);
    let (mz, _) = ion_text_mz("C6H12O6[2M6C13+Na]+").unwrap();
    near(mz, 2.0 * m + d + 22.989769282 - E);
    // a label of a nuclide the table does not list is refused
    assert!(ion_text_mz("C6H12O6 [M6C99+H]+").is_err());
}

#[test]
fn what_is_not_an_adduct_stays_unread() {
    for t in [
        "C9H8O4 [M+Xx]+",
        "C9H8O4 [M+H]",
        "[M+H]+",
        "C9H8O4 [2M]",
        "C9H8O4 [M+]+",
        "[]+",
        "C9H8O4 [M+H+",
    ] {
        assert!(ion_text_mz(t).is_err(), "{t}");
    }
    // the catalogue adducts keep their old bytes
    let (a, _) = ion_text_mz("C9H8O4 [M+Na]+").unwrap();
    near(
        a,
        mass(&parse_formula("C9H8O4").unwrap()) + 22.989769282 - E,
    );
}

#[test]
fn the_formula_route_answers_the_new_notations() {
    let j = formula_mz("C9H8O4[2M+Na]+", Some("none")).unwrap();
    assert!(j.contains("\"adduct\":\"[2M+Na]+\""), "{j}");
    assert!(j.contains("\"mz\":383.0737"), "{j}");
    let j = formula_mz("[C9H9O4]+", Some("none")).unwrap();
    assert!(
        j.contains("\"adduct\":\"[M]+\"") && j.contains("\"mz\":181.0495"),
        "{j}"
    );
    let j = formula_mz("CuSO4·5H2O", None).unwrap();
    assert!(j.contains("\"formula\":\"H10CuO9S\""), "{j}");
    // a text that read before gives the same bytes: the old route answered, the new one is not asked
    assert!(formula_mz("C9H8O4", None)
        .unwrap()
        .contains("\"neutral_da\":180.0423"));
    assert!(formula_mz("C9H8O4[2M+Zz]+", Some("none")).is_err());
}

#[test]
fn malformed_text_is_an_error_not_a_panic() {
    // a multi-byte character where a label expects an element symbol, and counts beyond u64
    assert!(formula_mz("C6H12O6[M1·13+H]+", Some("none")).is_err());
    assert!(formula_mz("[13C]18446744073709551616H4", Some("none")).is_err());
    assert!(formula_mz("H2O·18446744073709551616H2O", None).is_err());
}

#[test]
fn a_repeat_count_as_suffix_multiplies_the_formula() {
    assert_eq!(fmt(&parse_formula_any("C2H4Ox3").unwrap()), "C6H12O3");
    assert_eq!(fmt(&parse_formula_any("C2H4Ox1").unwrap()), "C2H4O");
    assert_eq!(fmt(&parse_formula_any("(CH2)2Ox2").unwrap()), "C4H8O2");
    near(
        mass(&parse_formula_any("CH2Ox4").unwrap()),
        4.0 * (C + 2.0 * H + O),
    );
}

#[test]
fn a_repeat_suffix_without_a_formula_is_still_an_error() {
    for t in ["x3", "C2H4Ox", "Qx3", "C2H4Ox3x"] {
        assert!(parse_formula_any(t).is_err(), "{t}");
    }
}

#[test]
fn the_solvents_and_acids_of_an_adduct_are_not_read_letter_by_letter() {
    // an invented C10H12O5 (M = 212.068473): shifts worked out by hand from the formulas
    let m = 10.0 * C + 12.0 * H + 5.0 * O;
    let n = 14.00307400443;
    for (t, atoms, z) in [
        ("[M+OAc]-", 2.0 * C + 3.0 * H + 2.0 * O, -1.0),
        ("[M+HAc-H]-", 2.0 * C + 3.0 * H + 2.0 * O, -1.0),
        ("[M+FA-H]-", C + H + 2.0 * O, -1.0),
        ("[M+ACN+H]+", 2.0 * C + 4.0 * H + n, 1.0),
        ("[M+2ACN+2H]2+", 4.0 * C + 8.0 * H + 2.0 * n, 2.0),
        ("[M+IsoProp+H]+", 3.0 * C + 9.0 * H + O, 1.0),
    ] {
        let want = (m + atoms - z * E) / f64::abs(z);
        near(parse_adduct(t).unwrap().mz(m), want);
    }
    // acetyl or acetate: refused, not guessed
    for t in ["[M+Ac]-", "[M+Ac2O+H]+"] {
        assert!(parse_adduct(t).is_none(), "{t}");
    }
}
