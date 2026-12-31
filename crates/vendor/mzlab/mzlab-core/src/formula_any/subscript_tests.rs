//! A formula with subscript counts reads exactly as the same formula with ordinary digits, through every text entry of the crate.

use super::*;
use crate::elements::{
    formula_mz_ext, ion_mz, ion_text_mz, normalize_formula, parse_formula, parse_formula_lenient,
    NO_ADDUCT,
};
use crate::formula_any::parse_formula_any;

/// The digits after a letter or a closed bracket as subscripts: what a page or a paper gives when it is copied.
fn sub(s: &str) -> String {
    let mut count = false;
    s.chars()
        .map(|c| {
            count = c.is_ascii_alphabetic()
                || matches!(c, ')' | ']')
                || count && (c.is_ascii_digit() || c == ' ');
            match c.to_digit(10).filter(|_| count) {
                Some(d) => char::from_u32('₀' as u32 + d).unwrap(),
                None => c,
            }
        })
        .collect()
}

#[test]
fn every_digit_and_group_reads_the_same() {
    for f in [
        "C12H22O11",
        "C10H23N4O5S6P7F8Cl9",
        "Ca(OH)2",
        "Fe2(SO4)3",
        "CuSO4·5H2O",
        "[13C]6H12O6",
        "C2H4Ox3",
        "c12h22o11",
        "C 12 H 22 O 11",
    ] {
        let s = sub(f);
        assert_ne!(s, f);
        assert_eq!(normalize_formula(&s), normalize_formula(f), "{f}");
        assert_eq!(parse_formula_any(&s).ok(), parse_formula_any(f).ok(), "{f}");
        assert!(parse_formula_any(&s).is_ok(), "{f}");
        assert_eq!(parse_formula(&s).ok(), parse_formula(f).ok(), "{f}");
        assert_eq!(parse_formula_lenient(&s), parse_formula_lenient(f), "{f}");
    }
    assert_eq!(
        parse_formula("C1₂H₂2O₁₁").unwrap(),
        parse_formula("C12H22O11").unwrap()
    );
}

#[test]
fn ions_and_adducts_read_the_same() {
    for t in [
        "C8H11N4O2+",
        "C8H10N4O2+NH4",
        "C8H10N4O2 [M+NH4]+",
        "C8H10N4O2 [M+H-H2O]+",
        "[C8H11N4O2]+",
        "C8H10N4O2 [2M+Na]+",
    ] {
        assert_eq!(
            ion_text_mz(&sub(t)).unwrap(),
            ion_text_mz(t).unwrap(),
            "{t}"
        );
        let mz = |t: &str| formula_mz_ext(t, Some(NO_ADDUCT)).map_err(|e| e.key);
        assert_eq!(mz(&sub(t)), mz(t), "{t}");
    }
    assert_eq!(ion_mz(100.0, "[M+NH₄]+"), ion_mz(100.0, "[M+NH4]+"));
    let named = |a| formula_mz_ext("C8H10N4O2", Some(a)).unwrap();
    assert_eq!(named("[M+NH₄]+"), named("[M+NH4]+"));
    assert!(crate::adduct_table::ion_terms("[M+NH₄]+").is_some());
    let table = |f| crate::adduct_table::table(f, "", "", "").unwrap();
    assert_eq!(table("C₈H₁₀N₄O₂"), table("C8H10N4O2"));
}

#[test]
fn what_is_no_formula_stays_refused() {
    // a count with nothing before it, a mass number written low, charges and mass numbers written high
    for t in [
        "₁₂",
        "₂H",
        "[₁₃C]6",
        "C₁₂H₂₂O₁₁⁺",
        "¹³C₆H₆",
        "C¹²",
        "Xx₂",
        "C₂)",
    ] {
        assert!(parse_formula_any(t).is_err(), "{t}");
    }
}

#[test]
fn names_and_smiles_are_not_rewritten() {
    for t in ["vitamin B₁₂", "Vitamin B₁₂", "C₂=O", "₁₂", "12", ""] {
        assert_eq!(typed_formula(t), t);
    }
    assert_eq!(typed_formula("Ca(OH)₂"), "Ca(OH)2");
    assert_eq!(typed_formula("C₆H₁₂O₆ [M+NH₄]+"), "C6H12O6 [M+NH4]+");
}

#[test]
fn the_search_box_and_the_reader_answer_the_same() {
    let ask = |t: &str| {
        let r = format!(r#"{{"text":"{t}","scans":true}}"#);
        crate::search_box::route(&r).unwrap()
    };
    let read = |t: &str| {
        let r = format!(r#"{{"text":"{t}","want":["formula"]}}"#);
        let answer = crate::textread::route(&r).unwrap();
        let from = answer.find("\"readings\"").unwrap();
        answer[from..].to_string()
    };
    for t in ["C8H10N4O2", "C8H10N4O2+NH4", "Ca(OH)2"] {
        assert_eq!(ask(&sub(t)), ask(t), "{t}");
        assert_eq!(read(&sub(t)), read(t), "{t}");
    }
}
