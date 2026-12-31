//! Tests of `ionpattern`: the sticks of known formulas (glucose, chlorobenzene, a zinc complex), the refused adducts and the rest filled in
//! for a known part with a total mass.

use super::*;
#[cfg(feature = "isotopi-tutti")]
use crate::isoscore::isotopes_of;

fn peaks(f: &str, a: &str) -> Vec<(i32, f64, f64)> {
    let (n, z) = ion_counts(f, a).unwrap();
    unit_pattern(&n, z)
        .unwrap()
        .iter()
        .map(|p| (p.off, p.mz, p.rel))
        .collect()
}

#[test]
fn protonated_glucose_has_m_plus_1_near_7_percent() {
    let p = peaks("C6H12O6", "[M+H]+");
    assert_eq!(p[0].0, 0);
    assert!((p[0].1 - 181.0707).abs() < 1e-3);
    assert!((p[1].2 - 6.9).abs() < 0.3, "{}", p[1].2);
}

#[test]
fn a_labelled_atom_counts_with_its_own_mass_and_no_other_isotope() {
    let plain = peaks("C6H12O6", "[M+H]+");
    let c13 = peaks("[13C]6H12O6", "[M+H]+");
    assert!((c13[0].1 - plain[0].1 - 6.0 * 1.00335483507).abs() < 1e-6);
    // the M+1 of the six carbons (6.5 %) is gone, that of H and O stays
    assert!(c13[1].2 < 0.5, "{}", c13[1].2);
    let d = peaks("C6H5D7O6", "[M+H]+");
    assert!((d[0].1 - plain[0].1 - 7.0 * 1.00627674589).abs() < 1e-6);
    assert!((peaks("C6H5[2H]7O6", "[M+H]+")[0].1 - d[0].1).abs() < 1e-6);
    // the fine pattern of high resolution starts at the same ion
    let (n, z) = ion_counts("[13C]6H12O6", "[M+H]+").unwrap();
    let fine = crate::isoscore::fine_pattern(&n.into_iter().collect(), z, 1.0).unwrap();
    assert!((fine[0].mz - c13[0].1).abs() < 1e-6);
}

#[cfg(feature = "isotopi-tutti")]
#[test]
fn a_metal_complex_with_nested_groups_has_a_pattern() {
    let p = peaks("Zn(HCOO)(CH3CN)2", "[M]+");
    assert!((p[0].1 - 190.979).abs() < 0.01, "{}", p[0].1);
    // 64Zn 49 %, 66Zn 28 %: M+2 is above half of M
    assert!(p.iter().find(|r| r.0 == 2).unwrap().2 > 50.0);
    let (n, _) = ion_counts("Zn(HCOO)(CH3CN)2", "[M]+").unwrap();
    assert_eq!((n["Zn"], n["C"], n["H"], n["N"], n["O"]), (1, 5, 7, 2, 2));
}

#[test]
fn chlorine_gives_a_third_of_m_plus_2() {
    let p = peaks("C6H5Cl", "[M]+");
    let m2 = p.iter().find(|r| r.0 == 2).unwrap();
    assert!((m2.2 / 100.0 - 0.32).abs() < 0.03, "{}", m2.2);
}

#[test]
fn adduct_that_removes_too_much_is_refused() {
    assert_eq!(
        ion_counts("CH4", "[M-H-H2O]-").unwrap_err().key,
        "err.iso.adductTooMany"
    );
    assert_eq!(
        ion_counts("C", "[M+X]+").unwrap_err().key,
        "err.adduct.unknown"
    );
}

#[cfg(feature = "isotopi-tutti")]
#[test]
fn a_known_part_and_a_total_mass_fill_the_rest_with_averagine() {
    let j = route_mass("ZnO", "[M]+", "400").unwrap();
    // 320 Da of rest: N4 O4 from the proportions, then C15 with the hydrogens that close the mass
    assert!(
        j.contains("\"mass\":400,\"rest\":{\"C\":15,\"H\":20,\"N\":4,\"O\":4}"),
        "{j}"
    );
    // the monoisotopic stick (64Zn) sits on the mass asked and 66Zn is still above half of it
    assert!(
        j.contains("\"peaks\":[{\"off\":0,\"mz\":400,\"abundance_pct\":100}"),
        "{j}"
    );
    let (mut n, z) = ion_counts("ZnO", "[M]+").unwrap();
    fill(&mut n, z, 400.0).unwrap();
    let p = unit_pattern(&n, z).unwrap();
    assert!(p.iter().find(|r| r.off == 2).unwrap().rel > 50.0);
    assert!(p.iter().find(|r| r.off == 1).unwrap().rel > 15.0);
    // the mass of the formula itself adds nothing; a lighter one and a text that is no mass are refused
    assert!(route_mass("ZnO", "[M]+", "79.9235")
        .unwrap()
        .contains("\"rest\":{}"));
    assert!(route_mass("ZnO", "[M]+", "94")
        .unwrap()
        .contains("\"rest\":{\"C\":1,\"H\":2}"));
    assert_eq!(
        route_mass("ZnO", "[M]+", "60").unwrap_err().key,
        "err.iso.massLow"
    );
    assert_eq!(
        route_mass("ZnO", "[M]+", "heavy").unwrap_err().key,
        "err.iso.mass"
    );
    assert_eq!(
        route_mass("ZnO", "[M]+", " ").unwrap(),
        route("ZnO", "[M]+").unwrap()
    );
}

#[cfg(feature = "isotopi-tutti")]
#[test]
fn elements_beyond_the_formula_parser_are_in_the_table() {
    assert!(element_dist("Fe").is_ok() && element_dist("Hg").is_ok());
    assert_eq!(element_dist("Xx").unwrap_err().key, "err.iso.element");
}

#[cfg(feature = "isotopi-tutti")]
#[test]
fn every_natural_element_has_isotopes_that_sum_to_one() {
    // the platinum-group, lanthanide and heavy elements of tools/generate_elements.py (IUPAC abundances)
    for el in [
        "Kr", "Zr", "Ru", "Pd", "In", "Te", "Xe", "La", "Ce", "Nd", "Sm", "Eu", "Gd", "Dy", "Er",
        "Yb", "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Th", "U",
    ] {
        let iso = isotopes_of(el).unwrap_or_else(|| panic!("{el} has no isotopes"));
        let sum: f64 = iso.iter().map(|i| i.1).sum();
        assert!((sum - 1.0).abs() < 2e-4, "{el}: {sum}");
    }
    assert_eq!(isotopes_of("Pt").unwrap().len(), 6);
    assert_eq!(isotopes_of("Pd").unwrap().len(), 6);
}

#[cfg(feature = "isotopi-tutti")]
#[test]
fn palladium_and_platinum_formulas_give_a_pattern() {
    // an invented dichloride of each: 102Pd + 2 x 35Cl, charge +1 (electron mass taken off)
    let p = peaks("PdCl2", "[M]+");
    assert!((p[0].1 - 171.8428).abs() < 2e-3, "{}", p[0].1);
    assert!(p.len() >= 8, "{} sticks", p.len());
    let pt = peaks("Pt(NH3)2Cl2", "[M]+");
    assert!(pt.iter().map(|r| r.2).fold(0.0, f64::max) > 99.9);
    assert!(pt.len() >= 9, "{} sticks", pt.len());
}
