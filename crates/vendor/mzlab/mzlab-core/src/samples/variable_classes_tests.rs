//! Units of concentration: how they are read, converted and counted.

use super::{conc_factor, conc_in, main_unit};

#[test]
fn a_unit_as_people_write_it_has_its_factor() {
    for u in [
        "ng/mL",
        "\u{b5}g/L",
        "\u{3bc}g L-1",
        "ug L^-1",
        "mcg/L",
        "ppb",
        "PPB ",
    ] {
        assert_eq!(conc_factor(u), Some(1e-3), "{u}");
    }
    for u in ["", "nM", "mm", "counts"] {
        assert_eq!(conc_factor(u), None, "{u}");
    }
}

#[test]
fn a_converted_concentration_has_no_tail() {
    assert_eq!(conc_in(500.0, "ppb", "ppm"), Some(0.5));
    assert_eq!(conc_in(7.2, "ppm", "ng/mL"), Some(7200.0));
    assert_eq!(conc_in(0.1 + 0.2, "nM", "nM"), Some(0.1 + 0.2));
    assert_eq!(conc_in(1.0, "nM", "ppb"), None);
}

#[test]
fn amounts_per_volume_convert_among_themselves_only() {
    for u in [
        "nmol/L",
        "nmol L-1",
        "nmol\u{b7}L\u{207b}\u{b9}",
        "NMOL/L",
        "pmol/mL",
        "nM",
    ] {
        assert_eq!(conc_in(1.0, "\u{b5}mol/L", u), Some(1000.0), "{u}");
        assert_eq!(conc_in(1000.0, u, "\u{3bc}M"), Some(1.0), "{u}");
    }
    assert_eq!(conc_in(2.0, "nmol/\u{b5}L", "mM"), Some(2.0));
    assert_eq!(conc_in(0.3, "M", "mol/L"), Some(0.3));
    // a length, an amount without a volume, an amount per mass, an inverse, a mass, an unknown word
    for u in [
        "nm",
        "mm",
        "nmol",
        "nmol/g",
        "nM-1",
        "XM",
        "\u{b5}g/L",
        "ppm",
        "counts",
        "",
    ] {
        assert_eq!(conc_in(1.0, "nM", u), None, "{u}");
        assert_eq!(conc_in(1.0, u, "nM"), None, "{u}");
    }
}

#[test]
fn the_unit_most_have_wins_and_the_first_on_a_tie() {
    assert_eq!(main_unit(&["ppb", "ppm", "ppm"]), "ppm");
    assert_eq!(main_unit(&["ppb", "ppm"]), "ppb");
    assert_eq!(main_unit(&[]), "");
}
