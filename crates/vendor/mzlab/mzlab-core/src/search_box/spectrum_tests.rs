//! The spectrum on screen in the search box: a typed m/z says whether the spectrum holds it.
use super::*;

fn ask(body: &str) -> Value {
    parse(route(body).unwrap().as_bytes()).unwrap()
}
fn row(v: &Value) -> Option<&Value> {
    v.get("groups")?
        .arr()
        .iter()
        .find(|g| s(g, "id") == "inspec")?
        .get("rows")?
        .arr()
        .first()
}
// invented centroids: the base peak 1000 at 305.1229, a small one at 150.0500, 305.2 with 400
const SPEC: &str =
    r#""spectrum":{"mz":[100.0,150.05,200.0,305.1229,305.2,400.0],"y":[0,250,0,1000,400,0]}"#;

#[test]
fn a_peak_in_the_window_gives_its_error_and_its_share_of_the_base_peak() {
    // 305.1234 against 305.1229: -1.6 ppm; 5 ppm window at high resolution
    let v = ask(&format!(r#"{{"text":"305.1234","hr":true,{SPEC}}}"#));
    let r = row(&v).unwrap();
    assert_eq!(s(r, "label_key"), "pal.inspec.found");
    let x = r.get("values").unwrap();
    assert_eq!(
        (s(x, "mz"), s(x, "ppm"), s(x, "pct")),
        ("305.1229", "−1.6", "100")
    );
    let v = ask(&format!(r#"{{"text":"150.0500","hr":true,{SPEC}}}"#));
    assert_eq!(s(row(&v).unwrap().get("values").unwrap(), "pct"), "25");
}

#[test]
fn no_peak_in_the_window_says_so_and_unit_resolution_uses_the_da_window() {
    let v = ask(&format!(r#"{{"text":"305.1500","hr":true,{SPEC}}}"#));
    assert_eq!(s(row(&v).unwrap(), "label_key"), "pal.inspec.none");
    // unit resolution: 0.5 Da, the nearest of 305.1229 and 305.2 to 305.15 is 305.1229
    let v = ask(&format!(r#"{{"text":"305","hr":false,{SPEC}}}"#));
    assert_eq!(s(row(&v).unwrap().get("values").unwrap(), "mz"), "305.1");
}

#[test]
fn a_formula_ion_and_an_m_z_jump_read_the_spectrum_too_and_no_spectrum_no_row() {
    // C7H7+ typed as an ion: m/z 91.0542, not in the invented spectrum
    let v = ask(&format!(r#"{{"text":"C7H7+H","hr":true,{SPEC}}}"#));
    assert!(row(&v).is_some());
    let v = ask(&format!(r#"{{"text":"m/z 305.1229",{SPEC}}}"#));
    assert_eq!(s(row(&v).unwrap(), "label_key"), "pal.inspec.found");
    assert!(row(&ask(r#"{"text":"305.1229","hr":true}"#)).is_none());
}

#[test]
fn a_profile_peak_is_its_apex_and_a_bad_spectrum_is_refused() {
    let p = r#""spectrum":{"mz":[305.10,305.11,305.12,305.13,305.14],"y":[10,200,900,300,20]}"#;
    let v = ask(&format!(r#"{{"text":"305.1200","hr":true,{p}}}"#));
    assert_eq!(s(row(&v).unwrap().get("values").unwrap(), "mz"), "305.1200");
    assert!(route(r#"{"text":"305","spectrum":{"mz":[1,2],"y":[1]}}"#).is_err());
    assert!(route(r#"{"text":"305","spectrum":5}"#).is_err());
}
