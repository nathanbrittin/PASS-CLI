//! The standards table written from a sample table (`standards_csv`) on the synthetic series of `tests/data/quan_curve`.

use super::from_json;
use super::standards::standards_csv;

fn doc() -> Vec<super::Sample> {
    let p = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/data/quan_curve/samples.json"
    );
    from_json(&std::fs::read(p).unwrap()).unwrap()
}

fn names(v: &[&str]) -> Vec<String> {
    v.iter().map(|s| s.to_string()).collect()
}

#[test]
fn roles_and_concentrations_come_from_the_sample_table() {
    let got = standards_csv(&doc(), &names(&["std1", "std3", "blank1", "qc1", "u1"])).unwrap();
    let want = "sample,concentration,unit,role\nstd1,1,ng/mL,standard\nstd3,5,ng/mL,standard\nblank1,,,blank\nqc1,8,ng/mL,qc\nu1,,,sample\n";
    assert_eq!(got, want);
}

#[test]
fn a_standard_without_concentration_is_a_sample_and_an_unknown_name_has_no_row() {
    let got = standards_csv(&doc(), &names(&["std6", "extra", "std2.mzML"])).unwrap();
    assert_eq!(
        got,
        "sample,concentration,unit,role\nstd6,,,sample\nstd2.mzML,2,ng/mL,standard\n"
    );
}

#[test]
fn a_name_with_a_comma_is_quoted() {
    let mut d = doc();
    d[0].file = "a,b.mzML".into();
    let got = standards_csv(&d, &names(&["a,b"])).unwrap();
    assert_eq!(
        got,
        "sample,concentration,unit,role\n\"a,b\",1,ng/mL,standard\n"
    );
}

#[test]
fn reversed_paths_keep_concentrations_and_ambiguous_names_stay_unknown() {
    let mut s = doc();
    s.truncate(2);
    for (i, folder) in ["a", "b"].iter().enumerate() {
        s[i].file = format!("{folder}/std1.mzML");
        s[i].kind = "std".into();
        s[i].conc = Some((i + 1) as f64);
        s[i].unit = None;
    }
    let rows = standards_csv(&s, &names(&["b/std1.mzML", "a/std1.mzML"])).unwrap();
    assert!(rows.ends_with("b/std1.mzML,2,,standard\na/std1.mzML,1,,standard\n"));
    assert_eq!(
        standards_csv(&s, &names(&["std1"])).unwrap(),
        super::standards::HEAD
    );
}

#[test]
fn a_leading_bom_in_a_standard_name_is_data() {
    let mut d = doc();
    d[0].file = "\u{feff}std1.mzML".into();
    let got = standards_csv(&d, &names(&["\u{feff}std1"])).unwrap();
    assert!(got.contains("\n\"\u{feff}std1\",1,ng/mL,standard\n"));
}

#[test]
fn literal_filename_and_injection_collision_is_not_a_standard() {
    let mut s = doc();
    s.truncate(2);
    s[0].sub = "A".into();
    for (container, literal, key) in [
        ("run.wiff", "run.wiff@A", "run.wiff@A"),
        ("a/run.wiff", "run.wiff@A", "run.wiff@A"),
        ("a/run.wiff", "b/run@A.mzML", "RUN@A"),
    ] {
        s[0].file = container.into();
        s[1].file = literal.into();
        assert_eq!(
            standards_csv(&s, &names(&[key])).unwrap(),
            super::standards::HEAD
        );
    }
}

#[test]
fn a_dilution_factor_of_the_sample_table_reaches_the_line() {
    use super::Cell;
    let mut s = doc();
    let at = |s: &[super::Sample], n: &str| s.iter().position(|x| x.file.starts_with(n)).unwrap();
    let (u, q) = (at(&s, "u1"), at(&s, "qc1"));
    s[u].set_extra("Dilution factor", Cell::Number(10.0));
    s[q].set_extra("dilution", Cell::Text("2.5".into()));
    let got = standards_csv(&s, &names(&["std1", "qc1", "u1"])).unwrap();
    assert_eq!(
        got,
        "sample,concentration,unit,role,dilution\nstd1,1,ng/mL,standard,\nqc1,8,ng/mL,qc,2.5\nu1,,,sample,10\n"
    );
}

#[test]
fn the_matrix_of_the_sample_table_reaches_the_line() {
    let mut s = doc();
    let std3 = s.iter().position(|x| x.file.starts_with("std3")).unwrap();
    s[std3].matrix = "plasma".into();
    let got = standards_csv(&s, &names(&["std1", "std3"])).unwrap();
    assert_eq!(
        got,
        "sample,concentration,unit,role,matrix\nstd1,1,ng/mL,standard,\nstd3,5,ng/mL,standard,plasma\n"
    );
}
