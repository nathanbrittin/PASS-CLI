use super::*;

fn m_doc() -> Value {
    json::parse(
        br#"{"quantification":{"compounds":[
        {"name":"a","mz":0,"ions":[{"mz":108.1},{"mz":135.1}]},
        {"name":"b","ions":[{"mz":111}]},
        {"name":"empty","ions":[]}]}}"#,
    )
    .unwrap()
}

fn sim(file: &str, ions: &[f64]) -> Value {
    let p: Vec<String> = ions
        .iter()
        .enumerate()
        .map(|(i, v)| format!("{{\"id\":\"ion{}\",\"value\":{v}}}", i + 1))
        .collect();
    let t = format!("{{\"sample\":{{\"method_file\":\"{file}\"}},\"ms\":{{\"periods\":[{{\"experiments\":[{{\"parameters\":[{}]}}]}}]}}}}", p.join(","));
    json::parse(t.as_bytes()).unwrap()
}

fn status(rows: &[Row]) -> Vec<&'static str> {
    rows.iter().map(|r| r.status).collect()
}

#[test]
fn names_that_differ_give_one_na_row_and_no_ion_rows() {
    let rows = check_run("Mine.m", &m_doc(), &sim("D:\\\\x\\\\Other.M", &[108.0]));
    assert_eq!(status(&rows), ["na"]);
}

#[test]
fn a_run_with_no_method_file_name_is_na() {
    let rows = check_run(
        "Mine.m",
        &m_doc(),
        &json::parse(br#"{"sample":{}}"#).unwrap(),
    );
    assert_eq!(status(&rows), ["na"]);
}

#[test]
fn equal_names_compare_every_compound_with_the_sim_list() {
    let rows = check_run(
        "Mine.m",
        &m_doc(),
        &sim("C:\\\\Methods\\\\mine.M", &[108.0, 111.0, 200.0]),
    );
    assert_eq!(status(&rows), ["ok", "diff", "ok"]);
    let mut o = Out::default();
    write_rows(&rows, &mut o);
    assert!(
        o.0.contains("chk.mNotInSim") && o.0.contains("\"ions\":\"135.1\""),
        "{}",
        o.0
    );
}

#[test]
fn a_scan_run_is_compared_with_its_mass_range() {
    let run = json::parse(br#"{"sample":{"method_file":"mine.m"},"ms":{"periods":[{"experiments":[{"mz":[35,120]}]}]}}"#).unwrap();
    let rows = check_run("Mine.m", &m_doc(), &run);
    assert_eq!(status(&rows), ["ok", "diff", "ok"]);
    let mut o = Out::default();
    write_rows(&rows, &mut o);
    assert!(o.0.contains("chk.mOutRange"), "{}", o.0);
}

#[test]
fn bad_json_is_an_error_not_a_panic() {
    assert!(check_json("m.m", "{", "{}").is_err());
}
