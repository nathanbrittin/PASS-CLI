//! Scan and file jumps of the search box.
use super::scanfile::scan_ref;
use super::*;

fn ask(body: &str) -> Value {
    parse(route(body).unwrap().as_bytes()).unwrap()
}
fn group<'a>(v: &'a Value, id: &str) -> Option<&'a [Value]> {
    Some(
        v.get("groups")?
            .arr()
            .iter()
            .find(|g| s(g, "id") == id)?
            .get("rows")?
            .arr(),
    )
}
const FILES: &str = r#""files":[{"k":0,"name":"A_01_blank.mzML"},{"k":1,"name":"A_02 sample.mzML"},{"k":2,"name":"B-01.mzML"}]"#;

#[test]
fn the_ways_to_write_a_scan() {
    let n = |t| scan_ref(t).map(|r| (r.n, r.file));
    assert_eq!(n("scan 1234"), Some((1234, None)));
    assert_eq!(n("Scan: 7"), Some((7, None)));
    assert_eq!(n("#s12"), Some((12, None)));
    assert_eq!(n("index 1233"), Some((1234, None)));
    assert_eq!(n("scan 10 in A_01"), Some((10, Some("A_01"))));
    assert_eq!(n("scan"), None);
    assert_eq!(n("scan 10 at A_01"), None);
    assert_eq!(n("scanner"), None);
}

#[test]
fn a_scan_is_a_jump_row_with_its_file_when_one_is_named() {
    let v = ask(&format!(
        r#"{{"text":"scan 10 in a02","scans":true,{FILES}}}"#
    ));
    let r = &group(&v, "jump").unwrap()[0];
    assert_eq!(s(r.get("action").unwrap(), "verb"), "go_scan");
    let a = r.get("action").unwrap().get("args").unwrap();
    assert_eq!((f(a, "n"), f(a, "k")), (Some(10.0), Some(1.0)));
    assert_eq!(s(r.get("values").unwrap(), "file"), "A_02 sample.mzML");
    // no file of that name: nothing; no scans open: nothing
    assert!(ask(&format!(
        r#"{{"text":"scan 10 in zzz","scans":true,{FILES}}}"#
    ))
    .get("groups")
    .unwrap()
    .arr()
    .is_empty());
    assert!(ask(r#"{"text":"scan 10"}"#)
        .get("groups")
        .unwrap()
        .arr()
        .is_empty());
}

#[test]
fn a_piece_of_a_name_finds_the_open_files() {
    let v = ask(&format!(r#"{{"text":"blank","scans":true,{FILES}}}"#));
    let rows = group(&v, "files").unwrap();
    assert_eq!(rows.len(), 1);
    assert_eq!(s(rows[0].get("values").unwrap(), "name"), "A_01_blank.mzML");
    // signs and case do not matter
    assert_eq!(
        group(
            &ask(&format!(r#"{{"text":"B01","{}":0,{FILES}}}"#, "scans")),
            "files"
        )
        .unwrap()
        .len(),
        1
    );
    assert!(group(&ask(r#"{"text":"blank"}"#), "files").is_none());
}
