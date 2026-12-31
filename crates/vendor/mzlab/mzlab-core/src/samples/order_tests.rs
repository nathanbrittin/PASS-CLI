//! Tests of `order_like` and `Sample::follow_start` (`order.rs`).
use super::{from_json, order_like, to_json, Sample};
use crate::json::parse;

fn names(v: &[&str]) -> Vec<String> {
    v.iter().map(|s| s.to_string()).collect()
}

const DOC: &str = r#"{"schema":"samples/1","samples":[{"file":"T10p25.mzML","kind":"sample"},{"file":"T2p5.mzML","kind":"sample"},{"file":"blank.mzML","kind":"blank"}]}"#;

#[test]
fn the_files_follow_the_names_of_the_table() {
    let got = order_like(DOC, &names(&["blank.mzidx", "T2p5", "dir/T10p25.mzML"])).unwrap();
    let files: Vec<String> = parse(got.as_bytes())
        .unwrap()
        .get("samples")
        .unwrap()
        .arr()
        .iter()
        .map(|v| v.get("file").unwrap().str().unwrap().to_string())
        .collect();
    assert_eq!(files, ["blank.mzML", "T2p5.mzML", "T10p25.mzML"]);
    assert!(got.contains(r#"{"file":"blank.mzML","kind":"blank"}"#));
}

#[test]
fn the_same_order_or_no_names_keep_the_bytes() {
    let same = names(&["T10p25.mzML", "T2p5.mzML", "blank.mzML"]);
    assert_eq!(order_like(DOC, &same).unwrap(), DOC);
    assert_eq!(order_like(DOC, &[]).unwrap(), DOC);
    assert_eq!(order_like(DOC, &names(&["a", "", "b"])).unwrap(), DOC);
}

#[test]
fn an_exact_name_wins_over_a_longer_one() {
    let doc = r#"{"schema":"samples/1","samples":[{"file":"S1.5.mzML"},{"file":"S1.mzML"}]}"#;
    let got = order_like(doc, &names(&["S1.mzML", "S1.5.mzML"])).unwrap();
    assert!(got.find("\"S1.mzML\"").unwrap() < got.find("\"S1.5.mzML\"").unwrap());
}

#[test]
fn a_missing_or_a_foreign_file_is_an_error_with_its_name() {
    let e = order_like(DOC, &names(&["T2p5", "T10p25", "T5"])).unwrap_err();
    assert_eq!(e.key, "error.badSamples");
    assert!(format!("{:?}", e.params).contains("T5"), "{:?}", e.params);
    let e = order_like(DOC, &names(&["T2p5", "T10p25"])).unwrap_err();
    assert!(
        format!("{:?}", e.params).contains("blank.mzML"),
        "{:?}",
        e.params
    );
    assert_eq!(
        order_like("{}", &names(&["a"])).unwrap_err().key,
        "error.badSamples"
    );
}

/// Files with their start time (empty: none), in the order of the list.
fn started(v: &[(&str, &str)]) -> Vec<Sample> {
    v.iter()
        .map(|(name, t)| Sample {
            acquired: Some(t.to_string()).filter(|t| !t.is_empty()),
            ..Sample::new(name, "", 7)
        })
        .collect()
}

fn places(l: &[Sample]) -> Vec<u32> {
    l.iter().map(|s| s.order).collect()
}

#[test]
fn a_blank_run_first_and_sorted_last_is_the_first_injection() {
    let mut l = started(&[
        ("a_sample.mzML", "2031-02-03T10:20:00Z"),
        ("b_sample.mzML", "2031-02-03T10:40:00Z"),
        ("z_blank.mzML", "2031-02-03T10:00:00Z"),
    ]);
    assert_eq!(Sample::follow_start(&mut l), None);
    assert_eq!(places(&l), [2, 3, 1]);
    assert!(Sample::in_run_order(&l));
}

#[test]
fn hours_months_fractions_and_zones_are_compared_as_times() {
    let mut l = started(&[
        ("a", "2032-03-01T00:10:00.5+01:00"),
        ("b", "2032-02-29T23:05:00Z"),
        ("c", "2032-03-01T00:10:00.25+0100"),
        ("d", "2032-02-29T18:00:00-05:00"),
    ]);
    // b 23:05 UTC, a and c 23:10 UTC, d 23:00 UTC
    assert_eq!(Sample::follow_start(&mut l), None);
    assert_eq!(places(&l), [4, 2, 3, 1]);
    let mut l = started(&[("a", "2031-12-31 23:59"), ("b", "2031-02-03 09:00:01")]);
    assert_eq!(Sample::follow_start(&mut l), None);
    assert_eq!(places(&l), [2, 1]);
}

#[test]
fn times_that_cannot_give_the_order_say_why() {
    let t = "2031-02-03T10:00:00";
    for (list, why, files) in [
        ([("a", t), ("b", "")], "missing", vec!["b"]),
        ([("a", t), ("b", "3 Feb 2031 10:00")], "missing", vec!["b"]),
        (
            [("a", t), ("b", "2031-13-03T10:00:00")],
            "missing",
            vec!["b"],
        ),
        ([("a", t), ("b", "2031-02-03T11:00:00Z")], "zone", vec!["a"]),
        ([("a", t), ("b", t)], "equal", vec!["a", "b"]),
    ] {
        let mut l = started(&list);
        let got = Sample::follow_start(&mut l).unwrap();
        assert_eq!(got, (why, names(&files)), "{list:?}");
        assert_eq!(places(&l), [0, 0]);
        assert!(!Sample::in_run_order(&l));
    }
}

#[test]
fn a_document_without_places_takes_them_from_the_times_and_a_written_place_wins() {
    let mut l = started(&[("a", "2031-02-03T10:20:00Z"), ("b", "2031-02-03T10:00:00Z")]);
    // the user wrote the opposite of the times
    (l[0].order, l[1].order) = (1, 2);
    assert_eq!(places(&from_json(to_json(&l).as_bytes()).unwrap()), [1, 2]);
    (l[0].order, l[1].order) = (0, 0);
    let read = from_json(to_json(&l).as_bytes()).unwrap();
    assert_eq!((read[0].file.as_str(), read[0].order), ("a", 2));
    // no time: the files stay as given and no place is made up
    l.reverse();
    l.iter_mut().for_each(|s| s.acquired = None);
    let read = from_json(to_json(&l).as_bytes()).unwrap();
    assert_eq!((read[0].file.as_str(), places(&read)), ("b", vec![0, 0]));
}
