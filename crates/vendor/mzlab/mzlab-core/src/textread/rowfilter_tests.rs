//! `rowfilter/1` on a table of five invented rows, small enough to check by hand.

use super::super::route_counted;
use crate::json::{parse, Value};

/// 0 has everything, 1 has no RT, 2 has no m/z, 3 has an accent, 4 has a number in its name.
const ROWS: &str = r#""rows":["Polyethylene glycol C10H22O6 PEG","Caffeine C8H10N4O2","Unknown","Acide benzoïque C7H6O2","PFAS 300 mix"],
"cols":{"mz":[305.12,195.0877,null,123.0441,412.97],"rt":[4.2,null,5.5,4.0,12]}"#;

fn ask(q: &str) -> Value {
    let body = format!("{{\"text\":{},{ROWS}}}", serde_json::to_string(q).unwrap());
    parse(route_counted(&body).unwrap().0.as_bytes()).unwrap()
}

fn kept(q: &str) -> Vec<i64> {
    let a = ask(q);
    let v = a.get("keep").unwrap().arr().iter();
    v.map(|x| x.f64().unwrap() as i64).collect()
}

#[test]
fn words_in_any_order_without_case_or_accents() {
    assert_eq!(kept(""), [0, 1, 2, 3, 4]);
    assert_eq!(kept("  "), [0, 1, 2, 3, 4]);
    assert_eq!(kept("glycol poly"), [0]);
    assert_eq!(kept("PEG GLYCOL"), [0]);
    assert_eq!(kept("peg caffeine"), [0i64; 0]);
    assert_eq!(kept("benzoique"), [3]);
    assert_eq!(kept("BENZOÏQUE"), [3]);
    assert_eq!(kept("benzoi\u{308}que acide"), [3]);
    assert_eq!(kept("c1"), [0]);
}

#[test]
fn comparisons_and_ranges_and_missing_values() {
    assert_eq!(kept("mz > 300"), [0, 4]);
    assert_eq!(kept("mz>300"), [0, 4]);
    assert_eq!(kept("m/z < 200"), [1, 3]);
    assert_eq!(kept("mz 300-310"), [0]);
    assert_eq!(kept("mz 310 – 300"), [0]);
    assert_eq!(kept("300-310"), [0]);
    assert_eq!(kept("rt 4-5"), [0, 3]);
    assert_eq!(kept("rt 4-5 min"), [0, 3]);
    assert_eq!(kept("rt > 4"), [0, 2, 4]);
    assert_eq!(kept("rt >= 4"), [0, 2, 3, 4]);
    assert_eq!(kept("rt ≤ 4,2"), [0, 3]);
    // the row without a value never meets a condition, from either side
    assert_eq!(kept("mz > 0"), [0, 1, 3, 4]);
    assert_eq!(kept("mz < 9999"), [0, 1, 3, 4]);
}

#[test]
fn a_tolerance_is_a_window() {
    // 5 ppm of 305.12 = 0.0015; 195.0877 is 11.8 ppm from 195.09
    assert_eq!(kept("305.12 5 ppm"), [0]);
    assert_eq!(kept("mz 305.121 5 ppm"), [0]);
    assert_eq!(kept("mz 305.122 5 ppm"), [0i64; 0]);
    assert_eq!(kept("195.09 11 ppm"), [0i64; 0]);
    assert_eq!(kept("195.09 12 ppm"), [1]);
    assert_eq!(kept("195.09 ± 0.01"), [1]);
    assert_eq!(kept("mz 195.09 3 mDa"), [1]);
    assert_eq!(kept("mz 195.09 2 mDa"), [0i64; 0]);
}

#[test]
fn a_single_number_is_all_that_rounds_to_it() {
    assert_eq!(kept("mz 305.1"), [0]);
    assert_eq!(kept("mz 305"), [0]);
    assert_eq!(kept("mz 305.2"), [0i64; 0]);
    assert_eq!(kept("rt 4"), [0, 3]);
    // without a column: in the text or in the main column
    assert_eq!(kept("300"), [4]);
    assert_eq!(kept("305.12"), [0]);
    assert_eq!(kept("413"), [4]);
}

#[test]
fn terms_add_up_and_the_answer_says_how_they_were_read() {
    assert_eq!(kept("mz > 300 rt 4-5"), [0]);
    assert_eq!(kept("rt 4-5 benzo"), [3]);
    assert_eq!(kept("pfas mz 400-420 rt > 10"), [4]);
    let a = ask("mz > 300 peg");
    let t = a.get("terms").unwrap();
    let first = t.at(0).unwrap();
    assert_eq!(first.get("kind").unwrap().str(), Some("range"));
    assert_eq!(first.get("col").unwrap().str(), Some("mz"));
    assert_eq!(first.get("lo").unwrap().f64(), Some(300.0));
    assert!(matches!(first.get("hi"), Some(Value::Null)));
    assert_eq!(first.get("lo_open").unwrap().bool(), Some(true));
    assert_eq!(t.at(1).unwrap().get("word").unwrap().str(), Some("peg"));
    assert_eq!(a.get("rows").unwrap().f64(), Some(5.0));
}

#[test]
fn an_unfinished_condition_is_left_out_and_named() {
    for q in ["mz", "mz >", "caffeine mz >", "rt", "caffeine rt >="] {
        let a = ask(q);
        let e = a.get("error").unwrap_or_else(|| panic!("{q}"));
        assert_eq!(e.get("key").unwrap().str(), Some("err.read.quantity"));
        let want: &[i64] = if q.contains("caff") {
            &[1]
        } else {
            &[0, 1, 2, 3, 4]
        };
        assert_eq!(kept(q), want, "{q}");
    }
    assert!(ask("mz > 300").get("error").is_none());
}

#[test]
fn words_that_look_like_conditions_stay_words() {
    let body =
        r#"{"text":"1,2-dichloro","rows":["1,2-Dichlorobenzene","2,1"],"cols":{"mz":[145.9,2]}}"#;
    assert!(route_counted(body).unwrap().0.contains("\"keep\":[0]"));
    let body =
        r#"{"text":"mzxml rtx","rows":["file.mzXML rtx","mz"],"cols":{"mz":[1,2],"rt":[1,2]}}"#;
    assert!(route_counted(body).unwrap().0.contains("\"keep\":[0]"));
    // a list without numeric columns: every term is a word
    let body = r#"{"text":"300-310 mz","rows":["mz 300-310","300"]}"#;
    assert!(route_counted(body).unwrap().0.contains("\"keep\":[0]"));
}

#[test]
fn a_request_with_columns_of_another_length_is_refused() {
    for body in [
        r#"{"text":"a","rows":["a","b"],"cols":{"mz":[1]}}"#,
        r#"{"text":"a","rows":["a",3]}"#,
        r#"{"text":"a","rows":"a"}"#,
    ] {
        assert_eq!(route_counted(body).unwrap_err().key, "err.search.request");
    }
}
