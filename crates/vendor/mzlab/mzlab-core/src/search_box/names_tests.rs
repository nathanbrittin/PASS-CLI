//! A name typed with an adduct (`caffeine M+Na`) reads as an ion; a name alone offers the common adducts of the polarity of the files.
use super::*;

const NAMES: &str = r#""names":[{"name":"Caffeine","formula":"C8H10N4O2","adduct":"[M+H]+"},{"name":"Caffeic acid","formula":"C9H8O4","adduct":"[M-H]-"}]"#;

fn ask(body: &str) -> Value {
    parse(route(body).unwrap().as_bytes()).unwrap()
}
fn group<'a>(v: &'a Value, id: &str) -> Option<&'a Value> {
    v.get("groups")
        .unwrap()
        .arr()
        .iter()
        .find(|g| s(g, "id") == id)
}
fn first_ion(v: &Value) -> (String, String, String) {
    let r = &group(v, "nameion").unwrap().get("rows").unwrap().arr()[0];
    let x = r.get("values").unwrap();
    (
        s(x, "formula").into(),
        s(x, "adduct").into(),
        s(x, "mz").into(),
    )
}

#[test]
fn the_adduct_is_read_before_or_after_the_name() {
    for t in [
        "caffeine M+Na",
        "caffeine [M+Na]+",
        "[M+Na]+ caffeine",
        "M+NA caffeine",
    ] {
        let v = ask(&format!(r#"{{"text":"{t}",{NAMES}}}"#));
        let (fm, ad, mz) = first_ion(&v);
        assert_eq!((fm.as_str(), ad.as_str()), ("C8H10N4O2", "[M+Na]+"), "{t}");
        assert_eq!(mz, "217.0696", "{t}: 194.0804 + 22.9892");
        assert_eq!(
            v.get("mz").and_then(Value::f64).map(|m| m.round()),
            Some(217.0),
            "{t}"
        );
        assert_eq!(s(v.get("ion").unwrap(), "adduct"), "[M+Na]+", "{t}");
    }
    assert_eq!(read::split_adduct("caffeine"), None);
    assert_eq!(
        read::split_adduct("M+H"),
        None,
        "an adduct alone names nothing"
    );
    assert_eq!(read::split_adduct("caffeine M+Q"), None);
    assert_eq!(
        read::split_adduct("caffeic acid [M-H]-"),
        Some(("caffeic acid".to_string(), "[M-H]-"))
    );
}

#[test]
fn the_xic_and_the_table_follow_the_adduct_typed() {
    let t = r#""table":[{"id":"7","mz":217.0696,"rt":2.0},{"id":"8","mz":195.0877,"rt":2.1}]"#;
    let v = ask(&format!(
        r#"{{"text":"caffeine M+Na","scans":true,{t},{NAMES}}}"#
    ));
    let x = &group(&v, "xicname").unwrap().get("rows").unwrap().arr()[0];
    let ads = x
        .get("action")
        .unwrap()
        .get("args")
        .unwrap()
        .get("adducts")
        .unwrap();
    assert_eq!(ads.arr().len(), 1);
    assert_eq!(ads.at(0).unwrap().str(), Some("[M+Na]+"));
    let feats = group(&v, "table").unwrap().get("rows").unwrap().arr();
    assert_eq!(feats.len(), 1, "only the feature at the sodium ion");
}

#[test]
fn a_name_alone_offers_the_common_adducts_of_the_polarity() {
    let v = ask(&format!(
        r#"{{"text":"caffeine","scans":true,"pol":"+",{NAMES}}}"#
    ));
    let x = &group(&v, "xicname").unwrap().get("rows").unwrap().arr()[0];
    let ads = x
        .get("action")
        .unwrap()
        .get("args")
        .unwrap()
        .get("adducts")
        .unwrap();
    assert!(ads.arr().len() > 1, "more than [M+H]+");
    assert!(ads
        .arr()
        .iter()
        .all(|a| a.str().is_some_and(|a| a.ends_with('+'))));
    let v = ask(&format!(
        r#"{{"text":"caffeine","scans":true,"pol":"-",{NAMES}}}"#
    ));
    let x = &group(&v, "xicname").unwrap().get("rows").unwrap().arr()[0];
    let ads = x
        .get("action")
        .unwrap()
        .get("args")
        .unwrap()
        .get("adducts")
        .unwrap();
    assert!(ads
        .arr()
        .iter()
        .all(|a| a.str().is_some_and(|a| a.ends_with('-'))));
}

#[test]
fn two_names_that_tie_give_two_ion_rows() {
    let v = ask(&format!(r#"{{"text":"caff M+H",{NAMES}}}"#));
    assert_eq!(
        group(&v, "nameion")
            .unwrap()
            .get("rows")
            .unwrap()
            .arr()
            .len(),
        2
    );
}

#[test]
fn without_scans_or_table_a_plain_name_stays_silent_but_an_ion_is_answered() {
    let v = ask(r#"{"text":"caffeine"}"#);
    assert!(v.get("needs").unwrap().arr().is_empty());
    let v = ask(r#"{"text":"caffeine M+H"}"#);
    assert_eq!(v.get("needs").unwrap().arr()[0].str(), Some("names"));
    assert_eq!(v.get("needs").unwrap().arr()[1].str(), Some("catalogue"));
}

/// Invented rows with the columns the pages send: a compound the lists do not have, one they have with a bracket, a cation.
const CATALOGUE: &str = r#""catalogue":"name;synonyms;molecular_formula;adducts\nexampline;exa-one|Examplíne B;C10H15NO;[M+H]+|[M+Na]+\nfoo phthalate;;C16H22O4;[M+H]+\nexamplonium;;C11H18NO;[M]+""#;

#[test]
fn a_compound_of_the_catalogue_is_found_by_name_and_synonym() {
    let lists =
        r#""names":[{"name":"foo phthalate (FOP)","formula":"C16H22O4","adduct":"[M+NH4]+"}]"#;
    let rows = |t: &str| {
        let v = ask(&format!(r#"{{"text":"{t}",{lists},{CATALOGUE}}}"#));
        let rows = group(&v, "nameion").map(|g| g.get("rows").unwrap().arr());
        rows.unwrap_or_default()
            .iter()
            .map(|r| s(r.get("values").unwrap(), "name").to_string())
            .collect::<Vec<_>>()
    };
    assert_eq!(rows("exampline M+H"), ["exampline"]);
    assert_eq!(rows("EXA one M+Na"), ["exampline"]);
    assert_eq!(
        rows("exampl M+H"),
        ["exampline"],
        "an ion by itself has no row"
    );
    // the lists have it with its short name: one row
    assert_eq!(rows("foo phthalate M+H"), ["foo phthalate (FOP)"]);
}
