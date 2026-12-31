use super::*;

fn ask(body: &str) -> Value {
    parse(route(body).unwrap().as_bytes()).unwrap()
}
fn kinds(v: &Value) -> Vec<String> {
    v.get("groups")
        .unwrap()
        .arr()
        .iter()
        .flat_map(|g| {
            g.get("rows")
                .unwrap()
                .arr()
                .iter()
                .map(|r| s(r, "kind").to_string())
        })
        .collect()
}
fn groups(v: &Value) -> Vec<String> {
    v.get("groups")
        .unwrap()
        .arr()
        .iter()
        .map(|g| s(g, "id").to_string())
        .collect()
}
const CONTAM: &str = r#""contam":[{"name":"Solvent A","adduct":"[M+H]+","mz":63.04406,"pol":1},{"name":"B","adduct":"[M-H]-","mz":18.2,"pol":-1}]"#;
const TABLE: &str =
    r#""table":[{"id":"12","mz":412.25,"rt":1.5},{"id":13,"mz":181.0707,"rt":2.0}]"#;

#[test]
fn the_text_is_read_as_the_search_box_reads_it() {
    for (t, k) in [
        ("", Kind::Empty),
        ("18", Kind::Number),
        ("−18,01", Kind::Number),
        ("m/z 305.2", Kind::Jump),
        ("xic 364", Kind::Jump),
        ("XIC 317.1642", Kind::Jump),
        ("extract ion 364", Kind::Jump),
        ("M+H 363.07", Kind::Jump),
        ("363 [M+Na]+", Kind::Jump),
        ("xic", Kind::Word),
        ("extract caffeine", Kind::Word),
        ("rt 1.5", Kind::Jump),
        ("t=2", Kind::Jump),
        ("1.5 min", Kind::Jump),
        ("C6H12O6", Kind::Formula),
        ("CO", Kind::Formula),
        ("C9H8O4 [M-H]-", Kind::Formula),
        ("Ca(OH)2", Kind::Formula),
        ("caffeine", Kind::Word),
        ("smoothing", Kind::Word),
    ] {
        assert_eq!(read::classify(t), k, "{t}");
    }
    assert_eq!(read::feature_id("feature 12"), Some("12"));
    assert_eq!(read::feature_id("#7"), Some("7"));
    assert_eq!(read::feature_id("row #3"), Some("3"));
    assert_eq!(read::feature_id("id: 4"), Some("4"));
    assert_eq!(read::feature_id("feature"), None);
    assert!(
        read::embedded_adduct("C6H12O6+Na")
            && read::embedded_adduct("C9H8O4[M-H]-")
            && !read::embedded_adduct("C6H12O6")
    );
    assert_eq!(read::decimals("18.011"), 3);
}

#[test]
fn a_number_asks_for_the_contaminants_first_then_answers_losses_adducts_jumps_and_the_table() {
    let v = ask(r#"{"text":"18"}"#);
    assert_eq!(v.get("needs").unwrap().arr()[0].str(), Some("contam"));
    let v = ask(&format!(
        r#"{{"text":"18","scans":true,"rt_range":[0,30],{CONTAM}}}"#
    ));
    assert_eq!(groups(&v), ["compat", "jump"]);
    let k = kinds(&v);
    assert!(
        k.contains(&"loss".into())
            && k.contains(&"adduct".into())
            && k.contains(&"xic".into())
            && k.contains(&"go_rt".into()),
        "{k:?}"
    );
    assert_eq!(v.get("hr").unwrap().bool(), Some(false));
    let v = ask(&format!(r#"{{"text":"63.0441",{CONTAM}}}"#));
    assert_eq!(v.get("hr").unwrap().bool(), Some(true));
    assert!(kinds(&v).contains(&"contaminant".into()));
    let v = ask(&format!(
        r#"{{"text":"412.2501","hr":true,{CONTAM},{TABLE}}}"#
    ));
    assert_eq!(groups(&v).last().map(String::as_str), Some("table"));
}

#[test]
fn a_formula_gives_its_ions_pattern_links_and_table_rows() {
    let v = ask(&format!(
        r#"{{"text":"C6H12O6","hr":true,"scans":true,{TABLE}}}"#
    ));
    assert_eq!(groups(&v), ["formula", "table"]);
    let k = kinds(&v);
    assert_eq!(k[0], "formula");
    assert!(
        k.contains(&"pattern".into())
            && k.iter().filter(|x| *x == "link").count() == 2
            && k.contains(&"xic".into())
    );
    let v = ask(r#"{"text":"C6H12O6+Na","hr":true}"#);
    assert_eq!(kinds(&v)[0], "ion");
    assert_eq!(s(v.get("ion").unwrap(), "adduct"), "[M+Na]+");
}

#[test]
fn a_word_asks_for_the_names_and_finds_them() {
    let v = ask(r#"{"text":"phthal","scans":true}"#);
    assert_eq!(v.get("needs").unwrap().arr()[0].str(), Some("names"));
    let names = r#""names":[{"name":"Dibutyl phthalate (DBP)","formula":"C16H22O4","adduct":"[M+Na]+"},{"name":"Dibutyl phthalate (DBP)","formula":"C16H22O4","adduct":"[M+H]+"},{"name":"PEG","formula":"C2H4Ox3","adduct":"[M+H]+"}]"#;
    let v = ask(&format!(r#"{{"text":"dbp","scans":true,{names}}}"#));
    let g = &v.get("groups").unwrap().arr()[0];
    let r = &g.get("rows").unwrap().arr()[0];
    let ad = r
        .get("action")
        .unwrap()
        .get("args")
        .unwrap()
        .get("adducts")
        .unwrap()
        .at(0)
        .unwrap()
        .str();
    assert_eq!(
        ad,
        Some("[M+H]+"),
        "one entry per name and formula, the preferred adduct kept"
    );
    assert_eq!(g.get("rows").unwrap().arr().len(), 1);
    assert_eq!(names::plain_formula("C2H4Ox3"), "C6H12O3");
    let v = ask(r#"{"text":"phthal"}"#);
    assert!(
        v.get("needs").unwrap().arr().is_empty(),
        "no scans and no table: nothing to ask"
    );
}

#[test]
fn feature_ids_and_bad_requests() {
    let v = ask(&format!(r#"{{"text":"feature 13",{TABLE}}}"#));
    assert_eq!(kinds(&v), ["feature"]);
    assert_eq!(s(&v, "kind"), "word");
    assert!(route(r#"{"text":"18","tol_ppm":-1}"#).is_err());
    assert!(route(r#"{}"#).is_err());
    assert!(route("not json").is_err());
}

/// The rows of every group, in order.
fn all_rows(v: &Value) -> Vec<&Value> {
    let gs = v.get("groups").unwrap().arr().iter();
    gs.flat_map(|g| g.get("rows").unwrap().arr()).collect()
}

#[test]
fn a_command_word_before_the_number_extracts_that_ion_first() {
    for (t, mz) in [
        ("xic 364", 364.0),
        ("xic 317.1642", 317.1642),
        ("EIC: 317,1642", 317.1642),
        ("xic m/z 364", 364.0),
        ("extract 364", 364.0),
        ("extract ion 364", 364.0),
    ] {
        let v = ask(&format!(r#"{{"text":"{t}","scans":true}}"#));
        let first = all_rows(&v)[0];
        assert_eq!(s(first, "label_key"), "pal.go.mz", "{t}");
        let act = first.get("action").unwrap();
        assert_eq!(s(act, "verb"), "xic", "{t}");
        assert_eq!(f(act.get("args").unwrap(), "mz"), Some(mz), "{t}");
        assert_eq!(f(&v, "mz"), Some(mz), "{t}");
    }
}

#[test]
fn an_adduct_with_a_neutral_mass_gives_its_ion_first() {
    for (t, hr, ad, shown) in [
        ("M+H 363.07", true, "[M+H]+", "364.0773"),
        ("363.07 [M+Na]+", true, "[M+Na]+", "386.0592"),
        ("[M-H]- 363.07", true, "[M-H]-", "362.0627"),
        ("m+h 363", false, "[M+H]+", "364"),
    ] {
        let body = format!(r#"{{"text":"{t}","hr":{hr},"scans":true}}"#);
        let v = ask(&body);
        let rows = all_rows(&v);
        let vals = rows[0].get("values").unwrap();
        assert_eq!(s(rows[0], "kind"), "ion", "{t}");
        assert_eq!((s(vals, "adduct"), s(vals, "mz")), (ad, shown), "{t}");
        assert_eq!(kinds(&v), ["ion", "xic"], "{t}");
        assert_eq!(
            s(all_rows(&v)[1].get("values").unwrap(), "mz"),
            shown,
            "{t}"
        );
    }
    assert!(groups(&ask(r#"{"text":"[M-H]- 0.5","scans":true}"#)).is_empty());
}
