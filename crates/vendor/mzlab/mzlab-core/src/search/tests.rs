use super::*;

const TABLES: &str = r#""losses":[{"id":"H2O","f":"H2O"},{"id":"NH3","f":"NH3"},{"id":"CO","f":"CO"}],
    "adducts":[{"id":"[M+H]+","k":1,"add":"H","z":1},{"id":"[M+NH4]+","k":1,"add":"NH4","z":1},{"id":"[M+Na]+","k":1,"add":"Na","z":1},
    {"id":"[M-H]-","k":1,"sub":"H","z":-1},{"id":"[2M+Na]+","k":2,"add":"Na","z":1},{"id":"[M]+","k":1,"add":"","z":1}],
    "contam":[{"id":"peg1","mz":63.04406,"pol":1},{"id":"x","mz":18.2,"pol":-1}]"#;

fn ids(x: &str, extra: &str) -> Vec<(String, String)> {
    let out = match_number(&format!(r#"{{"x":{x},{extra}{TABLES}}}"#)).unwrap();
    let v = parse(out.as_bytes()).unwrap();
    v.get("hits")
        .unwrap()
        .arr()
        .iter()
        .map(|h| {
            (
                h.get("kind").unwrap().str().unwrap().into(),
                h.get("id").unwrap().str().unwrap().into(),
            )
        })
        .collect()
}
fn has(h: &[(String, String)], k: &str, id: &str) -> bool {
    h.iter().any(|(a, b)| a == k && b == id)
}

#[test]
fn exact_masses_hr() {
    let hr = r#""hr":true,"tol_mda":3,"tol_ppm":5,"#;
    let h = ids("18.0106", hr);
    assert!(has(&h, "loss", "H2O") && !has(&h, "loss", "NH3"));
    assert!(!has(&h, "adduct", "[M+NH4]+"));
    assert!(has(&ids("22.9892", hr), "adduct", "[M+Na]+"));
    assert!(has(&ids("17.0265", hr), "loss", "NH3"));
    assert!(has(&ids("1.0073", hr), "adduct", "[M+H]+"));
}

#[test]
fn unit_resolution_is_half_a_dalton_without_decimals() {
    let h = ids("18", "");
    assert!(has(&h, "loss", "H2O") && has(&h, "adduct", "[M+NH4]+"));
    assert!(!has(&h, "loss", "NH3") && !has(&h, "loss", "CO"));
    let out = match_number(&format!(r#"{{"x":18,{TABLES}}}"#)).unwrap();
    assert!(out.contains("\"error_mda\":null") && out.contains("\"error_ppm\":null"));
}

#[test]
fn polarity_and_only_single_adducts() {
    let h = ids("22.99", r#""pol":"-","#);
    assert!(!has(&h, "adduct", "[M+Na]+"));
    assert!(
        has(&ids("22.99", ""), "adduct", "[M+Na]+")
            && !has(&ids("22.99", ""), "adduct", "[2M+Na]+")
    );
    assert!(!ids("0", "").iter().any(|(k, _)| k == "adduct"));
}

#[test]
fn contaminant_and_order() {
    let hr = r#""hr":true,"tol_ppm":5,"#;
    assert!(has(&ids("63.0441", hr), "contaminant", "peg1"));
    assert!(!has(&ids("63.0500", hr), "contaminant", "peg1"));
    let h = ids("63.2", "");
    assert!(has(&h, "contaminant", "peg1"));
}

#[test]
fn contaminant_window_in_da_or_ppm() {
    // 63.0441 vs 63.04406: 0.00004 Da = 0.6 ppm; 63.2 is 0.156 Da away
    let da = |x: &str, tol: &str| ids(x, &format!(r#""tol_unit":"da","tol":{tol},"#));
    assert!(has(&da("63.2", "0.2"), "contaminant", "peg1"));
    assert!(!has(&da("63.2", "0.1"), "contaminant", "peg1"));
    let ppm = |x: &str, tol: &str| ids(x, &format!(r#""hr":true,"tol_unit":"ppm","tol":{tol},"#));
    assert!(has(&ppm("63.0441", "2"), "contaminant", "peg1"));
    assert!(!has(&ppm("63.0441", "0.1"), "contaminant", "peg1"));
    // a unit without a value (or a bad value) keeps the old rule; the answer always says the window it used
    let out = match_number(&format!(
        r#"{{"x":63.2,"tol_unit":"da","tol":-1,{TABLES}}}"#
    ))
    .unwrap();
    assert!(
        out.contains(r#""contam":{"tol":0.5,"unit":"da"}"#)
            || out.contains(r#""contam":{"unit":"da","tol":0.5}"#),
        "{out}"
    );
    let out = match_number(&format!(
        r#"{{"x":63.2,"tol_unit":"ppm","tol":3,{TABLES}}}"#
    ))
    .unwrap();
    assert!(
        out.contains(r#""unit":"ppm""#)
            && out.contains(r#""tol":3"#)
            && !out.contains(r#""id":"peg1""#),
        "{out}"
    );
}

#[test]
fn bad_request_is_an_error_with_a_key() {
    assert_eq!(
        match_number(r#"{"losses":[]}"#).unwrap_err().key,
        "err.search.request"
    );
}

#[test]
fn the_answer_starts_with_its_schema_tag() {
    let out = match_number(&format!(r#"{{"x":18,{TABLES}}}"#)).unwrap();
    assert!(out.starts_with(r#"{"schema":"mz-match/1","#), "{out}");
}

/// The `mz-match/1` answer with a charge: its losses as (id, formula, ambiguous, error ppm).
fn charged(x: &str, extra: &str) -> Value {
    let hr = r#""hr":true,"tol_mda":3,"tol_ppm":5,"#;
    parse(
        match_number(&format!(r#"{{"x":{x},{hr}{extra}{TABLES}}}"#))
            .unwrap()
            .as_bytes(),
    )
    .unwrap()
}

fn loss_ids(v: &Value) -> Vec<String> {
    v.get("hits")
        .unwrap()
        .arr()
        .iter()
        .filter(|h| h.get("kind").unwrap().str() == Some("loss"))
        .map(|h| h.get("id").unwrap().str().unwrap().to_string())
        .collect()
}

#[test]
fn signed_delta_with_a_charge_offers_the_formula_and_the_signed_ppm() {
    // a drag from the precursor to a lower peak gives a negative Δm/z: the size is read, the loss named, the error keeps its sign
    let v = charged("-18.0100", r#""z":1,"tol_mda":3,"#);
    assert_eq!(loss_ids(&v), ["H2O"]);
    let h = &v.get("hits").unwrap().arr()[0];
    assert_eq!(h.get("formula").unwrap().str(), Some("H2O"));
    let ppm = h.get("error_ppm").unwrap().f64().unwrap();
    assert!(ppm < 0.0 && (ppm + 31.35).abs() < 0.5, "{ppm}");
    assert_eq!(v.get("z").unwrap().f64(), Some(1.0));
    assert_eq!(v.get("x").unwrap().f64(), Some(-18.01));
}

#[test]
fn usual_losses_are_found_by_their_formula() {
    let t = r#""losses":[{"id":"CO2","f":"CO2"},{"id":"SO3","f":"SO3"},{"id":"HCl","f":"HCl"}],"adducts":[],"contam":[]"#;
    let hr = r#""hr":true,"tol_mda":3,"tol_ppm":5,"z":1,"#;
    for (x, id) in [("43.9898", "CO2"), ("79.9568", "SO3"), ("35.9767", "HCl")] {
        let v = parse(
            match_number(&format!(r#"{{"x":{x},{hr}{t}}}"#))
                .unwrap()
                .as_bytes(),
        )
        .unwrap();
        assert_eq!(loss_ids(&v), [id], "{x}");
    }
}

#[test]
fn a_multiply_charged_pair_is_multiplied_by_its_charge() {
    // 9.0053 x 2 = 18.0106; at z = 1 the same number is no known loss
    assert_eq!(loss_ids(&charged("9.0053", r#""z":2,"#)), ["H2O"]);
    assert!(loss_ids(&charged("9.0053", r#""z":1,"#)).is_empty());
    let v = charged("9.0053", r#""z":2,"#);
    assert!((v.get("neutral_da").unwrap().f64().unwrap() - 18.0106).abs() < 1e-9);
    // no adduct shift or contaminant at z = 2: those are one-molecule shifts
    assert!(v
        .get("hits")
        .unwrap()
        .arr()
        .iter()
        .all(|h| h.get("kind").unwrap().str() == Some("loss")));
}

#[test]
fn an_unknown_charge_keeps_only_the_delta() {
    let v = charged("18.0106", r#""z":0,"#);
    assert!(v.get("hits").unwrap().arr().is_empty());
    assert_eq!(v.get("z"), Some(&Value::Null));
    assert_eq!(v.get("neutral_da"), Some(&Value::Null));
    assert_eq!(v.get("reason").unwrap().str(), Some("charge_unknown"));
}

#[test]
fn two_formulas_in_one_window_are_both_marked_ambiguous() {
    let t = r#""losses":[{"id":"CO","f":"CO"},{"id":"N2","f":"N2"}],"adducts":[],"contam":[]"#;
    let r = |mda: &str| {
        parse(
            match_number(&format!(
                r#"{{"x":28.0,"hr":true,"tol_mda":{mda},"z":1,{t}}}"#
            ))
            .unwrap()
            .as_bytes(),
        )
        .unwrap()
    };
    let wide = r("10");
    let flags: Vec<_> = wide
        .get("hits")
        .unwrap()
        .arr()
        .iter()
        .map(|h| h.get("ambiguous").unwrap().bool())
        .collect();
    assert_eq!(flags, [Some(true), Some(true)]);
    let one = parse(
        match_number(&format!(
            r#"{{"x":27.995,"hr":true,"tol_mda":2,"z":1,{t}}}"#
        ))
        .unwrap()
        .as_bytes(),
    )
    .unwrap();
    assert_eq!(
        one.get("hits").unwrap().arr()[0]
            .get("ambiguous")
            .unwrap()
            .bool(),
        Some(false)
    );
}

#[test]
fn a_bad_charge_is_an_error_and_no_charge_keeps_the_old_bytes() {
    assert!(match_number(&format!(r#"{{"x":18,"z":1.5,{TABLES}}}"#)).is_err());
    assert!(match_number(&format!(r#"{{"x":18,"z":-1,{TABLES}}}"#)).is_err());
    let a = match_number(&format!(r#"{{"x":18,{TABLES}}}"#)).unwrap();
    assert!(!a.contains("\"z\"") && !a.contains("formula") && !a.contains("neutral_da"));
}

/// A spectrum around [M+H]+ 301.1410 with its sodium adduct, a dimer, a water loss and an unrelated peak.
const SPEC: &str =
    r#""peaks":{"mz":[283.1305,301.1410,323.1230,601.2749,450.0],"i":[40,1000,300,90,500]},"#;

fn related_rows(extra: &str) -> Vec<Value> {
    let req = format!(r#"{{"x":301.1410,"hr":true,"tol_mda":3,"pol":"+",{SPEC}{extra}{TABLES}}}"#);
    let v = parse(match_number(&req).unwrap().as_bytes()).unwrap();
    v.get("related")
        .unwrap()
        .get("rows")
        .unwrap()
        .arr()
        .to_vec()
}

fn kind_id(r: &Value) -> (String, String) {
    (
        r.get("kind").unwrap().str().unwrap().into(),
        r.get("id").unwrap().str().unwrap().into(),
    )
}

#[test]
fn related_ions_list_the_adduct_the_dimer_and_the_in_source_loss_with_their_errors() {
    let rows = related_rows("");
    let ids: Vec<_> = rows.iter().map(kind_id).collect();
    assert!(ids.contains(&("adduct".into(), "[M+Na]+".into())));
    assert!(ids.contains(&("in_source_fragment".into(), "H2O".into())));
    // 450.0 is far from every relation: no row, and no [M+NH4]+ without a peak at 318.17
    assert!(rows
        .iter()
        .all(|r| (r.get("observed_mz").unwrap().f64().unwrap() - 450.0).abs() > 1.0));
    assert!(!ids.contains(&("adduct".into(), "[M+NH4]+".into())));
    let na = rows.iter().find(|r| kind_id(r).1 == "[M+Na]+").unwrap();
    assert!(na.get("error_ppm").unwrap().f64().unwrap().abs() < 5.0);
    assert!((na.get("rel_intensity").unwrap().f64().unwrap() - 0.3).abs() < 1e-9);
    assert_eq!(na.get("hypothesis").unwrap().bool(), Some(true));
    assert!(na.get("apex_diff").is_none(), "no traces, no time claim");
}

#[test]
fn the_apex_difference_and_the_shape_come_only_from_the_traces() {
    let tr = r#""traces":{"rt":[1.0,1.1,1.2,1.3,1.4],"sel":[0,5,10,5,0],"ions":[{"id":"[M+Na]+","kind":"adduct","y":[0,2,4,6,2]}]},"#;
    let rows = related_rows(tr);
    let na = rows.iter().find(|r| kind_id(r).1 == "[M+Na]+").unwrap();
    assert!((na.get("apex_diff").unwrap().f64().unwrap() - 0.1).abs() < 1e-9);
    assert!(na.get("r").unwrap().f64().is_some());
    let other = rows.iter().find(|r| kind_id(r).1 == "H2O").unwrap();
    assert!(other.get("apex_diff").is_none());
}

#[test]
fn unit_resolution_shows_no_errors_and_bad_peaks_are_refused() {
    let req =
        format!(r#"{{"x":301,"pol":"+","peaks":{{"mz":[301.2,323.0],"i":[10,5]}},{TABLES}}}"#);
    let v = parse(match_number(&req).unwrap().as_bytes()).unwrap();
    let rows = v
        .get("related")
        .unwrap()
        .get("rows")
        .unwrap()
        .arr()
        .to_vec();
    assert!(rows
        .iter()
        .any(|r| kind_id(r).1 == "[M+Na]+" && r.get("error_mda") == Some(&Value::Null)));
    assert!(match_number(&format!(
        r#"{{"x":301,"peaks":{{"mz":[1,2],"i":[1]}},{TABLES}}}"#
    ))
    .is_err());
}

#[test]
fn without_tables_the_built_in_ones_answer() {
    let v = parse(
        match_number(r#"{"x":-43.9898,"hr":true,"tol_mda":3,"z":1}"#)
            .unwrap()
            .as_bytes(),
    )
    .unwrap();
    let h = &v.get("hits").unwrap().arr()[0];
    assert_eq!(h.get("id").unwrap().str(), Some("CO2"));
    let two = parse(
        match_number(r#"{"x":9.0053,"hr":true,"tol_mda":3,"z":2}"#)
            .unwrap()
            .as_bytes(),
    )
    .unwrap();
    assert_eq!(
        two.get("hits").unwrap().arr()[0].get("id").unwrap().str(),
        Some("H2O")
    );
    // an adduct shift of the built-in catalogue at z = 1 in the old reading
    let na = match_number(r#"{"x":22.9892,"hr":true,"tol_mda":3,"pol":"+"}"#).unwrap();
    assert!(na.contains("[M+Na]+"), "{na}");
}
