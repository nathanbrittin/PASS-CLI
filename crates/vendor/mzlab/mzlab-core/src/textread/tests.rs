//! Tests of `read/1`: a table of typed texts (invented values) and the kinds they read as, in rank order.

use super::{read, Ctx};
use crate::json::{parse, Value};

fn ctx() -> Ctx {
    Ctx {
        hr: true,
        pol: 0,
        want: Vec::new(),
        ans: 0.0,
    }
}

fn answer(t: &str, c: &Ctx) -> Value {
    parse(read(t, c).0.as_bytes()).unwrap()
}

fn kinds(t: &str) -> String {
    let a = answer(t, &ctx());
    a.get("readings")
        .unwrap()
        .arr()
        .iter()
        .map(|r| r.get("kind").unwrap().str().unwrap().to_string())
        .collect::<Vec<_>>()
        .join(",")
}

fn first(t: &str) -> Value {
    answer(t, &ctx())
        .get("readings")
        .unwrap()
        .at(0)
        .cloned()
        .unwrap_or(Value::Null)
}

fn num(v: &Value, k: &str) -> f64 {
    v.get(k).and_then(Value::f64).unwrap_or(f64::NAN)
}

fn err_key(t: &str) -> String {
    answer(t, &ctx())
        .get("error")
        .and_then(|e| e.get("key"))
        .and_then(Value::str)
        .unwrap_or("")
        .to_string()
}

#[test]
fn the_kinds_of_forty_typed_texts_in_rank_order() {
    let table: &[(&str, &str)] = &[
        ("305.12", "number,mz,rt"),
        ("305,12", "number,mz,rt"),
        ("0.5", "number,rt"),
        ("-18", "number"),
        ("+16", "number"),
        ("m/z 305.12", "mz"),
        ("mz: 305,12", "mz"),
        ("M/Z=305.12", "mz"),
        ("305.12 5 ppm", "mz"),
        ("305.12 ±0.01", "mz"),
        ("305.12 +- 0.01 Da", "mz"),
        ("305.12±5ppm", "mz"),
        ("305.12 10 mDa", "mz"),
        ("rt 4.2", "rt"),
        ("RT: 4,2", "rt"),
        ("t 4.2", "rt"),
        ("4.2 min", "rt"),
        ("rt 4.2 min", "rt"),
        ("250.8-251.5", "range,expr"),
        ("250.8 - 251.5", "range,expr"),
        ("250.8−251.5", "range,expr"),
        ("rt 4-5", "range"),
        ("4-5 min", "range"),
        ("m/z 250.8-251.5", "range"),
        ("288.2+16", "mz,expr"),
        ("288.2-16", "mz,expr"),
        ("2*3", "expr"),
        ("(2+3)x4", "expr"),
        ("10/4", "expr"),
        ("Ans*2", "expr"),
        ("C6H12O6", "formula"),
        ("C6H12O6+Na", "formula"),
        ("C9H8O4 [M-H]-", "formula"),
        ("C9H8O4 [2M+H]+", "formula"),
        ("C8H11N4O2+", "formula"),
        ("C9H8O4-18", "formula"),
        ("C9H8O4+Na+16", "formula"),
        ("co", "formula,formula"),
        ("CO", "formula,smiles"),
        ("CCO", "formula,smiles"),
        ("CC(=O)Oc1ccccc1C(=O)O", "smiles"),
        ("C1=CC=CC=C1", "smiles"),
        ("InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3", "inchi"),
        ("Zn(HCOO)2", "formula"),
        ("", ""),
        ("hello", ""),
        ("C6H12O6+Xq", ""),
    ];
    let wrong: Vec<String> = table
        .iter()
        .filter(|(t, want)| kinds(t) != *want)
        .map(|(t, want)| format!("{t:?}: {} (want {want})", kinds(t)))
        .collect();
    assert!(wrong.is_empty(), "{wrong:#?}");
}

#[test]
fn values_of_the_numeric_readings() {
    let a = first("305.12 5 ppm");
    assert_eq!(num(&a, "mz"), 305.12);
    assert_eq!(num(a.get("tol").unwrap(), "value"), 5.0);
    assert_eq!(
        a.get("tol").unwrap().get("unit").unwrap().str(),
        Some("ppm")
    );
    assert_eq!(
        first("305.12 ±0.01")
            .get("tol")
            .unwrap()
            .get("unit")
            .unwrap()
            .str(),
        Some("da")
    );
    let r = first("250.8-251.5");
    assert_eq!((num(&r, "lo"), num(&r, "hi")), (250.8, 251.5));
    assert_eq!(first("rt 4-5").get("axis").unwrap().str(), Some("rt"));
    let s = first("288.2-16");
    assert_eq!((num(&s, "mz"), num(&s, "offset_da")), (272.2, -16.0));
    assert_eq!(num(&first("4,2 min"), "rt"), 4.2);
}

#[test]
fn an_expression_uses_ans_and_the_calculator_grammar() {
    let c = Ctx { ans: 5.0, ..ctx() };
    let a = answer("Ans*2+1", &c);
    let r = a.get("readings").unwrap().at(0).unwrap();
    assert_eq!(num(r, "value"), 11.0);
    assert_eq!(r.get("ans").and_then(Value::bool), Some(true));
    assert_eq!(num(&first("(2+3)x4"), "value"), 20.0);
    assert_eq!(num(&first("1,5×2"), "value"), 3.0);
}

#[test]
fn a_formula_carries_its_ion_and_the_ambiguity_stays_visible() {
    let f = first("C6H12O6+Na");
    assert_eq!(f.get("adduct").unwrap().str(), Some("[M+Na]+"));
    assert!((num(&f, "mz") - 203.0526).abs() < 1e-3, "{f:?}");
    let f = first("C9H8O4 [M-H]-");
    assert_eq!(num(&f, "polarity"), -1.0);
    assert!((num(&f, "mz") - 179.0350).abs() < 1e-3);
    // 2M: twice the neutral mass
    assert!((num(&first("C9H8O4 [2M+H]+"), "mz") - 361.0918).abs() < 1e-3);
    // a shift moves the m/z of the ion
    assert!((num(&first("C9H8O4+Na+16"), "mz") - 219.0315).abs() < 1e-3);
    let a = answer("co", &ctx());
    let names: Vec<&str> = a
        .get("readings")
        .unwrap()
        .arr()
        .iter()
        .map(|r| r.get("formula").unwrap().str().unwrap())
        .collect();
    assert_eq!(names, ["CO", "Co"]);
    assert_eq!(
        first("co").get("case_guessed").and_then(Value::bool),
        Some(true)
    );
    assert_eq!(
        first("CO").get("case_guessed").and_then(Value::bool),
        Some(false)
    );
}

#[test]
fn polarity_gives_the_default_adduct_without_hiding_the_neutral_formula() {
    let c = Ctx { pol: -1, ..ctx() };
    let a = answer("C9H8O4", &c);
    let r = a.get("readings").unwrap().at(0).unwrap();
    assert_eq!(r.get("default_adduct").unwrap().str(), Some("[M-H]-"));
    assert!(r.get("mz").unwrap().is_null());
    assert!((num(r, "default_mz") - 179.0350).abs() < 1e-3);
}

/// What the paste guard of Draw asks: does the line hold a structure? (cases of the JS rule it replaces; `Co` and `CO2` are not SMILES)
#[test]
fn a_line_with_a_structure_is_told_from_a_name() {
    let c = Ctx {
        want: vec!["smiles".into(), "inchi".into()],
        ..ctx()
    };
    let got = |t: &str| answer(t, &c).get("readings").unwrap().at(0).cloned();
    for t in [
        "aspirin",
        "acetic acid",
        "<foo>",
        "Co nitrate",
        "Sc oxide",
        "Cs chloride",
        "In vitro",
        "SO2 gas",
        "CO2 emissions",
        "Co",
        "CO2",
        "C1CC",
        ">>",
        "CCO\nCCN",
    ] {
        assert!(got(t).is_none(), "{t}");
    }
    for (t, smiles, key, val) in [
        ("CCO", "CCO", "", ""),
        ("[Cs+].[Cl-]", "[Cs+].[Cl-]", "", ""),
        ("CCO ethanol", "CCO", "title", "ethanol"),
        ("c1ccccc1 benzene", "c1ccccc1", "title", "benzene"),
        ("C1CC1  cyclopropane", "C1CC1", "title", "cyclopropane"),
        ("CO poisoning", "CO", "title", "poisoning"),
        (
            "C[C@H](N)C(=O)O |a:1|",
            "C[C@H](N)C(=O)O",
            "cxsmiles",
            "|a:1|",
        ),
    ] {
        let r = got(t).unwrap_or_else(|| panic!("{t}"));
        assert_eq!(r.get("smiles").and_then(Value::str), Some(smiles), "{t}");
        if !key.is_empty() {
            assert_eq!(r.get(key).and_then(Value::str), Some(val), "{t}");
        }
        assert!(r.get("reaction").is_none(), "{t}");
    }
    let r = got("CC=O.OCC>>CC(=O)OCC").unwrap();
    assert_eq!(r.get("reaction").and_then(Value::bool), Some(true));
    assert_eq!(num(&r, "atoms"), 12.0);
    let r = got("InChI=1S/CH4/h1H4 methane").unwrap();
    assert_eq!(r.get("formula").and_then(Value::str), Some("CH4"));
    assert_eq!(r.get("title").and_then(Value::str), Some("methane"));
}

/// The rule the periodic table («Build a formula») had in JS: a metal forms the ion itself, organic elements take a proton.
#[test]
fn a_metal_forms_the_ion_itself_in_positive_mode() {
    let default_of = |t: &str, pol: i32| {
        let a = answer(t, &Ctx { pol, ..ctx() });
        let r = a.get("readings").unwrap().at(0).unwrap();
        r.get("default_adduct")
            .and_then(Value::str)
            .map(str::to_string)
    };
    for t in ["ZnO", "(ZnO)5", "(ZnO", "C6H5Na", "KCl", "Zn(HCOO)2"] {
        assert_eq!(default_of(t, 1).as_deref(), Some("[M]+"), "{t}");
    }
    for t in ["C6H12O6", "C2H5Cl", "C3H9Si", "C5H11NO2Se"] {
        assert_eq!(default_of(t, 1).as_deref(), Some("[M+H]+"), "{t}");
    }
    assert_eq!(default_of("ZnO", -1).as_deref(), Some("[M-H]-"));
    assert_eq!(default_of("ZnO", 0), None);
    assert_eq!(default_of("C6H12O6+Na", 1), None);
}

/// A number still being typed keeps its reading, so a field that ranks by m/z does not flicker to a text search at the decimal mark.
#[test]
fn an_unfinished_decimal_is_the_number_typed_so_far() {
    for (t, v) in [("305.", 305.0), ("305,", 305.0), (".5", 0.5), (",25", 0.25)] {
        let r = first(t);
        assert_eq!(r.get("kind").and_then(Value::str), Some("number"), "{t}");
        assert_eq!(num(&r, "value"), v, "{t}");
    }
    for t in [".", ",", "305.x"] {
        let a = answer(t, &ctx());
        let kinds = a.get("readings").unwrap().arr().iter();
        assert!(
            !kinds
                .filter_map(|r| r.get("kind").and_then(Value::str))
                .any(|k| k == "number" || k == "mz"),
            "{t}"
        );
    }
}

#[test]
fn want_keeps_the_kinds_a_field_accepts_and_names_the_others() {
    let c = Ctx {
        want: vec!["mz".into()],
        ..ctx()
    };
    let a = answer("305.12", &c);
    assert_eq!(a.get("readings").unwrap().arr().len(), 1);
    let dropped: Vec<&str> = a
        .get("not_wanted")
        .unwrap()
        .arr()
        .iter()
        .filter_map(Value::str)
        .collect();
    assert_eq!(dropped, ["number", "rt"]);
    let a = answer("C6H12O6", &c);
    assert_eq!(
        a.get("error").unwrap().get("key").unwrap().str(),
        Some("err.read.notWanted")
    );
}

#[test]
fn a_failure_names_its_key_and_the_span() {
    assert_eq!(err_key(""), "err.read.empty");
    assert_eq!(err_key("hello"), "err.read.unreadable");
    assert_eq!(err_key("2+"), "err.read.exprUnfinished");
    assert_eq!(err_key("(2+3"), "err.read.exprUnfinished");
    assert_eq!(err_key("2)"), "err.read.exprClose");
    assert_eq!(err_key("5/0"), "err.read.divZero");
    assert_eq!(err_key("C6H12O6+Xq"), "err.formula.unreadable");
    assert_eq!(err_key("C6H12Zz6"), "err.formula.element");
    assert_eq!(err_key("m/z 0.2"), "err.read.mzLow");
    assert_eq!(err_key("rt 4 5 ppm"), "err.read.rtForm");
    assert_eq!(err_key("InChI=2/x"), "err.read.inchi");
    let e = answer("5/0", &ctx());
    let p = e.get("error").unwrap().get("params").unwrap();
    assert_eq!((num(p, "from"), num(p, "to")), (2.0, 3.0));
    let e = answer("C6H12Zz6", &ctx());
    let p = e.get("error").unwrap().get("params").unwrap();
    assert_eq!(num(p, "from"), 5.0);
}

#[test]
fn a_very_long_text_is_answered_and_does_not_fill_the_stack() {
    answer(&"co".repeat(100_000), &ctx());
    for t in ["x", "(", "-", "2-(", "+"] {
        let e = answer(&t.repeat(100_000), &ctx());
        assert!(e.get("error").is_some(), "{t}");
    }
    let deep = format!("2*{}3{}", "(".repeat(150), ")".repeat(150));
    assert_eq!(num(&first(&deep), "value"), 6.0);
    // the splits of a lower-case formula are as before
    assert!(kinds("ch3oh").contains("formula"));
}

#[test]
fn the_route_reads_its_request_and_refuses_one_without_text() {
    let out = super::route(r#"{"text":"m/z 305.12","hr":true,"want":["mz"]}"#).unwrap();
    assert!(
        out.starts_with(r#"{"schema":"read/1","text":"m/z 305.12","#),
        "{out}"
    );
    assert!(super::route(r#"{"hr":true}"#).is_err());
}

#[test]
fn the_count_tells_a_reading_from_none() {
    assert_eq!(super::route_counted(r#"{"text":"305.12"}"#).unwrap().1, 3);
    assert_eq!(super::route_counted(r#"{"text":"5/0"}"#).unwrap().1, 0);
}

#[test]
fn hydrates_isotopes_charges_in_brackets_and_free_adducts_are_formula_readings() {
    let mz = |t: &str| num(&first(t), "mz");
    let f = |t: &str| {
        first(t)
            .get("formula")
            .and_then(Value::str)
            .unwrap_or("")
            .to_string()
    };
    assert_eq!(f("CuSO4·5H2O"), "H10CuO9S");
    assert_eq!(f("CuSO4*5H2O"), "H10CuO9S");
    assert_eq!(f("[13C]6H12O6"), "H12[13C]6O6");
    // 6 x 13C + 12 H + 6 O, minus the electron of the charge
    assert!(
        (mz("[C8H11N4O2]+") - 195.0877).abs() < 1e-3,
        "{}",
        mz("[C8H11N4O2]+")
    );
    assert!((mz("C9H8O4 [2M+Na]+") - 383.0737).abs() < 1e-3);
    assert!(
        (mz("C9H8O4[M+2H]2+") - 91.0284).abs() < 1e-3,
        "{}",
        mz("C9H8O4[M+2H]2+")
    );
    assert!((mz("C9H8O4 [M6C13+H]+") - 187.0696).abs() < 1e-3);
    let r = first("C9H8O4 [M+3H]3+");
    assert_eq!(r.get("adduct").and_then(Value::str), Some("[M+3H]3+"));
    assert_eq!(r.get("polarity").and_then(Value::f64), Some(1.0));
    assert_eq!(
        first("[C7H5O2]-").get("polarity").and_then(Value::f64),
        Some(-1.0)
    );
    // the old readings keep their kinds and values
    assert!((mz("C8H11N4O2+") - 195.0877).abs() < 1e-3);
    assert_eq!(kinds("C9H8O4 [M+H]+"), "formula");
}

/// The cases of the old `tests/test_calcola.py`: what the header calculator asks of the reader (`want` = expression, number, formula).
fn calc(t: &str, ans: f64) -> (Vec<String>, Option<f64>, String) {
    let c = Ctx {
        want: ["expr", "number", "formula"].map(String::from).to_vec(),
        ans,
        ..ctx()
    };
    let a = answer(t, &c);
    let rs = a.get("readings").unwrap().arr();
    let kinds = rs
        .iter()
        .map(|r| r.get("kind").unwrap().str().unwrap().to_string())
        .collect();
    let v = rs.first().and_then(|r| r.get("value")).and_then(Value::f64);
    let key = a
        .get("error")
        .and_then(|e| e.get("key"))
        .and_then(Value::str)
        .unwrap_or("")
        .to_string();
    (kinds, v, key)
}

#[test]
fn the_calculator_values_signs_and_ans() {
    let cases = [
        ("364.4-194.2", 170.2),
        ("364,4 − 194,2", 170.2),
        ("(229.1-171.2)*2", 115.8),
        ("305+18", 323.0),
        ("5x3", 15.0),
        ("8 ÷ 2", 4.0),
        ("2+3*4", 14.0),
        ("-3+5", 2.0),
        ("10/4", 2.5),
        ("1,5+1,5", 3.0),
        ("1,5", 1.5),
        ("2", 2.0),
    ];
    for (t, want) in cases {
        let (k, v, _) = calc(t, 0.0);
        assert!(k[0] == "expr" || k[0] == "number", "{t}: {k:?}");
        assert!((v.unwrap() - want).abs() < 1e-9, "{t}: {v:?}");
    }
    assert_eq!(calc("Ans*2", 170.2).1, Some(340.4));
    assert_eq!(calc("Ans+1", 1.0).1, Some(2.0));
    assert_eq!(calc("Ans", 7.0).1, Some(7.0));
}

#[test]
fn the_calculator_keeps_an_unfinished_expression_apart_from_a_formula() {
    let unfinished = ["(", "+", "364.4-", "(1+2", "5*", "-"];
    for t in unfinished {
        let (k, _, key) = calc(t, 0.0);
        assert!(
            k.is_empty() && key == "err.read.exprUnfinished",
            "{t}: {k:?} {key}"
        );
    }
    assert_eq!(calc("1+2)", 0.0).2, "err.read.exprClose");
    for t in [")", "×", "x", ","] {
        assert_eq!(calc(t, 0.0).2, "err.read.exprSign", "{t}");
    }
    assert_eq!(calc("1/0", 0.0).2, "err.read.divZero");
    for t in ["C9H10Cl2N2O", "c9h10n2o", "CO", "Xe", "H2O", "C9H8O4+Na"] {
        let (k, _, _) = calc(t, 0.0);
        assert_eq!(k.first().map(String::as_str), Some("formula"), "{t}: {k:?}");
    }
}
