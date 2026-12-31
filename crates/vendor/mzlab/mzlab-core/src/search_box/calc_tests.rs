//! The calculations of the search box (`calc`): invented cases, the first calc row of each answer and what it copies.
use super::*;

const CSV: &str = "id;name;synonyms;molecular_formula;charge;monoisotopic_mass;smiles;inchikey;adducts;collections;classes;cas;pubchem_cid;notes;origin;catalog\n\
ik:RYYVLZVUVIJVGH-UHFFFAOYSA-N;caffeine;1,3,7-trimethylxanthine;C8H10N4O2;;194.080376;CN1C=NC2=C1C(=O)N(C(=O)N2C)C;RYYVLZVUVIJVGH-UHFFFAOYSA-N;[M+H]+|[M+Na]+|[M+NH4]+;;group:pharmaceutical;;2519;;catalog;hrms\n";

fn ask(text: &str, extra: &str) -> Value {
    let body = format!(r#"{{"text":{}{extra}}}"#, quote(text));
    parse(route(&body).unwrap().as_bytes()).unwrap()
}
fn all_rows(v: &Value) -> Vec<&Value> {
    v.get("groups")
        .unwrap()
        .arr()
        .iter()
        .flat_map(|g| g.get("rows").unwrap().arr())
        .collect()
}
/// What the first row of the answer copies.
fn copied(text: &str) -> String {
    let v = ask(text, r#","contam":[],"scans":true"#);
    let r = all_rows(&v);
    let r = r.first().unwrap_or_else(|| panic!("no row for {text:?}"));
    r.get("action")
        .unwrap()
        .get("args")
        .unwrap()
        .get("text")
        .and_then(Value::str)
        .unwrap_or("")
        .to_string()
}
fn kind(text: &str) -> String {
    s(&ask(text, r#","contam":[]"#), "kind").to_string()
}

#[test]
fn two_masses_a_window_and_the_resolving_power() {
    for (t, want) in [
        ("400.1 400.1023", "+0.0023 Da · +5.7 ppm"),
        ("ppm 400.1 400.1023", "+0.0023 Da · +5.7 ppm"),
        ("PPM 400.1023 400.1", "−0.0023 Da · −5.7 ppm"),
        ("200.1000 200.1010", "+0.0010 Da · +5.0 ppm"),
        ("301,1404 301,1405", "+0.0001 Da · +0.3 ppm"),
        ("500 500.5", "+0.5000 Da · +1000.0 ppm"),
        ("305.1234 - 261.1336", "43.9898"),
        ("305.1234-261.1336", "43.9898"),
        ("305.1234 261.1336", "43.9898"),
        ("305.1234 – 261.1336", "43.9898"),
        ("200 18", "182.0"),
        ("5 ppm 400", "±0.0020 Da (399.9980-400.0020)"),
        ("400 5 ppm", "±0.0020 Da (399.9980-400.0020)"),
        ("10ppm 250", "±0.0025 Da (249.9975-250.0025)"),
        ("0.002 Da 400", "±5.0 ppm"),
        ("400 0.002 Da", "±5.0 ppm"),
        ("3 mDa 300", "±10.0 ppm"),
        ("R 400 0.01", "40,000"),
        ("r 200 0.002", "100,000"),
        ("R 70000 400", "0.0057"),
        ("R 140000 200", "0.0014"),
    ] {
        assert_eq!(copied(t), want, "{t}");
        assert_eq!(kind(t), "calc", "{t}");
    }
}

#[test]
fn a_range_and_the_other_readings_stay_as_they_were() {
    assert_eq!(kind("250.8-251.5"), "word");
    assert_eq!(kind("18"), "number");
    assert_eq!(kind("-18"), "number");
    assert_eq!(kind("1.5 min"), "jump");
    assert_eq!(kind("C6H12O6"), "formula");
    assert_eq!(kind("m/z 305.2"), "jump");
    assert_eq!(kind("5 ppm"), "word");
    assert_eq!(kind("R 400"), "formula");
    assert_eq!(kind("dilute"), "word");
}

#[test]
fn a_loss_comes_with_what_it_is_compatible_with() {
    let v = ask("305.1234 - 261.1336", r#","contam":[]"#);
    let k: Vec<&str> = all_rows(&v).iter().map(|r| s(r, "kind")).collect();
    assert_eq!(k, ["calc", "loss"]);
    // without the contaminant list the engine asks for it, as a number does
    let v = ask("305.1234 261.1336", "");
    assert_eq!(v.get("needs").unwrap().arr()[0].str(), Some("contam"));
}

#[test]
fn concentrations_between_units_with_the_molar_mass_shown() {
    let cat = format!(r#","contam":[],"catalogue":{}"#, quote(CSV));
    let first = |t: &str, extra: &str| {
        let v = ask(t, extra);
        let r = all_rows(&v)[0].clone();
        (
            r.get("action")
                .unwrap()
                .get("args")
                .unwrap()
                .get("text")
                .and_then(Value::str)
                .unwrap()
                .to_string(),
            s(&r, "detail_key").to_string(),
            r.get("values")
                .unwrap()
                .get("mw")
                .and_then(Value::str)
                .unwrap_or("")
                .to_string(),
        )
    };
    for (t, want) in [
        ("10 ng/mL caffeine in nM", "51.5 nM"),
        ("10 ng/mL Caffeine to nM", "51.5 nM"),
        ("10 ng/mL 1,3,7-trimethylxanthine to nM", "51.5 nM"),
        ("10 ppb C8H10N4O2 to µM", "0.0515 µM"),
        ("10 ppb C8H10N4O2 to uM", "0.0515 uM"),
        ("51.5 nM caffeine to ng/mL", "10 ng/mL"),
        ("1 mM C6H12O6 in mg/mL", "0.18 mg/mL"),
        ("1 ug/mL C6H12O6 in uM", "5.55 uM"),
        ("2 pmol/µL C2H6O in ng/µL", "0.0921 ng/µL"),
    ] {
        let (c, rule, mw) = first(t, &cat);
        assert_eq!(c, want, "{t}");
        assert!(
            rule.starts_with("pal.calc.conv.m") && !mw.is_empty(),
            "{t}: {rule}"
        );
    }
    // the same dimension needs no compound
    for (t, want) in [
        ("1 ppb in ug/L", "1 ug/L"),
        ("1 µg/L to ng/mL", "1 ng/mL"),
        ("5 mg/kg to ug/mL", "5 ug/mL"),
        ("1 mM to µM", "1000 µM"),
        ("250 nM in pM", "250000 pM"),
        ("3 pmol/µL to nM", "3000 nM"),
        ("1 g/L to mg/mL", "1 mg/mL"),
        ("10 ng/mL in ppb", "10 ppb"),
        ("min to s", "60 s"),
        ("2.5 min to s", "150 s"),
        ("90 s in min", "1.5 min"),
        ("Da to mDa", "1000 mDa"),
        ("0.5 Da to mDa", "500 mDa"),
        ("12 mDa in Da", "0.012 Da"),
    ] {
        let (c, rule, mw) = first(t, r#","contam":[]"#);
        assert_eq!(c, want, "{t}");
        assert!(
            rule.starts_with("pal.calc.conv.r") && mw.is_empty(),
            "{t}: {rule}"
        );
    }
}

#[test]
fn an_unknown_name_asks_for_the_catalogue_then_says_it_was_not_found() {
    let v = ask("10 ng/mL caffeine in nM", r#","contam":[]"#);
    assert_eq!(v.get("needs").unwrap().arr()[0].str(), Some("catalogue"));
    let cat = format!(r#","contam":[],"catalogue":{}"#, quote(CSV));
    let v = ask("10 ng/mL unobtainium in nM", &cat);
    assert_eq!(s(all_rows(&v)[0], "label_key"), "pal.calc.noname");
    // no compound at all: nothing to say, the text is left to the other readers
    assert_eq!(kind("10 ng/mL in nM"), "word");
}

#[test]
fn an_ambiguous_unit_answers_with_both_readings() {
    let v = ask("2 ppt in g/L", r#","contam":[]"#);
    let r = all_rows(&v);
    assert_eq!(r.len(), 2);
    let c: Vec<&str> = r.iter().map(|x| s(x, "detail_key")).collect();
    assert_eq!(c, ["pal.calc.conv.rt", "pal.calc.conv.rk"]);
    let t: Vec<String> = r
        .iter()
        .map(|x| {
            x.get("action")
                .unwrap()
                .get("args")
                .unwrap()
                .get("text")
                .and_then(Value::str)
                .unwrap()
                .to_string()
        })
        .collect();
    assert_eq!(t, ["2e-9 g/L", "2 g/L"]);
}

#[test]
fn dilutions_and_the_speed_of_a_flow() {
    for (t, want) in [
        ("dilute 1 mg/mL to 10 ng/mL in 1 mL", "10 nL + 1 mL"),
        ("dilute 1 mg/mL to 1 ug/mL in 10 mL", "10 µL + 9.99 mL"),
        ("dilute 100 uM to 1 uM in 5 mL", "50 µL + 4.95 mL"),
        ("dilute 1 mg/mL to 10 ug/mL in 100 uL", "1 µL + 99 µL"),
        ("5 µL/min 2.1 mm", "1.44 mm/min"),
        ("0.3 mL/min 2.1 mm", "86.6 mm/min"),
        ("200 nL/min 0.075 mm", "45.3 mm/min"),
    ] {
        assert_eq!(copied(t), want, "{t}");
    }
    let v = ask(
        "dilute 1 mg/mL to 10 ng/mL in 1 mL in 3 steps",
        r#","contam":[]"#,
    );
    let r = all_rows(&v);
    assert_eq!(
        (s(r[0], "label_key"), s(r[1], "label_key")),
        ("pal.calc.dil", "pal.calc.serial")
    );
    assert_eq!(
        r[1].get("action")
            .unwrap()
            .get("args")
            .unwrap()
            .get("text")
            .and_then(Value::str),
        Some("21.5 µL + 978 µL")
    );
    // a stronger target than the stock, or other dimensions, are no dilution
    assert_eq!(kind("dilute 1 ng/mL to 10 ng/mL in 1 mL"), "word");
    assert_eq!(kind("dilute 1 mg/mL to 10 uM in 1 mL"), "word");
}

#[test]
fn a_mass_defect_window_is_one_row_with_its_command() {
    let v = ask("mdf 0.90-0.99 m/z 200-800", r#","contam":[]"#);
    let r = all_rows(&v);
    assert_eq!(r.len(), 1);
    let val = r[0].get("values").unwrap();
    assert_eq!(val.get("md").and_then(Value::str), Some("0.90-0.99"));
    assert_eq!(val.get("mz").and_then(Value::str), Some("200-800"));
    let w = ask("mdf 0.9-0.99", r#","contam":[]"#);
    assert_eq!(
        all_rows(&w)[0]
            .get("values")
            .unwrap()
            .get("md")
            .and_then(Value::str),
        Some("0.90-0.99")
    );
    // a window the other way round or outside 0..1 is no question
    for q in ["mdf 0.99-0.9", "mdf 1.2-1.5"] {
        assert!(
            all_rows(&ask(q, r#","contam":[]"#))
                .iter()
                .all(|x| s(x, "kind") != "calc"),
            "{q}"
        );
    }
}

#[test]
fn a_series_with_scans_names_its_members_for_the_open_files() {
    let v = ask("CF2 series 412.9664", r#","contam":[],"scans":true"#);
    let m = v.get("mzs").unwrap().arr();
    assert_eq!(m.len(), 11);
    assert!(
        (m[5].f64().unwrap() - 412.9664).abs() < 1e-9,
        "the typed mass is the middle one"
    );
    let w = ask("CF2 series 412.9664", r#","contam":[]"#);
    assert!(w.get("mzs").is_none(), "no scans: nothing to look for");
    let k = ask("kmd CF2 412.9664", r#","contam":[],"scans":true"#);
    assert!(k.get("mzs").is_none());
}

#[test]
fn with_scans_the_mass_defect_window_also_draws_its_trace() {
    let v = ask("mdf 0.90-0.99 m/z 200-800", r#","contam":[],"scans":true"#);
    let r = all_rows(&v);
    assert_eq!(r.len(), 2, "the copy row and the drawing row");
    let act = r[1].get("action").unwrap();
    assert_eq!(act.get("verb").and_then(Value::str), Some("mdf"));
    let a = act.get("args").unwrap();
    let pair = |k: &str| {
        let x = a.get(k).unwrap().arr();
        (x[0].f64().unwrap(), x[1].f64().unwrap())
    };
    assert_eq!((pair("md"), pair("mz")), ((0.9, 0.99), (200.0, 800.0)));
    // no m/z range typed: the route's default
    let w = ask("mdf 0.9-0.99", r#","contam":[],"scans":true"#);
    let a = all_rows(&w)[1]
        .get("action")
        .unwrap()
        .get("args")
        .unwrap()
        .clone();
    assert_eq!(a.get("mz").unwrap().at(1).unwrap().f64(), Some(3000.0));
    // without scans there is nothing to draw
    assert_eq!(all_rows(&ask("mdf 0.90-0.99", r#","contam":[]"#)).len(), 1);
}

#[test]
fn series_of_a_repeating_unit_and_the_kendrick_numbers() {
    let v = ask(
        "CF2 series 412.9664",
        r#","contam":[],"scans":true,"table":[{"id":"7","mz":362.9696,"rt":3.1}]"#,
    );
    let r = all_rows(&v);
    let k: Vec<&str> = r.iter().map(|x| s(x, "kind")).collect();
    assert_eq!(k, ["calc", "calc", "xic", "feature"]);
    let list = r[1]
        .get("values")
        .unwrap()
        .get("list")
        .and_then(Value::str)
        .unwrap();
    assert!(
        list.starts_with("162.9824, 212.9792") && list.ends_with("662.9504"),
        "{list}"
    );
    let x = r[2].get("action").unwrap().get("args").unwrap();
    assert_eq!(x.get("mzs").unwrap().arr().len(), 10);
    assert_eq!(copied("412.9664 +CF2"), "49.9968");
    assert_eq!(copied("CH2 series"), "14.0157");
    assert_eq!(copied("C2H4O series"), "44.0262");
    let v = ask("kmd CF2 412.9664", r#","contam":[]"#);
    let kmd = all_rows(&v)[1].get("values").unwrap().clone();
    assert_eq!(
        (s(&kmd, "km"), s(&kmd, "nkm"), s(&kmd, "kmd")),
        ("412.9928", "413", "0.0072")
    );
    // the plot row opens the Statistics tab on the unit typed and passes the typed point
    let act = all_rows(&v)[2].get("action").unwrap();
    assert_eq!(act.get("verb").and_then(Value::str), Some("open_tab"));
    let args = act.get("args").unwrap();
    assert_eq!(
        (
            args.get("tab").and_then(Value::str),
            args.get("unit").and_then(Value::str)
        ),
        (Some("stat"), Some("CF2"))
    );
    assert!((args.get("mz").and_then(Value::f64).unwrap() - 412.9664).abs() < 1e-6);
    assert!((args.get("km").and_then(Value::f64).unwrap() - 412.9928).abs() < 1e-4);
    assert!((args.get("kmd").and_then(Value::f64).unwrap() - 0.0072).abs() < 1e-4);
    let v2 = ask("kmd CH2 300.2500", r#","contam":[]"#);
    let args2 = all_rows(&v2)[2].get("action").unwrap().get("args").unwrap();
    assert_eq!(args2.get("unit").and_then(Value::str), Some("CH2"));
    assert!((args2.get("mz").and_then(Value::f64).unwrap() - 300.25).abs() < 1e-6);
    // the engine of the Statistics panel gives the same numbers
    let u = crate::kendrick::units()[0].clone();
    let (km, _, d) = crate::kendrick::kendrick(412.9664, &u);
    assert_eq!(
        (fixed(km, 4), fixed(d, 4)),
        ("412.9928".to_string(), "0.0072".to_string())
    );
    // a word that is no formula is no unit
    assert_eq!(kind("cf2x series 412.9664"), "word");
}

#[test]
fn the_molar_mass_is_the_average_mass() {
    let m = convert::molar_mass_of("C8H10N4O2");
    assert!((m - 194.19).abs() < 0.01, "{m}");
    assert!((convert::molar_mass_of("H2O") - 18.015).abs() < 0.01);
}

/// A metal has the average of its isotopes too: tin is not S + N, cobalt is not C + O (the full isotope table, as in the CLI and the site module).
#[cfg(feature = "isotopi-tutti")]
#[test]
fn the_molar_mass_of_a_metal_is_the_average_mass() {
    for (f, want) in [("C12H28Sn", 291.06), ("C63H88CoN14O14P", 1355.38)] {
        let m = convert::molar_mass_of(f);
        assert!((m - want).abs() < 0.03, "{f}: {m}");
    }
}

/// A conversion typed with a metal compound uses its molar mass: 1 mM of `C12H28Sn` is 291 mg/L.
#[cfg(feature = "isotopi-tutti")]
#[test]
fn a_metal_compound_is_converted() {
    let v = ask("1 mM C12H28Sn in mg/L", r#","contam":[]"#);
    let row = &all_rows(&v)[0];
    let val = |k: &str| {
        let x = row.get("values").and_then(|x| x.get(k));
        x.and_then(Value::str).unwrap_or("").to_string()
    };
    assert_eq!(val("what"), "C12H28Sn");
    assert_eq!(val("r"), "291");
}

/// No name of the catalogue, typed with a capital, is taken for a formula of metals.
#[test]
fn a_compound_name_is_not_read_as_a_metal_formula() {
    let csv = include_str!("../../../../mzlab/web/molecules/catalogue.csv");
    let mut wrong = Vec::new();
    convert::catalogue_rows(csv, &mut |[name, synonyms, ..]| {
        for n in std::iter::once(name).chain(synonyms.split('|')) {
            let mut c = n.chars();
            let typed: String = (c.next().into_iter().flat_map(char::to_uppercase))
                .chain(c)
                .collect();
            if convert::typed_formula(&typed).is_some()
                && crate::elements::parse_formula(&typed).is_err()
            {
                wrong.push(typed);
            }
        }
        false
    });
    assert!(wrong.is_empty(), "{wrong:?}");
}

#[test]
fn xic_with_a_window_is_one_row_with_its_half_width() {
    let scans = r#","contam":[],"scans":true"#;
    for (q, w) in [
        ("xic 305.1234 5 ppm", 0.001526),
        ("xic 305.1234 5ppm", 0.001526),
        ("xic 305.1234 0.01 Da", 0.01),
        ("xic 305.1234 10 mDa", 0.01),
    ] {
        let v = ask(q, scans);
        let r = all_rows(&v);
        assert_eq!(r.len(), 1, "{q}");
        assert_eq!(s(r[0], "kind"), "xic", "{q}");
        assert_eq!(s(r[0], "label_key"), "pal.go.xictol", "{q}");
        let a = r[0].get("action").unwrap();
        assert_eq!(a.get("verb").and_then(Value::str), Some("xic"));
        let args = a.get("args").unwrap();
        assert_eq!(args.get("mz").and_then(Value::f64), Some(305.1234), "{q}");
        assert_eq!(args.get("w").and_then(Value::f64), Some(w), "{q}");
    }
    // without scan files there is nothing to extract from, and a missing or zero window is no command
    assert!(all_rows(&ask("xic 305.1234 5 ppm", r#","contam":[]"#)).is_empty());
    assert!(all_rows(&ask("xic 305.1234 0 ppm", scans)).is_empty());
    assert!(all_rows(&ask("xic 100 0.0001 mDa", scans)).is_empty());
    let huge = format!("xic 100 {} Da", "9".repeat(400));
    assert!(all_rows(&ask(&huge, scans)).is_empty());
    let huge_mz = format!("xic {} 0.01 Da", "9".repeat(400));
    assert!(all_rows(&ask(&huge_mz, scans)).is_empty());
    // the per-file rows of a plain m/z would lose the window, so the answer names no m/z for them
    assert!(ask("xic 305.1234 5 ppm", scans)
        .get("mz")
        .is_none_or(|m| matches!(m, Value::Null)));
}
