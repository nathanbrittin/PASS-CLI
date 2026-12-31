use super::*;

fn run(csv: &str) -> Value {
    let body = write(&Obj::new().put("csv", text(csv)).done());
    parse(route(&body).unwrap().as_bytes()).unwrap()
}

fn n(v: &Value, k: &str) -> usize {
    v.get(k).unwrap().arr().len()
}

#[test]
fn rows_with_mz_or_formula_become_ions() {
    let v = run("mz;name;formula;polarity\n100.5;A;;+\n;B;C6H12O6;\n;C;C6H12O6;-\n");
    assert_eq!((n(&v, "items"), n(&v, "errors")), (3, 0));
    assert_eq!(v.get("compounds").and_then(Value::f64), Some(3.0)); // distinct names: A, B, C
    let it = v.get("items").unwrap().arr();
    assert_eq!(it[0].get("pol").and_then(Value::f64), Some(1.0));
    assert_eq!(it[1].get("adduct").and_then(Value::str), Some("[M+H]+"));
    assert_eq!(it[2].get("adduct").and_then(Value::str), Some("[M-H]-"));
    assert_eq!(it[1].get("mz").and_then(Value::f64), Some(181.07066));
}

/// The mass of a metal compound counts its metal: tin was read as S + N and cobalt as C + O, with no error.
#[test]
fn a_metal_in_a_formula_is_that_metal() {
    let v = run("name,formula\ntributyltin hydride,C12H28Sn\ncyanocobalamin,C63H88CoN14O14P\nferrocene,C10H10Fe\n");
    assert_eq!((n(&v, "items"), n(&v, "errors")), (3, 0));
    let it = v.get("items").unwrap().arr();
    for (row, want) in it.iter().zip([293.1286, 1355.5747, 187.0205]) {
        let mz = row.get("mz").and_then(Value::f64).unwrap();
        assert!((mz - want).abs() < 1e-3, "{mz} {want}");
    }
}

#[test]
fn wrong_rows_carry_their_file_line() {
    let v = run("# note\nmz,name,formula,polarity,adduct\n100,A,,,\nx,B,,,\n,C,,,\n,D,Zz9,,\n5,E,,up,\n5,F,,,[M+X]+\n");
    let e = v.get("errors").unwrap().arr();
    let got: Vec<(f64, &str)> = e
        .iter()
        .map(|r| {
            (
                r.get("line").and_then(Value::f64).unwrap(),
                r.get("key").and_then(Value::str).unwrap(),
            )
        })
        .collect();
    assert_eq!(
        got,
        vec![
            (4.0, "err.reflist.mz"),
            (5.0, "err.reflist.noMass"),
            (6.0, "err.reflist.formula"),
            (7.0, "err.reflist.polarity"),
            (8.0, "err.reflist.adduct")
        ]
    );
    assert_eq!(n(&v, "items"), 1);
}

#[test]
fn header_and_request_problems() {
    assert_eq!(n(&run("a;b\n1;2\n"), "errors"), 1);
    assert_eq!(n(&run(""), "errors"), 1);
    assert!(route("{}").is_err());
}

#[test]
fn norman_style_headers_and_decimal_comma_are_read() {
    let v = run("Compound_Name;Molecular_Formula;Monoisotopic_Mass;SMILES;Ionization_Mode\nCaffeine;C8H10N4O2;194,0804;CN1C=NC2=C1C(=O)N(C(=O)N2C)C;positive\n");
    assert_eq!((n(&v, "items"), n(&v, "errors")), (1, 0));
    let it = &v.get("items").unwrap().arr()[0];
    assert_eq!(it.get("name").and_then(Value::str), Some("Caffeine"));
    assert_eq!(it.get("mz").and_then(Value::f64), Some(194.0804));
    assert_eq!(it.get("pol").and_then(Value::f64), Some(1.0));
}

#[test]
fn a_header_with_monoisotopicmass_and_a_quoted_decimal_comma_gives_the_number() {
    let v = run("name,monoisotopicmass\nA,\"150,5\"\n");
    let it = &v.get("items").unwrap().arr()[0];
    assert_eq!(it.get("mz").and_then(Value::f64), Some(150.5));
}

fn look(extra: &str, mz: &[f64], pol: &[i64], group: &[i64]) -> Vec<(usize, f64)> {
    let j = |a: &[String]| a.join(",");
    let body = format!(
        "{{{extra},\"items\":{{\"mz\":[{}],\"pol\":[{}],\"group\":[{}]}}}}",
        j(&mz.iter().map(|v| v.to_string()).collect::<Vec<_>>()),
        j(&pol.iter().map(|v| v.to_string()).collect::<Vec<_>>()),
        j(&group.iter().map(|v| v.to_string()).collect::<Vec<_>>())
    );
    let v = parse(lookup::route(&body).unwrap().as_bytes()).unwrap();
    v.get("hits")
        .unwrap()
        .arr()
        .iter()
        .map(|h| {
            (
                h.get("i").and_then(Value::f64).unwrap() as usize,
                h.get("diff").and_then(Value::f64).unwrap(),
            )
        })
        .collect()
}

#[test]
fn ppm_window_orders_by_error_and_reports_a_both_polarity_ion_once() {
    // 300 ppm... 5 ppm at 500 is 2.5 mDa: 500.001 (2nd), 500.0005 (1st), 500.004 out of the window
    let h = look(
        "\"mz\":500,\"unit\":\"ppm\",\"tol\":5",
        &[500.001, 500.0005, 500.004],
        &[0, 0, 0],
        &[0, 1, 2],
    );
    assert_eq!(h.iter().map(|x| x.0).collect::<Vec<_>>(), vec![1, 0]);
}

#[test]
fn da_window_and_polarity_filter() {
    let mz = [100.2, 99.9, 100.4, 100.7];
    let all = look(
        "\"mz\":100,\"unit\":\"da\",\"tol\":0.5",
        &mz,
        &[1, -1, 1, 1],
        &[0, 1, 2, 3],
    );
    assert_eq!(all.iter().map(|x| x.0).collect::<Vec<_>>(), vec![1, 0, 2]);
    let neg = look(
        "\"mz\":100,\"pol\":\"-\",\"unit\":\"da\"",
        &mz,
        &[1, -1, 1, 1],
        &[0, 1, 2, 3],
    );
    assert_eq!(neg.iter().map(|x| x.0).collect::<Vec<_>>(), vec![1]);
}

#[test]
fn same_group_is_one_hit_and_a_low_mass_keeps_one_milli_dalton() {
    let h = look(
        "\"mz\":50,\"unit\":\"ppm\",\"tol\":5",
        &[50.0009, 50.0009],
        &[1, 1],
        &[7, 7],
    );
    assert_eq!(h.len(), 1); // 5 ppm of 50 is 0.25 mDa, the floor is 1 mDa
}

#[test]
fn a_broken_request_gives_the_request_error() {
    for b in [
        "{}",
        "{\"mz\":1,\"items\":{\"mz\":[1],\"pol\":[],\"group\":[]}}",
        "{\"mz\":1,\"unit\":\"x\",\"items\":{}}",
    ] {
        assert_eq!(
            lookup::route(b).unwrap_err().key,
            "err.reflist.request",
            "{b}"
        );
    }
}

fn review(csv: &str) -> Value {
    let body = write(
        &Obj::new()
            .put("csv", text(csv))
            .put("review", Value::Bool(true))
            .done(),
    );
    parse(route(&body).unwrap().as_bytes()).unwrap()
}

fn keys(v: &Value) -> Vec<(f64, String)> {
    v.get("errors")
        .unwrap()
        .arr()
        .iter()
        .map(|e| {
            (
                e.get("line").and_then(Value::f64).unwrap(),
                e.get("key").and_then(Value::str).unwrap().to_string(),
            )
        })
        .collect()
}

#[test]
fn review_keeps_ids_and_converts_the_unit() {
    let v = review("id,name,formula,rt (s),polarity\nT7,A,C6H12O6,90,+\n,B,C6H12O6,1.5 ,-\n");
    let it = v.get("items").unwrap().arr();
    assert_eq!(it[0].get("id").and_then(Value::str), Some("T7"));
    assert_eq!(it[0].get("rt_min").and_then(Value::f64), Some(1.5));
    assert_eq!(it[1].get("id").and_then(Value::str), Some("3")); // no id: the file line
    assert_eq!(it[1].get("adduct").and_then(Value::str), Some("[M-H]-"));
    assert_eq!(it[0].get("charge").and_then(Value::f64), Some(1.0));
    assert!(matches!(v.get("review"), Some(Value::Bool(true))));
}

#[test]
fn review_refuses_what_it_would_have_to_guess() {
    let v = review(
        "id,name,mz,rt,rt_unit,polarity,adduct,charge\n\
         a,A,100,2,,,,\n\
         b,B,100,2,hours,,,\n\
         c,C,100,500,min,,,\n\
         d,D,100,2,min,-,[M+H]+,\n\
         e,E,100,2,min,,[M+H]+,-1\n\
         f,F,100,2,min,,,9\n\
         g,G,100,2,min,,,\n\
         g,H,101,2,min,,,\n\
         h,I,100,x,min,,,\n",
    );
    assert_eq!(
        keys(&v),
        vec![
            (2.0, "err.reflist.rtUnit".to_string()),
            (3.0, "err.reflist.rtUnit".to_string()),
            (4.0, "err.reflist.rtRange".to_string()),
            (5.0, "err.reflist.polarityAdduct".to_string()),
            (6.0, "err.reflist.chargeAdduct".to_string()),
            (7.0, "err.reflist.charge".to_string()),
            (9.0, "err.reflist.idTwice".to_string()),
            (10.0, "err.reflist.rt".to_string()),
        ]
    );
    assert_eq!(
        v.get("errors").unwrap().arr()[0]
            .get("id")
            .and_then(Value::str),
        Some("a")
    );
    assert_eq!(v.get("items").unwrap().arr().len(), 1);
}

#[test]
fn review_derives_a_multiply_charged_mz_and_a_plain_list_is_unchanged() {
    let v = review("name,formula,charge\nA,C6H12O6,2\n");
    let it = &v.get("items").unwrap().arr()[0];
    assert_eq!(it.get("mz").and_then(Value::f64), Some(91.03897)); // (180.06339 + 2 x 1.007276) / 2
    assert_eq!(it.get("charge").and_then(Value::f64), Some(2.0));
    assert!(it.get("rt_min").is_some_and(|x| matches!(x, Value::Null)));
    let plain = run("mz;name\n100.5;A\n");
    assert!(plain.get("review").is_none());
    assert!(plain.get("items").unwrap().arr()[0].get("id").is_none());
}

#[test]
fn review_carries_an_earlier_decision_and_refuses_a_made_up_one() {
    let v = review("id,name,mz,decision,file,scan\na,A,100,Accepted,s1.mzML,42\nb,B,101,maybe,,\nc,C,102,,,x\n");
    let it = &v.get("items").unwrap().arr()[0];
    assert_eq!(it.get("decision").and_then(Value::str), Some("accepted"));
    assert_eq!(
        (
            it.get("file").and_then(Value::str),
            it.get("scan").and_then(Value::str)
        ),
        (Some("s1.mzML"), Some("42"))
    );
    assert_eq!(
        keys(&v),
        vec![
            (3.0, "err.reflist.decision".to_string()),
            (4.0, "err.reflist.scan".to_string())
        ]
    );
}

#[test]
fn review_takes_the_spreadsheet_apostrophe_off_a_name() {
    let v = review("id,name,mz\na,'=X,100\nb,'plain,101\n");
    let n: Vec<&str> = v
        .get("items")
        .unwrap()
        .arr()
        .iter()
        .map(|i| i.get("name").and_then(Value::str).unwrap())
        .collect();
    assert_eq!(n, vec!["=X", "'plain"]);
}

#[test]
fn review_reads_back_what_the_page_exports() {
    let v = review(
        "# mzlab target-review/1 list=t.csv sha256=ab\n# rt_min is minutes\n\
         id,name,formula,mz,rt_min,rt_unit,polarity,adduct,charge,decision,note,file,scan\n\
         T1,Alpha,C8H10N4O2,195.0876,2.5,min,+,[M+H]+,1,,,,\n\
         T4,Delta,C6H12O6,179.0561,1.2,min,-,[M-H]-,-1,uncertain,,s1.mzML,12\n",
    );
    assert_eq!(keys(&v), vec![]);
    assert_eq!(v.get("items").unwrap().arr().len(), 2);
}

/// The laboratory list writes a leading `'` before a text that starts like a formula (`csvCell` in liste.js): it comes back without it.
#[test]
fn the_formula_guard_of_our_csv_is_taken_off() {
    let v = run(
        "mz,name,formula,polarity,note\n100.5,'=1+1,,negative,'-H2O\n200.25,'quoted',,positive,\n",
    );
    let it = v.get("items").unwrap().arr();
    let cell = |i: usize, k: &str| it[i].get(k).and_then(Value::str);
    assert_eq!(cell(0, "name"), Some("=1+1"));
    assert_eq!(cell(0, "note"), Some("-H2O"));
    assert_eq!(cell(1, "name"), Some("'quoted'"));
}

/// A note written on two lines in a spreadsheet (Alt+Enter) stays one row, and the lines after it keep their numbers.
#[test]
fn a_cell_with_a_line_break_is_one_row() {
    let v = run("mz,name,note\n100.5,A,\"first\nsecond\"\nx,B,\n");
    let it = v.get("items").unwrap().arr();
    assert_eq!(it.len(), 1);
    assert_eq!(
        it[0].get("note").and_then(Value::str),
        Some("first\nsecond")
    );
    let e = v.get("errors").unwrap().arr();
    assert_eq!(
        (e.len(), e[0].get("line").and_then(Value::f64)),
        (1, Some(4.0))
    );
}
