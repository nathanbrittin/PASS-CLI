use super::route::{route, route_body};
use super::*;
use crate::error::Result;
use crate::json::Value;
use crate::routes::Query;

fn ask(seq: &str, rest: &[(&str, &str)]) -> Result<String> {
    let mut q = vec![("seq".to_string(), seq.to_string())];
    q.extend(rest.iter().map(|(k, v)| (k.to_string(), v.to_string())));
    route(&Query(q))
}

fn answer(seq: &str, rest: &[(&str, &str)]) -> Value {
    crate::json::parse(ask(seq, rest).unwrap().as_bytes()).unwrap()
}

fn texts(v: &Value, key: &str) -> Vec<String> {
    let all = v.get(key).unwrap().arr();
    all.iter().map(|x| x.str().unwrap().to_string()).collect()
}

#[test]
fn an_answer_says_what_it_was_made_with() {
    let v = answer("SAGEK/3", &[]);
    assert_eq!(v.get("schema").unwrap().str(), Some("peptide/1"));
    assert_eq!(v.get("model").unwrap().str(), Some(MODEL));
    assert_eq!(v.get("charge").unwrap().f64(), Some(3.0));
    let m = v.get("molecules").unwrap().at(0).unwrap();
    let ions = m.get("ions").unwrap().arr();
    assert_eq!(ions.len(), 4);
    let pattern = m.get("isotopes").unwrap().arr();
    assert_eq!(
        pattern[0].get("mz").unwrap().f64(),
        ions[2].get("mz").unwrap().f64(),
        "the pattern is that of the charge asked"
    );
    let f = v.get("fragments").unwrap();
    assert_eq!(f.get("max_charge").unwrap().f64(), Some(2.0));
    assert_eq!(texts(f, "series"), ["a", "b", "y"]);
    assert_eq!(f.get("ions").unwrap().arr().len(), 3 * 4 * 2);
}

#[test]
fn each_form_is_a_peptide_that_reads_back() {
    for (seq, n) in [
        ("[Phospho]?SAGTEK", 2),
        ("AS[Phospho#g(0.7)]GT[#g(0.3)]K", 2),
        ("[Acetyl]-A(SGTK)[Phospho]R", 2),
        ("ABK", 2),
        ("A(?SG)[+10]TK", 1),
        ("<[Carbamidomethyl]@C>{Hex}ACK", 1),
    ] {
        let v = answer(seq, &[]);
        let forms: Vec<String> = v
            .get("forms")
            .unwrap()
            .arr()
            .iter()
            .map(|f| f.get("text").unwrap().str().unwrap().to_string())
            .collect();
        assert_eq!(forms.len(), n, "{seq}: {forms:?}");
        let whole = Peptide::parse(seq).unwrap();
        let masses: Vec<f64> = whole.molecules().unwrap().iter().map(Atoms::mass).collect();
        for f in forms {
            let one = Peptide::parse(&f).unwrap();
            assert_eq!(one.forms().unwrap().len(), 1, "{seq}: {f} is still open");
            let m = one.molecules().unwrap()[0].mass();
            assert!(masses.iter().any(|x| (x - m).abs() < 1e-9), "{seq}: {f}");
        }
    }
}

#[test]
fn the_csv_has_the_fragments_of_the_json() {
    let ask_for = [("frag", "etd"), ("loss", "1")];
    let v = answer("AS[Phospho#g]GT[#g]K/3", &ask_for);
    let ions = v.get("fragments").unwrap().get("ions").unwrap().arr();
    let csv = ask(
        "AS[Phospho#g]GT[#g]K/3",
        &[("frag", "etd"), ("loss", "1"), ("format", "csv")],
    )
    .unwrap();
    let rows: Vec<&str> = csv.lines().skip(1).collect();
    assert_eq!(rows.len(), ions.len());
    for (row, ion) in rows.iter().zip(ions) {
        let cell: Vec<&str> = row.split(',').collect();
        assert_eq!(Some(cell[0]), ion.get("series").unwrap().str());
        assert_eq!(cell[4].parse().ok(), ion.get("mz").unwrap().f64());
        assert_eq!(cell[5].is_empty(), ion.get("forms").unwrap().is_null());
    }
    assert!(rows.iter().any(|r| r.starts_with("z',")), "{csv}");
}

#[test]
fn a_mass_without_atoms_has_no_formula_and_no_pattern() {
    let v = answer("AX[+100.5]K", &[]);
    let m = v.get("molecules").unwrap().at(0).unwrap();
    assert!(m.get("formula").unwrap().is_null());
    assert!(m.get("isotopes").unwrap().is_null());
}

#[test]
fn what_cannot_be_answered_is_an_error() {
    let many = format!("[Phospho][Oxidation]?{}", "S".repeat(100));
    // few enough forms, but each one has a thousand bonds
    let long = format!("[Phospho]?{}", "S".repeat(1000));
    for (seq, rest, key) in [
        ("", vec![], "err.peptide.syntax"),
        ("AGK", vec![("z", "0")], "err.request.badValue"),
        ("AGK", vec![("z", "1.5")], "err.request.badValue"),
        ("AGK", vec![("frag", "b,q")], "err.request.badValue"),
        ("AGK", vec![("loss", "yes")], "err.request.badValue"),
        ("AGK", vec![("iso", "0")], "err.request.badValue"),
        ("AGK", vec![("format", "xml")], "err.request.badValue"),
        (many.as_str(), vec![], "err.peptide.forms"),
        (long.as_str(), vec![], "err.peptide.forms"),
    ] {
        let e = ask(seq, &rest).unwrap_err();
        assert!(format!("{e:?}").contains(key), "{seq} {rest:?}: {e:?}");
    }
}

#[test]
fn the_sites_of_a_form_count_from_one() {
    let sites = |seq: &str| {
        let v = answer(seq, &[]);
        let list = v.get("forms").unwrap().at(0).unwrap().get("sites").unwrap();
        let one = |s: &Value| {
            let n = |k: &str| s.get(k).unwrap().f64().unwrap();
            let name = s.get("mod").unwrap().str().unwrap().to_string();
            (n("from"), n("to"), name)
        };
        list.arr().iter().map(one).collect::<Vec<_>>()
    };
    let named = |a: f64, b: f64, m: &str| (a, b, m.to_string());
    assert_eq!(
        sites("<[Carbamidomethyl]@C>[Acetyl]-ACK-[Amidated]"),
        [
            named(0.0, 0.0, "Acetyl"),
            named(2.0, 2.0, "Carbamidomethyl"),
            named(4.0, 4.0, "Amidated")
        ]
    );
    assert_eq!(sites("A(?SG)[Phospho]TK"), [named(2.0, 3.0, "Phospho")]);
}

#[test]
fn the_page_and_the_command_ask_the_same() {
    let body = r#"{"seq":"AGS[+80.5]K","z":3,"frag":"etd","fz":null,"loss":"1"}"#;
    let want = ask("AGS[+80.5]K", &[("z", "3"), ("frag", "etd"), ("loss", "1")]);
    assert_eq!(route_body(body).unwrap(), want.unwrap());
    assert!(route_body(r#"{"seq":["AGK"]}"#).is_err());
    assert!(route_body("AGK").is_err());
}
