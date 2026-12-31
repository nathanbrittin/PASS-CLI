//! The request and the answer, on the invented runs of the engine tests.

use super::super::tests::{list, near, run};
use super::*;

fn body(panel: &str, more: &str) -> String {
    let mut o = Out::default();
    o.raw("{\"panel\":").str(panel).raw(more).raw("}");
    o.0
}

/// A run whose light version is `x` times the one of the tests: its ratio to the standard is `x / 2`.
fn traces(panel: &Panel, x: f64) -> Vec<u8> {
    let t = run(panel, |c, _, peaks| {
        if c == 0 {
            peaks[0].1 *= x;
        }
    });
    RunTraces::Srm(t).pack()
}

fn answer(more: &str, files: &[(&str, f64)]) -> String {
    let panel = Panel::parse(&list()).unwrap();
    let mut s = Session::new(&body(&list(), more)).unwrap();
    for (file, x) in files {
        s.add(file, &traces(&panel, *x)).unwrap();
    }
    s.answer()
}

fn version(doc: &Value, run: usize, k: usize) -> &Value {
    let peptide = doc.get("runs").unwrap().at(run).unwrap();
    let peptide = peptide.get("peptides").unwrap().at(0).unwrap();
    peptide.get("versions").unwrap().at(k).unwrap()
}

#[test]
fn without_standards_the_amount_is_the_ratio_times_that_of_the_standard() {
    let doc = crate::json::parse(answer("", &[("a.mzML", 1.0)]).as_bytes()).unwrap();
    assert_eq!(doc.get("schema").unwrap().str(), Some("peptide-panel/1"));
    let light = version(&doc, 0, 0);
    near(light.get("ratio").unwrap().f64().unwrap(), 0.5, 0.02);
    near(light.get("amount").unwrap().f64().unwrap(), 25.0, 0.02);
    assert!(light.get("range").unwrap().is_null());
    assert!(version(&doc, 0, 1).get("ratio").unwrap().is_null());
    assert_eq!(light.get("ions").unwrap().arr().len(), 3);
}

#[test]
fn with_standards_the_amount_is_read_on_their_curve_and_says_its_range() {
    let text = "file,amount\ns1,10\ns2.mzML,20\ns3.mzML,40\nother.mzML,80\n";
    let mut more = Out::default();
    more.raw(",\"standards\":").str(text);
    let files = [
        ("s1.mzML", 1.0),
        ("s2.mzML", 2.0),
        ("s3.mzML", 4.0),
        ("inside.mzML", 3.0),
        ("above.mzML", 8.0),
    ];
    let doc = crate::json::parse(answer(&more.0, &files).as_bytes()).unwrap();
    for (run, amount, range) in [(3, 30.0, "inside"), (4, 80.0, "above")] {
        let v = version(&doc, run, 0);
        near(v.get("amount").unwrap().f64().unwrap(), amount, 0.03);
        assert_eq!(v.get("range").unwrap().str(), Some(range));
    }
    // the highest standard reads 40.x
    assert_eq!(
        version(&doc, 2, 0).get("range").unwrap().str(),
        Some("inside")
    );
    let peptide = doc.get("peptides").unwrap().at(0).unwrap();
    let curve = |k: usize| {
        peptide
            .get("versions")
            .unwrap()
            .at(k)
            .unwrap()
            .get("curve")
            .unwrap()
    };
    assert_eq!(curve(0).get("points").unwrap().f64(), Some(3.0));
    assert_eq!(curve(0).get("response").unwrap().str(), Some("ratio"));
    assert!(curve(1).is_null());
    let absent = doc.get("standards_not_found").unwrap();
    assert_eq!(absent.arr().len(), 1);
    assert_eq!(absent.at(0).unwrap().str(), Some("other.mzML"));
}

#[test]
fn the_csv_has_a_row_for_each_transition_and_a_full_header() {
    let csv = answer(",\"format\":\"csv\"", &[("a,b.mzML", 1.0), ("c.mzML", 2.0)]);
    let lines: Vec<&str> = csv.lines().collect();
    assert_eq!(lines.len(), 1 + 2 * 6);
    let columns = crate::csv_out::csv_cells(lines[0]).len();
    for l in &lines {
        assert_eq!(crate::csv_out::csv_cells(l).len(), columns, "{l}");
    }
    assert!(lines[1].starts_with("\"a,b.mzML\","));
}

#[test]
fn a_run_without_the_peptide_says_so() {
    let mut s = Session::new(&body(&list(), "")).unwrap();
    s.add("empty.mzML", &RunTraces::Srm(vec![]).pack()).unwrap();
    let doc = crate::json::parse(s.answer().as_bytes()).unwrap();
    let run = doc.get("runs").unwrap().at(0).unwrap();
    let flags = run.get("peptides").unwrap().at(0).unwrap().get("flags");
    assert_eq!(flags.unwrap().at(0).unwrap().str(), Some("not_in_run"));
}

#[test]
fn a_wrong_request_is_refused_with_its_name() {
    let key = |more: &str| Session::new(&body(&list(), more)).err().map(|e| e.key);
    for more in [
        ",\"set\":{\"min_sn\":0}",
        ",\"set\":{\"nothing\":1}",
        ",\"set\":{\"model\":\"cubic\"}",
        ",\"set\":{\"min_points\":2}",
        ",\"format\":\"xml\"",
    ] {
        assert_eq!(key(more), Some("err.request.badValue"), "{more}");
    }
    for rows in [
        "file,amount\\na.mzML",
        "a,1\\na,2",
        "a,1\\nb,x",
        "a,-1\\nb,2",
    ] {
        let more = format!(",\"standards\":\"{rows}\"");
        assert_eq!(key(&more), Some("err.peptidePanel.standards"), "{rows}");
    }
    assert_eq!(key(",\"set\":{\"min_sn\":\"5\",\"weight\":\"1\"}"), None);
}
