use crate::json::{parse, Value};
use crate::samples::import;

fn run(csv: &str) -> crate::error::Result<Value> {
    let mut body = crate::json::Out::default();
    body.raw("{\"text\":").str(csv);
    body.raw(",\"files\":[{\"name\":\"a.mzML\"},{\"name\":\"b.mzML\"}]}");
    Ok(parse(import(&body.0)?.as_bytes()).unwrap())
}

fn sample(doc: &Value, i: usize) -> &Value {
    &doc.get("samples").unwrap().get("samples").unwrap().arr()[i]
}

#[test]
fn phase_reactor_and_both_clocks_are_read_and_the_phase_is_confirmed() {
    let csv = "file,phase,reactor,adsorption_min,irradiation_time,irradiation_time_unit\n\
               a.mzML,Adsorbed,R1,30,0,min\n\
               b.mzML,light,R1,30,\"0,5\",h\n";
    let doc = run(csv).unwrap();
    for (i, phase, irradiation, unit) in [(0, "adsorbed", 0.0, "min"), (1, "light", 0.5, "h")] {
        let s = sample(&doc, i);
        let word = |k: &str| s.get(k).and_then(Value::str).unwrap();
        let num = |k: &str| s.get(k).and_then(Value::f64).unwrap();
        assert_eq!(word("phase"), phase);
        assert_eq!(s.get("phase_confirmed"), Some(&Value::Bool(true)));
        assert_eq!(word("reactor_id"), "R1");
        assert_eq!(num("adsorption_time"), 30.0);
        assert_eq!(word("adsorption_time_unit"), "min");
        assert_eq!(num("irradiation_time"), irradiation);
        assert_eq!(word("irradiation_time_unit"), unit);
    }
    let report = doc.get("report").unwrap();
    assert!(!report
        .get("choices")
        .unwrap()
        .arr()
        .iter()
        .any(|c| c.get("what").and_then(Value::str) == Some("ignored_column")));
}

#[test]
fn empty_cells_keep_the_sample_and_bad_values_name_row_and_column() {
    let doc = run("file,phase,irradiation_time\na.mzML,,\n").unwrap();
    assert!(sample(&doc, 0).get("irradiation_time").is_none());
    for (csv, column) in [
        ("file,phase\na.mzML,sunny\n", "phase"),
        ("file,irradiation_time\na.mzML,5\n", "irradiation_time_unit"),
        ("file,irradiation_min\na.mzML,-1\n", "irradiation_time"),
        (
            "file,adsorption_min,adsorption_time_unit\na.mzML,5,h\n",
            "adsorption_time_unit",
        ),
        (
            "file,adsorption_time,adsorption_min\na.mzML,5,5\n",
            "adsorption_min",
        ),
    ] {
        let e = run(csv).unwrap_err();
        assert_eq!(e.key, "error.badCsv", "{csv}");
        assert!(
            e.params.iter().any(|(k, v)| *k == "column" && v == column),
            "{csv}: {:?}",
            e.params
        );
    }
}
