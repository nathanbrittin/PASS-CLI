use super::{from_json, to_json, Sample};

fn document(fields: &str) -> String {
    format!(
        r#"{{"schema":"samples/1","columns":[],"samples":[{{
            "file":"example","sha256":"","injection_order":1,"time_unit":"min",
            "time_confirmed":false,"series":"","replicate":1,"istd":false,
            "note":"","compound":"",{fields}
        }}]}}"#
    )
}

#[test]
fn phases_and_independent_clocks_round_trip() {
    for phase in [
        "initial",
        "adsorption",
        "adsorbed",
        "light",
        "parallel_dark",
        "blank",
    ] {
        let mut sample = Sample::new("example", "", 1);
        sample.phase = phase.into();
        sample.phase_confirmed = true;
        sample.adsorption_time = Some(1.5);
        sample.adsorption_time_unit = "h".into();
        sample.irradiation_time = Some(0.0);
        sample.irradiation_time_unit = "min".into();
        let json = to_json(std::slice::from_ref(&sample));
        assert_eq!(from_json(json.as_bytes()).unwrap(), [sample]);
    }
}

#[test]
fn reactor_alias_is_canonical_and_phase_requires_explicit_confirmation() {
    let json = document(
        r#""kind":"sample","reactor":"A","phase":"light",
        "adsorption_time":2,"adsorption_time_unit":"d",
        "irradiation_time":30,"irradiation_time_unit":"s""#,
    );
    let rows = from_json(json.as_bytes()).unwrap();
    assert_eq!(rows[0].reactor_id, "A");
    assert_eq!(rows[0].phase, "light");
    assert!(!rows[0].phase_confirmed);
    let canonical = to_json(&rows);
    assert!(canonical.contains(r#""reactor_id":"A""#));
    assert!(!canonical.contains(r#""reactor":"#));
    assert_eq!(from_json(canonical.as_bytes()).unwrap(), rows);
}

#[test]
fn legacy_dark_role_does_not_imply_a_phase() {
    let rows = from_json(document(r#""kind":"dark""#).as_bytes()).unwrap();
    let mut expected = Sample::new("example", "", 1);
    expected.kind = "dark".into();
    assert_eq!(rows, [expected]);
}

#[test]
fn invalid_phase_metadata_is_rejected() {
    for fields in [
        r#""reactor":"A","reactor_id":"B""#,
        r#""phase":"unknown""#,
        r#""phase_confirmed":true"#,
        r#""adsorption_time":-1,"adsorption_time_unit":"min""#,
        r#""irradiation_time":-1,"irradiation_time_unit":"s""#,
        r#""adsorption_time":0"#,
        r#""irradiation_time":1"#,
        r#""irradiation_time":1,"irradiation_time_unit":"week""#,
    ] {
        let json = document(&format!(r#""kind":"sample",{fields}"#));
        assert!(from_json(json.as_bytes()).is_err(), "{fields}");
    }
}

#[test]
fn cads_is_only_a_proposal_from_a_file_token() {
    let names = [
        "run_CaDs.raw",
        "Cads2.raw",
        "Cads/run.raw",
        "scads.raw",
        "dark.raw",
    ];
    let files = names.map(|name| (name.to_owned(), String::new(), String::new()));
    let rows = super::propose(&files);
    for (i, row) in rows.iter().enumerate() {
        assert_eq!(
            row.phase,
            if i < 2 { "adsorbed" } else { "" },
            "{}",
            row.file
        );
        assert!(!row.phase_confirmed);
        assert_eq!((row.adsorption_time, row.irradiation_time), (None, None));
    }
}
