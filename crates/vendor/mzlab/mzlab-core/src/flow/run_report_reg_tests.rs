//! The rows of the "Regulatory lists" table: which hits and annotated rows a list names, and the words of each cell.

use super::Regulatory;
use crate::json::{parse, Out, Value};

const LISTS: &str =
    r#"[{"id":"T_A","tags":{"instrument":"Act A","version_date":"2000-01-01"}},{"id":"T_B"}]"#;

fn section(file: &str) -> Value {
    let mut reg = Regulatory::default();
    reg.read(&parse(file.as_bytes()).unwrap());
    let mut o = Out::default();
    reg.write(&mut o);
    let v = parse(format!("{{\"k\":0{}}}", o.0).as_bytes()).unwrap();
    v.get("regulatory").cloned().unwrap_or(Value::Null)
}

fn rows(file: &str) -> Vec<Value> {
    let v = section(file);
    v.get("rows").map_or(Vec::new(), |r| r.arr().to_vec())
}

#[test]
fn a_mass_hit_counts_only_its_listed_candidates() {
    let got = rows(&format!(
        r#"{{"format":"screen/1","suspect_files":[{{"name":"n.mzsus","lists":{LISTS}}}],"hits":[
        {{"feature":7,"adduct":"[M+H]+","formula":"C2H6O","delta_ppm":-1.5,"level":"4","candidates":[
          {{"name":"plain","inchikey":"K0","memberships":[]}},
          {{"name":"first","inchikey":"K1","memberships":[{{"list":"T_A","entry_ref":"12","attr":"as salt"}},{{"list":"T_B","entry_ref":"3","attr":""}}]}},
          {{"name":"second","inchikey":"K2","memberships":[{{"list":"T_X","entry_ref":"9"}}]}}]}},
        {{"feature":8,"formula":"CH4","candidates":[{{"name":"plain","memberships":[]}}]}}]}}"#
    ));
    let want = parse(
        br#"[{"path":"mass","feature":7,"adduct":"[M+H]+","formula":"C2H6O","delta_ppm":-1.5,"level":"4",
        "listed_in":"Candidate formula C2H6O matches 2 listed substances","candidates":[
          {"name":"first","inchikey":"K1","memberships":["Act A, 12 (as salt), version of 2000-01-01","T_B, 3"]},
          {"name":"second","inchikey":"K2","memberships":["T_X, 9"]}]}]"#,
    )
    .unwrap();
    assert_eq!(got, want.arr());
}

#[test]
fn an_annotated_row_says_how_its_structure_matched() {
    let row = |id: u32, how: &str| {
        format!(
            r#"{{"id":{id},"level":"2a","name":"n{id}","entry":"K{id}","regulatory":[{{"match":"{how}","membership":{{"list":"T_A","entry_ref":"5"}}}}]}}"#
        )
    };
    let got = rows(&format!(
        r#"{{"format":"annot/1","regulatory":{{"lists":{LISTS}}},"rows":[{},{},{{"id":3,"name":"none","regulatory":[]}}]}}"#,
        row(1, "InChIKey"),
        row(2, "first block")
    ));
    let cells: Vec<_> = got
        .iter()
        .map(|r| r.get("listed_in").and_then(Value::str).unwrap_or(""))
        .collect();
    assert_eq!(cells.len(), 2);
    assert!(cells[0].ends_with("(InChIKey)"));
    assert!(cells[1].contains("first block: stereo"));
    let member =
        r#"[{"name":"n1","inchikey":"K1","memberships":["Act A, 5, version of 2000-01-01"]}]"#;
    assert_eq!(
        got[0].get("candidates"),
        Some(&parse(member.as_bytes()).unwrap())
    );
}

/// A `presence` with this fold, two blanks and as many of them that do not reach the row.
fn presence(fold: &str, unread: u32) -> String {
    format!(
        r#"{{"samples":{{"files":3,"detected":3,"filled":0,"not_measured":0}},"blanks":{{"files":2,"detected":0,"filled":0,"not_measured":{unread}}},"blank_fold":{fold},"carryover":{{"pct":5}},"matrices":[]}}"#
    )
}

#[test]
fn both_paths_say_how_a_candidate_compares_with_the_blanks() {
    let roles = r#""roles":{"samples":3,"blanks":2,"unknown":1,"sequence":true}"#;
    let seen = [("1.25", 0), ("12.4", 0), ("null", 0), ("null", 2)];
    let want = [
        "1.3 times the blanks",
        "12 times the blanks",
        "not in the blanks",
        "",
    ];
    let hits: Vec<String> = seen
        .iter()
        .map(|(f, n)| {
            let p = presence(f, *n);
            format!(r#"{{"feature":1,"formula":"C","candidates":[{{"name":"a","memberships":[{{"list":"T_A"}}]}}],"presence":{p}}}"#)
        })
        .collect();
    let mass = format!(
        r#"{{"format":"screen/1","suspect_files":[{{"name":"n","lists":{LISTS}}}],{roles},"hits":[{}]}}"#,
        hits.join(",")
    );
    let named: Vec<String> = seen
        .iter()
        .map(|(f, n)| {
            let p = presence(f, *n);
            format!(r#"{{"id":"1","name":"a","regulatory":[{{"match":"InChIKey","membership":{{"list":"T_A"}}}}],"presence":{p}}}"#)
        })
        .collect();
    let structure = format!(
        r#"{{"format":"annot/1","regulatory":{{"lists":{LISTS},{roles}}},"rows":[{}]}}"#,
        named.join(",")
    );
    for file in [mass, structure] {
        let v = section(&file);
        assert_eq!(v.get("blanks_column").and_then(Value::str), Some("Blanks"));
        let note = v.get("blanks_note").and_then(Value::str).unwrap();
        assert!(
            note.contains("in the samples (3 files)") && note.contains("in the blanks (2 files)")
        );
        assert!(note.ends_with("Without a role: 1 file."), "{note}");
        let rows = v.get("rows").unwrap().arr();
        let said: Vec<_> = rows
            .iter()
            .map(|r| r.get("blanks").and_then(Value::str).unwrap())
            .collect();
        assert_eq!(said, want);
        assert!(!note.contains("Carry-over"), "{note}");
        // the measures of the step are in the row as they were
        let first = parse(presence("1.25", 0).as_bytes()).unwrap();
        assert_eq!(rows[0].get("presence"), Some(&first));
    }
}

#[test]
fn a_run_without_blanks_or_roles_says_no_comparison() {
    let file = |roles: &str| {
        format!(
            r#"{{"format":"screen/1","suspect_files":[{{"name":"n","lists":{LISTS}}}],{roles}"hits":[]}}"#
        )
    };
    let v = section(&file(
        r#""roles":{"samples":3,"blanks":0,"unknown":0,"sequence":true},"#,
    ));
    let note = v.get("blanks_note").and_then(Value::str).unwrap();
    assert!(
        note.contains("no comparison") && !note.contains("Without a role"),
        "{note}"
    );
    let old = section(&file(""));
    assert!(old.get("blanks_note").is_none() && old.get("blanks_column").is_none());
}

#[test]
fn an_unknown_order_of_the_injections_is_said_with_the_blanks() {
    let note = |blanks: u32| {
        let file = format!(
            r#"{{"format":"screen/1","suspect_files":[{{"name":"n","lists":{LISTS}}}],"roles":{{"samples":3,"blanks":{blanks},"unknown":0,"sequence":false}},"hits":[]}}"#
        );
        let v = section(&file);
        v.get("blanks_note")
            .and_then(Value::str)
            .unwrap()
            .to_string()
    };
    assert!(note(1).ends_with("the order of the injections is not known."));
    assert!(
        !note(0).contains("Carry-over"),
        "there is no blank to look at"
    );
}
