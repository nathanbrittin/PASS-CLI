use super::*;
use crate::json::parse;
use crate::samples::Sample;

const EXAMPLE: &str = include_str!("../../../../tests/data/mzrun/record.mzrun.json");

fn sha(c: char) -> String {
    c.to_string().repeat(64)
}

fn sample(file: &str, sha: &str, order: u32) -> Sample {
    Sample::new(file, sha, order)
}

fn parts_text() -> (String, String, Vec<Sample>) {
    let plan = format!(
        r#"{{"format":"mzflow/2","inputs":[{{"name":"S01","sha256":"{}","bytes":10,"type":"mzml"}}],"steps":[{{"id":"detect","step":"features.detect@1","in":{{"source":["file:S01"]}}}}]}}"#,
        sha('a')
    );
    let prov = format!(
        r#"{{"schema":"prov/1","agent":{{"name":"mzLab","version":"1.0.0","commit":"{}","platform":"native"}},"entity":{{"file:S01":{{"sha256":"{}","bytes":10,"type":"mzml"}},"detect.peaks[0]":{{"sha256":"{}","bytes":5,"type":"peaks"}}}},"activity":{{"detect":{{"step":"features.detect@1","algorithm":"masstrace@1","params":{{"ppm":5,"min_scans":3,"seed":7}},"estimates":{{"min_scans":{{"basis":"x"}}}},"params_sha256":"{}"}}}}}}"#,
        "1".repeat(40),
        sha('a'),
        sha('b'),
        sha('c')
    );
    (plan, prov, vec![sample("S01.mzML", &sha('a'), 1)])
}

fn built() -> String {
    let (plan, prov, roles) = parts_text();
    let (plan, prov) = (
        parse(plan.as_bytes()).unwrap(),
        parse(prov.as_bytes()).unwrap(),
    );
    build(&Parts {
        plan: &plan,
        prov: &prov,
        roles: &roles,
        resources: vec![],
        decisions: vec![],
        limits: vec![],
    })
    .unwrap()
}

#[test]
fn the_example_of_the_schema_verifies() {
    let v = verify(EXAMPLE.as_bytes()).unwrap();
    assert_eq!(v.problems, Vec::<String>::new());
}

#[test]
fn the_digest_is_over_sorted_name_tab_hash_lines() {
    let e = [("b".to_string(), sha('2')), ("a".to_string(), sha('1'))];
    let text = format!("a\t{}\nb\t{}\n", sha('1'), sha('2'));
    assert_eq!(
        results_digest(&e),
        crate::budget::sha256_hex(text.as_bytes())
    );
}

#[test]
fn a_built_record_verifies_and_is_the_same_bytes_twice() {
    let a = built();
    assert_eq!(a, built());
    assert!(a.ends_with("}\n"));
    assert_eq!(verify(a.as_bytes()).unwrap().problems, Vec::<String>::new());
    let v = parse(a.as_bytes()).unwrap();
    assert_eq!(
        v.get("seeds").unwrap().get("detect.seed").unwrap().f64(),
        Some(7.0)
    );
    let pin = v
        .get("resolved")
        .unwrap()
        .get("detect")
        .unwrap()
        .get("pin")
        .unwrap();
    assert_eq!(pin.get("min_scans").unwrap().str(), Some("estimate"));
    assert_eq!(pin.get("ppm").unwrap().str(), Some("fixed"));
    assert_eq!(
        v.get("results")
            .unwrap()
            .get("entities")
            .unwrap()
            .entries()
            .len(),
        1
    );
}

#[test]
fn a_changed_byte_names_what_no_longer_matches() {
    let a = built();
    // the first one is the hash of the entity inside the prov/1
    let t = a.replacen(&sha('b'), &sha('d'), 1);
    let p = verify(t.as_bytes()).unwrap().problems;
    assert_eq!(
        p,
        ["self_sha256", "entity:detect.peaks[0]"].map(String::from)
    );
    let t = a.replace(&sha('b'), &sha('d'));
    assert_eq!(
        verify(t.as_bytes()).unwrap().problems,
        ["self_sha256", "results_digest"].map(String::from)
    );
    let t = a.replace("\"ppm\":5", "\"ppm\":6");
    assert_eq!(
        verify(t.as_bytes()).unwrap().problems,
        ["self_sha256".to_string()]
    );
}

#[test]
fn a_newer_or_foreign_file_is_refused() {
    let t = built().replace("\"min_reader\":1", "\"min_reader\":3");
    assert_eq!(verify(t.as_bytes()).unwrap_err().key, "error.newerFormat");
    assert_eq!(
        verify(b"{\"schema\":\"x\"}").unwrap_err().key,
        "err.mzrun.read"
    );
}

#[test]
fn an_input_without_a_role_or_a_run_without_a_commit_does_not_build() {
    let (plan, prov, _) = parts_text();
    let (p, v) = (
        parse(plan.as_bytes()).unwrap(),
        parse(prov.as_bytes()).unwrap(),
    );
    let mk = |v: &Value, roles: &[Sample]| {
        build(&Parts {
            plan: &p,
            prov: v,
            roles,
            resources: vec![],
            decisions: vec![],
            limits: vec![],
        })
    };
    assert_eq!(mk(&v, &[]).unwrap_err().key, "err.mzrun.roleMissing");
    let nc = parse(prov.replace(&"1".repeat(40), "").as_bytes()).unwrap();
    assert_eq!(
        mk(&nc, &[sample("S01.mzML", &sha('a'), 1)])
            .unwrap_err()
            .key,
        "err.mzrun.commit"
    );
}

#[test]
fn only_scan_inputs_need_a_role() {
    let (plan, prov, roles) = parts_text();
    let with = plan.replace(
        r#""type":"mzml"}]"#,
        &format!(r#""type":"mzml"}},{{"name":"samples.json","sha256":"{}","bytes":4,"type":"samples"}}]"#, sha('d')),
    );
    assert_ne!(with, plan);
    let (p, v) = (
        parse(with.as_bytes()).unwrap(),
        parse(prov.as_bytes()).unwrap(),
    );
    let text = build(&Parts {
        plan: &p,
        prov: &v,
        roles: &roles,
        resources: vec![],
        decisions: vec![],
        limits: vec![],
    })
    .unwrap();
    let rec = parse(text.as_bytes()).unwrap();
    let ins = rec.get("inputs").unwrap().arr();
    assert_eq!(ins.len(), 2);
    assert!(ins[0].get("role").is_some());
    assert!(ins[1].get("role").is_none());
    assert_eq!(
        ins[1].get("sha256").and_then(Value::str),
        Some(sha('d').as_str())
    );
    assert_eq!(
        verify(text.as_bytes()).unwrap().problems,
        Vec::<String>::new()
    );
}

const PRESET: &str = include_str!("../../../../tests/data/mzrun/preset.mzrun.json");

/// The example preset with its instance turned into a `spectra.msn_graph@1` with old names.
fn preset_msn_1() -> String {
    PRESET
        .replace("features.detect@1", "spectra.msn_graph@1")
        .replace("\"params\":{\"ppm\":5}", "\"params\":{\"mz_basso\":120,\"scelte\":\"195.0877=C8H11N4O2+\"}")
        .replace("\"params\":{\"min_scans\":3,\"ppm\":5},\"pin\":{\"min_scans\":\"estimate\",\"ppm\":\"fixed\"}", "\"params\":{\"min_scans\":3,\"mz_basso\":120,\"scelte\":\"195.0877=C8H11N4O2+\"},\"pin\":{\"min_scans\":\"estimate\",\"mz_basso\":\"fixed\",\"scelte\":\"fixed\"}")
}

#[test]
fn a_preset_at_msn_graph_1_applies_as_2_with_migrated_changes() {
    let old = preset_msn_1();
    assert!(
        old.contains("\"mz_basso\":\"fixed\""),
        "the fixture was built"
    );
    let text = migrate(old.as_bytes()).unwrap();
    let v = parse(text.as_bytes()).unwrap();
    let plan = v.get("plan").unwrap().get("steps").unwrap().at(0).unwrap();
    assert_eq!(plan.get("step").unwrap().str(), Some("spectra.msn_graph@2"));
    assert_eq!(
        crate::flow::value_text(plan.get("params").unwrap()),
        r#"{"low_mz":120,"pick":"195.0877=C8H11N4O2+"}"#
    );
    let r = v.get("resolved").unwrap().get("detect").unwrap();
    assert_eq!(r.get("step").unwrap().str(), Some("spectra.msn_graph@2"));
    assert_eq!(
        crate::flow::value_text(r.get("pin").unwrap()),
        r#"{"low_mz":"fixed","min_scans":"estimate","pick":"fixed"}"#
    );
    let changes = crate::flow::value_text(v.get("compat").unwrap().get("changes").unwrap());
    assert_eq!(
        changes,
        r#"[{"confirmed":true,"instance":"detect","kind":"new","param":"min_scans","value":3},{"confirmed":true,"instance":"detect","kind":"migrated","param":"low_mz","value":120},{"confirmed":true,"instance":"detect","kind":"migrated","param":"pick","value":"195.0877=C8H11N4O2+"}]"#
    );
    let limits = v.get("limits").unwrap().arr();
    assert_eq!(
        limits.last().unwrap().get("code").unwrap().str(),
        Some("preset.param.migrated")
    );
    assert_eq!(
        limits.last().unwrap().get("detail").unwrap().str(),
        Some("detect: spectra.msn_graph@1 → @2 (mz_basso → low_mz, scelte → pick)")
    );
    // only the limit names the old parameters
    let kept = crate::flow::value_text(v.get("plan").unwrap())
        + &crate::flow::value_text(v.get("resolved").unwrap());
    for old_name in ["mz_basso", "scelte", "msn_graph@1"] {
        assert!(
            !kept.contains(old_name),
            "{old_name} is not in the plan nor in resolved"
        );
    }
    // the fingerprints follow the new content, and a second pass changes nothing
    assert_eq!(
        v.get("self_sha256").unwrap().str(),
        Some(self_sha256(v.entries()).as_str())
    );
    assert_eq!(
        v.get("plan_sha256").unwrap().str(),
        Some(
            crate::budget::sha256_hex(crate::flow::value_text(v.get("plan").unwrap()).as_bytes())
                .as_str()
        )
    );
    assert_eq!(migrate(text.as_bytes()).unwrap(), text);
}

#[test]
fn a_preset_with_nothing_to_migrate_keeps_its_content() {
    // the example preset at the current version of its step (it is saved at features.detect@1, which migrates)
    let current = PRESET.replace("features.detect@1", "features.detect@3");
    let text = migrate(current.as_bytes()).unwrap();
    assert_eq!(
        text,
        crate::flow::value_text(&parse(current.as_bytes()).unwrap()) + "\n"
    );
    assert_ne!(migrate(PRESET.as_bytes()).unwrap(), text);
    assert_eq!(
        migrate(b"{\"schema\":\"mzrun/2\",\"min_reader\":3}")
            .unwrap_err()
            .key,
        "error.newerFormat"
    );
    assert_eq!(migrate(b"[]").unwrap_err().key, "err.mzrun.read");
}

fn built_with(decisions: Vec<Value>) -> crate::error::Result<String> {
    let (plan, prov, roles) = parts_text();
    let (plan, prov) = (
        parse(plan.as_bytes()).unwrap(),
        parse(prov.as_bytes()).unwrap(),
    );
    build(&Parts {
        plan: &plan,
        prov: &prov,
        roles: &roles,
        resources: vec![],
        decisions,
        limits: vec![],
    })
}

#[test]
fn a_decision_with_its_actor_needs_reader_2_and_verifies() {
    let d = |actor: &str| {
        parse(format!(r#"{{"seq":1,"kind":"role","target":"S01","before":"sample","after":"blank","actor":"{actor}"}}"#).as_bytes()).unwrap()
    };
    let t = built_with(vec![d("agent")]).unwrap();
    assert!(t.contains("\"actor\":\"agent\"") && t.contains("\"min_reader\":2"));
    assert_eq!(verify(t.as_bytes()).unwrap().problems, Vec::<String>::new());
    let m = migrate(t.as_bytes()).unwrap();
    assert!(m.contains("\"actor\":\"agent\"") && m.contains("\"min_reader\":2"));
    // no actor: the bytes of reader 1, as before the key existed
    assert!(built().contains("\"min_reader\":1"));
    assert_eq!(
        built_with(vec![d("robot")]).unwrap_err().key,
        "err.oplog.actor"
    );
}
