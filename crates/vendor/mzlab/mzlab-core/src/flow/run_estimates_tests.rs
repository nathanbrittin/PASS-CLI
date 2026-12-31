//! The record of a per-file step that estimates on each file: every file's value is in it, in input order, and the step-level value stays only when the
//! files agree (the first item used to win, the last preset used to win).

use super::*;
use crate::flow::{parse, prov_json, Agent};
use crate::step::{Port, Step};

fn leak(s: &str) -> &'static str {
    Box::leak(s.to_string().into_boxed_str())
}

fn registry() -> Vec<Step> {
    let port = |n: &str| Port::new(leak(n.trim_end_matches('*')), DataType::Raw, "").many();
    let mut s = Step::core("t.detect", "", "");
    s.per_item = true;
    s.runs_in.native = true;
    s.ins = vec![port("raw*")];
    s.outs = vec![port("out*")];
    vec![s]
}

fn plan(files: &[&str]) -> Plan {
    let inputs: Vec<String> = files
        .iter()
        .map(|f| format!("{{\"name\":\"{f}\",\"sha256\":\"sha-{f}\"}}"))
        .collect();
    let refs: Vec<String> = files.iter().map(|f| format!("\"file:{f}\"")).collect();
    let text = format!(
        "{{\"format\":\"mzflow/2\",\"inputs\":[{}],\"steps\":[\
{{\"id\":\"det\",\"step\":\"t.detect@1\",\"in\":{{\"raw\":[{}]}}}}]}}",
        inputs.join(","),
        refs.join(",")
    );
    parse(text.as_bytes()).unwrap()
}

/// Every file estimates `defect` and `floor` from its own name: the defect of `a` and `b` differ, the floor does not; the preset is named by `b` only.
struct PerFile;

impl Runner for PerFile {
    fn run(&self, job: &Job) -> Result<Outcome> {
        let name = job.item_name.clone().unwrap_or_default();
        let a = Artifact {
            sha256: format!("out-{name}"),
            bytes: 1,
            ty: DataType::Raw,
            label: None,
        };
        let defect = if name == "a.raw" { 0.10 } else { 0.40 };
        Ok(Outcome {
            outputs: vec![("out".into(), a)],
            estimates: vec![
                (
                    "defect".into(),
                    Value::Num(defect),
                    Value::Str(name.clone()),
                ),
                ("floor".into(), Value::Num(7.0), Value::Str(name.clone())),
            ],
            preset: (name == "b.raw").then(|| "lr".to_string()),
            ..Outcome::default()
        })
    }
}

fn activity(files: &[&str]) -> Activity {
    let run = execute(&plan(files), &registry(), &PerFile, 2).unwrap();
    run.activities.into_iter().next().unwrap()
}

#[test]
fn files_that_disagree_are_each_in_the_record_in_input_order() {
    let a = activity(&["a.raw", "b.raw"]);
    let defect = &a.by_file.iter().find(|e| e.0 == "defect").unwrap().1;
    assert_eq!(
        defect,
        &[
            (
                "a.raw".to_string(),
                Value::Num(0.10),
                Value::Str("a.raw".into())
            ),
            (
                "b.raw".to_string(),
                Value::Num(0.40),
                Value::Str("b.raw".into())
            ),
        ]
    );
    // the step-level value is gone: no file is the one the step "used"
    assert!(a.params.iter().all(|p| p.0 != "defect"));
    assert!(a.estimates.iter().all(|p| p.0 != "defect"));
}

#[test]
fn files_that_agree_keep_the_step_level_value() {
    let a = activity(&["a.raw", "b.raw"]);
    assert!(a.by_file.iter().all(|e| e.0 != "floor"));
    assert!(a
        .params
        .iter()
        .any(|p| p.0 == "floor" && p.1 == Value::Num(7.0)));
    assert!(a.estimates.iter().any(|p| p.0 == "floor"));
}

#[test]
fn the_preset_follows_the_same_rule_as_the_estimates() {
    let a = activity(&["a.raw", "b.raw"]);
    assert_eq!(a.preset, None);
    let preset = &a.by_file.iter().find(|e| e.0 == "preset").unwrap().1;
    assert_eq!(preset.len(), 2);
    assert_eq!(preset[1].1, Value::Str("lr".into()));
    // one file: the step-level preset, as before
    let one = activity(&["b.raw"]);
    assert_eq!(one.preset.as_deref(), Some("lr"));
    assert!(one.by_file.is_empty());
}

#[test]
fn a_single_file_run_keeps_its_bytes() {
    let one = activity(&["a.raw"]);
    assert!(one.by_file.is_empty());
    assert!(one.params.iter().any(|p| p.0 == "defect"));
    let agent = Agent {
        name: "mzLab".into(),
        version: "x".into(),
        commit: None,
        platform: "native",
        ..Default::default()
    };
    let run = execute(&plan(&["a.raw"]), &registry(), &PerFile, 1).unwrap();
    assert!(!prov_json(&agent, Some("p"), &run).contains("by_file"));
}
