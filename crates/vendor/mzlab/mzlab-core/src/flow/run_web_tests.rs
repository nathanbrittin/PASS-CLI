//! `record_jobs`: the reports of jobs run elsewhere give the record of `execute` on the same jobs, byte for byte, with labels and failures as the runner names them.

use super::*;
use crate::flow::{execute, prov_json, Job, Runner};
use crate::json::Out;
use crate::step::Port;
use std::sync::Mutex;

fn leak(s: &str) -> &'static str {
    Box::leak(s.to_string().into_boxed_str())
}

fn step(id: &str, per_item: bool, ins: &str, outs: &str) -> Step {
    let many = |n: &str| {
        let p = Port::new(leak(n.trim_end_matches('*')), DataType::Raw, "");
        if n.ends_with('*') {
            p.many()
        } else {
            p
        }
    };
    let mut s = Step::core(leak(id), "", "");
    s.per_item = per_item;
    s.runs_in.native = true;
    s.ins = vec![many(ins)];
    s.outs = vec![many(outs)];
    s
}

fn registry() -> Vec<Step> {
    vec![
        step("t.index", true, "raw*", "index*"),
        step("t.table", false, "index*", "table"),
    ]
}

const FILES: [&str; 3] = ["a.mzML", "b.mzML", "c.mzML"];

fn text() -> String {
    let inputs: Vec<String> = FILES
        .iter()
        .map(|f| format!("{{\"name\":\"{f}\",\"sha256\":\"sha-{f}\",\"bytes\":9}}"))
        .collect();
    let refs: Vec<String> = FILES.iter().map(|f| format!("\"file:{f}\"")).collect();
    format!(
        "{{\"format\":\"mzflow/2\",\"inputs\":[{}],\"steps\":[\
{{\"id\":\"idx\",\"step\":\"t.index@1\",\"in\":{{\"raw\":[{}]}}}},\
{{\"id\":\"tab\",\"step\":\"t.table@1\",\"in\":{{\"index\":[\"idx.index\"]}}}}]}}",
        inputs.join(","),
        refs.join(",")
    )
}

/// Makes each output from what the job reads and writes the report of the job as the page does; the second step fails when `tab_fails`;
/// with `rich` each job also says warnings and what it did of its file, and the failure carries its parameters.
struct Reporting {
    reports: Mutex<Vec<String>>,
    tab_fails: bool,
    rich: bool,
}

impl Runner for Reporting {
    fn run(&self, job: &Job) -> Result<Outcome> {
        let id = &job.instance.id;
        let mut o = Out::default();
        o.raw("{\"instance\":").str(id).raw(",\"item\":");
        match &job.item_name {
            Some(n) => o.str(n),
            None => o.raw("null"),
        };
        if job.instance.id == "tab" && self.tab_fails {
            o.raw(",\"error_key\":\"err.flow.sample\"");
            let e = Error::new("err.flow.sample");
            if !self.rich {
                self.reports.lock().unwrap().push(o.0.clone() + "}");
                return Err(e);
            }
            o.raw(",\"params\":{\"sample\":\"b.mzML\"}}");
            self.reports.lock().unwrap().push(o.0.clone());
            return Err(e.with("sample", "b.mzML"));
        }
        let seen: Vec<&str> = job
            .inputs
            .iter()
            .flat_map(|(_, v)| v.iter().map(|a| a.sha256.as_str()))
            .collect();
        let sha = crate::budget::sha256_hex(format!("{id}|{}", seen.join(",")).as_bytes());
        let out = &job.step.outs[0];
        let (ext, ty) = if *id == "idx" {
            ("mzidx", DataType::Mzidx)
        } else {
            ("mzfeat", DataType::Table)
        };
        let label = match &job.item_root {
            Some(r) => format!("{id}-{r}.{ext}"),
            None => format!("{id}.{ext}"),
        };
        o.raw(",\"outputs\":[{\"port\":").str(out.name);
        o.raw(",\"ext\":").str(ext).raw(",\"type\":").str(ty.name());
        o.raw(",\"sha256\":").str(&sha).raw(",\"bytes\":42}],");
        o.raw("\"estimates\":[{\"name\":\"ppm\",\"value\":5,\"proof\":\"profile\"}],");
        let file = self.rich && *id == "idx";
        if self.rich {
            o.raw("\"warnings\":[\"warn.flow.sample\"],");
        }
        if file {
            o.raw("\"file\":{\"via\":\"centroided\"},");
        }
        o.raw("\"ms\":0.5,\"mem\":{\"mb\":3.9,\"via\":\"memory\"},\"cached\":false}");
        self.reports.lock().unwrap().push(o.0.clone());
        let a = Artifact {
            sha256: sha,
            bytes: 42,
            ty,
            label: Some(label),
        };
        Ok(Outcome {
            outputs: vec![(out.name.to_string(), a)],
            estimates: vec![("ppm".into(), Value::Num(5.0), Value::Str("profile".into()))],
            ms: 0.5,
            mem: Some(Mem {
                mb: 3.9,
                via: "memory",
            }),
            warnings: if self.rich {
                vec!["warn.flow.sample".into()]
            } else {
                Vec::new()
            },
            file: file.then(|| Value::Obj(vec![("via".into(), Value::Str("centroided".into()))])),
            ..Outcome::default()
        })
    }
}

fn agent() -> Agent {
    Agent {
        name: "mzLab".into(),
        version: "x".into(),
        commit: None,
        platform: "native",
        ..Default::default()
    }
}

fn both(tab_fails: bool) -> (String, String) {
    both_of(tab_fails, false)
}

fn both_of(tab_fails: bool, rich: bool) -> (String, String) {
    let text = text();
    let r = Reporting {
        reports: Mutex::new(Vec::new()),
        tab_fails,
        rich,
    };
    let native = execute(&parse(text.as_bytes()).unwrap(), &registry(), &r, 1).unwrap();
    // reports arrive in any order
    let mut reports = r.reports.into_inner().unwrap();
    reports.reverse();
    let (web, _) = record_jobs(
        text.as_bytes(),
        &registry(),
        &format!("[{}]", reports.join(",")),
    )
    .unwrap();
    (
        prov_json(&agent(), Some("p"), &native),
        prov_json(&agent(), Some("p"), &web),
    )
}

#[test]
fn the_reports_of_the_jobs_give_the_record_of_execute() {
    let (native, web) = both(false);
    assert!(
        native.contains("idx-a.mzidx") && native.contains("\"mem_mb\":3.9"),
        "{native}"
    );
    assert_eq!(web, native);
}

#[test]
fn a_failed_job_and_a_missing_report_are_recorded_as_in_execute() {
    let (native, web) = both(true);
    assert!(native.contains("err.flow.sample"), "{native}");
    assert_eq!(web, native);
    let (none, _) = record_jobs(text().as_bytes(), &registry(), "[]").unwrap();
    assert!(prov_json(&agent(), None, &none).contains("err.flow.worker"));
}

#[test]
fn the_warnings_and_the_file_of_a_job_are_recorded_as_in_execute() {
    let (native, web) = both_of(false, true);
    assert!(
        native.contains("warn.flow.sample") && native.contains("centroided"),
        "{native}"
    );
    assert_eq!(web, native);
}

#[test]
fn the_parameters_of_a_failure_are_recorded_as_in_execute() {
    let (native, web) = both_of(true, true);
    let tab = |p: &str| p[p.find("\"tab\":{").unwrap()..].to_string();
    assert!(tab(&native).contains("b.mzML"), "{native}");
    assert_eq!(tab(&web), tab(&native));
}

#[test]
fn the_route_refuses_what_it_cannot_read() {
    let r = Reporting {
        reports: Mutex::new(Vec::new()),
        tab_fails: false,
        rich: false,
    };
    execute(&parse(text().as_bytes()).unwrap(), &registry(), &r, 1).unwrap();
    let jobs = format!("[{}]", r.reports.into_inner().unwrap().join(","));
    let mut reg = Out::default();
    reg.raw("[]");
    let body = format!(
        "{{\"plan\":{},\"registry\":{},\"jobs\":{jobs}}}",
        Out::default().str(&text()).0,
        reg.0
    );
    // an unknown registry is an error, not a record
    assert!(route("prov", &body, &agent()).is_err());
    assert!(route("nothing", "{}", &agent()).is_err());
}

#[test]
fn the_record_names_the_commit_of_the_page() {
    let with = |c: &str| {
        let body = parse_json(format!("{{\"commit\":\"{c}\"}}").as_bytes()).unwrap();
        of_page(&agent(), &body).commit
    };
    let full = "0123456789abcdef0123456789abcdef01234567";
    assert_eq!(with(full).as_deref(), Some(full));
    assert_eq!(with("dev"), None);
    assert_eq!(of_page(&agent(), &Value::Obj(Vec::new())), agent());
}

#[test]
fn the_lost_of_an_index_is_recorded_as_its_warning_and_the_note_of_its_file() {
    let r = Reporting {
        reports: Mutex::new(Vec::new()),
        tab_fails: false,
        rich: false,
    };
    execute(&parse(text().as_bytes()).unwrap(), &registry(), &r, 1).unwrap();
    let reports = r.reports.into_inner().unwrap();
    let lost = r#"{"declared":12,"read":7,"cause":"warn.file.truncated"}"#;
    // the report of the page (`lost` of the index) and the one of a runner that says the same itself
    let with = |tail: &str| {
        let jobs: Vec<String> = reports
            .iter()
            .map(|j| match j.starts_with(r#"{"instance":"idx""#) {
                true => j.replacen(
                    "\"cached\":false}",
                    &format!("\"cached\":false,{tail}}}"),
                    1,
                ),
                false => j.clone(),
            })
            .collect();
        let (run, _) = record_jobs(
            text().as_bytes(),
            &registry(),
            &format!("[{}]", jobs.join(",")),
        )
        .unwrap();
        prov_json(&agent(), Some("p"), &run)
    };
    let page = with(&format!("\"lost\":{lost}"));
    let said = with(&format!(
        "\"warnings\":[\"warn.file.truncated\"],\"file\":{lost}"
    ));
    assert!(
        page.contains("warn.file.truncated") && page.contains("\"declared\":12"),
        "{page}"
    );
    assert_eq!(page, said);
    assert_ne!(page, with("\"x\":1"), "a report without lost says nothing");
}

#[test]
fn the_plan_of_the_route_has_the_hash_the_record_names() {
    let r = Reporting {
        reports: Mutex::new(Vec::new()),
        tab_fails: false,
        rich: false,
    };
    execute(&parse(text().as_bytes()).unwrap(), &registry(), &r, 1).unwrap();
    let jobs = format!("[{}]", r.reports.into_inner().unwrap().join(","));
    let (_, want) = record_jobs(text().as_bytes(), &registry(), &jobs).unwrap();
    // the text of the page is not the one `flow run` writes: the route gives the written one
    let body = format!("{{\"plan\":{}}}", Out::default().str(&text()).0);
    let got = route("plan", &body, &agent()).unwrap();
    assert_eq!(got, want);
    assert_ne!(got, text());
}

#[test]
fn a_link_without_t0_says_so() {
    let ask = |first: &str, time: Option<f64>| {
        let mut rows = vec![
            crate::samples::Sample::new("a.mzML", "", 1),
            crate::samples::Sample::new("b.mzML", "", 2),
        ];
        rows[0].kind = first.into();
        rows[1].set_time(time, "min");
        let samples = crate::samples::to_json(&rows);
        let mut body = Out::default();
        body.raw("{\"samples\":").str(&samples);
        body.raw(",\"names\":[\"a.mzML\",\"b.mzML\"]}");
        route("link_warnings", &body.0, &agent()).unwrap()
    };
    assert_eq!(ask("t0", Some(10.0)), "[]");
    assert_eq!(ask("blank", Some(10.0)), "[\"warn.flow.link.noT0\"]");
    let both = "[\"warn.flow.link.noT0\",\"warn.flow.link.noTimes\"]";
    assert_eq!(ask("blank", None), both);
}

#[test]
fn the_papers_of_a_step_are_in_the_record_of_a_registry_read_from_json() {
    let mut steps = registry();
    steps[1].references = vec![crate::step::Reference {
        doi: "10.1000/x",
        citation_key: "rossi2020made",
        note: "invented",
    }];
    let r = Reporting {
        reports: Mutex::new(Vec::new()),
        tab_fails: false,
        rich: false,
    };
    let native = execute(&parse(text().as_bytes()).unwrap(), &steps, &r, 1).unwrap();
    let reg = crate::step::json::registry_json(&steps);
    let jobs = format!("[{}]", r.reports.into_inner().unwrap().join(","));
    let plan = Out::default().str(&text()).0.clone();
    let body = format!("{{\"plan\":{plan},\"registry\":{reg},\"jobs\":{jobs}}}");
    let web = route("prov", &body, &agent()).unwrap();
    assert!(web.contains("\"references\":[\"rossi2020made\"]"), "{web}");
    let keys = |p: &str| p[p.find("\"references\"").unwrap()..].to_string();
    assert_eq!(keys(&web), keys(&prov_json(&agent(), None, &native)));
}
