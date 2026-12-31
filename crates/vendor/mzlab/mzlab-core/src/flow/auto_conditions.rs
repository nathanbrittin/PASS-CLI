//! The conditions of a group without sampling times (`cnd`, `table.conditions`): which files belong together and which controls each condition has, proposed
//! from the names when the samples file gives no series. The proposal is written in the plan as the parameters the user can change (`cnd.conditions`,
//! `cnd.controls`), with `proposed`: the report and the notes say it. A series with times has its own steps and gets none of this unless an edit asks.

use super::Plan;
use crate::json::Value;
use crate::samples::Sample;

/// The instance of `table.conditions` in the presets.
pub(super) const ID: &str = "cnd";
/// More conditions than this in the names are the names of the samples, not a design.
const MOST: usize = 12;
/// Words of a name that say control and that the roles of `samples/1` do not read.
const CONTROL: [&str; 7] = [
    "untreated",
    "unirradiated",
    "nonirradiated",
    "unstressed",
    "unexposed",
    "undegraded",
    "undosed",
];
/// Words of a role: they say nothing of the condition the control belongs to.
const ROLE: [&str; 11] = [
    "dark",
    "buio",
    "adsorption",
    "control",
    "ctrl",
    "darkcontrol",
    "darkctrl",
    "blank",
    "blk",
    "procedure",
    "t0",
];

fn is_control(s: &Sample) -> bool {
    matches!(s.role(), "t0" | "blank" | "dark")
}

/// The words of a file name without the number of the replicate at the end and the numbers of the sequence at the start.
fn words(file: &str) -> Vec<String> {
    let (stem, ..) = crate::project::guess_sample(file);
    let sep = |c: char| c.is_whitespace() || "_-.()".contains(c);
    let mut w: Vec<String> = stem
        .split(sep)
        .filter(|t| !t.is_empty())
        .map(String::from)
        .collect();
    let number = |t: &str| t.bytes().all(|b| b.is_ascii_digit());
    let replicate = |t: &str| {
        let low = t.to_lowercase();
        ["replicate", "repl", "rep", "r"].iter().any(|p| {
            low.strip_prefix(p)
                .is_some_and(|n| number(n) && (*p != "r" || !n.is_empty()))
        })
    };
    if w.len() > 1 && w.last().is_some_and(|t| number(t)) {
        w.pop();
    }
    if w.len() > 1 && w.last().is_some_and(|t| replicate(t)) {
        w.pop();
    }
    let first = w.iter().position(|t| !number(t)).unwrap_or(0);
    w.drain(..first);
    w
}

fn same(a: &[String], b: &[String]) -> bool {
    a.len() == b.len() && a.iter().zip(b).all(|(a, b)| a.eq_ignore_ascii_case(b))
}

/// The name of a file as a pattern of `cnd.conditions`: the signs of its syntax become `?`.
fn pattern(file: &str) -> String {
    file.trim().replace([',', ';', '=', '*'], "?")
}

/// Takes away the words every condition ends with (`_pos`, the name of a method), also from the controls: they say nothing of the condition.
fn trim_ends(found: &mut [(Vec<String>, Vec<usize>)], controls: &mut [(usize, Vec<String>)]) {
    while let Some(end) = found.first().and_then(|c| c.0.last()).cloned() {
        let ends = |w: &Vec<String>| w.last().is_some_and(|t| t.eq_ignore_ascii_case(&end));
        if found.len() < 2 || !found.iter().all(|c| c.0.len() > 1 && ends(&c.0)) {
            return;
        }
        for c in found.iter_mut() {
            c.0.pop();
        }
        for c in controls.iter_mut().filter(|c| ends(&c.1)) {
            c.1.pop();
        }
    }
}

/// The value of `conditions` or `controls` with the names `keep` says yes to, and the other names. A condition without files goes too.
fn only(key: &str, value: &str, keep: &dyn Fn(&str) -> bool) -> (String, Vec<String>) {
    let split = |names: &str| -> (Vec<String>, Vec<String>) {
        let names = names.split(',').map(str::trim).filter(|n| !n.is_empty());
        names.map(String::from).partition(|n| keep(n))
    };
    if key == "controls" {
        let (kept, gone) = split(value);
        return (kept.join(","), gone);
    }
    let (mut parts, mut gone) = (Vec::new(), Vec::new());
    for part in value.split(';').filter(|p| !p.trim().is_empty()) {
        // a part without `=` is an error the step explains
        let Some((name, files)) = part.split_once('=') else {
            parts.push(part.to_string());
            continue;
        };
        let (kept, lost) = split(files);
        gone.extend(lost);
        if !kept.is_empty() {
            parts.push(format!("{}={}", name.trim(), kept.join(",")));
        }
    }
    (parts.join(";"), gone)
}

/// `only` on the parameters of a step; the names that went.
fn prune(params: &mut [(String, Value)], keep: &dyn Fn(&str) -> bool) -> Vec<String> {
    let mut gone = Vec::new();
    for (key, value) in params.iter_mut() {
        if let ("conditions" | "controls", Some(v)) = (key.as_str(), value.str()) {
            let (kept, lost) = only(key, v, keep);
            gone.extend(lost);
            *value = Value::Str(kept);
        }
    }
    gone
}

/// Takes the files `gone` out of the conditions of a plan that is not compiled again (`batch_own`).
pub(super) fn without(plan: &mut Plan, gone: &[String]) {
    let gone: Vec<String> = gone.iter().map(|f| pattern(f)).collect();
    let steps = plan.steps.iter_mut();
    for s in steps.filter(|s| s.step == "table.conditions") {
        prune(&mut s.params, &|n| !gone.iter().any(|g| g == n));
        s.params.retain(|(k, v)| {
            !(matches!(k.as_str(), "conditions" | "controls") && v.str() == Some(""))
        });
    }
}

/// Whether a file of the group has this name, with `*` and `?`.
fn answers(name: &str, list: &[Sample]) -> bool {
    let chars = |s: &str| -> Vec<char> { crate::project::stem(s).to_lowercase().chars().collect() };
    let pat = chars(name);
    list.iter()
        .any(|s| crate::glob::glob(&pat, &chars(&s.file)))
}

/// An edit goes to every group of the batch: each keeps the files it has. The conditions and the controls the user wrote, without the files of the other groups; `None` when nothing of them is about this group.
fn given(params: &mut Vec<(String, Value)>, list: &[Sample]) -> (bool, Option<String>) {
    let gone = prune(params, &|n| answers(n, list));
    let empty = |v: &Value| v.str() == Some("");
    params.retain(|(k, v)| k != "controls" || !empty(v));
    let any = !params.iter().any(|(k, v)| k == "conditions" && empty(v));
    let note = format!(
        "the conditions name files this group does not have: {}",
        gone.join(", ")
    );
    (any, (!gone.is_empty()).then_some(note))
}

struct Proposal {
    conditions: String,
    controls: String,
    /// Whether there is more to say than each file says alone: a control, or replicates.
    control: bool,
    replicates: bool,
}

fn proposal(list: &[Sample]) -> Proposal {
    let mut controls: Vec<(usize, Vec<String>)> = Vec::new();
    let mut more = Vec::new();
    let mut found: Vec<(Vec<String>, Vec<usize>)> = Vec::new();
    for (i, s) in list.iter().enumerate() {
        let said = |t: &String| CONTROL.contains(&t.to_lowercase().as_str());
        let mut w = words(&s.file);
        let unsaid = s.role() == "sample" && w.iter().any(said);
        if is_control(s) || unsaid {
            if unsaid {
                more.push(pattern(&s.file));
            }
            w.retain(|t| !said(t) && !ROLE.contains(&t.to_lowercase().as_str()));
            controls.push((i, w));
        } else if s.role() == "sample" {
            match found.iter_mut().find(|c| same(&c.0, &w)) {
                Some(c) => c.1.push(i),
                None => found.push((w, vec![i])),
            }
        }
    }
    trim_ends(&mut found, &mut controls);
    // the words every condition starts with name the study, not the condition
    let shared = (0..)
        .take_while(|&k| {
            let first = found.first().map(|c| &c.0);
            found.len() > 1
                && first.is_some_and(|f| {
                    found.iter().all(|c| {
                        c.0.len() > k + 1 && f.len() > k + 1 && c.0[k].eq_ignore_ascii_case(&f[k])
                    })
                })
        })
        .count();
    let one = found.len() < 2 || found.len() > MOST;
    let mut parts = Vec::new();
    for (w, files) in found.iter().filter(|_| !one) {
        // a control whose words start the name of a condition belongs to it: `PE_dark` to `PE_light` and to `PE_light_acid`
        let own = |c: &&(usize, Vec<String>)| {
            c.1.len() > shared && c.1.len() <= w.len() && same(&c.1, &w[..c.1.len()])
        };
        let mine = controls.iter().filter(own).map(|c| c.0);
        let names: Vec<String> = files
            .iter()
            .copied()
            .chain(mine)
            .map(|i| pattern(&list[i].file))
            .collect();
        parts.push(format!(
            "{}={}",
            w[shared..].join(" ").replace(['=', ';'], " "),
            names.join(",")
        ));
    }
    Proposal {
        conditions: parts.join(";"),
        controls: more.join(","),
        control: !controls.is_empty(),
        replicates: !one && found.iter().any(|c| c.1.len() > 1),
    }
}

/// Fills the conditions of `cnd`, or takes the step out of a group that has nothing to compare. A note says what was proposed, or why an edit has no effect.
pub(super) fn settle(plan: &mut Plan, list: &[Sample]) -> Option<String> {
    let at = plan.steps.iter().position(|s| s.id == ID)?;
    let params = &mut plan.steps[at].params;
    let has = |p: &[(String, Value)], k: &str| p.iter().any(|(n, _)| n == k);
    let asked = !params.is_empty();
    let (any, away) = given(params, list);
    if any && has(params, "conditions") {
        return away;
    }
    if !any {
        plan.steps.remove(at);
        return away;
    }
    let treated = || list.iter().filter(|s| s.role() == "sample");
    let series = treated().any(|s| !s.series.is_empty());
    let timed = treated().any(|s| s.time_min.is_some());
    if treated().count() > 0 && (series || timed) {
        // a series with times has its own steps; the step reads the series of the samples file by itself
        if !asked && timed {
            plan.steps.remove(at);
        }
        return None;
    }
    let p = proposal(list);
    if treated().count() == 0 || !(p.control || p.replicates || has(params, "controls")) {
        plan.steps.remove(at);
        return asked.then(|| {
            "the comparison of the conditions is left out: this group has no control and no replicates".to_string()
        });
    }
    let mut said = Vec::new();
    for (key, value) in [("conditions", p.conditions), ("controls", p.controls)] {
        if !value.is_empty() && !has(params, key) {
            said.push(format!("{key} {value}"));
            params.push((key.into(), Value::Str(value)));
        }
    }
    if said.is_empty() {
        return None;
    }
    params.push(("proposed".into(), Value::Bool(true)));
    Some(format!(
        "proposed from the file names, not confirmed: {}",
        said.join("; ")
    ))
}

#[cfg(test)]
#[path = "auto_conditions_tests.rs"]
mod tests;
