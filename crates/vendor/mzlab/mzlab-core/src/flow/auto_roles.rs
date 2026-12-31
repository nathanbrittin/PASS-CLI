//! The roles of the files of a group and its `samples/1` list: the role and the time the user gave (`Facts`), else the one the name gives.

use super::auto::{split, Facts, Role};
use crate::readers::label::{labels, Member};
use crate::samples;

/// One sample of a container with several.
fn is_sample(f: &Facts) -> bool {
    f.samples > 1 && split(&f.name).1 > 0
}

/// The name each file has in the tables of the run: the label of its sample (`readers::label`, as `flow run` names the columns), else its own name.
fn columns(files: &[&Facts]) -> Vec<String> {
    let members: Vec<Member> = files
        .iter()
        .filter(|f| is_sample(f))
        .map(|f| Member {
            file: split(&f.name).0,
            id: split(&f.name).1,
            sample: &f.sample,
        })
        .collect();
    let mut made = labels(&members).into_iter().map(|(l, _)| l);
    let mut name = |f: &&Facts| {
        let label = if is_sample(f) { made.next() } else { None };
        label.unwrap_or_else(|| f.name.clone())
    };
    files.iter().map(&mut name).collect()
}

/// The roles of the files, never from the position: a name with no role word is a sample, marked doubtful. The samples of one container share its SHA-256,
/// which tells none of them, so `samples/1` finds them by name alone.
pub(super) fn roles(files: &[&Facts]) -> (Vec<samples::Sample>, Vec<Role>, Option<String>) {
    let named: Vec<(String, String, String)> = files
        .iter()
        .zip(columns(files))
        .map(|(f, column)| {
            let sha = if is_sample(f) { "" } else { &f.sha256 };
            (column, sha.to_string(), String::new())
        })
        .collect();
    let given: Vec<&str> = files.iter().map(|f| f.role.as_str()).collect();
    let mut list = Vec::new();
    let mut roles = Vec::new();
    for (f, mut p) in files
        .iter()
        .zip(samples::propose_with_roles(&named, &given))
    {
        if let Some(t) = f.time_min {
            samples::give_time(&mut p.sample, t);
        }
        let chosen = !f.role.is_empty() || f.time_min.is_some();
        let decided = chosen
            || p.positions
                .iter()
                .any(|x| matches!(x.field, "kind" | "blank_kind" | "time" | "concentration"));
        let role = p.sample.role().to_string();
        roles.push(Role {
            file: f.name.clone(),
            doubtful: role == "sample" && !decided,
            chosen,
            role,
        });
        p.sample.acquired = Some(f.acquired.clone()).filter(|t| !t.is_empty());
        list.push(p.sample);
    }
    let no_order = samples::Sample::follow_start(&mut list);
    // only a series with a blank or a QC beside other files has something to read along the order
    let reads = |r: &Role| matches!(r.role.as_str(), "blank" | "qc" | "pool");
    let note = no_order
        .filter(|_| roles.iter().any(reads) && !roles.iter().all(reads))
        .map(|(why, of)| order_note(why, &of));
    (list, roles, note)
}

/// The note of a group whose order of injection is not known: the files that hide it (at most three by name) and what the run leaves out.
fn order_note(why: &str, files: &[String]) -> String {
    let more = match files.len().saturating_sub(3) {
        0 => String::new(),
        n => format!(" and {n} more"),
    };
    let named = format!("{}{more}", files[..files.len().min(3)].join(", "));
    let reason = match why {
        "zone" => {
            format!("the start times of {named} do not say their time zone and the others do")
        }
        "equal" => format!("{named} have the same start time as another file"),
        _ => format!("no start time in {named}"),
    };
    format!("the order of injection is not known: {reason}. Carry-over and drift are not computed")
}

pub(super) fn role_notes(files: &[&Facts], roles: &[Role], notes: &mut Vec<String>) {
    match roles.iter().filter(|r| r.doubtful).count() {
        0 => {}
        1 => notes.push("1 file has no role or time in its name: it is read as a sample".into()),
        n => notes.push(format!(
            "{n} files have no role or time in their names: they are read as samples"
        )),
    }
    for (name, role) in columns(files).iter().zip(roles) {
        if let Some(signs) = samples::dose_signals(name) {
            let source = if role.chosen { "user input" } else { "name" };
            notes.push(format!(
                "{name}: saw {signs}, chose {} ({source})",
                role.role
            ));
        }
    }
}

#[cfg(test)]
#[path = "auto_name_tests.rs"]
mod tests;
