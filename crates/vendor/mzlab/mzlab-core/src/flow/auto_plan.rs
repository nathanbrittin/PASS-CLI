//! The plan of one group of `flow auto`: the steps of the preset with the placeholders filled, the edits of the user applied, the check against the
//! descriptors, and the list of values with their origin.

use super::auto::{Decision, Facts, Group, Options, PresetDef};
use super::auto_roles::roles;
use super::auto_rows::{self, refs, wanted};
use super::auto_tp::{self, Parent};
use super::{apply_sets, check, parse, Plan, Platform, Ref};
use crate::budget::sha256_hex;
use crate::error::Result;
use crate::json::{Out, Value};
use crate::samples;
use crate::step::Step;

fn text(v: &Value) -> String {
    super::value_text(v)
}

/// The inputs of the plan: the files, the sample list, the libraries, the suspect lists and the regulatory lists, as `mzflow/2` writes them.
fn inputs(members: &[&Facts], samples_sha: &str, opts: &Options, pol: i8, extra: &str) -> String {
    let mut o = Out::default();
    o.raw("[");
    for (k, f) in members.iter().enumerate() {
        o.raw(if k > 0 { "," } else { "" })
            .raw("{\"name\":")
            .str(&f.name);
        if !f.sha256.is_empty() {
            o.raw(",\"sha256\":").str(&f.sha256);
        }
        if let Some(b) = f.bytes {
            o.raw(",\"bytes\":").num(b as f64);
        }
        o.raw(",\"type\":")
            .str(if f.kind == "mzml" { "mzml" } else { "raw" });
        let mut facets = Vec::new();
        if !f.resolution.is_empty() {
            facets.push(format!("\"resolution\":[\"{}\"]", f.resolution));
        }
        if pol != 0 {
            facets.push(format!("\"polarity\":[{pol}]"));
        }
        if !facets.is_empty() {
            o.raw(&format!(",\"facets\":{{{}}}", facets.join(",")));
        }
        o.raw("}");
    }
    o.raw(",{\"name\":\"samples.json\",\"type\":\"samples\",\"sha256\":")
        .str(samples_sha)
        .raw("}");
    let lists = opts.libraries.iter().chain(&opts.suspects);
    for l in lists.chain(&opts.lists) {
        o.raw(",{\"name\":").str(&l.name);
        if !l.sha256.is_empty() {
            o.raw(",\"sha256\":").str(&l.sha256);
        }
        o.raw(",\"type\":\"library\"}");
    }
    o.raw(extra).raw("]");
    o.0
}

/// The readings of Waters functions the user set in these files: said once when every file has the same, else each with the name of its file.
fn functions_of(members: &[&Facts]) -> String {
    let first = members.first().map_or("", |f| f.functions.as_str());
    if members.iter().all(|f| f.functions == first) {
        return first.to_string();
    }
    let one = |f: &&Facts| {
        let mut list = crate::functions::parse(&f.functions).unwrap_or_default();
        list.iter_mut().for_each(|c| c.file = Some(f.name.clone()));
        crate::functions::text(&list)
    };
    let all: Vec<String> = members.iter().map(one).filter(|t| !t.is_empty()).collect();
    all.join(",")
}

/// What the user chose for the reading of these files, as the params of a step that reads them.
fn choices_of(step: &str, members: &[&Facts]) -> Vec<(String, Value)> {
    let id = step.split('@').next().unwrap_or("");
    let states = members
        .iter()
        .map(|f| (f.name.as_str(), f.lock_mass.as_str()));
    let (mut functions, mut lock) = (String::new(), String::new());
    if id == "index.mzidx" {
        functions = functions_of(members);
    }
    if ["index.mzidx", "spectra.centroid", "convert.mzml"].contains(&id) {
        lock = crate::lock_mass::of_files(states);
    }
    let all = [("functions", functions), ("lock_mass", lock)];
    let set = all.into_iter().filter(|p| !p.1.is_empty());
    set.map(|(k, v)| (k.to_string(), Value::Str(v))).collect()
}

/// The `mzflow/2` text of the preset for these files.
fn plan_text(
    def: &PresetDef,
    members: &[&Facts],
    samples_sha: &str,
    pol: i8,
    opts: &Options,
    tp: &auto_tp::Chain,
) -> String {
    let acq = super::auto::lead(members).acquisition.as_str();
    let mut o = Out::default();
    o.raw("{\"format\":\"mzflow/2\",\"inputs\":")
        .raw(&inputs(members, samples_sha, opts, pol, &tp.input))
        .raw(",\"steps\":[");
    let mut made: Vec<&str> = Vec::new();
    for s in &def.steps {
        let when = s.get("when").and_then(|v| v.str());
        let g = |k: &str| s.get(k).and_then(|v| v.str()).unwrap_or("");
        if !wanted(when, acq, opts, auto_rows::asked(&opts.sets, g("id"))) {
            continue;
        }
        o.raw(if made.is_empty() { "" } else { "," })
            .raw("{\"id\":")
            .str(g("id"))
            .raw(",\"step\":")
            .str(g("step"));
        made.push(g("id"));
        if !g("preset").is_empty() {
            o.raw(",\"preset\":").str(g("preset"));
        }
        o.raw(",\"in\":{");
        let ins = match s.get("in") {
            Some(Value::Obj(m)) => m.as_slice(),
            _ => &[],
        };
        let given = ins.iter().filter_map(|(port, r)| {
            let r = auto_rows::given(r.str().unwrap_or(""), &made)?;
            let list = refs(r, members, opts);
            (!list.is_empty()).then_some((port, list))
        });
        for (k, (port, list)) in given.enumerate() {
            o.raw(if k > 0 { "," } else { "" }).str(port).raw(":[");
            for (i, x) in list.iter().enumerate() {
                o.raw(if i > 0 { "," } else { "" }).str(x);
            }
            o.raw("]");
        }
        o.raw("}");
        let mut ps: Vec<(String, Value)> = choices_of(g("step"), members);
        if let Some(Value::Obj(own)) = s.get("params") {
            ps.extend(own.iter().map(|(k, v)| (k.to_string(), v.clone())));
        }
        if !ps.is_empty() || s.get("params").is_some() {
            o.raw(",\"params\":{");
            for (k, (name, v)) in ps.iter().enumerate() {
                let v = if v.str() == Some("@polarity") {
                    Value::Num(f64::from(pol))
                } else {
                    v.clone()
                };
                o.raw(if k > 0 { "," } else { "" })
                    .str(name)
                    .raw(":")
                    .raw(&text(&v));
            }
            o.raw("}");
        }
        o.raw("}");
    }
    o.raw(&tp.steps).raw("]}");
    o.0
}

/// Every value the plan carries beyond the defaults, and the parameters the step measures itself.
fn decisions(
    plan: &Plan,
    reg: &[Step],
    def: &PresetDef,
    sets: &[String],
    pol_why: &str,
) -> Vec<Decision> {
    let mut out = Vec::new();
    for inst in &plan.steps {
        instance_decisions(&mut out, inst, reg, def, sets);
    }
    for d in &mut out {
        if d.origin == "group" && d.param == "polarity" {
            d.reason = pol_why.into();
        }
    }
    out
}

fn decision(
    inst: &str,
    param: &str,
    value: String,
    unit: &str,
    origin: &'static str,
    reason: String,
) -> Decision {
    Decision {
        instance: inst.into(),
        param: param.into(),
        value,
        unit: unit.into(),
        origin,
        reason,
    }
}

/// The values of one instance.
fn instance_decisions(
    out: &mut Vec<Decision>,
    inst: &super::Instance,
    reg: &[Step],
    def: &PresetDef,
    sets: &[String],
) {
    let Some(step) = reg
        .iter()
        .find(|s| s.id == inst.step && s.version == inst.version)
    else {
        return;
    };
    let unit_of = |name: &str| {
        step.params
            .iter()
            .chain(step.algorithms.iter().flat_map(|a| a.params.iter()))
            .find(|p| p.name == name)
            .and_then(|p| p.unit)
            .unwrap_or("")
            .to_string()
    };
    let edited = |name: &str| {
        sets.iter()
            .any(|s| s.starts_with(&format!("{}.{name}=", inst.id)))
    };
    preset_decisions(out, inst, step, &unit_of, &edited);
    for (name, v) in &inst.params {
        if out
            .iter()
            .any(|d| d.instance == inst.id && d.param == *name)
        {
            continue;
        }
        let (origin, reason) =
            if edited(name) || ["functions", "lock_mass"].contains(&name.as_str()) {
                ("edit", "set by the user".to_string())
            } else if name == "polarity" {
                ("group", "polarity of the files of the group".to_string())
            } else {
                ("recipe", format!("preset {} of flow auto", def.id))
            };
        out.push(decision(
            &inst.id,
            name,
            text(v),
            &unit_of(name),
            origin,
            reason,
        ));
    }
    let measured: Vec<_> = step
        .params
        .iter()
        .filter(|p| {
            p.estimate
                && !out
                    .iter()
                    .any(|d: &Decision| d.instance == inst.id && d.param == p.name)
        })
        .collect();
    for p in measured {
        out.push(decision(
            &inst.id,
            p.name,
            "measured at the run".into(),
            p.unit.unwrap_or(""),
            "estimate",
            format!(
                "{} measures it from each file; a value you write wins",
                inst.step
            ),
        ));
    }
}

/// The values the preset of a step writes.
fn preset_decisions(
    out: &mut Vec<Decision>,
    inst: &super::Instance,
    step: &Step,
    unit_of: &dyn Fn(&str) -> String,
    edited: &dyn Fn(&str) -> bool,
) {
    if let Some(pid) = &inst.preset
        && let Some(p) = step.presets.iter().find(|p| p.id == pid)
    {
        for (name, v) in &p.params {
            let (origin, reason) = if edited(name) {
                ("edit", "set by the user".to_string())
            } else {
                ("recipe", format!("preset {pid} of {}: {}; features.estimate proposes values from the files, a value you write wins", inst.step, p.evidence))
            };
            let value = inst
                .params
                .iter()
                .find(|(k, _)| k == name)
                .map_or_else(|| text(v), |(_, v)| text(v));
            out.push(decision(
                &inst.id,
                name,
                value,
                &unit_of(name),
                origin,
                reason,
            ));
        }
    }
}

/// The TP chain of a group, when the caller asked for one.
fn chain_of(
    tp: Option<&Parent>,
    opts: &Options,
    members: &[&Facts],
    pol: i8,
    list: &[samples::Sample],
) -> Option<auto_tp::Chain> {
    match (tp, &opts.tp) {
        (Some(p), Some(req)) => Some(auto_tp::chain_of(
            req,
            p,
            super::auto::lead(members),
            pol,
            list,
        )),
        _ => None,
    }
}

/// The steps that read every scan, or the polarity most scans have, when the plan writes none: in a file of both they take the one of the group.
fn write_polarity(plan: &mut Plan, pol: i8) {
    let words = |pos: &str, neg: &str| Value::Str(if pol < 0 { neg } else { pos }.into());
    for inst in &mut plan.steps {
        let v = match inst.step.as_str() {
            "features.estimate" => Value::Num(f64::from(pol)),
            "features.group" => words("positive", "negative"),
            "features.union" => words("+", "-"), // to the targets, and `quant.targets` reads the scans of each target's polarity
            _ => continue,
        };
        if pol != 0 && !inst.params.iter().any(|(k, _)| k == "polarity") {
            inst.params.push(("polarity".into(), v));
        }
    }
}

/// The group: plan, samples, roles, decisions and the problems of the check.
pub(super) fn group(
    id: &str,
    (def, why): (&PresetDef, &str),
    members: &[&Facts],
    pol: i8,
    opts: &Options,
    tp: Option<&Parent>,
    reg: &[Step],
) -> Result<Group> {
    let (list, roles_list, no_order) = roles(members);
    let samples_json = samples::to_json(&list);
    let sha = sha256_hex(samples_json.as_bytes());
    let chain = chain_of(tp, opts, members, pol, &list);
    let none = auto_tp::Chain::default();
    let mut plan = parse(
        plan_text(
            def,
            members,
            &sha,
            pol,
            opts,
            chain.as_ref().unwrap_or(&none),
        )
        .as_bytes(),
    )?;
    if members.iter().any(|f| f.mixed) {
        write_polarity(&mut plan, pol);
    }
    let mine = sets_of_plan(&plan, &opts.sets);
    apply_sets(&mut plan, reg, &mine)?;
    let mut notes = auto_rows::settle(&mut plan, &list);
    let problems = check(&plan, reg, Platform::Native)
        .into_iter()
        .map(|p| (p.instance, p.error_key.to_string()))
        .collect();
    notes.extend(given_notes(&plan, def, members, opts));
    super::auto_roles::role_notes(members, &roles_list, &mut notes);
    notes.extend(no_order);
    if let Some(f) = members
        .iter()
        .find(|f| f.samples > 1 && !f.name.contains('@'))
    {
        notes.push(format!(
            "{} holds {} samples: only the first is planned",
            f.name, f.samples
        ));
    }
    if let Some(c) = &chain {
        notes.extend(c.notes.iter().cloned());
    }
    let (pol_why, pol_note) = polarity_of(members, pol);
    notes.extend(pol_note);
    let decisions = decisions(&plan, reg, def, &opts.sets, &pol_why);
    let first = super::auto::lead(members);
    Ok(Group {
        id: id.into(),
        files: members.iter().map(|f| f.name.clone()).collect(),
        acquisition: first.acquisition.clone(),
        resolution: first.resolution.clone(),
        polarity: pol,
        lc: first.lc.clone(),
        preset: def.id.clone(),
        reason: why.into(),
        plan,
        samples_json,
        roles: roles_list,
        decisions,
        notes,
        tp: chain.map(|c| c.info),
        problems,
    })
}

/// Why the group has its polarity, and the note when a file of it declares none.
fn polarity_of(members: &[&Facts], pol: i8) -> (String, Option<String>) {
    let from = |w: &str| {
        members
            .iter()
            .filter(|f| f.polarity_from == w)
            .map(|f| f.name.as_str())
            .collect::<Vec<_>>()
    };
    // a list of transitions has no polarity to choose
    let (ei, user) = if pol == 0 {
        (vec![], vec![])
    } else {
        (from("ei"), from("user"))
    };
    let sign = if pol < 0 { "negative" } else { "positive" };
    let why = match (user.is_empty(), ei.is_empty()) {
        (false, _) => format!("the files declare no polarity: {sign} is the answer of the user"),
        (_, false) => "the files declare no polarity: positive is deduced from electron ionization, which makes positive ions".into(),
        _ => return ("polarity of the files of the group".into(), None),
    };
    let names = if user.is_empty() { ei } else { user };
    let note = (names.len() < members.len()).then(|| format!("{why} ({})", names.join(", ")));
    (why.clone(), Some(note.unwrap_or(why)))
}

/// What the group does without a library, or why no step of its plan reads the one given.
fn library_note(plan: &Plan, def: &PresetDef, acq: &str, opts: &Options) -> Option<String> {
    let is_library =
        |r: &Ref| matches!(r, Ref::File(n) if opts.libraries.iter().any(|l| l.name == *n));
    let mut read = plan.steps.iter().flat_map(|s| &s.ins).flat_map(|(_, r)| r);
    let when = |s: &Value| s.get("when").and_then(|v| v.str()) == Some("ms2+library");
    let has_step = def.steps.iter().any(when);
    if opts.libraries.is_empty() {
        let left_out = has_step && wanted(Some("ms2"), acq, opts, false);
        return left_out
            .then(|| "no library given: the match of the spectra is left out".to_string());
    }
    if read.any(is_library) {
        return None;
    }
    Some(match has_step {
        true => "the library is not used: these files have no MS2 spectra to match".to_string(),
        false => format!(
            "the library is not used: preset {} has no library search",
            def.id
        ),
    })
}

/// What the plan does not read of the libraries and the lists the user gave.
fn given_notes(plan: &Plan, def: &PresetDef, members: &[&Facts], opts: &Options) -> Vec<String> {
    let acquisition = &super::auto::lead(members).acquisition;
    let notes = [
        library_note(plan, def, acquisition, opts),
        suspects_note(plan, def, opts),
        lists_note(plan, opts),
    ];
    notes.into_iter().flatten().collect()
}

/// Why no step of the plan reads the suspect lists the user gave.
fn suspects_note(plan: &Plan, def: &PresetDef, opts: &Options) -> Option<String> {
    let searched = plan.steps.iter().any(|s| s.step == "screen.suspects");
    (!opts.suspects.is_empty() && !searched).then(|| {
        format!(
            "the suspect list is not used: preset {} has no suspect search",
            def.id
        )
    })
}

/// Why no step of the plan reads the regulatory lists the user gave: they are looked up by the InChIKey of a name, and only the match with a library gives one.
fn lists_note(plan: &Plan, opts: &Options) -> Option<String> {
    let read = plan.steps.iter().any(|s| s.step == "annot.regulatory");
    (!opts.lists.is_empty() && !read).then(|| {
        "the regulatory lists are not used: no compound of this group gets a name from a library"
            .to_string()
    })
}

/// The edits of the options whose step this plan holds; `compile` says so when no group holds the step.
fn sets_of_plan(plan: &Plan, sets: &[String]) -> Vec<String> {
    sets.iter()
        .filter(|s| {
            s.split_once('.')
                .is_some_and(|(i, _)| plan.steps.iter().any(|x| x.id == i))
        })
        .cloned()
        .collect()
}
