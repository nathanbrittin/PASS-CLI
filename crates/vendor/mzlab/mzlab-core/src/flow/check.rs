//! Check of a whole plan against the step descriptors, before anything starts: unknown steps and versions, steps or algorithms that cannot run here,
//! parameters out of range, ports (types, conversions, cardinality, facets) and cycles. It returns every problem, not the first.

use super::canon::{canonical, effective};
use super::check_format::{file_format, format_fit};
use super::check_params::param_problems;
use super::order::{cyclic, plan_order};
use super::{Instance, Observed, Plan, Ref};
use crate::step::{find, DataType, Port, Status, Step, WrittenIf};

#[path = "check_names.rs"]
mod names;

/// Where the plan is going to run: a step with no module for it is refused (`err.flow.unavailable`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Platform {
    Native,
    Wasm,
}

impl Platform {
    pub fn name(self) -> &'static str {
        match self {
            Platform::Native => "native",
            Platform::Wasm => "wasm",
        }
    }
    /// The platform this build runs on.
    pub fn current() -> Platform {
        if cfg!(target_family = "wasm") {
            Platform::Wasm
        } else {
            Platform::Native
        }
    }
    fn runs(self, step: &Step) -> bool {
        match self {
            Platform::Native => step.runs_in.native,
            Platform::Wasm => step.runs_in.wasm.is_some(),
        }
    }
}

/// One thing wrong in a plan. `error_key` is an i18n key (`err.flow.*`) and `params` its values, as in `Error`; `port` is empty when the problem is not
/// about a port.
#[derive(Debug, Clone, PartialEq)]
pub struct Problem {
    pub instance: String,
    pub port: String,
    pub error_key: &'static str,
    pub params: Vec<(&'static str, String)>,
}

/// The shortest chain of registered conversion steps that turns `from` into `to` (empty when they are the same type); None when there is none.
pub fn conversion_path(registry: &[Step], from: DataType, to: DataType) -> Option<Vec<&Step>> {
    let mut seen = vec![(from, Vec::<&Step>::new())];
    let mut at = 0;
    while at < seen.len() {
        let (ty, path) = seen[at].clone();
        if ty == to {
            return Some(path);
        }
        for s in registry {
            if let Some((a, b)) = s.converts
                && a == ty
                && !seen.iter().any(|(t, _)| *t == b)
            {
                let mut p = path.clone();
                p.push(s);
                seen.push((b, p));
            }
        }
        at += 1;
    }
    None
}

pub(super) struct Ctx<'a> {
    plan: &'a Plan,
    registry: &'a [Step],
    platform: Platform,
    problems: Vec<Problem>,
}

/// A requirement is not met when something is known about the data and not all of what is required is in it (unknown = checked when the step starts).
fn misses<T, H>(want: &[T], have: &[H], has: impl Fn(&T, &[H]) -> bool) -> bool {
    !have.is_empty() && !want.iter().all(|w| has(w, have))
}

pub(super) fn add(
    c: &mut Ctx,
    i: &Instance,
    port: &str,
    key: &'static str,
    params: &[(&'static str, &str)],
) {
    let p = Problem {
        instance: i.id.clone(),
        port: port.to_string(),
        error_key: key,
        params: params.iter().map(|(k, v)| (*k, v.to_string())).collect(),
    };
    if !c.problems.contains(&p) {
        c.problems.push(p);
    }
}

fn step_of<'a>(c: &'a Ctx, i: &Instance) -> Option<&'a Step> {
    find(c.registry, &i.step).filter(|s| s.version == i.version)
}

/// The step, algorithm and preset an instance names; a problem for anything unknown or unavailable.
fn step_level(c: &mut Ctx, i: &Instance) -> Option<Step> {
    let Some(known) = find(c.registry, &i.step) else {
        add(c, i, "", "err.flow.step.unknown", &[("step", &i.step)]);
        return None;
    };
    if known.version != i.version {
        let (have, want) = (known.version.to_string(), i.version.to_string());
        add(
            c,
            i,
            "",
            "err.flow.step.version",
            &[("step", &i.step), ("version", &want), ("available", &have)],
        );
        return None;
    }
    let step = known.clone();
    if !c.platform.runs(&step) {
        add(
            c,
            i,
            "",
            "err.flow.unavailable",
            &[("step", &i.step), ("platform", c.platform.name())],
        );
    }
    match effective(i, &step) {
        Ok((Some(a), _)) if a.status == Status::Planned => {
            add(
                c,
                i,
                "",
                "err.flow.algorithm.unavailable",
                &[("step", &i.step), ("algorithm", a.id)],
            );
        }
        Ok(_) => {}
        Err(e) => {
            let value = e.params.first().map(|p| p.1.clone()).unwrap_or_default();
            let name = if e.key.ends_with("preset.unknown") {
                "preset"
            } else {
                "algorithm"
            };
            add(c, i, "", e.key, &[(name, &value)]);
        }
    }
    Some(step)
}

fn params(c: &mut Ctx, i: &Instance, step: &Step) {
    for p in param_problems(i, step) {
        if !c.problems.contains(&p) {
            c.problems.push(p);
        }
    }
}

/// The type a reference gives: of an input file (when declared) or of an output of another instance.
/// The type of a reference, whether it is a list, and its format when known (an input file: from its extension only).
fn source_type(
    c: &mut Ctx,
    i: &Instance,
    port: &Port,
    r: &Ref,
) -> Option<(DataType, bool, Option<&'static str>)> {
    match r {
        Ref::File(name) => {
            let Some(f) = c.plan.input(name) else {
                add(c, i, port.name, "err.flow.input.unknown", &[("ref", name)]);
                return None;
            };
            let ty = f.ty.as_deref().and_then(DataType::from_name)?;
            Some((ty, false, file_format(name)))
        }
        Ref::Out {
            instance,
            port: out,
        } => {
            let text = format!("{instance}.{out}");
            let Some(src) = c.plan.instance(instance) else {
                add(c, i, port.name, "err.flow.ref.unknown", &[("ref", &text)]);
                return None;
            };
            // an unknown step of the source is already a problem of the source
            let step = step_of(c, src)?;
            let Some(o) = step.outs.iter().find(|o| o.name == out) else {
                add(c, i, port.name, "err.flow.port.unknown", &[("ref", &text)]);
                return None;
            };
            if let Some(w) = o.written_if.as_ref().filter(|w| !written(src, step, w)) {
                let param = w
                    .param
                    .map(|(p, not)| format!("{p}={not}"))
                    .unwrap_or_default();
                let p = [
                    ("ref", text.as_str()),
                    ("input", w.input),
                    ("param", &param),
                ];
                add(c, i, port.name, "err.flow.port.unwritten", &p);
                return None;
            }
            Some((o.ty, o.many, o.format.or(o.ty.default_format())))
        }
    }
}

/// Does instance `src` of `step` write an output written only on `w`? An instance whose parameters cannot be resolved is a problem of its own: yes.
fn written(src: &Instance, step: &Step, w: &WrittenIf) -> bool {
    let wired = src.ins.iter().any(|(n, r)| n == w.input && !r.is_empty());
    let param_ok = w.param.is_none_or(|(name, not)| {
        canonical(src, step).map_or(true, |r| {
            r.params
                .iter()
                .find(|(k, _)| k == name)
                .and_then(|(_, v)| v.str())
                != Some(not)
        })
    });
    wired && param_ok
}

/// Whether the table of `r` was aligned in this plan: an output that hands a lineage on (`Port::lineage`), made by its step or passed from its table
/// inputs; a file never is. A source the check cannot follow (unknown, a cycle) is left to its own problems.
fn aligned_here(c: &Ctx, r: &Ref, depth: usize) -> bool {
    let Ref::Out { instance, port } = r else {
        return false;
    };
    let Some((src, step)) = c
        .plan
        .instance(instance)
        .and_then(|s| Some((s, step_of(c, s)?)))
    else {
        return true;
    };
    if depth > c.plan.steps.len() {
        return true;
    }
    if !step.outs.iter().any(|o| o.name == port && o.lineage) {
        return false;
    }
    let table = |p: &Port| p.ty == DataType::Table || p.accepts.contains(&DataType::Table);
    src.ins
        .iter()
        .filter(|(n, _)| step.ins.iter().any(|p| p.name == n && table(p)))
        .flat_map(|(_, refs)| refs)
        .all(|r| aligned_here(c, r, depth + 1))
}

/// An input file named by the plan whose `type` is not declared.
fn untyped_file(c: &Ctx, r: &Ref) -> bool {
    matches!(r, Ref::File(n) if c.plan.input(n).is_some_and(|f| f.ty.is_none()))
}

fn ports(c: &mut Ctx, i: &Instance, step: &Step, seen: &[Observed]) {
    for (name, refs) in &i.ins {
        let Some(port) = step.ins.iter().find(|p| p.name == name) else {
            add(c, i, name, "err.flow.port.unknown", &[("port", name)]);
            continue;
        };
        if !port.many && refs.len() > 1 {
            add(
                c,
                i,
                name,
                "err.flow.cardinality",
                &[("port", name), ("count", &refs.len().to_string())],
            );
        }
        for r in refs {
            let Some((ty, list, format)) = source_type(c, i, port, r) else {
                // a file with no declared type cannot be an index: it would fail only when the step runs
                if port.ty == DataType::Mzidx && untyped_file(c, r) {
                    add(
                        c,
                        i,
                        name,
                        "err.flow.type",
                        &[("from", "untyped"), ("to", "mzidx")],
                    );
                }
                continue;
            };
            if list && !port.many {
                add(
                    c,
                    i,
                    name,
                    "err.flow.cardinality",
                    &[("port", name), ("count", "many")],
                );
            }
            let fits = ty == port.ty || port.accepts.contains(&ty);
            if fits {
                format_fit(c, i, port, r, ty, format);
                if port.lineage && !aligned_here(c, r, 0) {
                    add(c, i, name, "err.flow.lineage", &[("step", step.id)]);
                }
            } else if conversion_path(c.registry, ty, port.ty).is_none() {
                add(
                    c,
                    i,
                    name,
                    "err.flow.type",
                    &[("from", ty.name()), ("to", port.ty.name())],
                );
            }
        }
    }
    for port in step.ins.iter().filter(|p| !p.optional) {
        if !i.ins.iter().any(|(n, r)| n == port.name && !r.is_empty()) {
            add(
                c,
                i,
                port.name,
                "err.flow.port.missing",
                &[("port", port.name)],
            );
        }
    }
    facets(c, i, step, seen);
}

fn facets(c: &mut Ctx, i: &Instance, step: &Step, seen: &[Observed]) {
    let have = observed(c, i, seen);
    // each value once, in the order the sources give them
    let list = |v: Vec<String>| {
        let mut once: Vec<String> = Vec::new();
        for x in v {
            if !once.contains(&x) {
                once.push(x);
            }
        }
        once.join("|")
    };
    for port in &step.ins {
        let want = &port.requires;
        // the refusal names the step, what it needs and what the data are
        let mut refuse = |facet: &str, want: String, have: String| {
            let p = [
                ("facet", facet),
                ("step", step.id),
                ("want", &want),
                ("have", &have),
            ];
            add(c, i, port.name, "err.flow.facet", &p);
        };
        if misses(&want.ms_levels, &have.ms_levels, |w, h| h.contains(w)) {
            let w = want.ms_levels.iter().map(u32::to_string).collect();
            let h = have.ms_levels.iter().map(u32::to_string).collect();
            refuse("ms_levels", list(w), list(h));
        }
        if misses(&want.polarity, &have.polarity, |w, h| {
            *w == 0 || h.contains(w)
        }) {
            let w = want.polarity.iter().map(i8::to_string).collect();
            let h = have.polarity.iter().map(i8::to_string).collect();
            refuse("polarity", list(w), list(h));
        }
        // a port takes data of any of the resolutions it lists: every resolution of the data must be one of them
        if !want.resolution.is_empty()
            && have
                .resolution
                .iter()
                .any(|h| !want.resolution.contains(&h.as_str()))
        {
            let w = want.resolution.iter().map(|x| x.to_string()).collect();
            refuse("resolution", list(w), list(have.resolution.clone()));
        }
    }
}

/// What is known of the data an instance reads: the union of its sources.
fn observed(c: &Ctx, i: &Instance, seen: &[Observed]) -> Observed {
    let mut o = Observed::default();
    for r in i.ins.iter().flat_map(|(_, r)| r) {
        let s = match r {
            Ref::File(n) => c.plan.input(n).map(|f| f.observed.clone()),
            Ref::Out { instance, .. } => c
                .plan
                .steps
                .iter()
                .position(|x| x.id == *instance)
                .map(|k| seen[k].clone()),
        };
        let s = s.unwrap_or_default();
        o.ms_levels.extend(s.ms_levels);
        o.polarity.extend(s.polarity);
        o.resolution.extend(s.resolution);
    }
    o
}

/// Every problem of `plan` for `platform`, in the order of the instances of the file (cycles last).
pub fn check(plan: &Plan, registry: &[Step], platform: Platform) -> Vec<Problem> {
    let mut c = Ctx {
        plan,
        registry,
        platform,
        problems: Vec::new(),
    };
    for (k, i) in plan.steps.iter().enumerate() {
        if plan.steps[..k].iter().any(|x| x.id == i.id) {
            add(&mut c, i, "", "err.flow.instance.duplicate", &[]);
        }
    }
    names::shared_names(&mut c);
    let order = plan_order(plan).unwrap_or_else(|_| (0..plan.steps.len()).collect());
    let mut seen = vec![Observed::default(); plan.steps.len()];
    let duplicates = std::mem::take(&mut c.problems);
    let mut by_instance: Vec<Vec<Problem>> = vec![Vec::new(); plan.steps.len()];
    for &k in &order {
        let i = &plan.steps[k];
        let before = c.problems.len();
        if let Some(step) = step_level(&mut c, i) {
            params(&mut c, i, &step);
            ports(&mut c, i, &step, &seen);
            // the resolution and the polarity of the series pass to everything made from it; the MS levels only to the outputs that still are scans
            let mut o = observed(&c, i, &seen);
            if !step
                .outs
                .iter()
                .any(|o| matches!(o.ty, DataType::Raw | DataType::Mzml | DataType::Mzidx))
            {
                o.ms_levels.clear();
            }
            seen[k] = o;
        }
        by_instance[k] = c.problems.split_off(before);
    }
    // report in the order of the file, not the order of the run
    let mut all: Vec<Problem> = duplicates
        .into_iter()
        .chain(by_instance.into_iter().flatten())
        .collect();
    crate::sortc::slice_by_key(&mut all, |p| {
        plan.steps.iter().position(|x| x.id == p.instance)
    });
    c.problems = all;
    for k in cyclic(plan) {
        let i = &plan.steps[k];
        add(&mut c, i, "", "err.flow.cycle", &[]);
    }
    c.problems
}
