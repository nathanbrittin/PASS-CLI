//! The optional row filter of `flow auto` (`when: set` in the presets): two switches of the user, "drop what the blank shows" (`flt.blank_ratio`) and "keep the
//! rows that repeat in the QC files" (`flt.qc_cv_max`), and the other rules of `table.filter`. A rule a group cannot judge (no blank, too few QC files)
//! is left out of that group and said in a note: the step would stop and take the table export with it. Also what a step of a preset reads and when it is there.

use super::auto::{Facts, Library, Options};
use super::{Plan, Ref};
use crate::json::Value;
use crate::samples::Sample;

/// The instance of the filter in the presets.
const ID: &str = "flt";
/// The instance of `table.trend` in the presets.
const TREND: &str = "trd";
/// The instance of `table.plausible` in the presets.
const VALUES: &str = "pls";
/// The steps of every preset that a group can leave out.
pub(super) const LEFT_OUT: [&str; 3] = [ID, TREND, super::auto_conditions::ID];
/// The same filter on the table of the products (`also_products`).
const PRODUCTS: &str = "tpv";
/// The QC files `table.filter` asks for when the plan writes no `qc_min_files`.
const QC_MIN: f64 = 3.0;

/// Do the edits name this step?
pub(super) fn asked(sets: &[String], id: &str) -> bool {
    sets.iter()
        .any(|s| s.split_once('.').is_some_and(|(i, _)| i == id))
}

/// A reference of the preset: `@files`, `@samples`, `@libraries`, `@suspects`, `@lists` (the regulatory package), `@lists+` (the lists after it), `inst.port`, or `flt.table|inst.port` (the filter when the edits ask for it).
pub(super) fn refs(r: &str, members: &[&Facts], opts: &Options) -> Vec<String> {
    let names = |l: &[Library]| l.iter().map(|l| format!("file:{}", l.name)).collect();
    match r {
        "@files" => members.iter().map(|f| format!("file:{}", f.name)).collect(),
        "@samples" => vec!["file:samples.json".into()],
        "@libraries" => names(&opts.libraries),
        "@suspects" => names(&opts.suspects),
        "@lists" => names(&opts.lists[..opts.lists.len().min(1)]),
        "@lists+" => names(opts.lists.get(1..).unwrap_or_default()),
        other => match other.split_once('|') {
            Some((first, _)) if asked(&opts.sets, ID) => vec![first.into()],
            Some((_, plain)) => vec![plain.into()],
            None => vec![other.into()],
        },
    }
}

/// The reference of an input the step can do without (`?inst.port`, or `?a.port|b.port`: the first one made): none when the plan did not make that step.
pub(super) fn given<'a>(r: &'a str, made: &[&str]) -> Option<&'a str> {
    match r.strip_prefix('?') {
        Some(r) => r
            .split('|')
            .find(|r| made.contains(&r.split('.').next().unwrap_or(""))),
        None => Some(r),
    }
}

/// Does the step of the preset belong to this group (`when`: `ms2`, `ms2+library`, `ms2+bkg` = MS2 files and the background step was asked, `ms2+formulas` = formulas asked of MS2 files, `lists` = a library and a regulatory list, `suspects` = a list was given, `identified` = a library, a list
/// or the formulas say something of the rows, `set` = an edit names it)?
pub(super) fn wanted(when: Option<&str>, acq: &str, opts: &Options, set: bool) -> bool {
    let ms2 = matches!(acq, "dda" | "ms2-targeted" | "epi" | "dia");
    let (library, suspects) = (ms2 && !opts.libraries.is_empty(), !opts.suspects.is_empty());
    match when {
        // `conditions`: `auto_conditions::settle` takes it out again where there is nothing to compare
        None | Some("conditions") => true,
        Some("ms2") => ms2,
        Some("ms2+library") => library,
        // the MS2 spectra of the rows, only for the published fragments of the background step the user added
        Some("ms2+bkg") => ms2 && asked(&opts.sets, "bkg"),
        Some("lists") => library && !opts.lists.is_empty(),
        Some("suspects") => suspects,
        Some("ms2+formulas") => ms2 && asked(&opts.sets, "frm"),
        Some("identified") => library || suspects || asked(&opts.sets, "frm"),
        Some("set") => set,
        Some(_) => false,
    }
}

/// Is there a series with two times (a time zero counts as one)? Without it `table.trend` has nothing to follow.
fn two_times(list: &[Sample]) -> bool {
    let timed = |s: &&Sample| s.role() == "sample" && s.time_min.is_some();
    list.iter().filter(timed).any(|a| {
        list.iter().any(|b| match b.role() {
            "t0" => b.group.is_empty() || b.group == a.group,
            _ => timed(&b) && b.group == a.group && b.time_min != a.time_min,
        })
    })
}

/// With a molecule the trend and the check of the values read the table of `tp.link`, which numbers its rows again and adds some: it is the table the page shows.
fn read_products(plan: &mut Plan) {
    if !plan.steps.iter().any(|s| s.id == "tpl") {
        return;
    }
    let (moved, mut kept): (Vec<_>, Vec<_>) = std::mem::take(&mut plan.steps)
        .into_iter()
        .partition(|s| [TREND, VALUES].contains(&s.id.as_str()));
    kept.extend(moved.into_iter().map(|mut s| {
        for (_, r) in s.ins.iter_mut().filter(|(p, _)| p == "table") {
            *r = vec![Ref::Out {
                instance: "tpl".into(),
                port: "tp".into(),
            }];
        }
        s
    }));
    plan.steps = kept;
}

/// Takes out of the plan the trend of a group without two times, and says so: the step would stop and leave the group partial.
fn settle_trend(plan: &mut Plan, list: &[Sample]) -> Option<String> {
    let at = plan.steps.iter().position(|s| s.id == TREND)?;
    (!two_times(list)).then(|| {
        plan.steps.remove(at);
        "the trend is left out: it needs samples of this group at two times or more".to_string()
    })
}

/// Takes out of the plan the rules this group cannot judge, then the filter itself when no rule is left. The notes say why. The rules left also go to the table of the products.
pub(super) fn settle(plan: &mut Plan, list: &[Sample]) -> Vec<String> {
    let mut notes = Vec::from_iter(settle_trend(plan, list));
    notes.extend(super::auto_conditions::settle(plan, list));
    read_products(plan);
    let Some(at) = plan.steps.iter().position(|s| s.id == ID) else {
        return notes;
    };
    let count = |kind: &str| list.iter().filter(|s| s.kind == kind).count();
    let params = &mut plan.steps[at].params;
    let number = |params: &[(String, Value)], name: &str| {
        params
            .iter()
            .find(|(k, _)| k == name)
            .and_then(|(_, v)| v.f64())
    };
    if number(params, "blank_ratio").is_some() && count("blank") == 0 {
        notes.push("the blank rule is left out: no file of this group is a blank".to_string());
        params.retain(|(k, _)| !k.starts_with("blank_"));
    }
    let need = number(params, "qc_min_files").unwrap_or(QC_MIN).max(2.0);
    if number(params, "qc_cv_max").is_some() && (count("qc") as f64) < need {
        notes.push(format!(
            "the QC rule is left out: this group has {} QC files and the rule needs {need}",
            count("qc")
        ));
        params.retain(|(k, _)| !k.starts_with("qc_"));
    }
    if !params.is_empty() {
        also_products(plan);
        return notes;
    }
    let table = plan
        .steps
        .remove(at)
        .ins
        .into_iter()
        .find(|(p, _)| p == "table");
    let table = table.and_then(|(_, r)| r.into_iter().next());
    let refs = plan.steps.iter_mut().flat_map(|s| &mut s.ins);
    for r in refs.flat_map(|(_, r)| r) {
        if let (Ref::Out { instance, .. }, Some(t)) = (&*r, &table)
            && instance == ID
        {
            *r = t.clone();
        }
    }
    notes
}

/// The same rules on the table of `tp.link` (`tpv`): it has more rows than the one `flt` reads and numbers them again, so the view of `flt` does not fit it.
fn also_products(plan: &mut Plan) {
    let find = |id: &str| plan.steps.iter().position(|s| s.id == id);
    let (Some(rules), Some(at)) = (find(ID), find("tpc")) else {
        return;
    };
    let mut view = plan.steps[rules].clone();
    view.id = PRODUCTS.into();
    // the filter reads what the export read, the export reads the filter
    let mut from = vec![Ref::Out {
        instance: PRODUCTS.into(),
        port: "table".into(),
    }];
    for s in [&mut plan.steps[at], &mut view] {
        for (_, r) in s.ins.iter_mut().filter(|(p, _)| p == "table") {
            std::mem::swap(r, &mut from);
        }
    }
    plan.steps.insert(at, view);
}
