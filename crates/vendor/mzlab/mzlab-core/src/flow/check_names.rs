//! Two steps of a plan that would write one file (`err.flow.instance.output`). An id may hold a dot, and what a step writes is named after its id: the bundle `a`
//! writes `a.fbmn.mgf`, and so does an MS2 step called `a.fbmn`. The page also keeps the second output of a step under `<id>.<output>`, so no step may have that
//! name either. `flow/lazy/flow-check.js` holds the same rule; `tests/data/flow_check_cases.json` of `mzlab-feat` keeps the two equal.

use super::{add, step_of, Ctx};
use crate::flow::run::file_roots;
use crate::flow::{plan_order, Instance, Ref};
use crate::step::Step;
use std::collections::HashMap;

/// What follows the id in the files a step writes. A step whose only file has an ending of its own (`.md`, `.mzTab`, ...) can meet no other and has none here.
fn endings(step: &str) -> &'static [&'static str] {
    match step {
        "import.raw" | "export.mztab" | "msn.library_export" | "msn.figure" | "report.methods" => {
            &[]
        }
        "convert.mzml" | "spectra.centroid" => &[".mzML"],
        "index.mzidx" => &[".mzidx"],
        "features.detect" => &[".mzfeatf"],
        "features.align" | "features.gapfill" | "tp.suspects" => &[".mzfeat"],
        "qc.mass_accuracy" => &[".json", ".mzfeat"],
        "table.kinetic_class" => &[".json", ".features.mzfeat"],
        "tp.link" => &[".mzfeat", ".pairing.json"],
        "spectra.ms2" | "spectra.chimeric" | "spectra.lookup" => &[".mgf"],
        "features.union" => &[".csv", ".union.json"],
        "features.pair" => &[".csv", ".pair.json"],
        "quant.targets" => &[".csv", ".log.json"],
        "quant.curve" | "table.conditions" => &[".json", ".csv"],
        "tp.scheme" => &[".csv", ".svg", ".json"],
        "tp.chains" => &[".csv", ".json"],
        "quant.semi_estimate" => &[".semi.csv", ".semi.json"],
        "export.fbmn_bundle" => &[".fbmn.quant.csv", ".fbmn.mgf", ".fbmn.pairs.csv"],
        "features.table" | "export.table_csv" | "export.inclusion" | "export.annotations"
        | "msn.table_export" | "quant.calibrate" | "chrom.uv_peaks" | "chrom.transitions"
        | "structure.moiety" => &[".csv"],
        _ => &[".json"],
    }
}

/// The plan inputs a step runs once for, by position; `None` when it runs once for all. The driver is the first `many` port that reads something, as in `run::jobs`.
fn items(c: &Ctx, i: &Instance, step: &Step, known: &[Option<Vec<usize>>]) -> Option<Vec<usize>> {
    if !step.per_item || !step.outs.iter().any(|p| p.many) {
        return None;
    }
    let ports = step.ins.iter().filter(|p| p.many);
    let refs = ports
        .filter_map(|p| i.ins.iter().find(|(n, r)| n == p.name && !r.is_empty()))
        .map(|(_, r)| r)
        .next()?;
    let mut out: Vec<usize> = Vec::new();
    for r in refs {
        let found = match r {
            Ref::File(n) => c
                .plan
                .inputs
                .iter()
                .position(|f| f.name == *n)
                .into_iter()
                .collect(),
            Ref::Out { instance, .. } => {
                let s = c.plan.steps.iter().position(|x| x.id == *instance)?;
                known[s].clone()?
            }
        };
        for k in found {
            if !out.contains(&k) {
                out.push(k);
            }
        }
    }
    Some(out)
}

/// One problem for each step that would take a name another step of the plan already has, on the later of the two.
pub(super) fn shared_names(c: &mut Ctx) {
    // a plan with a cycle has its own problem and no order to follow
    let Ok(order) = plan_order(c.plan) else {
        return;
    };
    let plan = c.plan;
    let mut known: Vec<Option<Vec<usize>>> = vec![None; plan.steps.len()];
    for k in order {
        let i = &plan.steps[k];
        known[k] = step_of(c, i).and_then(|s| items(c, i, s, &known));
    }
    let roots = file_roots(plan);
    // a file and a kept result are two kinds of name: a step called `a.json` does not touch the file `a.json`.
    // Files are compared without case: `a.json` and `A.json` are one file on most Mac and Windows disks
    let mut taken: HashMap<(bool, String), usize> = HashMap::new();
    let mut found: Vec<(usize, usize, String)> = Vec::new();
    for (k, i) in plan.steps.iter().enumerate() {
        let Some(step) = step_of(c, i) else {
            continue;
        };
        let stems: Vec<String> = match &known[k] {
            Some(v) => v
                .iter()
                .map(|&f| format!("{}-{}", i.id, roots[f]))
                .collect(),
            None => vec![i.id.clone()],
        };
        let files = stems.iter().flat_map(|s| {
            endings(step.id)
                .iter()
                .map(move |e| (true, format!("{s}{e}")))
        });
        let kept = step
            .outs
            .iter()
            .skip(1)
            .map(|p| (false, format!("{}.{}", i.id, p.name)));
        let mut first = None;
        for name in files.chain([(false, i.id.clone())]).chain(kept) {
            let key = if name.0 {
                name.1.to_ascii_lowercase()
            } else {
                name.1.clone()
            };
            let owner = *taken.entry((name.0, key)).or_insert(k);
            // two steps with one id already have `err.flow.instance.duplicate`
            if first.is_none() && plan.steps[owner].id != i.id {
                first = Some((owner, k, name.1));
            }
        }
        found.extend(first);
    }
    for (a, b, name) in found {
        let p = [
            ("first", plan.steps[a].id.as_str()),
            ("second", plan.steps[b].id.as_str()),
            ("name", name.as_str()),
        ];
        add(c, &plan.steps[b], "", "err.flow.instance.output", &p);
    }
}
