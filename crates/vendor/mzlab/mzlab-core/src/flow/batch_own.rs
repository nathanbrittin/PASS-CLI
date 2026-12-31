//! A group of the batch that runs the plan of the user in place of the automatic one (`flow batch --plan GROUP=FILE`; on the page, the plan changed in Advanced).
//! The plan is never rebuilt: it only loses the files that are not in the batch or that failed, and takes the sample list of the group unless the user has one.

use super::auto::{Group, Skipped};
use super::batch::{after, extra, Batch, Pass, Problem};
use super::{check, Instance, Plan, Platform, Ref};
use crate::budget::sha256_hex;
use crate::error::Result;
use crate::samples;
use crate::step::Step;

/// The plan of the user, and their `samples/1` text when they changed the sample list.
pub(super) struct Own {
    plan: Plan,
    samples: Option<String>,
}

fn is_scan(ty: Option<&str>) -> bool {
    matches!(ty, Some("raw" | "mzml" | "mzidx"))
}

/// Takes the scan files that are not in `files` out of the plan, and every reference to them.
fn only(plan: &mut Plan, files: &[String]) {
    let gone: Vec<String> = plan
        .inputs
        .iter()
        .filter(|f| is_scan(f.ty.as_deref()) && !files.contains(&f.name))
        .map(|f| f.name.clone())
        .collect();
    plan.inputs.retain(|f| !gone.contains(&f.name));
    for s in &mut plan.steps {
        for (_, refs) in &mut s.ins {
            refs.retain(|r| !matches!(r, Ref::File(n) if gone.contains(n)));
        }
        s.ins.retain(|(_, refs)| !refs.is_empty());
    }
    super::auto_conditions::without(plan, &gone);
}

impl Own {
    /// Puts the plan of the user in `g`, for the files of `g`.
    pub(super) fn dress(&self, g: &mut Group, reg: &[Step]) -> Result<()> {
        let mut plan = self.plan.clone();
        only(&mut plan, &g.files);
        if let Some(text) = &self.samples {
            for s in samples::from_json(text.as_bytes())? {
                if let Some(r) = g.roles.iter_mut().find(|r| r.file == s.file) {
                    r.role = s.role().to_string();
                    r.doubtful = false;
                }
            }
            g.samples_json.clone_from(text);
        }
        let list = |f: &&mut super::FileInput| f.ty.as_deref() == Some("samples");
        if let Some(f) = plan.inputs.iter_mut().find(list) {
            f.sha256 = sha256_hex(g.samples_json.as_bytes());
            f.bytes = None;
        }
        let of = |p: super::Problem| (p.instance, p.error_key.to_string());
        g.problems = check(&plan, reg, Platform::Native)
            .into_iter()
            .map(of)
            .collect();
        g.plan = plan;
        g.decisions.clear();
        g.notes.clear();
        Ok(())
    }
}

impl Batch {
    /// Group `k` runs `plan` as it is. A file of the group that the plan does not read is left out (`not_in_plan`); a file of the plan that is not in the group is
    /// taken out of it. `samples` is the sample list of the user (`samples/1`), None for the one of the group.
    pub fn use_plan(&mut self, k: usize, plan: Plan, samples: Option<String>) -> Result<()> {
        let Some(old) = self.auto.groups.get(k).cloned() else {
            return Ok(());
        };
        let reads = |n: &String| {
            let mut scans = plan.inputs.iter().filter(|f| is_scan(f.ty.as_deref()));
            scans.any(|f| f.name == *n)
        };
        let (keep, out): (Vec<String>, Vec<String>) = old.files.iter().cloned().partition(reads);
        if keep.is_empty() {
            self.refuse(k, true, "err.flow.input.missing");
            self.walks[k].begun = false;
            return Ok(());
        }
        let mut g = if out.is_empty() {
            old
        } else {
            self.compiled(k, &keep)?
        };
        let own = Own { plan, samples };
        own.dress(&mut g, &self.reg)?;
        self.auto
            .skipped
            .extend(out.into_iter().map(|file| Skipped {
                file,
                reason: "not_in_plan",
                detail: g.id.clone(),
            }));
        crate::sortc::any_by(&mut self.auto.skipped, |a, b| a.file.cmp(&b.file));
        self.auto.groups[k] = g.clone();
        self.walks[k] = super::batch::Walk::of(g, Some(own));
        Ok(())
    }

    /// Whether group `k` runs the plan of the user.
    pub fn is_own(&self, k: usize) -> bool {
        self.walks.get(k).is_some_and(|w| w.own.is_some())
    }

    /// Takes a failure of the run of group `k` that is not about a file: of a step the table does not need, or of the table.
    pub fn failed(&self, k: usize, pass: &mut Pass, p: Problem) {
        let tp = self.walks.get(k).and_then(|w| w.now.tp.as_ref());
        if tp.is_some_and(|t| t.steps.contains(&p.instance)) {
            pass.search.get_or_insert(p);
        } else if self.extra(k, &p.instance) {
            pass.search
                .get_or_insert(Problem::of((p.instance, p.error_key)));
        } else {
            // its values can be of this computer (a path, its memory), so the document does not have them
            pass.whole.get_or_insert((p.instance, p.error_key));
        }
    }

    /// Whether the table of group `k` stands without `instance`; in the plan of the user, also without any step that reads the finished table.
    fn extra(&self, k: usize, instance: &str) -> bool {
        let Some(w) = self.walks.get(k) else {
            return false;
        };
        let plan = &w.now.plan;
        let is_table = |s: &&Instance| super::batch_json::TABLE.contains(&s.step.as_str());
        let table = || plan.steps.iter().rev().find(is_table);
        extra(plan, instance)
            || w.own.is_some()
                && table().is_some_and(|t| after(plan, &t.id).iter().any(|s| s == instance))
    }
}

#[cfg(test)]
#[path = "batch_own_tests.rs"]
mod tests;
