//! The batch of the Flow button without its I/O: the groups of `flow auto`, what each run of a group left, which files go on after a failure and the state of
//! every file. `mzlab-cli flow batch` and the page (`flowplan` .wasm) run the steps their own way, report each run as a `Pass` and write the same `flowbatch/1`
//! (`batch_json.rs`). Nothing here reads a file or a clock.

use super::auto::{compile, Auto, Facts, Group, Options, Skipped};
use super::auto_tp::{parent_json, Parent};
use super::batch_own::Own;
use super::{Mem, Plan};
use crate::error::{Error, Result};
use crate::step::Step;

/// An input whose job failed: the instance and the error key of its first failure.
#[derive(Debug, Clone, PartialEq)]
pub struct Lost {
    pub file: String,
    pub step: String,
    pub error_key: String,
}

/// A failure that is not about a file: the instance, the error key and its values.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Problem {
    pub instance: String,
    pub error_key: String,
    pub params: Vec<(String, String)>,
}

impl Problem {
    pub(super) fn of((instance, error_key): (String, String)) -> Self {
        Self {
            instance,
            error_key,
            params: Vec::new(),
        }
    }
}

/// What one run of a group left behind.
#[derive(Debug, Clone, Default)]
pub struct Pass {
    /// The failed per-file jobs, in the order of the plan (a file can fail in several steps: the first one counts).
    pub lost: Vec<Lost>,
    /// The first failure that is not about a file: the instance and the error key.
    pub whole: Option<(String, String)>,
    /// The first failure of a step the table does not need: the search of the TP option (a molecule absent from the files), the spectra, the library. It is an
    /// extra, so the table of the group stands.
    pub search: Option<Problem>,
    /// The first step whose work this program does not do (the page leaves it to a computer): the table of the group stands without it.
    pub undone: Option<(String, String)>,
    /// The run was stopped (time limit, Cancel) before every job was done.
    pub stopped: bool,
    /// The memory the alignment asked for and the way it took.
    pub align: Option<Mem>,
}

/// Where a group is.
pub(super) struct Walk {
    /// The group as it runs now: without the files that failed.
    pub now: Group,
    /// `planned`, `complete`, `partial`, `failed`, `stopped` or `invalid`.
    pub state: &'static str,
    /// The group was started (or left out by a stop): its files are no longer `planned`.
    pub begun: bool,
    pub failed: Vec<Lost>,
    pub problem: Option<Problem>,
    pub align: Option<Mem>,
    /// The instances that run again to take a failed file in: what follows the step that failed.
    pub then: Vec<String>,
    /// The plan of the user, when the group runs it in place of the automatic one.
    pub own: Option<Own>,
}

impl Walk {
    /// A group that has not started.
    pub(super) fn of(g: Group, own: Option<Own>) -> Self {
        Self {
            state: if g.problems.is_empty() {
                "planned"
            } else {
                "invalid"
            },
            begun: false,
            failed: Vec::new(),
            problem: g.problems.first().cloned().map(Problem::of),
            align: None,
            then: Vec::new(),
            now: g,
            own,
        }
    }
}

/// The groups of a set of files and how far each one got.
pub struct Batch {
    pub auto: Auto,
    pub(super) facts: Vec<Facts>,
    pub(super) reg: Vec<Step>,
    pub(super) walks: Vec<Walk>,
    /// The pairs of polarities that could not be made (`batch_pairs.rs`).
    pub(super) unpaired: Vec<super::batch_pairs::Failed>,
    opts: Options,
}

/// The instances that read, directly or not, what `first` makes, in the order of the plan.
pub(super) fn after(plan: &Plan, first: &str) -> Vec<String> {
    let mut hit = vec![first.to_string()];
    for s in &plan.steps {
        if s.sources().iter().any(|x| hit.iter().any(|h| h == x)) {
            hit.push(s.id.clone());
        }
    }
    hit.remove(0);
    hit
}

/// The table of the plan is made without the step `id`: it is not the export of the table, nor something the export reads. A plan with no export has no such step.
pub(super) fn extra(plan: &Plan, id: &str) -> bool {
    let csv = |s: &&super::Instance| s.step == "export.table_csv";
    let Some(csv) = plan.steps.iter().find(csv) else {
        return false;
    };
    csv.id != id && plan.steps.iter().any(|s| s.id == id) && !after(plan, id).contains(&csv.id)
}

impl Batch {
    /// Compiles the plans; `unreadable` are the files whose facts could not be read, left out with the reason.
    pub fn new(
        facts: Vec<Facts>,
        opts: Options,
        reg: Vec<Step>,
        unreadable: Vec<Skipped>,
    ) -> Result<Batch> {
        let mut auto = compile(&facts, &opts, &reg)?;
        auto.skipped.extend(unreadable);
        let walks = auto.groups.iter().cloned();
        let walks = walks.map(|g| Walk::of(g, None)).collect();
        Ok(Batch {
            auto,
            facts,
            reg,
            walks,
            unpaired: Vec::new(),
            opts,
        })
    }

    pub fn registry(&self) -> &[Step] {
        &self.reg
    }

    /// Group `k` as it has to run now, None past the last one.
    pub fn now(&self, k: usize) -> Option<&Group> {
        self.walks.get(k).map(|w| &w.now)
    }

    /// Starts group `k`: false when its plan fails the check, so there is nothing to run.
    pub fn begin(&mut self, k: usize) -> bool {
        let w = &mut self.walks[k];
        w.begun = true;
        w.state != "invalid"
    }

    /// Group `k` was not reached: the time limit or Cancel came first.
    pub fn unreached(&mut self, k: usize) {
        if self.begin(k) {
            self.walks[k].state = "stopped";
        }
    }

    /// Group `k` cannot run (`invalid`: its plan fails the check against the files; else the run could not start).
    pub fn refuse(&mut self, k: usize, invalid: bool, error_key: &str) {
        let w = &mut self.walks[k];
        w.begun = true;
        w.state = if invalid { "invalid" } else { "failed" };
        w.problem = Some(Problem::of((String::new(), error_key.to_string())));
    }

    /// Takes what a run of group `k` left. True: some files failed and the others have to run again (`now` is the group without them).
    pub fn report(&mut self, k: usize, pass: Pass) -> bool {
        let first = &self.auto.groups[k];
        let w = &mut self.walks[k];
        w.begun = true;
        w.align = pass.align;
        let mut lost: Vec<Lost> = Vec::new();
        for l in pass.lost {
            w.then.extend(after(&first.plan, &l.step));
            if w.now.files.contains(&l.file) && !lost.iter().any(|x| x.file == l.file) {
                lost.push(l);
            }
        }
        let place = |i: &String| first.plan.steps.iter().position(|s| s.id == *i);
        crate::sortc::any_by(&mut w.then, |a, b| place(a).cmp(&place(b)));
        w.then.dedup();
        let keep: Vec<String> = w
            .now
            .files
            .iter()
            .filter(|f| !lost.iter().any(|l| l.file == **f))
            .cloned()
            .collect();
        let some_lost = !lost.is_empty();
        w.failed.extend(lost);
        let short = pass.undone.is_some() || pass.search.is_some();
        w.state = match (pass.whole.is_some() || keep.is_empty(), pass.stopped) {
            (true, _) => "failed",
            (_, true) => "stopped",
            _ if w.failed.is_empty() && !short => "complete",
            _ => "partial",
        };
        let whole = pass.whole.map(Problem::of).or(pass.search);
        w.problem = whole.or(pass.undone.map(Problem::of));
        if !some_lost || w.state != "partial" {
            return false;
        }
        match self.without(k, &keep) {
            Ok(g) => {
                self.walks[k].now = g;
                true
            }
            Err(e) => {
                self.refuse(k, false, e.key);
                false
            }
        }
    }

    /// Group `k` for the files still in: the plan of the user without the others, else the automatic one.
    fn without(&self, k: usize, keep: &[String]) -> Result<Group> {
        let mut g = self.compiled(k, keep)?;
        if let Some(own) = &self.walks[k].own {
            own.dress(&mut g, &self.reg)?;
        }
        Ok(g)
    }

    /// Group `k` compiled again on the files `keep` with the same options, so the same decisions, under the same id.
    pub(super) fn compiled(&self, k: usize, keep: &[String]) -> Result<Group> {
        let kept = |f: &&Facts| keep.contains(&f.name);
        let facts: Vec<Facts> = self.facts.iter().filter(kept).cloned().collect();
        let id = &self.auto.groups[k].id;
        match <[Group; 1]>::try_from(compile(&facts, &self.opts, &self.reg)?.groups) {
            Ok([mut g]) => {
                g.id.clone_from(id);
                Ok(g)
            }
            Err(_) => Err(Error::new("err.flow.batch.regroup").with("group", id)),
        }
    }

    /// The text of `parent.json` of group `k`, the input of the TP plan (`flow auto --out` writes the same file); None without a usable molecule.
    pub fn parent_file(&self, k: usize) -> Option<String> {
        let w = self.walks.get(k)?;
        let adduct = w.now.tp.as_ref().map_or("", |t| t.adduct.as_str());
        parent_json(self.auto.tp.as_ref()?, adduct, &self.auto.tp_profile)
    }

    /// The exit code of `flow batch`, also in the document: 0 every group complete (or planned), 1 a file or a group failed or nothing is planned, 3 a plan
    /// fails the check, 5 the molecule of the TP option is not usable (the groups ran without TP), 9 stopped.
    pub fn code(&self) -> u8 {
        let any = |s: &str| self.walks.iter().any(|w| w.state == s);
        let unread = self.auto.skipped.iter().any(|s| s.reason == "unreadable");
        match () {
            () if self.walks.is_empty() => 1,
            () if any("invalid") => 3,
            () if any("stopped") || self.pairing_stopped() => 9,
            () if any("failed") || any("partial") || unread || !self.unpaired.is_empty() => 1,
            () if matches!(&self.auto.tp, Some(p) if !matches!(p, Parent::Found(_) | Parent::Formula(_))) => {
                5
            }
            () => 0,
        }
    }
}

#[cfg(test)]
#[path = "batch_tests.rs"]
mod tests;
#[cfg(test)]
#[path = "batch_tp_tests.rs"]
mod tp_tests;
