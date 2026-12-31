//! The live scheduler of a workflow: a state machine over the jobs of an `mzflow/2` plan (one per instance, or one per item of a `per_item` step) that knows
//! which jobs exist, in which state they are and which are ready, and reacts to a plan that changes. Pure: no threads, files, clock or network; the executor
//! (threads, Workers) asks `next`, reports `started`/`progress`/`finished`/`cached` and reads `events_since`. Design: `docs/agenti/flow-live.md`.

#[cfg(test)]
use crate::error::Error;
use crate::flow::{check, Plan, Platform};
use crate::step::Step;
use events::plan_event;
use graph::{build, Node};
use std::collections::HashMap;

#[path = "sched_events.rs"]
mod events;
#[path = "sched_exec.rs"]
mod exec;
#[path = "sched_graph.rs"]
mod graph;
#[path = "sched_view.rs"]
mod view;

pub use events::{NodeView, State};
pub(super) use graph::refs_of;
pub use graph::JobId;

impl Sched {
    /// `identities`: for a plan input that carries no `sha256`, the text that stands for its content (name, size, mtime) as the caller knows it.
    pub fn new(
        plan: &Plan,
        registry: &[Step],
        program_version: &str,
        identities: &[(String, String)],
    ) -> Sched {
        let mut s = Sched {
            registry: registry.to_vec(),
            program: program_version.to_string(),
            identities: identities.to_vec(),
            plan: Plan::default(),
            jobs: Vec::new(),
            problems: Vec::new(),
            resources: Vec::new(),
            ghosts: Vec::new(),
            gone: Vec::new(),
            rev: 0,
            seq: 0,
            log: Vec::new(),
            paused: false,
            shown_nodes: Vec::new(),
        };
        s.apply(plan);
        s
    }

    /// The plan changed (a new version of it): keeps the jobs whose key is the same, makes the others stale or waiting, drops the jobs that are gone.
    /// Returns what to cancel.
    pub fn update(&mut self, plan: &Plan) -> Vec<Command> {
        self.rev += 1;
        self.apply(plan)
    }

    /// The file-name root of each input of the plan, by name (`file_roots`, the root of `<instance>-<root>.<ext>` that `flow run` writes).
    pub fn roots(&self) -> Vec<(String, String)> {
        let roots = crate::flow::file_roots(&self.plan);
        self.plan
            .inputs
            .iter()
            .map(|f| f.name.clone())
            .zip(roots)
            .collect()
    }

    /// Sets the fingerprint of a plan input that has no `sha256` (takes effect at the next `update`).
    pub fn set_identity(&mut self, name: &str, text: &str) {
        match self.identities.iter_mut().find(|i| i.0 == name) {
            Some(i) => i.1 = text.to_string(),
            None => self.identities.push((name.to_string(), text.to_string())),
        }
    }

    /// Declares the exclusive resources a job holds while it runs (`dataset:<path>`, `opfs:<file>`): two jobs with one in common never start together.
    pub fn set_resources(&mut self, id: &JobId, resources: Vec<String>) {
        self.resources.retain(|r| r.0 != *id);
        self.resources.push((id.clone(), resources));
    }

    fn apply(&mut self, plan: &Plan) -> Vec<Command> {
        let identity = |n: &str| identity_of(plan, &self.identities, n);
        let nodes = match build(plan, &self.registry, &self.program, &identity) {
            Ok(n) => n,
            Err(e) => {
                self.plan = plan.clone();
                self.push(|seq, rev| plan_event(seq, rev, e.key));
                return Vec::new();
            }
        };
        self.problems = Vec::new();
        for p in check(plan, &self.registry, Platform::current()) {
            if !self.problems.iter().any(|x| x.0 == p.instance) {
                let by = if p.error_key == "err.flow.unavailable" {
                    "platform.computer"
                } else {
                    "plan.problem"
                };
                self.problems.push((p.instance, by));
            }
        }
        let mut old: Vec<Option<Job>> = std::mem::take(&mut self.jobs)
            .into_iter()
            .map(Some)
            .collect();
        let mut cmds = Vec::new();
        for node in nodes {
            let found = old
                .iter_mut()
                .find(|o| o.as_ref().is_some_and(|j| j.node.id == node.id));
            let job = match found.and_then(Option::take) {
                Some(mut j) => {
                    if j.node.key != node.key {
                        if matches!(j.state, State::Running { .. }) {
                            cmds.push(Command::Cancel(node.id.clone()));
                            j.zombie = Some(j.node.key.clone());
                        }
                        // a new key is a new job: a hold was the page's answer for the old one (what it lacked then)
                        (j.state, j.ms, j.held) = (State::Waiting, 0.0, None);
                    }
                    j.node = node;
                    j
                }
                None => Job {
                    node,
                    state: State::Waiting,
                    has_output: false,
                    go: false,
                    ms: 0.0,
                    zombie: None,
                    held: None,
                    shown: None,
                },
            };
            self.jobs.push(job);
        }
        for j in old.into_iter().flatten() {
            if matches!(j.state, State::Running { .. }) {
                cmds.push(Command::Cancel(j.node.id.clone()));
                self.ghosts.push((j.node.id.clone(), j.node.key.clone()));
            }
            self.gone.push((j.node.id, j.node.key));
        }
        self.plan = plan.clone();
        self.settle();
        self.flush();
        cmds
    }

    /// Derives the state of every job that is not running, done or failed from the jobs it reads; jobs are in dependency order.
    fn settle(&mut self) {
        let pos: HashMap<JobId, usize> = self
            .jobs
            .iter()
            .enumerate()
            .map(|(i, j)| (j.node.id.clone(), i))
            .collect();
        for i in 0..self.jobs.len() {
            let (mut failed, mut ok) = (false, true);
            for d in &self.jobs[i].node.deps {
                match pos.get(d).map(|&p| &self.jobs[p].state) {
                    Some(State::Done | State::Reused) => {}
                    Some(
                        State::Error { .. }
                        | State::Refused { .. }
                        | State::Skipped
                        | State::Cancelled,
                    ) => failed = true,
                    _ => ok = false,
                }
            }
            let by = self
                .problems
                .iter()
                .find(|p| p.0 == self.jobs[i].node.id.instance)
                .map(|p| p.1);
            let j = &mut self.jobs[i];
            j.go = ok && !failed;
            if matches!(
                j.state,
                State::Running { .. }
                    | State::Done
                    | State::Reused
                    | State::Error { .. }
                    | State::Refused { .. }
                    | State::Cancelled
            ) {
                continue;
            }
            j.state = if j.node.invalid {
                State::Blocked {
                    by: "plan.problem".into(),
                }
            } else if let Some(by) = by {
                State::Blocked { by: by.into() }
            } else if let Some(by) = &j.held {
                State::Blocked { by: by.clone() }
            } else if failed {
                State::Skipped
            } else if j.has_output {
                State::Stale
            } else if ok {
                State::Ready
            } else {
                State::Waiting
            };
        }
    }

    fn at(&self, id: &JobId) -> Option<usize> {
        self.jobs.iter().position(|j| j.node.id == *id)
    }

    fn startable(&self, j: &Job) -> bool {
        let id = &j.node.id;
        j.go && matches!(j.state, State::Ready | State::Stale)
            && j.zombie.is_none()
            && !self.ghosts.iter().any(|g| g.0 == *id)
    }

    fn after(&mut self) {
        self.settle();
        self.flush();
    }
}

/// What the executor has free right now.
#[derive(Debug, Clone, Copy)]
pub struct Limits {
    pub slots: usize,
    pub mem_mb: f64,
}

/// A job to start: `mb` is the executor's estimate, `resources` the exclusive ones it declared for the job.
#[derive(Debug, Clone, PartialEq)]
pub struct JobSpec {
    pub id: JobId,
    pub key: String,
    pub mb: f64,
    pub resources: Vec<String>,
}

/// What `update` asks the executor to do; the new work comes from `next`.
#[derive(Debug, Clone, PartialEq)]
pub enum Command {
    Cancel(JobId),
}

/// What the executor measured for a job that finished.
#[derive(Debug, Clone, Copy)]
pub struct Done {
    pub ms: f64,
}

/// What became of a result: a result of a key that is no longer expected is not used, but it is a true result of that key (the caller caches it).
#[derive(Debug, Clone, PartialEq)]
pub enum Landed {
    Accepted,
    Discarded { key: String },
    Unknown,
}

struct Job {
    node: Node,
    state: State,
    /// There is an output, of the current key or of an older one.
    has_output: bool,
    /// Every job it reads is done or reused.
    go: bool,
    ms: f64,
    /// The key of a run that was cancelled but has not reported yet.
    zombie: Option<String>,
    /// Held by the caller (a permission is missing).
    held: Option<String>,
    shown: Option<(State, String, u64)>,
}

/// The scheduler; see the module header.
pub struct Sched {
    registry: Vec<Step>,
    program: String,
    identities: Vec<(String, String)>,
    plan: Plan,
    jobs: Vec<Job>,
    /// First problem of each instance, from `check`: (instance, blocked-by).
    problems: Vec<(String, &'static str)>,
    resources: Vec<(JobId, Vec<String>)>,
    /// Cancelled runs of jobs that are gone from the plan, with their key.
    ghosts: Vec<(JobId, String)>,
    gone: Vec<(JobId, String)>,
    rev: u64,
    seq: u64,
    log: Vec<(u64, String)>,
    paused: bool,
    shown_nodes: Vec<NodeView>,
}

/// Events kept in the log; a reader that is behind gets what is left.
const LOG_CAP: usize = 8192;

/// The fingerprint of a plan input: its `sha256`, else the text the caller gave for it.
fn identity_of(plan: &Plan, identities: &[(String, String)], name: &str) -> String {
    match plan.input(name) {
        Some(f) if !f.sha256.is_empty() => f.sha256.clone(),
        _ => identities
            .iter()
            .find(|i| i.0 == name)
            .map(|i| i.1.clone())
            .unwrap_or_default(),
    }
}

#[cfg(test)]
#[path = "sched_tests.rs"]
pub(in crate::flow) mod tests;
