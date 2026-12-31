//! The executor side of the live scheduler: what to start (`next`) and what the executor reports back (`started`, `progress`, `finished`, `cached`),
//! with the holds and the pause. A child of `sched` so that it sees the private state of `Sched`.

use super::{Done, JobId, JobSpec, Landed, Limits, Sched, State};
use crate::error::Error;
use std::collections::HashSet;

impl Sched {
    /// The jobs to start now, most urgent first: the items already under way go deeper before a new item is opened, then the order of the inputs of the
    /// plan, then the order of the plan. A job is left out when it does not fit the free slots or memory, or shares an exclusive resource with a job that
    /// runs or was chosen before it. Nothing is started by this call: `started` does it.
    pub fn next<F: Fn(&JobId) -> f64>(&self, limits: &Limits, estimate: F) -> Vec<JobSpec> {
        if self.paused {
            return Vec::new();
        }
        let live = |s: &State| matches!(s, State::Running { .. } | State::Done | State::Reused);
        let touched: HashSet<&str> = self
            .jobs
            .iter()
            .filter(|j| live(&j.state))
            .filter_map(|j| j.node.id.item.as_deref())
            .collect();
        let mut held: Vec<String> = Vec::new();
        for (id, res) in &self.resources {
            let running = self.at(id).is_some_and(|p| {
                matches!(self.jobs[p].state, State::Running { .. }) || self.jobs[p].zombie.is_some()
            });
            if running || self.ghosts.iter().any(|g| g.0 == *id) {
                held.extend(res.iter().cloned());
            }
        }
        let mut order: Vec<usize> = (0..self.jobs.len())
            .filter(|&p| self.startable(&self.jobs[p]))
            .collect();
        crate::sortc::slice_by_key(&mut order, |&p| {
            let n = &self.jobs[p].node;
            let started = n.id.item.as_deref().is_some_and(|i| touched.contains(i));
            (
                !started,
                if started { usize::MAX - n.depth } else { 0 },
                n.item_order,
                n.inst,
                p,
            )
        });
        let (mut slots, mut mem) = (limits.slots, limits.mem_mb);
        let mut out = Vec::new();
        for p in order {
            let id = &self.jobs[p].node.id;
            let mb = estimate(id);
            let res: Vec<String> = self
                .resources
                .iter()
                .find(|r| r.0 == *id)
                .map(|r| r.1.clone())
                .unwrap_or_default();
            if slots == 0 || mb > mem || res.iter().any(|r| held.contains(r)) {
                continue;
            }
            slots -= 1;
            mem -= mb;
            held.extend(res.iter().cloned());
            out.push(JobSpec {
                id: id.clone(),
                key: self.jobs[p].node.key.clone(),
                mb,
                resources: res,
            });
        }
        out
    }

    /// The executor started the job; false when it is not one `next` could give.
    pub fn started(&mut self, id: &JobId) -> bool {
        let Some(p) = self.at(id) else { return false };
        if !self.startable(&self.jobs[p]) {
            return false;
        }
        self.jobs[p].state = State::Running { frac: None };
        self.after();
        true
    }

    /// The share done of a running job (0 to 1); other jobs ignore it.
    pub fn progress(&mut self, id: &JobId, frac: f64) {
        if let Some(p) = self.at(id)
            && let State::Running { frac: f } = &mut self.jobs[p].state
        {
            *f = Some(frac.clamp(0.0, 1.0));
            self.after();
        }
    }

    /// A job ended. `error.featMemory` is a refusal (`refused`), `err.flow.cancelled` a cancellation, any other error is an `error`.
    pub fn finished(&mut self, id: &JobId, result: Result<Done, Error>) -> Landed {
        if let Some(p) = self.at(id) {
            if let Some(key) = self.jobs[p].zombie.take() {
                self.after();
                return Landed::Discarded { key };
            }
            if matches!(self.jobs[p].state, State::Running { .. }) {
                let j = &mut self.jobs[p];
                match result {
                    Ok(d) => {
                        j.state = State::Done;
                        j.has_output = true;
                        j.ms = d.ms;
                    }
                    Err(e) => {
                        let params = e
                            .params
                            .iter()
                            .map(|(k, v)| (k.to_string(), v.clone()))
                            .collect();
                        let key = e.key.to_string();
                        j.state = match e.key {
                            "err.flow.cancelled" => State::Cancelled,
                            "error.featMemory" => State::Refused { key, params },
                            _ => State::Error { key, params },
                        };
                    }
                }
                self.after();
                return Landed::Accepted;
            }
        }
        match self.ghosts.iter().position(|g| g.0 == *id) {
            Some(g) => {
                let key = self.ghosts.remove(g).1;
                Landed::Discarded { key }
            }
            None => Landed::Unknown,
        }
    }

    /// The `plan_key` of the job is in the cache: the job is `reused` without running. False when it is running or unknown.
    pub fn cached(&mut self, id: &JobId) -> bool {
        let Some(p) = self.at(id) else { return false };
        let j = &mut self.jobs[p];
        if matches!(j.state, State::Running { .. }) || j.zombie.is_some() || j.node.invalid {
            return false;
        }
        j.state = State::Reused;
        j.has_output = true;
        j.ms = 0.0;
        self.after();
        true
    }

    /// Holds a job that is not running (a permission is missing: `permission.memory`) until `unblock`.
    pub fn block(&mut self, id: &JobId, by: &str) -> bool {
        let Some(p) = self.at(id) else { return false };
        if matches!(self.jobs[p].state, State::Running { .. }) {
            return false;
        }
        self.jobs[p].held = Some(by.to_string());
        self.after();
        true
    }

    pub fn unblock(&mut self, id: &JobId) {
        if let Some(p) = self.at(id) {
            self.jobs[p].held = None;
            self.after();
        }
    }

    /// Puts a failed, refused or cancelled job back in line.
    pub fn retry(&mut self, id: &JobId) {
        if let Some(p) = self.at(id)
            && matches!(
                self.jobs[p].state,
                State::Error { .. } | State::Refused { .. } | State::Cancelled
            )
        {
            self.jobs[p].state = State::Waiting;
            self.after();
        }
    }

    /// No new job starts while paused; the ones running go on.
    pub fn pause(&mut self) {
        self.paused = true;
        self.flush();
    }

    pub fn resume(&mut self) {
        self.paused = false;
        self.flush();
    }
}
