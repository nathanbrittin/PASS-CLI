//! The workflow of mzLab: read an `mzflow/2` file (`parse`), check the whole plan against the step descriptors before anything starts (`check`), resolve every
//! instance to its canonical parameters (`canon`), order it (`order`), run it through a `Runner` and write the `prov/1` record (`run`, `prov`).
//! Pure Rust with no I/O and no clock: the caller owns files and time (`crates/mzlab-cli/examples/flow.rs`), the same code runs in the engine and natively.

pub mod auto;
mod auto_conditions;
mod auto_facts;
pub mod auto_input;
mod auto_json;
mod auto_plan;
mod auto_roles;
mod auto_rows;
pub mod auto_tp;
mod auto_tp_judge;
mod auto_tp_text;
pub mod batch;
mod batch_json;
mod batch_own;
mod batch_pairs;
mod canon;
mod check;
mod check_format;
mod check_params;
mod command;
mod line;
#[cfg(test)]
mod line_tests;
pub mod lineage;
pub mod migrate;
mod order;
mod parse;
mod parse_shape;
mod prov;
#[cfg(test)]
mod prov_states_tests;
mod run;
mod run_report;
mod run_report_reg;
pub mod sched;
mod sched_route;
pub mod states;
mod write;

pub use auto_facts::{facts_of_info, facts_of_samples};
pub use auto_json::auto_json;
pub use batch_json::Room;
pub use canon::{cache_key, canonical, value_text, Resolved};
pub use check::{check, conversion_path, Platform, Problem};
pub use check_params::param_problems;
pub use command::{command, route as command_route};
pub use line::{apply_set, apply_sets, line, route as line_route, sets_of};
pub use lineage::{job_layers_text, job_lineage_text, lineage_from_text, written, Layer, Lineage};
pub use migrate::{migrate, migrate_name, Migrated, MIGRATIONS};
pub use order::{levels, plan_order};
pub use parse::{instance_id_ok, parse};
pub use prov::{
    build_agent, by_file_member, prov_json, prov_json_llm, prov_with_llm, Activity, Agent,
    ErrorRecord, LlmRef, Mem,
};
pub use run::{
    check_run, execute, file_roots, record, record_jobs, record_route, work, Artifact, Core, Ctx,
    Hooks, Job, Outcome, Results, Run, Runner,
};
pub use run_report::{build as run_report_build, Output, RunReport};
pub use sched_route::{
    act as sched_act, ask as sched_ask, cancels as sched_cancels, route as sched_route,
};
pub use write::plan_json;

/// `err.flow.check` for a plan with `problems` (not empty): their count and the first one's instance and key, the values its text names.
pub fn check_error(problems: &[Problem]) -> crate::Error {
    let first = problems.first();
    crate::Error::new("err.flow.check")
        .with("count", problems.len())
        .with("instance", first.map_or("", |p| p.instance.as_str()))
        .with("error_key", first.map_or("", |p| p.error_key))
}

use crate::json::Value;

/// `program` of the file: the program that wrote it.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Program {
    pub name: String,
    pub version: String,
    pub commit: Option<String>,
}

/// What is known about the data before it is read: empty = unknown (a requirement on an unknown facet is checked again when the step starts).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Observed {
    pub resolution: Vec<String>,
    pub polarity: Vec<i8>,
    pub ms_levels: Vec<u32>,
}

/// An entry of `inputs`: a file by name, identified by its SHA-256 (never by the name).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct FileInput {
    pub name: String,
    pub sha256: String,
    pub bytes: Option<u64>,
    /// A `dataType` name; absent = not declared, the type is not checked.
    pub ty: Option<String>,
    pub observed: Observed,
}

/// A reference of an `in` port: an input file or an output of another instance.
#[derive(Debug, Clone, PartialEq)]
pub enum Ref {
    File(String),
    Out { instance: String, port: String },
}

/// One step instance of the file.
#[derive(Debug, Clone, PartialEq)]
pub struct Instance {
    pub id: String,
    /// The step id without the version (`features.detect`).
    pub step: String,
    pub version: u32,
    pub algorithm: Option<String>,
    pub preset: Option<String>,
    pub label: Option<String>,
    /// Port name and its references, in the order written.
    pub ins: Vec<(String, Vec<Ref>)>,
    /// Only the values that differ from the defaults, in the order written.
    pub params: Vec<(String, Value)>,
    /// The names in `params` whose value a person gave (`--set`, the Flow form), the key `user` of the file; the other values were written by whoever made the plan.
    pub user: Vec<String>,
}

impl Instance {
    /// `id@version` as the file writes it.
    pub fn step_ref(&self) -> String {
        format!("{}@{}", self.step, self.version)
    }
    /// The instances this one reads from, once each, in the order of its references.
    pub fn sources(&self) -> Vec<&str> {
        let mut v: Vec<&str> = Vec::new();
        for (_, refs) in &self.ins {
            for r in refs {
                if let Ref::Out { instance, .. } = r
                    && !v.contains(&instance.as_str())
                {
                    v.push(instance);
                }
            }
        }
        v
    }
}

/// A workflow file, `mzflow/2` or the old `mzflow/1` (no steps, only its log of operations).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Plan {
    pub format: String,
    pub program: Program,
    pub inputs: Vec<FileInput>,
    pub steps: Vec<Instance>,
    /// The log of `mzflow/1`, passed through untouched.
    pub operations: Option<Value>,
    /// The instance whose table the user marked as the final one (a user decision; nothing sets it automatically).
    pub final_table: Option<String>,
}

impl Plan {
    pub fn instance(&self, id: &str) -> Option<&Instance> {
        self.steps.iter().find(|s| s.id == id)
    }
    pub fn input(&self, name: &str) -> Option<&FileInput> {
        self.inputs.iter().find(|f| f.name == name)
    }
}
