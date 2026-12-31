//! Writer of the `prov/1` record of a run (`docs/studies/workflow/contract.schema.json`, def `prov1`): an entity for every file read or made, an activity for
//! every instance, the agent that ran them. The same inputs and parameters give the same text, but for `ms` and `heap_peak_bytes`.

use super::canon::value_text;
use super::check::Platform;
use super::run::Run;
use crate::json::{Out, Value};

/// The program that ran the plan. The build keys after `platform` are written only when present, so a record without them keeps its old bytes.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Agent {
    pub name: String,
    pub version: String,
    pub commit: Option<String>,
    /// `native` or `wasm`.
    pub platform: &'static str,
    /// Target of the build: `MZLAB_TARGET`, else `ARCH-OS`.
    pub target: Option<String>,
    /// `rustc -V` of the build (`MZLAB_RUSTC`).
    pub rustc: Option<String>,
    /// SHA-256 of `Cargo.lock` (`MZLAB_CARGO_LOCK_SHA256`).
    pub cargo_lock_sha256: Option<String>,
    /// Name -> SHA-256 of the code modules that ran (the CLI executable, the `.wasm` files of the page), sorted by name.
    pub modules: Vec<(String, String)>,
}

/// The agent of this build: crate version, platform and, from the variables the build tools set (`tools/prepara_sito.py`), `rustc` and the SHA-256 of
/// `Cargo.lock`. The full `commit` only comes from the caller (the CLI build script): the engine never reads `MZLAB_COMMIT`, so a `.wasm` built with it
/// set still has none and its bytes do not change at every commit. `modules` is left to the caller (it needs I/O).
pub fn build_agent(name: &str, commit: Option<&str>) -> Agent {
    let target = option_env!("MZLAB_TARGET")
        .map(str::to_string)
        .unwrap_or_else(|| {
            [std::env::consts::ARCH, std::env::consts::OS]
                .iter()
                .filter(|p| !p.is_empty())
                .copied()
                .collect::<Vec<_>>()
                .join("-")
        });
    Agent {
        name: name.into(),
        version: env!("CARGO_PKG_VERSION").into(),
        commit: commit.map(str::to_string),
        platform: Platform::current().name(),
        target: Some(target),
        rustc: option_env!("MZLAB_RUSTC").map(str::to_string),
        cargo_lock_sha256: option_env!("MZLAB_CARGO_LOCK_SHA256").map(str::to_string),
        modules: Vec::new(),
    }
}

/// Why an activity stopped: an `err.*` key and its values.
#[derive(Debug, Clone, PartialEq)]
pub struct ErrorRecord {
    pub error_key: String,
    pub params: Vec<(String, String)>,
    /// The inputs of a per-file step whose job failed, each with its own error key, in input order (`flow batch` drops them and runs the others). Not written
    /// in `prov/1`.
    pub files: Vec<(String, String)>,
}

/// The working memory a step asked for and the way it took: `memory`, `slabs` (same bytes in less memory) or `refused`.
#[derive(Debug, Clone, PartialEq)]
pub struct Mem {
    pub mb: f64,
    pub via: &'static str,
}

/// One parameter (or `preset`) with what each file used: `(file, value, proof)` in input order.
pub type ByFile = (String, Vec<(String, Value, Value)>);

/// What one instance did.
#[derive(Debug, Clone, PartialEq)]
pub struct Activity {
    pub instance: String,
    /// `id@version` of the step.
    pub step: String,
    /// `id@version` of the algorithm that ran.
    pub algorithm: Option<String>,
    pub preset: Option<String>,
    /// Canonical parameters, the measured ones included.
    pub params: Vec<(String, Value)>,
    pub params_sha256: String,
    /// Parameter, proof of the estimate.
    pub estimates: Vec<(String, Value)>,
    /// What each file used where the files disagree (a per-file step estimates on its own file): parameter (or `preset`) -> `(file, value, proof)` in input
    /// order. A name is here instead of in `params` and `estimates` when the files did not all use the same value.
    pub by_file: Vec<ByFile>,
    /// Parameter, who gave its value (`Resolved::origin`); a value the step measured is in `estimates` or `by_file` and has none.
    pub origin: Vec<(String, &'static str)>,
    /// Input of the plan, what the step says of it: only the per-file steps that tell write it; an alignment says it of its series under `""`.
    pub files: Vec<(String, Value)>,
    /// The value states a statistic accepted (`states::accepted`, a bit mask over the vocabulary; 0 = none): only the steps with a `states` parameter write it.
    pub states: u8,
    pub used: Vec<String>,
    pub generated: Vec<String>,
    pub ms: f64,
    pub heap_peak_bytes: Option<u64>,
    /// The estimate of the memory of the step, when it has one (feature alignment); it does not depend on the run, the way does on the budget.
    pub mem: Option<Mem>,
    /// `warn.*` keys: what the step noticed and went on with.
    pub warnings: Vec<String>,
    pub error: Option<ErrorRecord>,
    pub cached: bool,
    /// `citation_key` of the step and of the algorithm that ran.
    pub references: Vec<String>,
}

fn object(o: &mut Out, kv: &[(String, Value)]) {
    let mut kv: Vec<&(String, Value)> = kv.iter().collect();
    crate::sortc::slice_by(&mut kv, |a, b| a.0.cmp(&b.0));
    o.raw("{");
    for (k, (key, v)) in kv.into_iter().enumerate() {
        o.raw(if k > 0 { "," } else { "" })
            .str(key)
            .raw(":")
            .raw(&value_text(v));
    }
    o.raw("}");
}

/// `"states":[...]`: the words of the mask in the order of the vocabulary. One copy, out of line (this module is linked into the nearly full `rotte`).
#[inline(never)]
fn states_member(o: &mut Out, mask: u8) {
    o.raw(",\"states\":[");
    let mut sep = "";
    for (i, w) in crate::value_word::STATES.iter().enumerate() {
        if mask >> i & 1 == 1 {
            o.raw(sep).str(w);
            sep = ",";
        }
    }
    o.raw("]");
}

/// `"by_file":{"name":[{"file","value","proof"?}]}`: what each file used where the files disagree, in input order. Out of line like `states_member`.
#[inline(never)]
pub fn by_file_member(o: &mut Out, by: &[ByFile]) {
    let mut by: Vec<_> = by.iter().collect();
    crate::sortc::slice_by(&mut by, |a, b| a.0.cmp(&b.0));
    o.raw(",\"by_file\":{");
    for (k, (name, list)) in by.into_iter().enumerate() {
        o.raw(if k > 0 { "," } else { "" }).str(name).raw(":[");
        for (j, (file, value, proof)) in list.iter().enumerate() {
            o.raw(if j > 0 { "," } else { "" })
                .raw("{\"file\":")
                .str(file);
            o.raw(",\"value\":").raw(&value_text(value));
            if *proof != Value::Null {
                o.raw(",\"proof\":").raw(&value_text(proof));
            }
            o.raw("}");
        }
        o.raw("]");
    }
    o.raw("}");
}

fn activity(o: &mut Out, a: &Activity) {
    o.str(&a.instance).raw(":{\"step\":").str(&a.step);
    if let Some(x) = &a.algorithm {
        o.raw(",\"algorithm\":").str(x);
    }
    if let Some(x) = &a.preset {
        o.raw(",\"preset\":").str(x);
    }
    o.raw(",\"params\":");
    object(o, &a.params);
    o.raw(",\"params_sha256\":").str(&a.params_sha256);
    if !a.estimates.is_empty() {
        o.raw(",\"estimates\":");
        object(o, &a.estimates);
    }
    if !a.by_file.is_empty() {
        by_file_member(o, &a.by_file);
    }
    if !a.origin.is_empty() {
        o.raw(",\"origin\":{");
        for (k, (name, who)) in a.origin.iter().enumerate() {
            o.raw(if k > 0 { "," } else { "" })
                .str(name)
                .raw(":")
                .str(who);
        }
        o.raw("}");
    }
    if !a.files.is_empty() {
        o.raw(",\"files\":");
        object(o, &a.files);
    }
    if a.states != 0 {
        states_member(o, a.states);
    }
    o.raw(",\"used\":");
    o.strs(&a.used);
    o.raw(",\"generated\":");
    o.strs(&a.generated);
    o.raw(",\"ms\":").num((a.ms * 10.0).round() / 10.0);
    if let Some(h) = a.heap_peak_bytes {
        o.raw(",\"heap_peak_bytes\":").int(h as i64);
    }
    if let Some(m) = &a.mem {
        o.raw(",\"mem_mb\":")
            .num((m.mb * 10.0).round() / 10.0)
            .raw(",\"via\":")
            .str(m.via);
    }
    if !a.warnings.is_empty() {
        o.raw(",\"warnings\":");
        o.strs(&a.warnings);
    }
    if let Some(e) = &a.error {
        o.raw(",\"error\":{\"error_key\":")
            .str(&e.error_key)
            .raw(",\"params\":{");
        for (k, (name, v)) in e.params.iter().enumerate() {
            o.raw(if k > 0 { "," } else { "" })
                .str(name)
                .raw(":")
                .str(v);
        }
        o.raw("}}");
    }
    if a.cached {
        o.raw(",\"cached\":true");
    }
    if !a.references.is_empty() {
        o.raw(",\"references\":");
        o.strs(&a.references);
    }
    o.raw("}");
}

/// The assistant that launched a run: the key `llm` of `prov/1`, absent for a run the user started.
#[derive(Debug, Clone, PartialEq)]
pub struct LlmRef {
    pub log_sha256: String,
    pub turn: u32,
    pub provider: String,
    pub model: String,
    pub level: String,
}

/// The `prov/1` text of a run; `plan_sha256` is the SHA-256 of the file that was run.
pub fn prov_json(agent: &Agent, plan_sha256: Option<&str>, run: &Run) -> String {
    prov_json_llm(agent, plan_sha256, run, None)
}

/// `prov_json` plus, when an assistant launched the run, `llm{log_sha256, turn, provider, model, level}`; with `None` the bytes are those of `prov_json`.
pub fn prov_json_llm(
    agent: &Agent,
    plan_sha256: Option<&str>,
    run: &Run,
    llm: Option<&LlmRef>,
) -> String {
    let mut o = Out::default();
    o.raw("{\"schema\":\"prov/1\",\"agent\":{\"name\":")
        .str(&agent.name);
    o.raw(",\"version\":").str(&agent.version);
    if let Some(c) = &agent.commit {
        o.raw(",\"commit\":").str(c);
    }
    o.raw(",\"platform\":").str(agent.platform);
    for (key, v) in [
        ("target", &agent.target),
        ("rustc", &agent.rustc),
        ("cargo_lock_sha256", &agent.cargo_lock_sha256),
    ] {
        if let Some(v) = v {
            o.raw(",\"").raw(key).raw("\":").str(v);
        }
    }
    if !agent.modules.is_empty() {
        let mut m: Vec<_> = agent.modules.iter().collect();
        crate::sortc::slice_ord(&mut m);
        o.raw(",\"modules\":{");
        for (k, (name, sha)) in m.into_iter().enumerate() {
            o.raw(if k > 0 { "," } else { "" })
                .str(name)
                .raw(":")
                .str(sha);
        }
        o.raw("}");
    }
    o.raw("}");
    if let Some(p) = plan_sha256 {
        o.raw(",\"plan_sha256\":").str(p);
    }
    o.raw(",\"entity\":{");
    for (k, (key, e)) in run.entities.iter().enumerate() {
        o.raw(if k > 0 { "," } else { "" }).str(key);
        o.raw(":{\"sha256\":")
            .str(&e.sha256)
            .raw(",\"bytes\":")
            .int(e.bytes as i64);
        o.raw(",\"type\":").str(e.ty.name());
        if let Some(l) = &e.label {
            o.raw(",\"label\":").str(l);
        }
        o.raw("}");
    }
    o.raw("},\"activity\":{");
    for (k, a) in run.activities.iter().enumerate() {
        o.raw(if k > 0 { "," } else { "" });
        activity(&mut o, a);
    }
    o.raw("}");
    if let Some(l) = llm {
        llm_block(&mut o, l);
    }
    o.raw("}\n");
    o.0
}

fn llm_block(o: &mut Out, l: &LlmRef) {
    o.raw(",\"llm\":{\"log_sha256\":").str(&l.log_sha256);
    o.raw(",\"turn\":").int(i64::from(l.turn));
    o.raw(",\"provider\":").str(&l.provider);
    o.raw(",\"model\":").str(&l.model);
    o.raw(",\"level\":").str(&l.level).raw("}");
}

/// A `prov/1` text that was written without the assistant, with `llm` added: the same bytes as `prov_json_llm` with `Some`. Used where the text comes from the runner.
pub fn prov_with_llm(prov: &str, llm: &LlmRef) -> String {
    let mut o = Out::default();
    let t = prov.trim_end();
    o.raw(t.strip_suffix('}').unwrap_or(t));
    llm_block(&mut o, llm);
    o.raw("}\n");
    o.0
}

#[cfg(test)]
#[path = "prov_tests.rs"]
mod tests;
