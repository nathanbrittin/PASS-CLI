//! The TP option of `flow auto`: one molecule chosen by the user becomes the parent card (name, formula, structure), the rules of one generation and the
//! chain that searches its transformation products in each group. HR groups get `tp.generate`, `tp.link`, `tp.filter` and, for the products the table
//! misses, `tp.suspects`, `features.union`, `quant.targets`, then `tp.network`, `tp.scheme` and, with a structure, `tp.position`; unit-resolution groups get the weak `tp.dig_lr` apart; MRM groups get no chain (the transitions
//! are the method's). Pure, no network: the caller reads the catalogue and gives the candidates it found for the name.

use super::auto::Facts;
use super::auto_tp_judge::{course, evidence, kinetics};
use super::auto_tp_text::{drawn, formula_of};
use crate::elements::{self, PROTON};
use crate::json::Out;

/// A molecule of the local catalogue (the hits of `mol find`).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Candidate {
    pub id: String,
    pub name: String,
    pub formula: String,
    pub smiles: String,
    pub synonyms: Vec<String>,
}

pub use polymer::PolymerReq;
use polymer::{polymer_chain, polymer_json, polymer_of};

/// What the user asks for with the TP option.
#[derive(Debug, Clone, Default)]
pub struct TpRequest {
    /// The name, synonym, formula or SMILES typed (or the name of the chosen record).
    pub query: String,
    /// The catalogue records found for it, in any order.
    pub candidates: Vec<Candidate>,
    /// `[M+H]+`, `[M-H]-`, `[M+Na]+`, `[M+NH4]+` or `[M+Cl]-`; empty: the one of the polarity of the group.
    pub adduct: String,
    /// Formulas kept per generation (0: `DEFAULT_MAX_PER_GENERATION`).
    pub max_per_generation: u32,
    /// The user confirmed the roles and times of the files in the dialog (the kinetics need it).
    pub roles_confirmed: bool,
    /// The set of reactions of the rule file (`profiles` of `regole_tp_3.json`); empty: the default one of the file. Written in `parent.json`.
    pub profile: String,
    /// The molecule is a polymer: its chains are searched and no signal of the polymer is asked for. `query` may hold the SMILES of the unit or the name.
    pub polymer: Option<PolymerReq>,
}

/// How the typed molecule was read.
#[derive(Debug, Clone, PartialEq)]
pub enum Parent {
    /// One record: name, formula and structure are known. A typed SMILES is a record without a name.
    Found(Candidate),
    /// A formula only: no structure, so the rules with groups are not used.
    Formula(String),
    /// Several records answer the name; the user chooses, nothing is guessed.
    Ambiguous(Vec<Candidate>),
    /// A polymer: a solid, so there is no parent in the files to find; its short chains and their products are searched.
    Polymer(PolymerReq),
    /// The text is not a molecule of the catalogue and not a formula.
    Unknown,
    /// A formula that cannot exist (an element that is not known, no atoms, a zero count).
    Impossible(String),
}

fn norm(s: &str) -> String {
    s.chars()
        .filter(|c| c.is_alphanumeric())
        .flat_map(char::to_lowercase)
        .collect()
}

/// Reads the typed text: a record of the catalogue by exact name or synonym first, then a SMILES, then a formula.
pub fn resolve(req: &TpRequest) -> Parent {
    if let Some(p) = &req.polymer {
        return polymer_of(req, p);
    }
    let q = norm(&req.query);
    let mut hit: Vec<&Candidate> = req
        .candidates
        .iter()
        .filter(|c| {
            !q.is_empty() && (norm(&c.name) == q || c.synonyms.iter().any(|s| norm(s) == q))
        })
        .collect();
    crate::sortc::any_by(&mut hit, |a, b| a.id.cmp(&b.id));
    hit.dedup_by(|a, b| a.id == b.id);
    match hit.as_slice() {
        [one] => return Parent::Found((*one).clone()),
        [] => {}
        many => return Parent::Ambiguous(many.iter().map(|c| (*c).clone()).collect()),
    }
    if let Some(c) = drawn(&req.query) {
        return Parent::Found(c);
    }
    match formula_of(&req.query) {
        Some(Ok(f)) => Parent::Formula(f),
        Some(Err(why)) => Parent::Impossible(why),
        None => Parent::Unknown,
    }
}

impl Parent {
    /// The formula to search from, when there is one.
    pub fn formula(&self) -> Option<&str> {
        match self {
            Parent::Found(c) => Some(&c.formula),
            Parent::Formula(f) => Some(f),
            _ => None,
        }
    }
    pub fn key(&self) -> &'static str {
        match self {
            Parent::Found(_) => "found",
            Parent::Formula(_) => "formula",
            Parent::Polymer(_) => "polymer",
            Parent::Ambiguous(_) => "ambiguous",
            Parent::Unknown => "unknown",
            Parent::Impossible(_) => "impossible",
        }
    }
}

/// The adduct written, or the default of the polarity; with the mass it adds to M.
pub fn adduct_of(want: &str, pol: i8) -> Option<(String, f64)> {
    let e = 0.000_548_579_909;
    let m = |s: &str| elements::mass_of(s).unwrap_or(0.0);
    let all = [
        ("[M+H]+", PROTON),
        ("[M+Na]+", m("Na") - e),
        ("[M+NH4]+", m("N") + 4.0 * m("H") - e),
        ("[M-H]-", -PROTON),
        ("[M+Cl]-", m("Cl") + e),
    ];
    let neg = |a: &str| a.ends_with('-');
    let pick = if want.is_empty() {
        if pol < 0 {
            "[M-H]-"
        } else {
            "[M+H]+"
        }
    } else {
        want
    };
    all.iter()
        .find(|(a, _)| *a == pick && (pol == 0 || neg(a) == (pol < 0)))
        .map(|(a, d)| ((*a).to_string(), *d))
}

/// The adduct a group has when none is asked: left out of the plan and of `parent.json`, which keep the bytes they had (empty: a group without a chain).
fn by_polarity(adduct: &str) -> bool {
    matches!(adduct, "" | "[M+H]+" | "[M-H]-")
}

/// What the TP option does in one group, for the dialog before Start.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct GroupTp {
    /// `planned`, `weak` (unit resolution), `not_acquired` (MRM), `no_parent` or `polarity`.
    pub status: &'static str,
    pub adduct: String,
    pub expected_mz: Option<f64>,
    pub kinetics: &'static str,
    pub steps: Vec<String>,
    /// The role no file of the group has and `tp.link` needs: `control` (a time zero, a blank or a dark control), `treated` or empty.
    pub missing: &'static str,
}

/// The extra inputs and steps of a group (JSON fragments to append) and its summary.
#[derive(Default)]
pub struct Chain {
    pub input: String,
    pub steps: String,
    pub info: GroupTp,
    pub notes: Vec<String>,
}

pub(super) fn step(
    o: &mut Out,
    id: &str,
    name: &str,
    ins: &[(&str, &str)],
    params: &[(&str, String)],
) {
    o.raw(",{\"id\":")
        .str(id)
        .raw(",\"step\":")
        .str(name)
        .raw(",\"in\":{");
    for (k, (port, r)) in ins.iter().enumerate() {
        o.raw(if k > 0 { "," } else { "" }).str(port).raw(":[");
        for (i, one) in r.split(',').enumerate() {
            o.raw(if i > 0 { "," } else { "" }).str(one);
        }
        o.raw("]");
    }
    o.raw("}");
    if !params.is_empty() {
        o.raw(",\"params\":{");
        for (k, (p, v)) in params.iter().enumerate() {
            o.raw(if k > 0 { "," } else { "" }).str(p).raw(":").raw(v);
        }
        o.raw("}");
    }
    o.raw("}");
}

/// The chain of a group: the parent file's hash and whether the samples hold more than one time come from the group's own sample list.
pub fn chain_of(
    req: &TpRequest,
    parent: &Parent,
    f: &Facts,
    pol: i8,
    list: &[crate::samples::Sample],
) -> Chain {
    let adduct = adduct_of(&req.adduct, pol).map_or(String::new(), |a| a.0);
    let sha = parent_json(parent, &adduct, &req.profile)
        .map_or(String::new(), |t| crate::budget::sha256_hex(t.as_bytes()));
    let mut times = list.iter().filter_map(|s| s.time_min.map(f64::to_bits));
    let first = times.next();
    let series = times.any(|t| Some(t) != first);
    let treated = !crate::samples::per_tp(list).treated.is_empty();
    let mut c = chain(req, parent, f, pol, &sha, (series, treated));
    if c.info.status == "planned" && !matches!(parent, Parent::Polymer(_)) {
        c.info.missing = crate::samples::missing_role(list);
        c.notes.extend(roles_note(list, c.info.missing));
    }
    c
}

/// What the roles of the group mean for `tp.link`, said before the run: the one that is missing, or treated files without a time.
fn roles_note(list: &[crate::samples::Sample], missing: &str) -> Option<String> {
    let needs = match missing {
        "treated" => "a treated file (role sample)",
        "control" => "a file to compare it with (role t0, blank or dark)",
        _ => {
            return crate::samples::per_tp(list).treated.is_empty().then(|| {
                "the treated files have no time: the products are judged against the controls only, without kinetics".to_string()
            });
        }
    };
    Some(format!(
        "the search for products needs {needs} and the group has none: set the role in the sample list"
    ))
}

/// The parameters of `tp.generate`; the adduct only when it is not the one of the polarity.
fn generate_params(
    profile: &str,
    polarity: &str,
    adduct: &str,
    cap: u32,
) -> Vec<(&'static str, String)> {
    // Include phase II conjugates of phase I products in both generation and filtering.
    let depth = if profile == "metabolism_I_II" {
        "2"
    } else {
        "1"
    };
    let mut params = vec![
        ("polarity", polarity.to_string()),
        ("max_steps", depth.into()),
        ("max_per_generation", cap.to_string()),
        ("generation_log", "true".into()),
        ("formula_filter", "true".into()),
        ("filter_steps", depth.into()),
    ];
    if !by_polarity(adduct) {
        let mut name = Out::default();
        name.str(adduct);
        params.push(("adduct", name.0));
    }
    params
}

/// Da on each side of an m/z for the targets made of a high-resolution table and for their areas: the 0.5 Da the steps start from belongs to unit
/// resolution, and here it would join neighbouring ions and sum the background of a whole mass into the area.
const HR_DA: f64 = 0.01;
/// Formulas one generation of `tp.generate` keeps when the request gives no cap: 200 (measured on the development studies, #10032: 56 of the 61 known products
/// the rules can reach instead of 38 at 100, with the rows shown unchanged and the time of the 13-file series within +10 %; 300 costs +17 % in time).
pub const DEFAULT_MAX_PER_GENERATION: u32 = 200;

fn hr_steps(
    o: &mut Out,
    req: &TpRequest,
    polarity: &str,
    adduct: &str,
    cap: u32,
    (time_known, treated, structure): (bool, bool, bool),
) -> Vec<String> {
    let (parent_ref, table, idx) = ("file:parent.json", "gap.table", "idx.index");
    let params = generate_params(&req.profile, polarity, adduct, cap);
    step(
        o,
        "tpg",
        "tp.generate@1",
        &[("parent", parent_ref), ("index", idx)],
        &params,
    );
    step(
        o,
        "tpl",
        "tp.link@2",
        &[
            ("table", table),
            ("samples", "file:samples.json"),
            ("parent", parent_ref),
            ("index", idx),
            ("hypotheses", "tpg.hypotheses"),
        ],
        &[("polarity", polarity.to_string())],
    );
    // the table the page shows: the rows of `gap` and the products `tp.link` adds, numbered again. `csv` stays, for when `tp.link` cannot run
    step(
        o,
        "tpc",
        "export.table_csv@1",
        &[("table", "tpl.tp"), ("samples", "file:samples.json")],
        &[],
    );
    step(
        o,
        "tpf",
        "tp.filter@2",
        &[("tp", "tpl.tp"), ("hypotheses", "tpg.hypotheses")],
        &[],
    );
    step(
        o,
        "tps",
        "tp.suspects@1",
        &[("hypotheses", "tpg.hypotheses")],
        &[],
    );
    step(
        o,
        "tpu",
        "features.union@1",
        &[("table", "tps.table,gap.table")],
        &[("da", HR_DA.to_string())],
    );
    step(
        o,
        "tpq",
        "quant.targets@1",
        &[("raw", idx), ("targets", "tpu.targets")],
        &[("da", HR_DA.to_string())],
    );
    let mut ids: Vec<String> = ["tpg", "tpl", "tpc", "tpf", "tps", "tpu", "tpq"]
        .map(String::from)
        .to_vec();
    if req.roles_confirmed && time_known {
        kinetics(o, &mut ids);
    }
    evidence(o, structure, &mut ids);
    if req.roles_confirmed && time_known && treated {
        course(o, &mut ids);
    }
    ids
}

fn notes_of(
    parent: &Parent,
    (hr, kinetics): (bool, &str),
    cap: u32,
    (adduct, mz): (&str, f64),
) -> Vec<String> {
    let mut notes = vec![format!("TP search: one generation, at most {cap} formulas; expected m/z {mz:.4} as {adduct}; the search runs even if the parent is absent from the files")];
    if matches!(parent, Parent::Formula(_)) {
        notes.push("the parent is a formula only: rules that need a structure are not used".into());
    }
    if !hr {
        notes.push("unit resolution: tp.dig_lr proposes candidates apart; the areas of the table are untouched".into());
        if !by_polarity(adduct) {
            notes.push(format!("unit resolution: {adduct} is used for the parent only, the products are searched as the ion of the polarity"));
        }
    }
    if kinetics != "ready" {
        notes.push("no kinetics: roles and times must be confirmed in the dialog, never taken from one file".into());
    }
    notes
}

fn without(status: &'static str, note: String) -> Chain {
    Chain {
        input: String::new(),
        steps: String::new(),
        info: GroupTp {
            status,
            kinetics: "off",
            ..GroupTp::default()
        },
        notes: vec![note],
    }
}

fn lr_steps(o: &mut Out) -> Vec<String> {
    let ins = [
        ("table", "gap.table"),
        ("samples", "file:samples.json"),
        ("parent", "file:parent.json"),
        ("index", "idx.index"),
    ];
    step(o, "tpd", "tp.dig_lr@1", &ins, &[("max_steps", "1".into())]);
    vec!["tpd".to_string()]
}

/// The chain for one group, or why it has none.
pub fn chain(
    req: &TpRequest,
    parent: &Parent,
    f: &Facts,
    pol: i8,
    parent_sha: &str,
    (time_known, treated): (bool, bool),
) -> Chain {
    let none = without;
    if let Parent::Polymer(p) = parent {
        return polymer_chain(req, p, f, pol, parent_sha);
    }
    let Some(formula) = parent.formula() else {
        return none(
            "no_parent",
            "TP search left out: the molecule is not resolved".into(),
        );
    };
    if f.acquisition == "mrm" {
        return none("not_acquired", "TP search not planned in MRM: a product whose transition is not in the method is \"not acquired\", never \"no peak\"".into());
    }
    let Some((adduct, delta)) = adduct_of(&req.adduct, pol) else {
        return none(
            "polarity",
            format!(
                "adduct {} does not fit the polarity of the group",
                req.adduct
            ),
        );
    };
    let mass = elements::parse_formula(formula)
        .map(|f| elements::mass(&f))
        .unwrap_or(0.0);
    let cap = if req.max_per_generation == 0 {
        DEFAULT_MAX_PER_GENERATION
    } else {
        req.max_per_generation
    };
    let hr = f.resolution == "hr";
    let mut o = Out::default();
    let ids = if hr {
        let polarity = if pol < 0 { "-1" } else { "1" };
        let structure = matches!(parent, Parent::Found(c) if !c.smiles.is_empty());
        let series = (time_known, treated, structure);
        hr_steps(&mut o, req, polarity, &adduct, cap, series)
    } else {
        lr_steps(&mut o)
    };
    let kinetics = if !req.roles_confirmed {
        "needs_confirmation"
    } else if !time_known {
        "no_times"
    } else {
        "ready"
    };
    let notes = notes_of(parent, (hr, kinetics), cap, (&adduct, mass + delta));
    let mut sha = Out::default();
    sha.str(parent_sha);
    let input = format!(
        ",{{\"name\":\"parent.json\",\"type\":\"structure\",\"sha256\":{}}}",
        sha.0
    );
    Chain {
        input,
        steps: o.0,
        info: GroupTp {
            status: if hr { "planned" } else { "weak" },
            adduct,
            expected_mz: Some(mass + delta),
            kinetics,
            steps: ids,
            missing: "",
        },
        notes,
    }
}

/// The text of `parent.json`, the file the plan reads (`{name, formula, smiles}`, `adduct` when it is not the one of the polarity, and `profile` when the user
/// chose a set of reactions: without them the bytes are the same as before).
pub fn parent_json(p: &Parent, adduct: &str, profile: &str) -> Option<String> {
    let (n, f, s) = match p {
        Parent::Found(c) => (c.name.as_str(), c.formula.as_str(), c.smiles.as_str()),
        Parent::Formula(f) => ("", f.as_str(), ""),
        Parent::Polymer(q) => return Some(polymer_json(q, adduct, profile)),
        _ => return None,
    };
    let mut o = Out::default();
    o.raw("{\"name\":")
        .str(n)
        .raw(",\"formula\":")
        .str(f)
        .raw(",\"smiles\":")
        .str(s);
    if !by_polarity(adduct) {
        o.raw(",\"adduct\":").str(adduct);
    }
    if !profile.is_empty() {
        o.raw(",\"profile\":").str(profile);
    }
    o.raw("}\n");
    Some(o.0)
}

#[path = "auto_tp_polymer.rs"]
mod polymer;

#[cfg(test)]
#[path = "auto_tp_tests.rs"]
mod tests;
