//! The polymer as the molecule of the TP option (#9298): its request, the chain of steps (`tp.generate` from the chains, then the chains as targets
//! measured in the raw files) and the text of `parent.json`. Part of `auto_tp.rs`.

use super::*;

/// A polymer as the molecule of the TP option: the same cells as a row of a suspect list that is a polymer (`screen.suspects`). The chains of the polymer are what is
/// searched, and the reactions of the rule file are applied to each one. All text; `tp.generate` reads it and says which cell it cannot read.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct PolymerReq {
    pub name: String,
    /// The repeat unit as SMILES with two open ends (`*CC(Cl)*`).
    pub smiles: String,
    /// The repeat unit as a formula, when there is no SMILES.
    pub unit: String,
    /// One chain length or a range (`3-8`).
    pub n: String,
    /// `H/OH; H/acid`; empty: the common ends of a cut chain.
    pub ends: String,
    /// A molecule a chain may lose (`HCl`, `HCl:5`).
    pub loss: String,
}

/// The polymer of the request: the unit is the typed SMILES with two open ends, else the `unit` formula, and the typed text is the name when the unit is
/// given another way. A polymer with no unit or no length is `Impossible`, with what is missing.
pub(super) fn polymer_of(req: &TpRequest, p: &PolymerReq) -> Parent {
    let mut p = p.clone();
    let typed = req.query.trim();
    if typed.matches('*').count() == 2 && p.smiles.is_empty() {
        p.smiles = typed.to_string();
    } else if p.name.is_empty() {
        p.name = typed.to_string();
    }
    if p.smiles.is_empty() && p.unit.is_empty() {
        return Parent::Impossible(
            "a polymer needs its repeat unit: a SMILES with two open ends (*CC*) or its formula"
                .into(),
        );
    }
    if p.n.trim().is_empty() {
        return Parent::Impossible("a polymer needs the chain lengths, for example 3-8".into());
    }
    Parent::Polymer(p)
}

/// The chain of a polymer: the chains and their products from `tp.generate`, written as targets and measured in the raw files (`tp.suspects`, `features.union`,
/// `quant.targets`). There is no `tp.link`: the polymer is not in the files, so there is no parent row to find, no decay and no kinetics, and a run without any
/// chain ends with the full table and no product.
pub(super) fn polymer_chain(
    req: &TpRequest,
    p: &PolymerReq,
    f: &Facts,
    pol: i8,
    parent_sha: &str,
) -> Chain {
    if f.acquisition == "mrm" {
        return without("not_acquired", "TP search not planned in MRM: a product whose transition is not in the method is \"not acquired\", never \"no peak\"".into());
    }
    if f.resolution != "hr" {
        return without(
            "no_parent",
            "TP search of a polymer needs high resolution: the chains are told apart by their formula".into(),
        );
    }
    let Some((adduct, _)) = adduct_of(&req.adduct, pol) else {
        return without(
            "polarity",
            format!(
                "adduct {} does not fit the polarity of the group",
                req.adduct
            ),
        );
    };
    let cap = if req.max_per_generation == 0 {
        100
    } else {
        req.max_per_generation
    };
    let polarity = if pol < 0 { "-1" } else { "1" };
    let mut o = Out::default();
    let ids = polymer_steps(&mut o, req, polarity, &adduct, cap);
    let mut sha = Out::default();
    sha.str(parent_sha);
    let note = format!(
        "TP search of a polymer ({}, n {}): the short chains and the products of the reactions from each one are searched as formulas; the polymer itself is a solid and no signal of it is asked for, so the run does not stop when a chain is absent; no decay curve is made",
        if p.name.is_empty() { "unnamed" } else { &p.name },
        p.n
    );
    Chain {
        input: format!(
            ",{{\"name\":\"parent.json\",\"type\":\"structure\",\"sha256\":{}}}",
            sha.0
        ),
        steps: o.0,
        info: GroupTp {
            status: "planned",
            adduct,
            expected_mz: None,
            kinetics: "off",
            steps: ids,
            missing: "",
        },
        notes: vec![note],
    }
}

/// `tp.generate` from the polymer, then the chains as targets (`tps`, `tpu`) measured in the raw files (`tpq`)
/// and listed with their length, ends and reaction (`tpm`).
fn polymer_steps(
    o: &mut Out,
    req: &TpRequest,
    polarity: &str,
    adduct: &str,
    cap: u32,
) -> Vec<String> {
    let (parent_ref, idx) = ("file:parent.json", "idx.index");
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
    step(
        o,
        "tpm",
        "tp.chains@1",
        &[
            ("hypotheses", "tpg.hypotheses"),
            ("union", "tpu.union"),
            ("areas", "tpq.table"),
        ],
        &[],
    );
    ["tpg", "tps", "tpu", "tpq", "tpm"]
        .map(String::from)
        .to_vec()
}

/// The text of `parent.json` of a polymer: `{"polymer": {name, smiles or unit, n, ends, loss}}`, with the adduct and the profile as for a molecule.
pub(super) fn polymer_json(p: &PolymerReq, adduct: &str, profile: &str) -> String {
    let mut o = Out::default();
    o.raw("{\"polymer\":{\"name\":").str(&p.name);
    for (k, v) in [
        ("smiles", &p.smiles),
        ("unit", &p.unit),
        ("n", &p.n),
        ("ends", &p.ends),
        ("loss", &p.loss),
    ] {
        if !v.is_empty() {
            o.raw(",").str(k).raw(":").str(v);
        }
    }
    o.raw("}");
    if !by_polarity(adduct) {
        o.raw(",\"adduct\":").str(adduct);
    }
    if !profile.is_empty() {
        o.raw(",\"profile\":").str(profile);
    }
    o.raw("}\n");
    o.0
}
