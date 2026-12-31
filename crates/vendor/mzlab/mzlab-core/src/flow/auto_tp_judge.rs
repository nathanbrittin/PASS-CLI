//! The steps of `flow auto --tp` that judge the products `tp.link` found: the network, the scheme and the place of the change, and, when the user confirmed the times, the
//! course of each one and the support of its link to the parent. They add files: the tables and the CSV stay as they are.

use super::auto_tp::step;
use crate::json::Out;

/// What the MS2 and the masses say about the products `tp.link` found: which rule joins one to another, and, with a structure, which zone of the parent changed.
pub(super) fn evidence(o: &mut Out, structure: bool, ids: &mut Vec<String>) {
    let tp = "tpl.tp";
    let ins = [("tp", tp), ("table", tp), ("samples", "file:samples.json")];
    step(o, "tpn", "tp.network@1", &ins, &[]);
    ids.push("tpn".into());
    let mut ins = vec![("tp", tp), ("network", "tpn.network")];
    if structure {
        ins.push(("parent", "file:parent.json"));
    }
    step(o, "tpd", "tp.scheme@1", &ins, &[]);
    ids.push("tpd".into());
    if structure {
        let ins = [("tp", tp), ("parent", "file:parent.json")];
        step(o, "tpp", "tp.position@1", &ins, &[]);
        ids.push("tpp".into());
    }
}

/// The kinetics of the areas of the products (`tpk`), when the user confirmed the roles and the times.
pub(super) fn kinetics(o: &mut Out, ids: &mut Vec<String>) {
    let ins = [("areas", "tpq.table"), ("samples", "file:samples.json")];
    step(o, "tpk", "quant.kinetics@1", &ins, &[]);
    ids.push("tpk".into());
}

/// How each product goes over time (`tpo`, kinetic-class/1) and what supports its link to the parent: MS2, retention time, kinetics (`tpe`, pillars/1).
pub(super) fn course(o: &mut Out, ids: &mut Vec<String>) {
    let samples = ("samples", "file:samples.json");
    let ins = [("table", "tpl.tp"), samples];
    step(o, "tpo", "table.kinetic_class@1", &ins, &[]);
    step(o, "tpe", "tp.pillars@1", &[("tp", "tpl.tp"), samples], &[]);
    ids.extend(["tpo".into(), "tpe".into()]);
}
