//! The `flowauto/1` document of `flow auto`: the groups with their plans, the files left out and why, and the value of every decision.

use super::auto::Auto;
use super::auto_tp::{GroupTp, Parent};
use super::plan_json;
use crate::json::Out;

/// Stable keys; groups in the order of their key, files by name. The plan and the sample list are the documents `mzflow/2` and `samples/1` as they are.
pub fn auto_json(a: &Auto) -> String {
    let mut o = Out::default();
    o.raw("{\"schema\":\"flowauto/1\",\"preset\":")
        .str(&a.preset);
    o.raw(",\"files\":")
        .num(a.files as f64)
        .raw(",\"groups\":[");
    for (k, g) in a.groups.iter().enumerate() {
        group_json(&mut o, k, g);
    }
    o.raw("],\"skipped\":[");
    for (i, s) in a.skipped.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" })
            .raw("{\"file\":")
            .str(&s.file)
            .raw(",\"reason\":")
            .str(s.reason);
        o.raw(",\"detail\":").str(&s.detail).raw("}");
    }
    o.raw("]");
    if let Some(p) = &a.tp {
        o.raw(",\"tp\":");
        parent_json(&mut o, p);
    }
    o.raw("}\n");
    o.0
}

/// How the molecule of the TP option was read: `state`, and what was found or why not.
pub(super) fn parent_json(o: &mut Out, p: &Parent) {
    o.raw("{\"state\":").str(p.key());
    match p {
        Parent::Found(c) => {
            o.raw(",\"name\":").str(&c.name).raw(",\"id\":").str(&c.id);
            o.raw(",\"formula\":")
                .str(&c.formula)
                .raw(",\"structure\":");
            o.raw(if c.smiles.is_empty() { "false" } else { "true" });
        }
        Parent::Formula(f) => {
            o.raw(",\"formula\":").str(f).raw(",\"structure\":false");
        }
        Parent::Polymer(q) => {
            o.raw(",\"name\":").str(&q.name);
            o.raw(",\"unit\":").str(if q.smiles.is_empty() {
                &q.unit
            } else {
                &q.smiles
            });
            o.raw(",\"n\":").str(&q.n).raw(",\"structure\":false");
        }
        Parent::Ambiguous(list) => {
            o.raw(",\"candidates\":[");
            for (i, c) in list.iter().enumerate() {
                o.raw(if i > 0 { "," } else { "" })
                    .raw("{\"id\":")
                    .str(&c.id);
                o.raw(",\"name\":")
                    .str(&c.name)
                    .raw(",\"formula\":")
                    .str(&c.formula)
                    .raw("}");
            }
            o.raw("]");
        }
        Parent::Impossible(why) => {
            o.raw(",\"reason\":").str(why);
        }
        Parent::Unknown => {}
    }
    o.raw("}");
}

pub(super) fn group_tp(o: &mut Out, t: &GroupTp) {
    o.raw(",\"tp\":{\"status\":")
        .str(t.status)
        .raw(",\"adduct\":")
        .str(&t.adduct);
    o.raw(",\"expected_mz\":");
    match t.expected_mz {
        Some(m) => o.raw(&format!("{m:.6}")),
        None => o.raw("null"),
    };
    o.raw(",\"kinetics\":").str(t.kinetics).raw(",\"steps\":[");
    for (i, s) in t.steps.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" }).str(s);
    }
    o.raw("]");
    if !t.missing.is_empty() {
        o.raw(",\"missing\":").str(t.missing);
    }
    o.raw("}");
}

/// One group, `k` its position.
fn group_json(o: &mut Out, k: usize, g: &super::auto::Group) {
    o.raw(if k > 0 { "," } else { "" })
        .raw("{\"id\":")
        .str(&g.id)
        .raw(",\"preset\":")
        .str(&g.preset);
    o.raw(",\"reason\":")
        .str(&g.reason)
        .raw(",\"count\":")
        .num(g.files.len() as f64);
    o.raw(",\"acquisition\":")
        .str(&g.acquisition)
        .raw(",\"resolution\":")
        .str(&g.resolution);
    o.raw(",\"polarity\":")
        .num(f64::from(g.polarity))
        .raw(",\"lc\":")
        .str(&g.lc);
    o.raw(",\"ok\":").raw(if g.problems.is_empty() {
        "true"
    } else {
        "false"
    });
    o.raw(",\"files\":[");
    for (i, f) in g.files.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" }).str(f);
    }
    o.raw("],\"roles\":[");
    for (i, r) in g.roles.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" })
            .raw("{\"file\":")
            .str(&r.file)
            .raw(",\"role\":")
            .str(&r.role);
        o.raw(",\"doubtful\":")
            .raw(if r.doubtful { "true" } else { "false" });
        // only on a role the user gave: the document of the other files keeps its bytes
        o.raw(if r.chosen { ",\"from\":\"user\"}" } else { "}" });
    }
    o.raw("],\"decisions\":[");
    for (i, d) in g.decisions.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" })
            .raw("{\"instance\":")
            .str(&d.instance)
            .raw(",\"param\":")
            .str(&d.param);
        o.raw(",\"value\":")
            .str(&d.value)
            .raw(",\"unit\":")
            .str(&d.unit)
            .raw(",\"origin\":")
            .str(d.origin);
        o.raw(",\"reason\":").str(&d.reason).raw("}");
    }
    o.raw("],\"notes\":[");
    for (i, n) in g.notes.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" }).str(n);
    }
    o.raw("]");
    if let Some(t) = &g.tp {
        group_tp(o, t);
    }
    o.raw(",\"problems\":[");
    for (i, (inst, key)) in g.problems.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" })
            .raw("{\"instance\":")
            .str(inst)
            .raw(",\"error_key\":")
            .str(key)
            .raw("}");
    }
    o.raw("],\"samples\":").raw(g.samples_json.trim());
    o.raw(",\"plan\":").raw(plan_json(&g.plan).trim()).raw("}");
}
