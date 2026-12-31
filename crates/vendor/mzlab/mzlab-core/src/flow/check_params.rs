//! The parameters an instance writes against the ones its step declares: unknown names, wrong types, values out of range.
//! Used by `check` and by the check of `meta.compare` in the CLI crate; the page has the same rules in `flow/lazy/flow-check.js` (`F.paramProblems`).

use super::canon::{declared, effective};
use super::{Instance, Problem};
use crate::json::Value;
use crate::kendrick::unit_of;
use crate::step::{Kind, Param, Step};

fn param_error(p: &Param, v: &Value) -> Option<&'static str> {
    let num = |x: &Value| x.f64().filter(|n| n.is_finite());
    let out_of = |n: f64| p.min.is_some_and(|m| n < m) || p.max.is_some_and(|m| n > m);
    match &p.kind {
        Kind::Number => match num(v) {
            None => Some("err.flow.param.type"),
            Some(n) if out_of(n) => Some("err.flow.param.range"),
            Some(_) => None,
        },
        Kind::Integer => match num(v) {
            Some(n) if n.fract() != 0.0 => Some("err.flow.param.type"),
            None => Some("err.flow.param.type"),
            Some(n) if out_of(n) => Some("err.flow.param.range"),
            Some(_) => None,
        },
        Kind::Bool => v.bool().is_none().then_some("err.flow.param.type"),
        Kind::Text if p.list == Some("unit") => match v.str() {
            None => Some("err.flow.param.type"),
            Some(t) if p.examples.contains(&t) || unit_of(t).is_ok() => None,
            Some(_) => Some("err.flow.param.unit"),
        },
        Kind::Text => v.str().is_none().then_some("err.flow.param.type"),
        Kind::Pair(min) => match (v.at(0).and_then(num), v.at(1).and_then(num), v.arr().len()) {
            (Some(a), Some(b), 2) if a >= *min && b >= a => None,
            (Some(_), Some(_), 2) => Some("err.flow.param.range"),
            _ => Some("err.flow.param.type"),
        },
        Kind::Choice(all) => (!all.contains(v)).then_some("err.flow.param.range"),
    }
}

/// The problems of the parameters of `i`, in the order they are written.
pub fn param_problems(i: &Instance, step: &Step) -> Vec<Problem> {
    let algorithm = effective(i, step).ok().and_then(|(a, _)| a);
    let known: Vec<&Param> = declared(step, algorithm).collect();
    let mut out = Vec::new();
    for (name, v) in &i.params {
        let key = match known.iter().find(|p| p.name == name) {
            None => Some("err.flow.param.unknown"),
            Some(p) => param_error(p, v),
        };
        if let Some(error_key) = key {
            let mut params = vec![("param", name.clone())];
            if error_key == "err.flow.param.unit" {
                params.push(("unit", v.str().unwrap_or("").to_string()));
            }
            out.push(Problem {
                instance: i.id.clone(),
                port: String::new(),
                error_key,
                params,
            });
        }
    }
    out
}
