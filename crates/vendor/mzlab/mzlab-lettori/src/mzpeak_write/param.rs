//! The terms of an mzML element and their two forms in an mzPeak: a value of a table and an object of the index.
use std::collections::BTreeSet;

use mzlab_core::json::Out;
use mzlab_core::mzml_validate::term_name;
use mzlab_parquet::write::{Kind, Node, Val};

use super::dom::{El, Groups};

/// A cvParam, or a userParam when it has no accession.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Param {
    pub acc: String,
    pub name: String,
    pub value: String,
    pub unit: String,
}

/// The vocabularies of the terms written so far (`MS`, `UO`): the index declares each one.
#[derive(Default)]
pub struct Seen(pub BTreeSet<String>);

impl Seen {
    pub fn term(&mut self, acc: &str) {
        if let Some((cv, _)) = acc.split_once(':')
            && !self.0.contains(cv)
        {
            self.0.insert(cv.into());
        }
    }
    fn param(&mut self, p: &Param) {
        self.term(&p.acc);
        self.term(&p.unit);
    }
}

impl Param {
    pub fn new(acc: &str, name: &str, value: &str) -> Param {
        Param {
            acc: acc.into(),
            name: name.into(),
            value: value.into(),
            unit: String::new(),
        }
    }
    fn of(e: &El) -> Option<Param> {
        let user = e.name == "userParam";
        if !user && e.name != "cvParam" {
            return None;
        }
        let get = |k: &str| e.attr(k).unwrap_or_default().to_string();
        let acc = if user {
            String::new()
        } else {
            get("accession")
        };
        // programs write old names and their own spellings: the term says the name
        let name = term_name(&acc).map_or_else(|| get("name"), String::from);
        Some(Param {
            acc,
            name,
            value: get("value"),
            unit: get("unitAccession"),
        })
    }
    pub fn number(&self) -> Option<f64> {
        self.value
            .trim()
            .parse()
            .ok()
            .filter(|v: &f64| v.is_finite())
    }
    /// The value with its type. A text stays a text unless the number gives the same text again (`007` is not 7) or has a unit.
    fn typed(&self) -> Val {
        let v = self.value.as_str();
        if v.is_empty() {
            return Val::Null;
        }
        if let Some(i) = v.parse::<i64>().ok().filter(|i| i.to_string() == v) {
            return Val::Int(i);
        }
        match self.number() {
            Some(f) if !self.unit.is_empty() || f.to_string() == v => Val::Float(f),
            _ => Val::Text(self.value.clone()),
        }
    }
    pub fn val(&self) -> Val {
        let slots = match self.typed() {
            v @ Val::Int(_) => vec![v],
            v @ Val::Float(_) => vec![Val::Null, v],
            v @ Val::Text(_) => vec![Val::Null, Val::Null, v],
            _ => Vec::new(),
        };
        let name = Val::Text(self.name.clone());
        Val::Group(vec![
            Val::Group(slots),
            text(&self.acc),
            name,
            text(&self.unit),
        ])
    }
    fn json(&self, o: &mut Out) {
        o.raw("{\"name\":").str(&self.name).raw(",\"accession\":");
        opt(o, &self.acc);
        o.raw(",\"value\":");
        match self.typed() {
            Val::Int(i) => o.int(i),
            Val::Float(f) => o.raw(&f.to_string()),
            Val::Text(t) => o.str(&t),
            _ => o.raw("null"),
        };
        if !self.unit.is_empty() {
            o.raw(",\"unit\":").str(&self.unit);
        }
        o.raw("}");
    }
}

/// A text or `null` when it is empty.
pub fn text(s: &str) -> Val {
    match s {
        "" => Val::Null,
        s => Val::Text(s.into()),
    }
}

pub fn opt(o: &mut Out, s: &str) {
    match s {
        "" => o.raw("null"),
        s => o.str(s),
    };
}

/// The parameters of `e`, with those of the groups it refers to in their place.
pub fn params(e: &El, groups: &Groups, seen: &mut Seen) -> Vec<Param> {
    let mut out = Vec::new();
    for k in &e.kids {
        let group = (k.name == "referenceableParamGroupRef")
            .then(|| groups.get(k.attr("ref").unwrap_or_default()))
            .flatten();
        match group {
            Some(g) => out.extend(g.iter().filter_map(Param::of)),
            None => out.extend(Param::of(k)),
        }
    }
    out.iter().for_each(|p| seen.param(p));
    out
}

/// The `parameters` list of a row.
pub fn list(p: &[Param]) -> Val {
    Val::List(p.iter().map(Param::val).collect())
}

pub fn json_list(o: &mut Out, p: &[Param]) {
    o.raw("[");
    for (i, p) in p.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" });
        p.json(o);
    }
    o.raw("]");
}

/// The columns of one parameter.
pub fn node(name: &str) -> Node {
    Node::group(
        name,
        vec![
            Node::group(
                "value",
                vec![
                    Node::leaf("integer", Kind::I64),
                    Node::leaf("float", Kind::F64),
                    Node::leaf("string", Kind::Text),
                    Node::leaf("boolean", Kind::Bool),
                ],
            ),
            Node::leaf("accession", Kind::Text),
            Node::leaf("name", Kind::Text),
            Node::leaf("unit", Kind::Text),
        ],
    )
}

pub fn list_node() -> Node {
    Node::list("parameters", node("item"))
}
