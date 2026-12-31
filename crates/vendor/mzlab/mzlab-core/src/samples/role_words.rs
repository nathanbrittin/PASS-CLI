//! The role words of a lab: a user list `role -> words` (`--role dark=dc,dk`, `"roles":{"dark":["dc","dk"]}`) whose whole tokens of a file name give
//! that role, ahead of the built-in words. Each use is logged with the word and its place in the name, as the built-in words are. The `model` op
//! with a `roles` key (`model_route`) is served by the app, the CLI and the lazy `.wasm` `search`, never by `route_all` (the `rotte` module is full).

use super::json::role_alias;
use super::{apply_model, table_from_value, table_to_json, Sample, Table};
use crate::error::{Error, Result};
use crate::json::{parse, Out, Value};

/// The user words by role, in the order given: the first role with a word in the name wins.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct RoleWords(pub Vec<(&'static str, Vec<String>)>);

/// A word of the list found in a name: the role and the span of the token, in characters of the whole name (folders included), end excluded.
#[derive(Debug, Clone, PartialEq)]
pub struct Hit {
    pub role: &'static str,
    pub start: usize,
    pub end: usize,
}

/// One role a user word gave: the file, the role before and after, the word as written in the name and its span.
#[derive(Debug, Clone, PartialEq)]
pub struct RoleWordUse {
    pub file: String,
    pub before: String,
    pub role: String,
    pub word: String,
    pub start: usize,
    pub end: usize,
}

fn bad_role(role: &str) -> Error {
    Error::new("error.badRole").with("role", role)
}

/// The name of a role the user wrote (`control` is `dark`, `standard` is `std`); `error.badRole` for a role the model does not know.
pub fn known_role(role: &str) -> Result<&'static str> {
    role_alias(&role.trim().to_lowercase()).ok_or_else(|| bad_role(role))
}

impl RoleWords {
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// Adds the words of one role (a synonym such as `control` or `standard` is read as its role); a role the model does not know is
    /// `error.badRole`, a word that is not letters and digits `error.badRoleWord`.
    pub fn add(&mut self, role: &str, words: &[&str]) -> Result<()> {
        let r = known_role(role)?;
        let mut ws = Vec::with_capacity(words.len());
        for w in words {
            let w = w.trim().to_lowercase();
            if w.is_empty() || !w.chars().all(|c| c.is_ascii_alphanumeric()) {
                return Err(Error::new("error.badRoleWord").with("word", w));
            }
            ws.push(w);
        }
        match self.0.iter_mut().find(|(k, _)| *k == r) {
            Some((_, v)) => v.extend(ws),
            None => self.0.push((r, ws)),
        }
        Ok(())
    }

    /// One `ROLE=W1,W2` of the command line.
    pub fn add_spec(&mut self, spec: &str) -> Result<()> {
        let (role, words) = spec.split_once('=').ok_or_else(|| bad_role(spec))?;
        self.add(role, &words.split(',').collect::<Vec<_>>())
    }

    /// The `roles` object of a request: `{"dark":["dc","dk"],"std":["ref"]}` (a single word may be a string).
    pub fn from_value(v: &Value) -> Result<Self> {
        let mut out = RoleWords::default();
        let Value::Obj(fields) = v else {
            return Err(bad_role(""));
        };
        for (role, words) in fields {
            let ws: Vec<&str> = match words {
                Value::Str(s) => vec![s.as_str()],
                Value::Arr(a) => a.iter().map(|w| w.str().unwrap_or("")).collect(),
                _ => vec![""],
            };
            out.add(role, &ws)?;
        }
        Ok(out)
    }

    /// The first role of the list with a word equal to a whole token of `name` (letters and digits, any case); the span is that token's.
    pub fn find(&self, name: &str) -> Option<Hit> {
        let chars: Vec<char> = name.chars().collect();
        let mut toks = Vec::new();
        let mut i = 0;
        while i < chars.len() {
            if !chars[i].is_ascii_alphanumeric() {
                i += 1;
                continue;
            }
            let e = i + chars[i..]
                .iter()
                .take_while(|c| c.is_ascii_alphanumeric())
                .count();
            toks.push((i, e, chars[i..e].iter().collect::<String>().to_lowercase()));
            i = e;
        }
        self.0.iter().find_map(|(role, words)| {
            toks.iter()
                .find(|(_, _, t)| words.iter().any(|w| w == t))
                .map(|(a, b, _)| Hit {
                    role,
                    start: *a,
                    end: *b,
                })
        })
    }

    /// Gives each sample whose name holds a word its role (`set_role`), and logs each use.
    pub fn apply(&self, samples: &mut [Sample]) -> Vec<RoleWordUse> {
        let mut uses = Vec::new();
        for c in samples.iter_mut() {
            let Some(h) = self.find(&c.file) else {
                continue;
            };
            uses.push(use_of(&c.file, c.role(), &h));
            set_role(c, h.role);
        }
        uses
    }
}

/// The log entry of one hit on `name`, whose role was `before`.
pub(super) fn use_of(name: &str, before: &str, h: &Hit) -> RoleWordUse {
    RoleWordUse {
        file: name.to_string(),
        before: before.to_string(),
        role: h.role.to_string(),
        word: name.chars().skip(h.start).take(h.end - h.start).collect(),
        start: h.start,
        end: h.end,
    }
}

/// The role of a user word on a sample already read, with the clean-up of the built-in rules: only a sample, a time zero and a dark keep a time.
pub(super) fn set_role(c: &mut Sample, role: &str) {
    c.kind = role.to_string();
    if !matches!(role, "sample" | "t0" | "dark") {
        let unit = c.time_unit.clone();
        c.set_time(None, &unit);
    }
    if role != "blank" {
        c.blank_kind = None;
    }
}

/// `[{"before","end","file","role","start","word"}]`, keys in alphabetical order, in the order of the files.
pub fn uses_json(uses: &[RoleWordUse]) -> String {
    let mut o = Out::default();
    o.raw("[");
    for (i, u) in uses.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" })
            .raw("{\"before\":")
            .str(&u.before)
            .raw(",\"end\":")
            .int(u.end as i64)
            .raw(",\"file\":")
            .str(&u.file)
            .raw(",\"role\":")
            .str(&u.role)
            .raw(",\"start\":")
            .int(u.start as i64)
            .raw(",\"word\":")
            .str(&u.word)
            .raw("}");
    }
    o.raw("]");
    o.0
}

/// The `model` op with the role words: `{"roles":{ROLE:[WORDS]}, "model"?, "files"|"samples"}` → the answer of `apply_model` (or, without a
/// `model`, `{"samples","positions":[],"unmatched":[]}`) with `"role_words"` added at its end. The words apply first (on `files`, before the
/// replicates are numbered), then the model, whose captured `kind` wins. Without `roles` it is `apply_model` byte for byte.
pub fn model_route(input: &str) -> Result<String> {
    let v = parse(input.as_bytes())?;
    let Some(r) = v.get("roles") else {
        return apply_model(input);
    };
    let words = RoleWords::from_value(r)?;
    let (samples, uses) = match v.get("samples") {
        Some(d) => {
            let mut t = table_from_value(d)?;
            let uses = words.apply(&mut t.samples);
            (table_to_json(&t), uses)
        }
        None => {
            let files = super::files_of(input)?;
            let (cs, uses) = super::names::propose_with_words(&files, &words);
            let t = Table {
                samples: cs,
                columns: Vec::new(),
            };
            (table_to_json(&t), uses)
        }
    };
    let body = match v.get("model").and_then(Value::str) {
        Some(m) => {
            let mut o = Out::default();
            o.raw("{\"model\":")
                .str(m)
                .raw(",\"samples\":")
                .raw(&samples)
                .raw("}");
            apply_model(&o.0)?
        }
        None => format!("{{\"samples\":{samples},\"positions\":[],\"unmatched\":[]}}"),
    };
    let head = body.strip_suffix('}').unwrap_or(&body);
    Ok(format!("{head},\"role_words\":{}}}", uses_json(&uses)))
}

/// The samples ops of the app (`lr_samples`): `route_all`, with `model` through `model_route` (the role words; the same bytes without `roles`) and `pair`
/// (`pair_route`, the check of `sample pair`).
pub fn route_app(op: &str, input: &str) -> Result<String> {
    if op == "model" {
        model_route(input)
    } else if op == "role_suggest" {
        super::role_suggest_route(input)
    } else if op == "name_preview" {
        super::name_preview_route(input)
    } else if op == "pair" {
        super::pair_route(input)
    } else {
        super::route_all(op, input)
    }
}
