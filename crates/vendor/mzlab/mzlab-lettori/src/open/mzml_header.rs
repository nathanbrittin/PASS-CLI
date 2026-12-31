//! The scanner of tags and the reader of the header of the original mzML for `mzml_numpress.rs` (the parameters of a spectrum: `mzml_extra.rs`).

use crate::term_today::current_name;
use mzlab_core::error::Result;
use mzlab_core::mzmlwrite::{generic_term, generic_user_name, Header};
use mzlab_core::readers::Limits;

/// `custom unreleased software tool`.
const UNREGISTERED: &str = "MS:1000799";

// ---- a tiny scanner of tags: the header of an mzML is cut before `<run` (and so not a document), and the module may not take a new XML crate ----

pub(super) struct Tag {
    pub(super) name: String,
    pub(super) attr: Vec<(String, String)>,
    pub(super) closing: bool,
    pub(super) empty: bool,
}

impl Tag {
    pub(super) fn get(&self, n: &str) -> &str {
        self.attr
            .iter()
            .find(|(k, _)| k == n)
            .map_or("", |(_, v)| v.as_str())
    }
}

pub(super) fn unescape(s: &str) -> String {
    if !s.contains('&') {
        return s.to_string();
    }
    s.replace("&#9;", "\t")
        .replace("&#13;", "\r")
        .replace("&#10;", "\n")
        .replace("&lt;", "<")
        .replace("&gt;", ">")
        .replace("&quot;", "\"")
        .replace("&apos;", "'")
        .replace("&amp;", "&")
}

/// The tags of `s` in order (declarations, comments and text are skipped). A tag ends at the first `>` outside quotes.
pub(super) fn tag_di(s: &str) -> Vec<Tag> {
    let mut out = Vec::new();
    let b = s.as_bytes();
    let mut i = 0;
    while let Some(p) = s.get(i..).and_then(|r| r.find('<')) {
        let a = i + p + 1;
        let mut q = a;
        let mut quoted = 0u8;
        while let Some(&c) = b.get(q) {
            match (quoted, c) {
                (0, b'"') | (0, b'\'') => quoted = c,
                (x, y) if x != 0 && x == y => quoted = 0,
                (0, b'>') => break,
                _ => {}
            }
            q += 1;
        }
        let Some(body) = s.get(a..q) else { break };
        i = q + 1;
        if body.starts_with(['?', '!']) {
            continue;
        }
        let (chiusura, corpo) = match body.strip_prefix('/') {
            Some(r) => (true, r),
            None => (false, body),
        };
        let (empty, corpo) = match corpo.strip_suffix('/') {
            Some(r) => (true, r),
            None => (false, corpo),
        };
        let mut parts = corpo.splitn(2, |c: char| c.is_whitespace());
        let name = parts.next().unwrap_or("").to_string();
        let mut attr = Vec::new();
        let mut remainder = parts.next().unwrap_or("");
        while let Some(e) = remainder.find('=') {
            let key = remainder[..e].trim().to_string();
            let v = remainder[e + 1..].trim_start();
            let Some(quotes) = v.chars().next().filter(|c| *c == '"' || *c == '\'') else {
                break;
            };
            let Some(fine) = v[1..].find(quotes) else {
                break;
            };
            attr.push((key, unescape(&v[1..1 + fine])));
            remainder = &v[fine + 2..];
        }
        out.push(Tag {
            name,
            attr,
            closing: chiusura,
            empty,
        });
    }
    out
}

// ---- the header of the original mzML ----

/// A `referenceableParamGroup` or a component of the instrument: its id and its (accession, name, value) triples.
type Group = (String, Vec<(String, String, String)>);

/// Where the walk over the header stands.
#[derive(Default)]
struct State {
    gruppi: Vec<Group>,
    ic_seen: usize,
    component_with_cv: bool,
    /// The last component is an attribute (a value, an inlet), not a type.
    attribute: bool,
    /// The `software` being read: its version and its first term.
    soft: Option<(String, Option<(String, String)>)>,
}

/// Whether a term says what the file holds. An imaging run also puts there the UUID and the layout of its `.ibd`, which the mzML we write does not have, and one
/// writer gives the UUID the accession of another term.
fn content_term(acc: &str, name: &str) -> bool {
    acc.starts_with("MS:")
        && ["spectrum", "chromatogram", "data file content"]
            .iter()
            .any(|e| name.ends_with(e))
}

/// A `cvParam` of the header, by the element that holds it.
fn cv_param(h: &mut Header, st: &mut State, parent: &str, g: &Tag) {
    let (a, v) = (g.get("accession"), g.get("value"));
    let n = current_name(a, g.get("name"));
    match parent {
        "fileContent" if a != "MS:1000579" && content_term(a, n) => {
            h.content.push((a.into(), n.into()));
        }
        "sourceFile" if a == "MS:1000569" => h.source_sha1.push(v.into()),
        "sourceFile" => {
            if h.sources.len() == 1 && !h.source_cv.iter().any(|(x, _)| x == a) {
                h.source_cv.push((a.into(), n.into()));
            }
        }
        "referenceableParamGroup" => {
            if let Some((_, cvs)) = st.gruppi.last_mut() {
                cvs.push((a.into(), n.into(), v.into()));
            }
        }
        "instrumentConfiguration" if st.ic_seen == 1 => model(h, a, n, v),
        "source" | "analyzer" | "detector" if st.ic_seen == 1 && !st.component_with_cv => {
            // OpenMS writes the attributes of a component before its type: one is kept only until the type comes
            let kind = v.is_empty() && !n.ends_with(" inlet") && !n.starts_with("reflectron");
            if st.attribute {
                h.components.pop();
            }
            (st.component_with_cv, st.attribute) = (kind, !kind);
            h.components.push((parent.to_string(), a.into(), n.into()));
        }
        "software" => {
            if let Some((_, c @ None)) = st.soft.as_mut() {
                // an unregistered program: its name is the value of the term
                let text = if a == UNREGISTERED && !v.is_empty() {
                    v
                } else {
                    n
                };
                *c = Some((a.into(), text.into()));
            }
        }
        _ => {}
    }
}

/// A `userParam` of the header: a parameter of the run, or the text of a generic term of the instrument or of a program, which replaces the CV name
/// the term was read with (`mzmlwrite::header_term` writes it back the same way).
fn user_param(h: &mut Header, st: &mut State, parent: &str, g: &Tag) {
    let (n, v) = (g.get("name"), g.get("value"));
    let text = |acc: &str, name: &mut String| {
        if let Some(cv) = generic_term(acc)
            && *name == cv
            && generic_user_name(cv) == n
        {
            *name = v.to_string();
        }
    };
    match parent {
        "run" => h.run_params.push((n.to_string(), v.to_string())),
        "instrumentConfiguration" if st.ic_seen == 1 => {
            if let Some((a, m)) = h.instrument.as_mut() {
                text(a, m);
            }
        }
        "source" | "analyzer" | "detector" if st.ic_seen == 1 => {
            if let Some((k, a, m)) = h.components.last_mut()
                && k == parent
            {
                text(a, m);
            }
        }
        "software" => {
            if let Some((_, Some((a, m)))) = st.soft.as_mut() {
                text(a, m);
            }
        }
        _ => {}
    }
}

/// The header of the mzML we write: the instrument, the sources with their SHA-1, the software and the run of the original, and mzLab as the program that wrote this file.
pub(super) fn header_from(head: &str, name: &str, limits: &Limits) -> Result<Header> {
    let mut h = Header {
        run: name.rsplit_once('.').map_or(name, |(s, _)| s).to_string(),
        software: ("mzLab".into(), env!("CARGO_PKG_VERSION").into()),
        ..Header::default()
    };
    let mut stack: Vec<String> = Vec::new();
    let mut st = State::default();
    let mut source_ids: Vec<String> = Vec::new();
    for g in tag_di(head) {
        if g.closing {
            if stack.pop().as_deref() == Some("software") {
                if let Some((v, Some((a, nm)))) = st.soft.take() {
                    h.extra_software.push((a, nm, v));
                }
                st.soft = None;
            }
            continue;
        }
        let parent = stack.last().cloned().unwrap_or_default();
        match g.name.as_str() {
            "referenceableParamGroup" => st.gruppi.push((g.get("id").to_string(), Vec::new())),
            "instrumentConfiguration" => st.ic_seen += 1,
            "sourceFile" => {
                h.sources.push(g.get("name").to_string());
                source_ids.push(g.get("id").to_string());
            }
            "sample" if h.sample.is_none() => {
                h.sample = Some((g.get("id").to_string(), g.get("name").to_string()))
            }
            "software" => st.soft = Some((g.get("version").to_string(), None)),
            "run" => {
                h.run = g.get("id").to_string();
                h.acquired = Some(g.get("startTimeStamp").to_string()).filter(|t| !t.is_empty());
            }
            "source" | "analyzer" | "detector" if st.ic_seen == 1 => {
                (st.component_with_cv, st.attribute) = (false, false)
            }
            "referenceableParamGroupRef"
                if st.ic_seen == 1 && parent == "instrumentConfiguration" =>
            {
                let r = g.get("ref");
                if let Some((_, cvs)) = st.gruppi.iter().find(|(id, _)| id == r) {
                    for (a, n, v) in cvs {
                        model(&mut h, a, n, v);
                    }
                }
            }
            "userParam" => user_param(&mut h, &mut st, &parent, &g),
            "cvParam" => cv_param(&mut h, &mut st, &parent, &g),
            _ => {}
        }
        if !g.empty {
            limits.profondita_ok(stack.len() + 1)?;
            stack.push(g.name);
        }
    }
    h.opaque = super::mzml_opaque::opaque_of(head, &source_ids);
    Ok(h)
}

/// A cvParam of the instrument configuration: the serial number, else the first term is the model.
fn model(h: &mut Header, acc: &str, name: &str, value: &str) {
    if acc == "MS:1000529" {
        h.serial = Some(value.to_string()).filter(|s| !s.is_empty());
    } else if h.instrument.is_none() {
        h.instrument = Some((acc.to_string(), name.to_string()));
    }
}

#[cfg(test)]
#[path = "mzml_header_tests.rs"]
mod tests;
