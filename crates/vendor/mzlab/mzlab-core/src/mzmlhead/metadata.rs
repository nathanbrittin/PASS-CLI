//! The instrument facts of an mzML header: instrument, serial, components, analyzers, source files and software (`metadata` and `_read_header`
//! of `mzlab/reader/mzml.py`). Text is searched as the Python regular expressions do.

use super::params::{self, names, with_texts};
use super::{find_tag, is_word, part, text, Mzml};
use crate::error::Result;
use crate::idxread::ReadAt;

/// `<analyzer\b.*?</analyzer>`
fn analyzer_blocks(s: &str) -> Vec<&str> {
    let mut out = vec![];
    let mut rest = s;
    while let Some(a) = rest.find("<analyzer") {
        let boundary = !rest[a + 9..].chars().next().is_some_and(is_word);
        match rest[a..].find("</analyzer>") {
            Some(b) if boundary => {
                out.push(&rest[a..a + b + 11]);
                rest = &rest[a + b + 11..];
            }
            _ => rest = &rest[a + 9..],
        }
    }
    out
}

/// Thermo-style analyzer code from the names of the analyzer components of an instrumentConfiguration.
pub fn analyzer_from_components(names: &[String]) -> String {
    let low = names
        .iter()
        .map(|n| n.to_ascii_lowercase())
        .collect::<Vec<_>>()
        .join(" ");
    let n_q = low.matches("quadrupole").count();
    // FT-ICR (MS:1000079) reads as FTMS like the Orbitrap, also behind a quadrupole or a linear trap
    if low.contains("orbitrap") || low.contains("cyclotron") {
        "FTMS".into()
    } else if low.contains("time-of-flight") || low.contains("time of flight") {
        "TOFMS".into()
    } else if low.contains(crate::scantable::IMAGE_CURRENT) {
        "FTMS".into()
    } else if n_q >= 2 {
        "TQMS".into()
    } else if low.contains("ion trap") {
        "ITMS".into()
    } else if n_q > 0 {
        "SQMS".into()
    } else {
        "?".into()
    }
}

#[derive(Debug, Clone, Default)]
pub struct Metadata {
    pub instrument: String,
    pub serial: String,
    pub components: Vec<String>,
    pub analyzers: Vec<String>,
    pub source_files: Vec<String>,
    pub software: Vec<String>,
}

/// The text of every `<kind ...>...</kind>` block in `s` (the regex `<kind .*?</kind>` with DOTALL).
fn blocks<'a>(s: &'a str, kind: &str) -> Vec<&'a str> {
    let (open, close) = (format!("<{kind} "), format!("</{kind}>"));
    let mut out = vec![];
    let mut rest = s;
    while let Some(a) = rest.find(&open) {
        match rest[a..].find(&close) {
            Some(b) => {
                out.push(&rest[a..a + b + close.len()]);
                rest = &rest[a + b + close.len()..];
            }
            None => break,
        }
    }
    out
}

/// The text of the first instrument configuration.
fn first_configuration(head: &str) -> Option<&str> {
    let a = head.find("<instrumentConfiguration")?;
    head[a..]
        .find("</instrumentConfiguration>")
        .map(|b| &head[a..a + b + 25])
}

fn serial_of(head: &str) -> Option<String> {
    const SERIAL: &str = "name=\"instrument serial number\" value=\"";
    head.find(SERIAL).map(|p| {
        let v = &head[p + SERIAL.len()..];
        v[..v.find('"').unwrap_or(0)].to_string()
    })
}

/// The names an instrument configuration gives before its components (`own`), with those of the param groups it refers to.
fn instrument_names(head: &str, own: &str) -> Vec<String> {
    let mut pool = names(own);
    let mut rest = own;
    while let Some(p) = rest.find("<referenceableParamGroupRef") {
        let t = &rest[p + 27..];
        let t2 = t.trim_start();
        if t2.len() < t.len() && t2.starts_with("ref=\"") {
            let r = &t2[5..];
            if let Some(e) = r.find('"') {
                let id = &r[..e];
                let open = format!("id=\"{id}\"");
                if let Some(g) = head
                    .match_indices("<referenceableParamGroup")
                    .find(|(i, _)| {
                        let after = &head[i + 24..];
                        let a2 = after.trim_start();
                        a2.len() < after.len()
                            && a2.starts_with(&open)
                            && head[i + 24..]
                                .chars()
                                .next()
                                .is_some_and(char::is_whitespace)
                    })
                {
                    let body = &head[g.0..];
                    let from = body.find(&open).map_or(0, |i| i + open.len());
                    let to = body
                        .find("</referenceableParamGroup>")
                        .unwrap_or(body.len());
                    if from <= to {
                        pool.extend(names(&body[from..to]));
                    }
                }
            }
        }
        rest = t;
    }
    // the bare term says only that the file names no instrument
    pool.retain(|n| n != "instrument serial number" && n != "instrument model");
    pool
}

fn source_files(head: &str) -> Vec<String> {
    let mut src = vec![];
    let mut rest = head;
    while let Some(p) = rest.find("<sourceFile id=\"") {
        let t = &rest[p + 16..];
        if let Some(e) = t.find('"') {
            let after = &t[e + 1..];
            if let Some(nm) = after.strip_prefix(" name=\"")
                && let Some(e2) = nm.find('"')
            {
                src.push(nm[..e2].to_string());
                rest = &nm[e2..];
                continue;
            }
        }
        rest = t;
    }
    src
}

/// (version, name) of every software.
fn software_of(head: &str) -> Vec<(String, String)> {
    let mut soft = vec![];
    let mut rest = head;
    while let Some(p) = rest.find("<software id=\"") {
        let t = &rest[p + 14..];
        rest = t;
        let Some(e) = t.find('"') else { continue };
        let Some(v) = t[e + 1..].strip_prefix(" version=\"") else {
            continue;
        };
        let Some(e2) = v.find('"') else { continue };
        let Some(tail) = v[e2 + 1..].strip_prefix('>') else {
            continue;
        };
        let Some(cv) = tail.trim_start().strip_prefix("<cvParam ") else {
            continue;
        };
        let head_end = cv.find('>').unwrap_or(cv.len());
        if let Some(q) = cv[..head_end].rfind("name=\"") {
            let nv = &cv[q + 6..];
            if let Some(e3) = nv.find('"') {
                let mut name = vec![nv[..e3].to_string()];
                with_texts(
                    &tail[..tail.find("</software>").unwrap_or(tail.len())],
                    &mut name,
                );
                if let Some(n) = params::unregistered(t, &cv[..head_end]) {
                    name.insert(0, n);
                }
                soft.push((v[..e2].to_string(), name.swap_remove(0)));
            }
        }
    }
    soft
}

fn components_of(configuration: &str) -> Vec<String> {
    ["source", "analyzer", "detector"]
        .iter()
        .flat_map(|kind| blocks(configuration, kind))
        .flat_map(names)
        .collect()
}

impl<R: ReadAt> Mzml<R> {
    /// Instrument, serial, components, analyzers, source files and software from the header (`Run.metadata`).
    pub fn metadata(&mut self) -> Result<Metadata> {
        let head = self.head()?;
        let ic = first_configuration(&head);
        let own = ic
            .map(|s| s.split("<componentList").next().unwrap_or(""))
            .unwrap_or("");
        let pool = instrument_names(&head, own);
        let mut analyzers: Vec<String> = self.analyzers()?.into_iter().map(|(_, a)| a).collect();
        crate::sortc::slice_ord(&mut analyzers);
        analyzers.dedup();
        Ok(Metadata {
            instrument: pool.first().cloned().unwrap_or_default(),
            serial: serial_of(&head).unwrap_or_default(),
            components: ic.map(components_of).unwrap_or_default(),
            analyzers,
            source_files: source_files(&head),
            software: software_of(&head)
                .into_iter()
                .map(|(v, n)| format!("{n} {v}").trim().to_string())
                .collect(),
        })
    }

    /// (instrumentConfiguration id, analyzer code) in file order, and nothing else (`Run._read_header`).
    pub fn analyzers(&mut self) -> Result<Vec<(String, String)>> {
        let probe = self.until_run(0)?;
        let end = match find_tag(&probe, b"<run", 0) {
            Some(p) if p > 0 => p,
            _ => probe.len().min(200_000),
        };
        let head = text(part(&probe, 0, end));
        let mut out = vec![];
        let mut rest = head.as_str();
        while let Some(p) = rest.find("<instrumentConfiguration") {
            let t = &rest[p + 24..];
            rest = t;
            let t2 = t.trim_start();
            if t2.len() == t.len() || !t2.starts_with("id=\"") {
                continue;
            }
            let r = &t2[4..];
            let Some(e) = r.find('"') else { continue };
            let Some(close) = r[e..].find("</instrumentConfiguration>") else {
                continue;
            };
            let body = &r[e + 1..e + close];
            let mut an = vec![];
            for b in analyzer_blocks(body) {
                an.extend(names(b));
            }
            out.push((r[..e].to_string(), analyzer_from_components(&an)));
        }
        Ok(out)
    }
}
