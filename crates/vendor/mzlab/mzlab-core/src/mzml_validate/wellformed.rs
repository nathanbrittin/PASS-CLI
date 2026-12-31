//! The strict XML 1.0 pass the validator applies to every event before any mzML check: characters outside the `Char` production (in text, names,
//! attributes, comments, references), malformed or repeated attributes, `<` in an attribute value, unknown entities, and content outside the one root.
//! quick-xml accepts all of these; a conforming XML parser stops at the first, so the validator does too.

use quick_xml::events::{BytesStart, Event};

use crate::mzmlwrite::xml_char;

/// Whether the walk has seen the root element.
#[derive(Default)]
pub(super) struct Doc {
    root_open: bool,
}

/// Validate the event at the current depth and return the decoded character for a reference.
pub(super) fn check(ev: &Event, depth: usize, doc: &mut Doc) -> Result<Option<char>, String> {
    // the arrays are base64: printable ASCII needs no decoding
    let plain = ev
        .bytes()
        .all(|b| matches!(b, 0x20..=0x7E | b'\t' | b'\n' | b'\r'));
    if let Some(c) = (!plain)
        .then(|| ev.chars().find(|&c| !xml_char(c)))
        .flatten()
    {
        return Err(format!(
            "character U+{:04X} is not allowed in XML 1.0",
            c as u32
        ));
    }
    match ev {
        Event::Start(e) | Event::Empty(e) => {
            if depth == 0 {
                if doc.root_open {
                    return Err("a second root element".into());
                }
                doc.root_open = true;
            }
            attributes(e)?;
            Ok(None)
        }
        Event::Text(t) if depth == 0 && !t.trim_matches(['\t', '\n', '\r', ' ']).is_empty() => {
            Err("text outside the root element".into())
        }
        Event::CData(_) | Event::GeneralRef(_) if depth == 0 => {
            Err("content outside the root element".into())
        }
        Event::Decl(_) | Event::DocType(_) if doc.root_open => {
            Err("a declaration after the root element".into())
        }
        Event::GeneralRef(r) => entity(r).map(Some),
        _ => Ok(None),
    }
}

/// Every attribute parses (quoted, not repeated), holds no `<` and only known references to allowed characters.
fn attributes(e: &BytesStart) -> Result<(), String> {
    for a in e.attributes().with_checks(true) {
        let a = match a {
            Ok(a) => a,
            Err(x) => return Err(format!("malformed attribute: {x}")),
        };
        if a.value.contains('<') {
            return Err(format!(
                "'<' in the value of attribute {}",
                a.key.into_inner()
            ));
        }
        let mut rest: &str = &a.value;
        while let Some(p) = rest.find('&') {
            let tail = &rest[p + 1..];
            let Some(end) = tail.find(';') else {
                return Err(format!(
                    "'&' without ';' in attribute {}",
                    a.key.into_inner()
                ));
            };
            entity(&tail[..end])?;
            rest = &tail[end + 1..];
        }
    }
    Ok(())
}

/// Only the five predefined entities and XML 1.0 character references are allowed.
fn entity(name: &str) -> Result<char, String> {
    match name {
        "lt" => return Ok('<'),
        "gt" => return Ok('>'),
        "amp" => return Ok('&'),
        "quot" => return Ok('"'),
        "apos" => return Ok('\''),
        _ => {}
    }
    // Rust accepts a leading plus sign, but XML requires digits only.
    let code = if let Some(h) = name.strip_prefix("#x") {
        h.bytes()
            .all(|b| b.is_ascii_hexdigit())
            .then(|| u32::from_str_radix(h, 16).ok())
            .flatten()
    } else if let Some(d) = name.strip_prefix('#') {
        d.bytes()
            .all(|b| b.is_ascii_digit())
            .then(|| d.parse::<u32>().ok())
            .flatten()
    } else {
        return Err(format!("unknown entity &{name};"));
    };
    match code.and_then(char::from_u32) {
        Some(c) if xml_char(c) => Ok(c),
        _ => Err(format!(
            "character reference &{name}; is not an XML 1.0 character"
        )),
    }
}
