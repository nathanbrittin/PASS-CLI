//! The texts of the writer: escaping (the five XML characters, and the characters outside the XML 1.0 `Char` production replaced, so that no string of
//! a vendor file makes the output malformed) and the generic PSI-MS terms that a reader gives with a text of the file, written with their CV name
//! and the text in a `userParam`.

use super::{cv, Header};

/// `s` with `&`, `<`, `>` and `"` escaped and every character outside the XML 1.0 `Char` production (control characters, U+FFFE, U+FFFF) replaced by
/// U+FFFD, in one pass (a text with none of them is copied once): no string read from a vendor file can make the output malformed.
pub(crate) fn esc(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 16);
    esc_into(&mut out, s);
    out
}

/// `s` as an `xs:ID` (an NCName), which the schema wants for the run and sample ids: every byte but ASCII letters, digits, `_`, `-` and `.` becomes
/// `_`, and a first character that cannot start one gets a `_` before it. A file name with a space or a leading digit is common; the name itself stays in
/// `name` and `sourceFile`. ASCII only: the Unicode letter tables would grow every reader module's `.wasm`.
pub(crate) fn xml_id(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 1);
    if !s
        .bytes()
        .next()
        .is_some_and(|b| b.is_ascii_alphabetic() || b == b'_')
    {
        out.push('_');
    }
    for b in s.bytes() {
        let ok = b.is_ascii_alphanumeric() || matches!(b, b'_' | b'-' | b'.');
        out.push(if ok { b as char } else { '_' });
    }
    out
}

/// `c` is in the XML 1.0 `Char` production (a Rust `char` is never a surrogate).
pub(crate) fn xml_char(c: char) -> bool {
    matches!(c, '\t' | '\n' | '\r' | ' '..='\u{D7FF}' | '\u{E000}'..='\u{FFFD}' | '\u{10000}'..)
}

/// `esc` appended to `out`.
pub(crate) fn esc_into(out: &mut String, s: &str) {
    if !s
        .bytes()
        .any(|b| matches!(b, b'&' | b'<' | b'>' | b'"' | 0..=0x1F | 0xEF))
    {
        out.push_str(s);
        return;
    }
    for c in s.chars() {
        match c {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            // a parser turns a raw tab or line break of an attribute into a space
            '\t' => out.push_str("&#9;"),
            '\n' => out.push_str("&#10;"),
            '\r' => out.push_str("&#13;"),
            c if !xml_char(c) => out.push('\u{FFFD}'),
            c => out.push(c),
        }
    }
}

/// The term of a program without one of its own, whose value is the name of the program.
const UNREGISTERED: &str = "MS:1000799";

/// The PSI-MS parent terms a reader gives with a text of the file when the exact term is unknown (a model, a program, a kind of source, analyzer
/// or detector), with their CV names.
const GENERIC: [(&str, &str); 24] = [
    ("MS:1000031", "instrument model"),
    ("MS:1000483", "Thermo Fisher Scientific instrument model"),
    ("MS:1000490", "Agilent instrument model"),
    ("MS:1000121", "SCIEX instrument model"),
    ("MS:1000122", "Bruker Daltonics instrument model"),
    ("MS:1000697", "Bruker Daltonics HCT Series"),
    ("MS:1001533", "Bruker Daltonics esquire series"),
    ("MS:1001545", "Bruker Daltonics amaZon series"),
    ("MS:1001534", "Bruker Daltonics flex series"),
    ("MS:1001536", "Bruker Daltonics micrOTOF series"),
    ("MS:1001547", "Bruker Daltonics maXis series"),
    ("MS:1001548", "Bruker Daltonics solarix series"),
    ("MS:1001556", "Bruker Daltonics apex series"),
    ("MS:1000126", "Waters instrument model"),
    ("MS:1000124", "Shimadzu instrument model"),
    ("MS:1000495", "Applied Biosystems instrument model"),
    ("MS:1003453", "JEOL instrument model"),
    ("MS:1000531", "software"),
    (UNREGISTERED, "custom unreleased software tool"),
    ("MS:1000692", "Bruker software"),
    ("MS:1001557", "Shimadzu Corporation software"),
    ("MS:1000008", "ionization type"),
    ("MS:1000443", "mass analyzer type"),
    ("MS:1000026", "detector type"),
];

/// The CV name of `acc` when it is a generic term (`GENERIC`).
pub fn generic_term(acc: &str) -> Option<&'static str> {
    GENERIC.iter().find(|(a, _)| *a == acc).map(|(_, n)| *n)
}

/// `name` itself when it is the CV name of a generic term.
pub fn generic_name(name: &str) -> Option<&'static str> {
    GENERIC.iter().find(|(_, n)| *n == name).map(|(_, n)| *n)
}

/// The name of the `userParam` that carries the text of a generic term: `instrument model` for every maker's model term, `software` for every
/// maker's software term (the PSI mapping wants a child of `software`, not the term itself), else the CV name.
pub fn generic_user_name(cv_name: &str) -> &str {
    if cv_name.ends_with("instrument model") || cv_name.starts_with("Bruker Daltonics ") {
        "instrument model"
    } else if cv_name.ends_with("software") {
        "software"
    } else {
        cv_name
    }
}

/// A term of the header from a reader: a generic term with a text of the file keeps its CV name and the text (without a leading `NAME: `) goes in a
/// `userParam` (`generic_user_name`), which `mzmlhead`, `scantable` and the readers module read back; any other term is written as given.
pub(super) fn header_term(acc: &str, name: &str) -> String {
    let (term, text) = header_term_parts(acc, name);
    term + &text
}

/// `header_term` as its two parts, the cvParam and the userParam (empty for a term with no text): a param group holds every cvParam before any userParam.
fn header_term_parts(acc: &str, name: &str) -> (String, String) {
    match generic_term(acc) {
        Some(cv_name) if acc == UNREGISTERED && name != cv_name => {
            (cv(acc, cv_name, esc(name)), String::new())
        }
        Some(cv_name) if name != cv_name => {
            let text = name
                .strip_prefix(cv_name)
                .and_then(|t| t.strip_prefix(": "))
                .unwrap_or(name);
            (
                cv(acc, cv_name, ""),
                format!(
                    "<userParam name=\"{}\" value=\"{}\"/>",
                    generic_user_name(cv_name),
                    esc(text)
                ),
            )
        }
        _ => (cv(acc, name, ""), String::new()),
    }
}

/// The terms of the instrument configuration: the model (the parent term when the reader does not know it), the serial number, then the userParam that carries the model text (the schema wants the
/// cvParams of the group first).
pub(super) fn instrument_terms(h: &Header) -> String {
    let (model, text) = h.instrument.as_ref().map_or_else(
        || (cv("MS:1000031", "instrument model", ""), String::new()),
        |(acc, name)| header_term_parts(acc, name),
    );
    let serial = h.serial.as_ref().map_or(String::new(), |sn| {
        cv("MS:1000529", "instrument serial number", esc(sn))
    });
    model + &serial + &text
}

/// The `componentList` of the instrument, left out when the reader gave none. The schema wants at least one source, one analyzer and one detector, in
/// that order: the components are written in that order, and a kind the reader did not give is the generic parent term of its kind (the type is
/// not known, nothing is made up). A complete list in order is written as it was.
pub(super) fn component_list(components: &[(String, String, String)]) -> String {
    if components.is_empty() {
        return String::new();
    }
    const KINDS: [(&str, &str, &str); 3] = [
        ("source", "MS:1000008", "ionization type"),
        ("analyzer", "MS:1000443", "mass analyzer type"),
        ("detector", "MS:1000026", "detector type"),
    ];
    let mut list: Vec<(&str, &str, &str)> = Vec::new();
    for (kind, acc, name) in KINDS {
        let from = list.len();
        list.extend(
            components
                .iter()
                .filter(|c| c.0 == kind)
                .map(|c| (kind, c.1.as_str(), c.2.as_str())),
        );
        if list.len() == from {
            list.push((kind, acc, name));
        }
    }
    let mut s = format!("<componentList count=\"{}\">", list.len());
    for (i, (kind, acc, name)) in list.into_iter().enumerate() {
        s += &format!(
            "<{kind} order=\"{}\">{}</{kind}>",
            i + 1,
            header_term(acc, name)
        );
    }
    s + "</componentList>"
}
