//! The XML documents of the archive. Most of what they say is in nested bags of named values: a bag has a list of (name, value) and a list of bags.

use mzlab_core::xmltree::{self, El};

/// The document in `b`. Its first line says UTF-16, the bytes seen are UTF-8 with a mark: the mark decides.
pub fn document(b: &[u8]) -> Option<El> {
    let units = |of: fn([u8; 2]) -> u16| {
        let all: Vec<u16> = b[2..].chunks_exact(2).map(|c| of([c[0], c[1]])).collect();
        String::from_utf16_lossy(&all)
    };
    let text = match b {
        [0xFF, 0xFE, ..] => units(u16::from_le_bytes),
        [0xFE, 0xFF, ..] => units(u16::from_be_bytes),
        [0xEF, 0xBB, 0xBF, rest @ ..] => String::from_utf8_lossy(rest).into_owned(),
        _ => String::from_utf8_lossy(b).into_owned(),
    };
    xmltree::parse(&text)
}

/// The text of the child `name`, without the spaces around it; `None` when there is none.
pub fn text<'a>(e: &'a El, name: &str) -> Option<&'a str> {
    e.findtext(name).map(str::trim).filter(|t| !t.is_empty())
}

/// An identifier as it is compared: one program writes it in braces, another in capitals.
pub fn guid(t: &str) -> String {
    t.trim_matches(['{', '}']).to_ascii_lowercase()
}

/// The named values of a bag that have a value.
pub fn values(bag: &El) -> impl Iterator<Item = (&str, &str)> {
    let all = bag.find("SerialisedPropertyBagProperties").into_iter();
    all.flat_map(|p| p.findall("PersistedPropertyBagProperty"))
        .filter_map(|p| Some((text(p, "Identifier")?, text(p, "Value")?)))
}

pub fn value<'a>(bag: &'a El, name: &str) -> Option<&'a str> {
    values(bag).find(|(n, _)| *n == name).map(|(_, v)| v)
}

/// The bags under `e`, at any depth, that have a value called `name`.
pub fn having<'a>(e: &'a El, name: &str) -> Vec<&'a El> {
    let mut all = Vec::new();
    e.iter("PropertyBag", &mut all);
    e.iter("SerialisablePropertyBag", &mut all);
    all.retain(|b| value(b, name).is_some());
    all
}
