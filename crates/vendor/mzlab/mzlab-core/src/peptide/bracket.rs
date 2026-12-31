//! What stands between two brackets of the ProForma text: descriptors, a label with its score, a list of sites, an isotope.

use super::atoms::element;
use super::mods::Modification;
use super::read::unsupported;
use super::Target;
use crate::error::Result;

/// `K,N-term,C-term:G`; none when a part is not a site.
pub(super) fn parse_targets(list: &str) -> Option<Vec<Target>> {
    let one = |s: &str| {
        let b = s.as_bytes();
        (b.len() == 1 && b[0].is_ascii_alphabetic()).then(|| b[0].to_ascii_uppercase())
    };
    let part = |p: &str| {
        let (head, residue) = match p.split_once(':') {
            Some((h, r)) => (h, Some(one(r)?)),
            None => (p, None),
        };
        if head.eq_ignore_ascii_case("N-term") {
            Some(Target::NTerm(residue))
        } else if head.eq_ignore_ascii_case("C-term") {
            Some(Target::CTerm(residue))
        } else {
            one(p).map(Target::Residue)
        }
    };
    list.split(',').map(part).collect()
}

/// The text between two brackets: a modification, a label, or both.
pub(super) struct Bracket {
    pub modification: Option<Modification>,
    pub label: Option<(String, Option<String>)>,
}

/// `13C`, `D`, `T` -> the isotope as the counts name it; none when the table has no such nuclide.
pub(super) fn isotope(text: &str) -> Option<String> {
    let text = match text {
        "D" | "d" => "2H",
        "T" | "t" => "3H",
        _ => text,
    };
    let el = element(text);
    let a: u16 = text[..text.len() - el.len()].parse().ok()?;
    let known = el != "D" && el != "T" && crate::elements::nuclide(el, Some(a)).is_some();
    known.then(|| format!("{a}{el}"))
}

/// The descriptors between two brackets, split at `|`; none when one is empty or a label is not one.
pub(super) fn read_body(body: &str) -> Result<Option<Bracket>> {
    let (mut tags, mut label) = (vec![], None);
    for tag in body.split('|') {
        let note = tag
            .get(..5)
            .is_some_and(|h| h.eq_ignore_ascii_case("INFO:"));
        let (name, mark) = match tag.split_once('#').filter(|_| !note) {
            Some((name, mark)) => (name, Some(mark)),
            None => (tag, None),
        };
        if let Some(mark) = mark {
            let upper = mark.to_ascii_uppercase();
            if upper.starts_with("XL") || upper == "BRANCH" {
                return Err(unsupported("crosslink"));
            }
            let Some(read) = read_label(mark).filter(|_| label.is_none()) else {
                return Ok(None);
            };
            label = Some(read);
        }
        if !name.is_empty() {
            tags.push(name.to_string());
        } else if mark.is_none() {
            return Ok(None);
        }
    }
    // comments beside a bare label have no place in the model
    let only_notes = tags
        .iter()
        .all(|t| t.get(..5).is_some_and(|h| h.eq_ignore_ascii_case("INFO:")));
    if label.is_some() && only_notes && !tags.is_empty() {
        return Err(unsupported("labelNote"));
    }
    let modification = match tags.is_empty() {
        true => None,
        false => Some(Modification::new(tags)?),
    };
    Ok(Some(Bracket {
        modification,
        label,
    }))
}

/// `g1` or `g1(0.90)`.
fn read_label(mark: &str) -> Option<(String, Option<String>)> {
    let (name, score) = match mark.split_once('(') {
        Some((n, s)) => (n, Some(s.strip_suffix(')')?)),
        None => (mark, None),
    };
    let named = !name.is_empty() && name.bytes().all(|b| b.is_ascii_alphanumeric());
    let number = |s: &str| {
        let ok = s
            .bytes()
            .all(|b| b.is_ascii_digit() || matches!(b, b'.' | b'-' | b'+'));
        ok && s.parse::<f64>().is_ok()
    };
    (named && score.is_none_or(number)).then(|| (name.to_string(), score.map(str::to_string)))
}
