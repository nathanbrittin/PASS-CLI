//! How `flow auto --tp` reads a typed text that is not a name: a formula, or a SMILES as the structure of a molecule without a name.

use super::auto_tp::Candidate;
use crate::elements;

/// A formula written the way `elements::fmt` writes it, or why it is not one.
pub(super) fn formula_of(q: &str) -> Option<std::result::Result<String, String>> {
    let t = &*crate::formula_any::typed_formula(q.trim());
    let shaped = !t.is_empty()
        && t.starts_with(|c: char| c.is_ascii_uppercase())
        && t.chars().any(|c| c.is_ascii_digit())
        && t.chars()
            .all(|c| c.is_ascii_alphanumeric() || "()[]".contains(c));
    if !shaped {
        return None;
    }
    match elements::parse_formula(t) {
        Ok(f) if f.is_empty() || f.iter().all(|(_, n)| *n == 0) => Some(Err("no atoms".into())),
        Ok(f) => Some(Ok(elements::fmt(&f))),
        Err(_) => Some(Err("an element or a count that does not exist".into())),
    }
}

/// A typed SMILES as a record without a name: the rules with groups need the structure. A text that is also a formula (`C6Cl6`) is a SMILES only with
/// something no formula has: a bond, an aromatic atom, or no hydrogen and one element written three times or more. An acronym (`PFOS`, `NNN`) is a name.
pub(super) fn drawn(q: &str) -> Option<Candidate> {
    let t = q.trim();
    // `.` parts a salt or a mixture: which part is the molecule is not guessed
    if t.contains('.') || !t.contains(|c: char| c.is_ascii_digit() || "(=#".contains(c)) {
        return None;
    }
    let formula = crate::search_box::smiles::formula_of(t)?;
    let c: Vec<char> = t.chars().collect();
    let symbol = |i: usize| {
        i > 0
            && c[i - 1].is_ascii_uppercase()
            && !c.get(i + 1).is_some_and(char::is_ascii_lowercase)
    };
    let aromatic = (0..c.len()).any(|i| "bcnops".contains(c[i]) && !symbol(i));
    let often = |el: char| c.iter().filter(|x| **x == el).count() > 2;
    let own = t.contains(['=', '#', '@', '/', '\\', '%'])
        || aromatic
        || !t.contains('H') && ['C', 'N', 'O', 'F'].into_iter().any(often);
    (own || formula_of(t).is_none()).then(|| Candidate {
        formula,
        smiles: t.to_string(),
        ..Candidate::default()
    })
}
