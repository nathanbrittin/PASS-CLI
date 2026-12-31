//! Subscript counts of a typed or pasted formula: `C₁₂H₂₂O₁₁` reads as `C12H22O11`. Only the digits `₀`-`₉` where a count can stand change; superscripts
//! (charges, mass numbers) and a subscript anywhere else stay as typed, so a text that is no formula is still refused.

use std::borrow::Cow;

fn digit(c: char) -> Option<char> {
    ('₀'..='₉')
        .contains(&c)
        .then(|| char::from(b'0' + (c as u32 - '₀' as u32) as u8))
}

/// `s` with the subscript digits after an element, a digit or a closed group as ordinary digits. For a text already known to be a formula or an adduct.
pub fn plain_counts(s: &str) -> Cow<'_, str> {
    if !s.contains(|c| digit(c).is_some()) {
        return Cow::Borrowed(s);
    }
    let mut prev = ' ';
    let plain = |c: char| {
        let holds = prev.is_ascii_alphanumeric() || matches!(prev, ')' | ']');
        let c = digit(c).filter(|_| holds).unwrap_or(c);
        if !c.is_whitespace() {
            prev = c;
        }
        c
    };
    Cow::Owned(s.chars().map(plain).collect())
}

/// `plain_counts` for a text that may also be a name or a SMILES: it changes only when every part is an element, a count, a bracket, a dot or a sign.
pub fn typed_formula(s: &str) -> Cow<'_, str> {
    let (mut element, mut lower) = (false, false);
    for c in s.chars().filter(|c| !c.is_whitespace()) {
        let fits = match c {
            'A'..='Z' => true,
            'a'..='z' => lower,
            _ => c.is_ascii_digit() || digit(c).is_some() || "()[]·.*+-−".contains(c),
        };
        if !fits {
            return Cow::Borrowed(s);
        }
        lower = c.is_ascii_uppercase();
        element |= lower;
    }
    if element {
        plain_counts(s)
    } else {
        Cow::Borrowed(s)
    }
}

#[cfg(test)]
#[path = "subscript_tests.rs"]
mod tests;
