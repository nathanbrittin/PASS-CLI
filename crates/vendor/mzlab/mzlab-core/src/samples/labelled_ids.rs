//! Identifiers a name states with a word: `batch`, `lot`, `plate`, `well`, `vial` and `run` followed by a value (`Plate02_A01`, `batch_3`, `20261213_Run_5`).
//! Only the word makes it an identifier: a bare number, a date or a code like `S07` is never read. A well (`A01`) counts only next to a `plate` or `well` word.
//! Read for `name_preview`; it changes no sample and no role. The spans are in characters of the whole name.

use super::time_token::is_sep;
use crate::project::guess_sample;

/// One identifier read from a name: the field, the value as written, its span in the name and the word that labelled it.
pub(super) struct Labelled {
    pub field: &'static str,
    pub value: String,
    pub span: (usize, usize),
}

/// The label words and the field each one gives; `lot` is a batch.
const WORDS: [(&str, &str); 6] = [
    ("batch", "batch"),
    ("lot", "batch"),
    ("plate", "plate"),
    ("well", "well"),
    ("vial", "vial"),
    ("run", "run"),
];

/// The span of an alphanumeric token starting at `i` (letters and digits, at most `max`), or None when it is empty, too long or has no digit.
fn value_at(s: &[char], i: usize, max: usize, digit_only: bool) -> Option<usize> {
    let n = s[i..]
        .iter()
        .take_while(|c| c.is_ascii_alphanumeric())
        .count();
    let tok = &s[i..i + n];
    let ok = n >= 1
        && n <= max
        && tok.iter().any(char::is_ascii_digit)
        && (!digit_only || tok.iter().all(char::is_ascii_digit));
    ok.then_some(i + n)
}

/// A well such as `A01` or `h12`: a row letter A to P and one or two digits, as a whole token.
fn is_well(tok: &[char]) -> bool {
    let (l, d) = match tok.split_first() {
        Some(x) => x,
        None => return false,
    };
    matches!(l.to_ascii_lowercase(), 'a'..='p')
        && (1..=2).contains(&d.len())
        && d.iter().all(char::is_ascii_digit)
}

/// The token of letters and digits that starts at `i`.
fn token_at(s: &[char], i: usize) -> usize {
    s[i.min(s.len())..]
        .iter()
        .take_while(|c| c.is_ascii_alphanumeric())
        .count()
}

/// The end of the value of a `field` word whose value starts at `j`; `glued` when no separator stands between the word and the value.
/// A batch, lot or vial may carry letters (`A3`, `2026B`); a plate or a run is a number; a well is a row and a number. Glued to the word the value
/// starts with a digit (`batch3`, not `lotus2`).
fn value_end(low: &[char], j: usize, glued: bool, field: &str) -> Option<usize> {
    if field == "well" {
        let n = token_at(low, j);
        return is_well(&low[j..j + n]).then_some(j + n);
    }
    if glued && !low.get(j).is_some_and(char::is_ascii_digit) {
        return None;
    }
    value_at(low, j.min(low.len()), 12, matches!(field, "plate" | "run"))
}

/// The well that follows a plate (`Plate02_A01`) when no `well` word gave one.
fn well_after_plate(out: &[Labelled], stem: &[char], low: &[char], off: usize) -> Option<Labelled> {
    let plate = out.iter().find(|x| x.field == "plate")?;
    if out.iter().any(|x| x.field == "well") {
        return None;
    }
    let at = plate.span.1 - off;
    let s = if at < low.len() && is_sep(low[at]) {
        at + 1
    } else {
        at
    };
    let n = token_at(low, s);
    (n > 0 && is_well(&low[s..s + n]) && (s + n == low.len() || is_sep(low[s + n]))).then(|| {
        Labelled {
            field: "well",
            value: stem[s..s + n].iter().collect(),
            span: (off + s, off + s + n),
        }
    })
}

/// The identifiers of the last path part of `name`, in the order they stand.
pub(super) fn of_name(name: &str) -> Vec<Labelled> {
    let stem: Vec<char> = guess_sample(name).0.chars().collect();
    let base = name
        .rsplit(['/', '\\'])
        .next()
        .unwrap_or(name)
        .chars()
        .count();
    if stem.len() > base {
        return Vec::new();
    }
    let off = name.chars().count() - base;
    let low: Vec<char> = stem.iter().map(char::to_ascii_lowercase).collect();
    let mut out: Vec<Labelled> = Vec::new();
    let mut i = 0;
    while i < low.len() {
        let word = WORDS
            .iter()
            .find(|(w, _)| low[i..].starts_with(&w.chars().collect::<Vec<_>>()));
        let (Some((w, field)), true) = (word, i == 0 || is_sep(low[i - 1])) else {
            i += 1;
            continue;
        };
        let glued = !matches!(low.get(i + w.len()), Some('_' | '-' | ' '));
        let j = i + w.len() + usize::from(!glued);
        match value_end(&low, j, glued, field) {
            Some(e) if e == low.len() || is_sep(low[e]) => {
                out.push(Labelled {
                    field,
                    value: stem[j..e].iter().collect(),
                    span: (off + i, off + e),
                });
                i = e;
            }
            _ => i += 1,
        }
    }
    out.extend(well_after_plate(&out, &stem, &low, off));
    out
}
