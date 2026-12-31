//! The value states a statistic accepted (AU-3): the `states` parameter of `table.stats` and `quant.curve`, and the list the `prov/1` activity records for
//! them. A set of states is a bit mask over `value_word::STATES` (bit 0 = `detected`); the engine of each step and the record read the same functions,
//! so the site, the app and the CLI write the same words. Kept small: it is linked into the `rotte` module, which is nearly at its cap.

use crate::json::Value;
use crate::value_word::STATES;

/// The mask of a comma list of states (spaces around a word are ignored); `Err(word)` for the first word that is not a state, `Err("")` for a list
/// without a word.
pub fn parse(list: &str) -> Result<u8, &str> {
    let mut mask = 0;
    for w in list.split(',') {
        let w = w.trim_matches(' ');
        if !w.is_empty() {
            mask |= 1 << STATES.iter().position(|s| *s == w).ok_or(w)?;
        }
    }
    if mask == 0 {
        return Err("");
    }
    Ok(mask)
}

/// Whether `word` is in `mask`.
pub fn has(mask: u8, word: &str) -> bool {
    STATES
        .iter()
        .position(|s| *s == word)
        .is_some_and(|i| mask >> i & 1 == 1)
}

/// The mask `step` accepts under `params`: the `states` parameter when it is given and valid, else the default of the step (its behaviour before the
/// parameter existed: `table.stats` uses the area of every cell of the table, `quant.curve` the peaks that were found); 0 for a step with no such
/// parameter. An invalid list is refused by the step itself, so the record falls back to the default and never invents a word.
pub fn accepted(step: &str, params: &[(String, Value)]) -> u8 {
    let default = match step {
        "table.stats" | "table.pca" | "table.compare" => 0b11_0111,
        "quant.curve" => 0b1,
        _ => return 0,
    };
    // the words `parse` takes, matched byte by byte between the commas (small: this path is linked into `rotte`)
    let mut mask = 0;
    for (k, v) in params {
        let list = v.str().filter(|_| k == "states").unwrap_or("").as_bytes();
        let mut seg = list;
        loop {
            let end = seg.iter().position(|c| *c == b',').unwrap_or(seg.len());
            let mut w = &seg[..end];
            while let [b' ', rest @ ..] = w {
                w = rest;
            }
            while let [rest @ .., b' '] = w {
                w = rest;
            }
            for (i, s) in STATES.iter().enumerate() {
                if s.as_bytes() == w {
                    mask |= 1 << i;
                }
            }
            if end == seg.len() {
                break;
            }
            seg = &seg[end + 1..];
        }
    }
    if mask == 0 {
        default
    } else {
        mask
    }
}

/// The words of `mask` in the order of the vocabulary (tests; the record writes them in `prov.rs`).
#[cfg(test)]
pub fn words(mask: u8) -> impl Iterator<Item = &'static str> {
    STATES
        .into_iter()
        .enumerate()
        .filter(move |(i, _)| mask >> i & 1 == 1)
        .map(|(_, s)| s)
}
