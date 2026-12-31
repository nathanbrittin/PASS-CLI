//! Formulas in the MS2 fragment search (`frag C7H7+`, `nl CO2`, `product C7H7+ loss H2O`): the words that are formulas become numbers, so
//! `op=find` of `/api/rawms2` only ever reads numbers. The page asks `search/1` for the
//! rewritten text (`ms2`), the CLI calls `list` on `--product` and `--loss`; both come from here, so the numbers are the same.

use crate::elements::{mass, ELECTRON};
use crate::formula_any::parse_formula_any;

/// A word as a plain number (a comma is a decimal point).
fn plain(w: &str) -> bool {
    w.replace(',', ".").parse::<f64>().is_ok()
}

/// The m/z of a fragment written as a formula: `C7H7+` the cation, `C6H5O-` the anion, `C6H12O6++` two charges, no sign = cation.
fn ion_mz(w: &str) -> Option<f64> {
    let t = w.trim_end_matches(['+', '-']);
    let sign = &w[t.len()..];
    let z = sign.len().max(1) as f64;
    let q = if sign.starts_with('-') { -z } else { z };
    let m = mass(&parse_formula_any(t).ok()?);
    Some((m - q * ELECTRON) / z)
}

/// The mass (Da) of a neutral loss written as a formula (`CO2`, `C2H4O`).
fn loss_mass(w: &str) -> Option<f64> {
    Some(mass(&parse_formula_any(w).ok()?)).filter(|m| *m > 0.0)
}

/// The number of one word of a fragment (`loss` false) or neutral-loss list: a number stays as typed, a formula is read. `None` = neither.
fn number(w: &str, loss: bool) -> Option<String> {
    if plain(w) {
        return Some(w.to_string());
    }
    let x = if loss { loss_mass(w) } else { ion_mz(w) }?;
    Some(format!("{x:.5}"))
}

/// A comma list of the CLI (`--product C7H7+,91.0542`): every formula as a number; a word that is neither is kept, the engine names it in its error.
pub fn list(v: &str, loss: bool) -> String {
    let words: Vec<String> = v
        .split(',')
        .map(|w| {
            let w = w.trim();
            number(w, loss).unwrap_or_else(|| w.to_string())
        })
        .collect();
    words.join(",")
}

/// The text of the search box rewritten for `op=find` when it is a fragment text (`frag`, `fragment(s)`, `product`, `nl`, `loss(es)` then words):
/// `None` for any other text, or when a word is neither a number nor a formula.
pub fn resolve_text(text: &str) -> Option<String> {
    let mut mode = 0u8;
    let mut out = Vec::new();
    for w in text
        .split(|c: char| c.is_whitespace() || c == ';')
        .filter(|w| !w.is_empty())
    {
        match w.to_ascii_lowercase().as_str() {
            "frag" | "fragment" | "fragments" | "product" => mode = 1,
            "nl" | "loss" | "losses" => mode = 2,
            // the tolerance and the share are read by the engine (`tol 5ppm`, `min 10`): kept as typed
            "tol" | "tolerance" | "min" | "rel" if mode != 0 => mode = 3,
            _ if mode == 0 => return None,
            _ if mode == 3 => {
                out.push(w.to_string());
                continue;
            }
            _ => {
                out.push(number(w, mode == 2)?);
                continue;
            }
        }
        out.push(w.to_ascii_lowercase());
    }
    (out.len() > 1 && mode != 0).then(|| out.join(" "))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn formulas_become_the_numbers_the_engine_reads() {
        // C7H7+ (tropylium): 7 C + 7 H - one electron
        assert_eq!(resolve_text("frag C7H7+").unwrap(), "frag 91.05423");
        assert_eq!(resolve_text("nl CO2").unwrap(), "nl 43.98983");
        assert_eq!(
            resolve_text("product C7H7+ 65,0386 loss H2O").unwrap(),
            "product 91.05423 65,0386 loss 18.01056"
        );
        assert_eq!(resolve_text("FRAG 91.0542").unwrap(), "frag 91.0542");
        assert_eq!(
            resolve_text("fragments C6H5O-").unwrap(),
            "fragments 93.03459"
        );
        assert_eq!(
            resolve_text("frag C7H7").unwrap(),
            "frag 91.05423",
            "no sign = cation"
        );
        assert_eq!(resolve_text("frag C6H12O6++").unwrap(), "frag 90.03115");
    }

    #[test]
    fn other_texts_are_left_alone() {
        for t in [
            "",
            "frag",
            "caffeine",
            "C7H7+ frag",
            "frag notaformula!",
            "nl Qq",
        ] {
            assert_eq!(resolve_text(t), None, "{t}");
        }
    }

    #[test]
    fn the_cli_lists_read_formulas_and_keep_the_rest() {
        assert_eq!(list("C7H7+, 65.0386", false), "91.05423,65.0386");
        assert_eq!(list("CO2,H2O", true), "43.98983,18.01056");
        assert_eq!(list("zz9", true), "zz9");
    }
}
