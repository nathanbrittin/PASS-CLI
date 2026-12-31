//! The name of a library record as a key: the appended adduct, the case and the punctuation do not tell two compounds apart. Used by the libraries
//! (`mzlab-lib`, `compound.rs`) and by the levels of the Flow (`mzlab-feat`, `flow_level`, built without the library engine). Twins: `nameKey` of `livelli.js`
//! and `libreria-worker.js`; `tests/compound_names.json` runs the same names through all of them.

/// Names of adduct parts that are not formulas.
const PARTS: [&str; 8] = ["FA", "HAc", "Hac", "Ac", "ACN", "MeOH", "DMSO", "TFA"];
/// Elements an adduct is written with, the two-letter ones first.
const ELEMENTS: [&str; 20] = [
    "Na", "Cl", "Br", "Li", "Si", "Ca", "Mg", "Fe", "Zn", "Cs", "Ag", "C", "H", "N", "O", "S", "P",
    "F", "I", "K",
];

fn digits(s: &str) -> &str {
    s.trim_start_matches(|c: char| c.is_ascii_digit())
}

/// The rest of the word after one part («H», «2H2O», «ACN»), `None` when it does not start with one.
fn part(s: &str) -> Option<&str> {
    let s = digits(s);
    let ends = |r: &&str| r.is_empty() || r.starts_with(['+', '-', ']']);
    if let Some(r) = PARTS.iter().find_map(|p| s.strip_prefix(p).filter(ends)) {
        return Some(r);
    }
    let mut rest = s;
    while let Some(r) = ELEMENTS.iter().find_map(|e| rest.strip_prefix(e)) {
        rest = digits(r);
    }
    (rest.len() < s.len()).then_some(rest)
}

/// Whether a word is an adduct («[M+H]+», «M+Na», «[2M-H]-») and not the end of a name («m-toluate», «M-CRESOL»).
pub fn is_adduct_word(word: &str) -> bool {
    if let Some(t) = word.strip_prefix('[') {
        return digits(t)
            .strip_prefix(['M', 'm'])
            .is_some_and(|r| r.starts_with(['+', '-', ']']));
    }
    let Some(mut rest) = digits(word)
        .strip_prefix('M')
        .filter(|r| r.starts_with(['+', '-']))
    else {
        return false;
    };
    let mut parts = 0;
    while let Some(r) = rest.strip_prefix(['+', '-']).and_then(part) {
        (rest, parts) = (r, parts + 1);
    }
    let tail = digits(rest.strip_prefix(']').unwrap_or(rest));
    (parts > 0 || rest.len() == 1) && tail.chars().all(|c| matches!(c, '+' | '-' | '*'))
}

/// The name without the appended adduct, case and punctuation; empty for a record with no real name («unknown…», «NA», «null»).
pub fn name_key(name: &str) -> String {
    let mut w: Vec<&str> = name.split_whitespace().collect();
    if w.len() > 1 && w.last().is_some_and(|t| is_adduct_word(t)) {
        w.pop();
    }
    let mut n = w.concat().to_lowercase();
    n.retain(char::is_alphanumeric);
    if n.starts_with("unknown") || n == "na" || n == "null" {
        n.clear();
    }
    n
}

fn lipid_class(class: &str) -> bool {
    matches!(
        class,
        "FA" | "CAR"
            | "CE"
            | "NAE"
            | "LPC"
            | "LPE"
            | "LPA"
            | "LPG"
            | "LPI"
            | "LPS"
            | "MG"
            | "PC"
            | "PE"
            | "PA"
            | "PG"
            | "PI"
            | "PS"
            | "DG"
            | "BMP"
            | "TG"
            | "LCL"
            | "CL"
            | "SPB"
            | "CER"
            | "CERP"
            | "HEXCER"
            | "HEX2CER"
            | "HEX3CER"
            | "SHEXCER"
            | "SM"
    )
}

/// Shorthand preserving the resolution of a lipid hypothesis, without an adduct.
pub fn lipid(name: &str) -> Option<String> {
    use crate::sortc::SortC;
    if !name.contains(':') {
        return None;
    }
    let mut words: Vec<_> = name.split_whitespace().collect();
    if words.last().is_some_and(|w| is_adduct_word(w)) {
        words.pop();
    }
    let text = words.join(" ").to_ascii_uppercase();
    let (class, tail) = text.split_at(text.find([' ', '('])?);
    if !lipid_class(class) {
        return None;
    }
    let tail = tail.replace(' ', "");
    let tail = tail
        .strip_prefix('(')
        .and_then(|t| t.strip_suffix(')'))
        .unwrap_or(&tail);
    let (carbon, unsaturation) = tail.split_once(':')?;
    let carbon = ["O-", "P-", "D", "T", "M"]
        .iter()
        .find_map(|prefix| carbon.strip_prefix(prefix))
        .unwrap_or(carbon);
    if carbon.is_empty()
        || !carbon.bytes().all(|b| b.is_ascii_digit())
        || !unsaturation.starts_with(|c: char| c.is_ascii_digit())
    {
        return None;
    }
    // Only underscore chains are unordered. Preserve sn order and all position/geometry marks.
    let mut chains: Vec<_> = tail.split('_').collect();
    if !tail.contains('/') {
        chains.sortc();
    }
    Some(format!("{class} {}", chains.join("_")))
}

#[cfg(test)]
mod tests {
    use super::name_key;
    use crate::json::{self, Value};

    #[test]
    fn the_shared_names_give_the_same_answer_as_the_other_copies() {
        let v = json::parse(include_bytes!("../../../tests/compound_names.json")).unwrap();
        for c in v.get("cases").unwrap().arr() {
            let s = |k: &str| name_key(c.get(k).and_then(Value::str).unwrap());
            let same = !s("a").is_empty() && s("a") == s("b");
            assert_eq!(
                Some(same),
                c.get("same").and_then(Value::bool),
                "{} {}",
                s("a"),
                s("b")
            );
        }
    }

    #[test]
    fn greek_letters_distinguish_competitors() {
        assert_ne!(name_key("α-acid"), name_key("β-acid"));
    }
}
