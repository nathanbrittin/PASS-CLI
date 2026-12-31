//! Which transitions belong to one compound, from the names the acquisition method gives them. Two compounds can share a Q1 (isomers, or two ions of
//! close mass at unit resolution): a ratio between their transitions is not an ion ratio.

/// The word that ends a transition's name when it says which transition it is, not which compound: `quant`, `qual`, `light`, `heavy`, or a short one
/// (`q`, `t2`, `conf`, `174.1`, `+2y10`).
fn is_mark(w: &str) -> bool {
    w.len() <= 3
        || (w.len() <= 7 && w.bytes().any(|b| b.is_ascii_digit()))
        || ["quant", "qual", "conf", "light", "heavy"]
            .iter()
            .any(|m| w.starts_with(m))
}

/// What may stand between the words of a transition's name.
const GAPS: [char; 11] = [' ', '.', '_', '-', '/', '@', '#', ':', '(', ')', '\t'];

/// `name` in lower case without the marks at its end; the first word always stays.
fn stem(name: &str) -> String {
    let mut s = name.trim().to_lowercase();
    // a mark typed with no blank before it (`acid d7confirm`)
    if let Some(head) = s.strip_suffix("confirm").filter(|h| !h.is_empty()) {
        s.truncate(head.len());
    }
    while let Some((head, w)) = s.rsplit_once(GAPS) {
        if head.is_empty() || !is_mark(w) {
            break;
        }
        s.truncate(head.len());
    }
    // the blanks inside a name are typed as they come (`acetone phosphate`, `acetonephosphate`)
    s.retain(|c| !c.is_whitespace());
    s
}

/// Whether a name says no compound: empty, only numbers (`253>180`), `quant...`, `qual...`, or a count (`T1`, `MRM 3`).
pub(super) fn unsaid(name: &str) -> bool {
    let n = name.trim().to_lowercase();
    let word = n.trim_end_matches(|c: char| !c.is_alphabetic());
    !n.contains(char::is_alphabetic)
        || n.starts_with("quant")
        || n.starts_with("qual")
        || ["t", "q", "tr", "ch", "ion", "mrm", "srm", "transition"].contains(&word)
}

/// The place of a transition among those of its compound for the choice of the quantifier: 0 when its name says `quant` (`Quant`, `Alphazine quantifier`,
/// `Alphazine_quant_1`), 2 when it says that it is not (`qual`, `confirm`), 1 when it says neither. The marks at the end decide before the first word.
pub fn role_rank(name: &str) -> u8 {
    let s = name.trim().to_lowercase();
    let said = |w: &str| {
        if w.starts_with("quant") {
            Some(0)
        } else if w.starts_with("qual") || w.starts_with("conf") || w.ends_with("confirm") {
            Some(2)
        } else {
            None
        }
    };
    let words = s.rsplit(GAPS);
    let marks = words.take_while(|w| is_mark(w) || w.ends_with("confirm"));
    marks
        .filter_map(said)
        .next()
        .or_else(|| said(&s))
        .unwrap_or(1)
}

/// Whether two transitions of one Q1 can be of one compound: `true` unless both names say a compound and the two differ. The names decide only when they
/// are clear; a doubt keeps the pair.
pub fn same_compound(a: &str, b: &str) -> bool {
    unsaid(a) || unsaid(b) || stem(a) == stem(b)
}

#[cfg(test)]
mod tests {
    use super::{role_rank, same_compound};

    #[test]
    fn the_name_says_the_quantifier_wherever_the_word_stands() {
        for (name, rank) in [
            ("Quant", 0),
            ("quant 1", 0),
            ("Alphazine quantifier", 0),
            ("Alphazine_Quant_1", 0),
            ("Alphazine (quant)", 0),
            ("Alphazine", 1),
            ("", 1),
            ("Alphazine 174.1", 1),
            ("253>180", 1),
            ("Qual", 2),
            ("Alphazine qualifier 2", 2),
            ("Alphazine acid d7confirm", 2),
            ("Alphazine confirm", 2),
        ] {
            assert_eq!(role_rank(name), rank, "{name}");
        }
    }

    #[test]
    fn marks_of_a_transition_do_not_make_a_second_compound() {
        for (a, b) in [
            ("Quant", "Qual"),
            ("quant 1", "Alphazine"),
            ("", "Alphazine"),
            ("253>180", "253>152"),
            ("T1", "T2"),
            ("Alphazine", "alphazine"),
            ("Alphazine 1", "Alphazine 2"),
            ("Alphazine_Q", "Alphazine_q"),
            ("Alphazine quantifier", "Alphazine qualifier"),
            ("Alphazine", "Alphazine confirm"),
            ("Alphazine acid d7", "Alphazine acid d7confirm"),
            ("alpha zine", "alphazine confirm"),
            ("Alphazine 174.1", "Alphazine 104"),
            ("100-20-3 q", "100-20-3 Q"),
            ("prot1.PEPTIDEK.+2y5.light", "prot1.PEPTIDEK.+2y10.light"),
        ] {
            assert!(same_compound(a, b) && same_compound(b, a), "{a} {b}");
        }
    }

    #[test]
    fn two_names_are_two_compounds() {
        for (a, b) in [
            ("Leu", "Ile"),
            ("Alphazine", "Betazine"),
            ("Alphazine q", "Betazine q"),
            ("8-HETE", "9-HETE"),
        ] {
            assert!(!same_compound(a, b) && !same_compound(b, a), "{a} {b}");
        }
    }
}
