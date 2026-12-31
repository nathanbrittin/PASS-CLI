//! Words of a file name that suggest a blank (`wash`, `MQ`, `milliq`, the whole token `H2O`, never `H2O2`), read from `data/blank-names.json`;
//! used by `names.rs` for the role Auto.
//! A name with a time or an extra series token (`MQ_PMS_T00`) is a sample: the matrix MilliQ is not a blank.

use std::sync::OnceLock;

struct Table {
    words: Vec<String>,
    exact: Vec<String>,
    neutral: Vec<String>,
}

fn table() -> &'static Table {
    static T: OnceLock<Table> = OnceLock::new();
    T.get_or_init(|| {
        let v = crate::json::parse(include_bytes!("../../data/blank-names.json"))
            .expect("blank-names.json is valid");
        let list = |k: &str| -> Vec<String> {
            v.get(k)
                .map(|a| {
                    a.arr()
                        .iter()
                        .filter_map(|x| x.str().map(String::from))
                        .collect()
                })
                .unwrap_or_default()
        };
        Table {
            words: list("words"),
            exact: list("exact"),
            neutral: list("neutral"),
        }
    })
}

/// A token is a word or a word followed by digits only (`wash1`).
fn is_word(tok: &str, word: &str) -> bool {
    tok.starts_with(word) && tok[word.len()..].bytes().all(|c| c.is_ascii_digit())
}

/// Whether the lowercase name (without folders and extension) reads as a blank: a blank word is there and every other letter token is neutral
/// (digits, polarity, the `q` of `milli-q`); a token with a time (`t00`, `5min`) is not neutral.
pub fn is_blank_name(stem_low: &str) -> bool {
    let t = table();
    let toks: Vec<&str> = stem_low
        .split(|c: char| !c.is_ascii_alphanumeric())
        .filter(|w| !w.is_empty())
        .collect();
    let hit = |w: &&str| {
        is_word(w, "solventblank")
            || t.words.iter().any(|x| is_word(w, x))
            || t.exact.iter().any(|x| x == w)
    };
    toks.iter().any(hit)
        && toks.iter().all(|w| {
            hit(w) || w.bytes().all(|c| c.is_ascii_digit()) || t.neutral.iter().any(|n| n == w)
        })
}

#[cfg(test)]
mod tests {
    use super::is_blank_name;

    #[test]
    fn h2o_is_a_blank_only_as_a_whole_token() {
        for b in ["h2o", "h2o_1", "milliq", "mq 2", "mq_wash_1"] {
            assert!(is_blank_name(b), "{b}");
        }
        for s in ["h2o2", "h2o2_1", "h2o_t10", "mq_pms_t00", "tw_h2o"] {
            assert!(!is_blank_name(s), "{s}");
        }
    }
}
