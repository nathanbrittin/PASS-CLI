//! Search box, command part (`cmd-fuzzy/1`): which commands a typed text finds. The page sends the texts it shows (name, short label,
//! keywords, group order) and its recent ids; this module scores them with the fzf v2 values (a modified Smith-Waterman, junegunn/fzf
//! `src/algo/algo.go`) and, when the letters are not in order or one is wrong, with one or two typos. Each hit carries its class,
//! score and field rank, so the page can show why it is there; the order is a function of the request alone.

use crate::error::{Error, Result};
use crate::json::{parse, Value};
use crate::jsonb::{int, text, write, Obj};
use crate::sortc;

const MATCH: i32 = 16;
const GAP_START: i32 = -3;
const GAP_EXT: i32 = -1;
const BOUNDARY: i32 = MATCH / 2;
const CAMEL: i32 = BOUNDARY + GAP_EXT;
const CONSECUTIVE: i32 = -(GAP_START + GAP_EXT);
const FIRST_MULT: i32 = 2;
/// Points of the most recent command, one less for each older one (a matched letter is worth 16).
const RECENT_TOP: i32 = 5;
/// Points of a typo-tolerant letter: lower than a real match, so the typo class stays below the others anyway.
const TYPO_LETTER: i32 = 8;
const NEG: i32 = i32::MIN / 2;

/// How a word was found; the order of the variants is the order of the answer.
#[derive(Clone, Copy, PartialEq, PartialOrd)]
enum Class {
    /// the word is a piece of the name, the label or the keywords
    Exact,
    /// its letters are there in order (fzf)
    Fuzzy,
    /// a letter is wrong, missing, added or swapped
    Typo,
}

impl Class {
    fn name(self) -> &'static str {
        match self {
            Class::Exact => "exact",
            Class::Fuzzy => "fuzzy",
            Class::Typo => "typo",
        }
    }
}

/// 0 separator, 1 lower-case letter, 2 upper-case letter, 3 digit. ASCII rules only: the page strips the accents, and the Unicode tables would weigh on the `.wasm`.
fn kind(c: char) -> u8 {
    match c {
        'a'..='z' => 1,
        'A'..='Z' => 2,
        '0'..='9' => 3,
        c if c.is_ascii() => 0,
        _ => 1,
    }
}

/// Bonus of a letter from the one before it: a word start counts most, then a hump or a digit.
fn bonus(prev: Option<char>, cur: char) -> i32 {
    let (pk, ck) = (prev.map_or(0, kind), kind(cur));
    if ck == 0 {
        0
    } else if pk == 0 {
        BOUNDARY
    } else if (pk == 1 && ck == 2) || (pk != 3 && ck == 3) {
        CAMEL
    } else {
        0
    }
}

fn fold(c: char) -> char {
    c.to_ascii_lowercase()
}

/// fzf v2 score of the folded `pat` inside `s`, or `None` when its letters are not there in order.
fn fzf(pat: &[char], s: &[char], low: &[char]) -> Option<i32> {
    let (m, n) = (pat.len(), s.len());
    if m == 0 || m > n {
        return None;
    }
    // hit[i][j]: pattern letters 1..=i placed, the last on text letter j; gap[i][j]: the same, then skipped letters up to j
    let mut hit = vec![vec![NEG; n]; m + 1];
    let mut gap = vec![vec![NEG; n]; m + 1];
    let mut best = NEG;
    for j in 0..n {
        let b = bonus(j.checked_sub(1).map(|k| s[k]), s[j]);
        for i in 1..=m {
            if low[j] == pat[i - 1] {
                let from = if i == 1 {
                    Some((0, b * FIRST_MULT))
                } else if j == 0 {
                    None
                } else {
                    let (h, g) = (hit[i - 1][j - 1], gap[i - 1][j - 1]);
                    // after a match the bonus is at least the consecutive one; after a gap it is the letter's own
                    [
                        (h > NEG).then_some((h, b.max(CONSECUTIVE))),
                        (g > NEG).then_some((g, b)),
                    ]
                    .into_iter()
                    .flatten()
                    .max_by_key(|(p, bn)| p + bn)
                };
                if let Some((p, bn)) = from {
                    hit[i][j] = p + MATCH + bn;
                }
            }
            if j > 0 {
                let (h, g) = (hit[i][j - 1], gap[i][j - 1]);
                gap[i][j] = [
                    (h > NEG).then_some(h + GAP_START),
                    (g > NEG).then_some(g + GAP_EXT),
                ]
                .into_iter()
                .flatten()
                .max()
                .unwrap_or(NEG);
            }
        }
        best = best.max(hit[m][j]);
    }
    (best > NEG).then_some(best)
}

/// Edits (change, loss, addition, swap of neighbours) between two words; the optimal string alignment distance.
fn osa(a: &[char], b: &[char]) -> usize {
    let (n, m) = (a.len(), b.len());
    let mut d = vec![vec![0usize; m + 1]; n + 1];
    for (i, row) in d.iter_mut().enumerate() {
        row[0] = i;
    }
    for (j, c) in d[0].iter_mut().enumerate() {
        *c = j;
    }
    for i in 1..=n {
        for j in 1..=m {
            let c = usize::from(a[i - 1] != b[j - 1]);
            d[i][j] = (d[i - 1][j] + 1)
                .min(d[i][j - 1] + 1)
                .min(d[i - 1][j - 1] + c);
            if i > 1 && j > 1 && a[i - 1] == b[j - 2] && a[i - 2] == b[j - 1] {
                d[i][j] = d[i][j].min(d[i - 2][j - 2] + 1);
            }
        }
    }
    d[n][m]
}

/// Typo score of a word against the start of any word of the field: one typo from 3 letters, two from 8.
fn typo(pat: &[char], low: &[char]) -> Option<i32> {
    let n = pat.len();
    let allowed = if n >= 8 {
        2
    } else if n >= 3 {
        1
    } else {
        0
    };
    if allowed == 0 {
        return None;
    }
    let mut best: Option<i32> = None;
    let mut i = 0;
    while i < low.len() {
        if kind(low[i]) == 0 {
            i += 1;
            continue;
        }
        let end = low[i..]
            .iter()
            .position(|&c| kind(c) == 0)
            .map_or(low.len(), |p| i + p);
        let w = &low[i..end];
        for len in n.saturating_sub(allowed)..=(n + allowed).min(w.len()) {
            let d = osa(pat, &w[..len]);
            if d <= allowed {
                let sc = (n - d.min(n)) as i32 * TYPO_LETTER - d as i32 * 10;
                best = best.max(Some(sc));
            }
        }
        i = end;
    }
    best
}

/// A text as typed (for the humps) and folded to lower case (for the letters).
struct Text {
    raw: Vec<char>,
    low: Vec<char>,
    flat: String,
}

impl Text {
    fn new(s: &str) -> Text {
        let raw: Vec<char> = s.chars().collect();
        let low: Vec<char> = raw.iter().map(|&c| fold(c)).collect();
        Text {
            flat: low.iter().collect(),
            raw,
            low,
        }
    }
}

struct Item {
    id: String,
    group: i64,
    fields: [Text; 3],
}

/// Rank of a field (name 0, label 2, keywords 3); a name is 1 when the word is found inside it, not at a word start.
fn field_rank(f: usize) -> i32 {
    if f == 0 {
        0
    } else {
        f as i32 + 1
    }
}

/// How one word of the query meets one command: its class, field rank (name at a word start 0, inside 1, label 2, keywords 3) and score.
fn meet(word: &[char], it: &Item) -> Option<(Class, i32, i32)> {
    let w: String = word.iter().collect();
    for (f, t) in it.fields.iter().enumerate() {
        if let Some(at) = t.flat.find(&w) {
            let start = at == 0
                || !t.flat[..at]
                    .chars()
                    .next_back()
                    .is_some_and(char::is_alphanumeric);
            let rank = if f == 0 {
                i32::from(!start)
            } else {
                f as i32 + 1
            };
            return Some((Class::Exact, rank, fzf(word, &t.raw, &t.low).unwrap_or(0)));
        }
    }
    for (f, t) in it.fields.iter().enumerate() {
        if let Some(sc) = fzf(word, &t.raw, &t.low) {
            return Some((Class::Fuzzy, field_rank(f), sc));
        }
    }
    for (f, t) in it.fields.iter().enumerate() {
        if let Some(sc) = typo(word, &t.low) {
            return Some((Class::Typo, field_rank(f), sc));
        }
    }
    None
}

struct Hit {
    id: String,
    class: Class,
    rank: i32,
    score: i32,
    group: i64,
    at: usize,
}

fn field(v: &Value, k: &str) -> Result<String> {
    v.get(k)
        .and_then(Value::str)
        .map(str::to_string)
        .ok_or_else(|| Error::new("err.search.request").with("field", k))
}

/// One command of the request against every word: its hit, or `None` when a word finds nothing.
fn score_item(o: &Value, at: usize, words: &[Vec<char>], recent: &[&str]) -> Result<Option<Hit>> {
    let it = Item {
        id: field(o, "id")?,
        group: o.get("group").and_then(Value::f64).unwrap_or(0.0) as i64,
        fields: [
            field(o, "name")?,
            field(o, "label").unwrap_or_default(),
            field(o, "kw").unwrap_or_default(),
        ]
        .map(|s| Text::new(&s)),
    };
    let mut h = Hit {
        id: it.id.clone(),
        class: Class::Exact,
        rank: 0,
        score: 0,
        group: it.group,
        at,
    };
    if words.is_empty() {
        return Ok(None);
    }
    for w in words {
        let Some((c, rk, sc)) = meet(w, &it) else {
            return Ok(None);
        };
        h.class = if c > h.class { c } else { h.class };
        h.rank += rk;
        h.score += sc;
    }
    if let Some(p) = recent.iter().position(|&x| x == it.id) {
        h.score += (RECENT_TOP - p as i32).max(0);
    }
    Ok(Some(h))
}

/// `{q, items:[{id, name, label, kw, group}], recent:[id]}` -> `{schema, q, n, hits:[{id, class, rank, score}]}`, best first.
/// `q` words (split on spaces) must all find the command; `recent` is the newest first. Ties go to the group order, then the page order.
pub fn route(req: &str) -> Result<String> {
    let r = parse(req.as_bytes())?;
    let q = field(&r, "q")?;
    let words: Vec<Vec<char>> = q
        .split_whitespace()
        .map(|w| w.chars().map(fold).collect())
        .collect();
    let recent: Vec<&str> = r
        .get("recent")
        .map(|a| a.arr().iter().filter_map(Value::str).collect())
        .unwrap_or_default();
    let items = r
        .get("items")
        .ok_or_else(|| Error::new("err.search.request").with("field", "items"))?
        .arr();
    let mut hits = Vec::new();
    for (at, o) in items.iter().enumerate() {
        if let Some(h) = score_item(o, at, &words, &recent)? {
            hits.push(h);
        }
    }
    sortc::any_by_key(&mut hits, |a| {
        (
            a.class != Class::Exact,
            a.rank,
            a.class as u8,
            -a.score,
            a.group,
            a.at,
        )
    });
    let shown = hits
        .iter()
        .map(|h| {
            Obj::new()
                .put("id", text(&h.id))
                .put("class", text(h.class.name()))
                .put("rank", int(h.rank as i64))
                .put("score", int(h.score as i64))
                .done()
        })
        .collect();
    Ok(write(
        &Obj::new()
            .put("schema", text("cmd-fuzzy/1"))
            .put("q", text(&q))
            .put("n", int(items.len() as i64))
            .put("hits", Value::Arr(shown))
            .done(),
    ))
}

#[cfg(test)]
mod tests;
