//! One filter rule for every table and list (`rowfilter/1`): the text of a filter field against the rows the page or the CLI hands over.
//! A row is one text (its searchable cells joined) and one value per numeric column, in the order the caller names them; the first column is the main one.
//!
//! Every term must hold. A term is a word (found in the text of the row in any place, case and accents ignored) or a condition on a numeric column:
//! `mz > 300`, `mz 300-310`, `rt 4-5`, `mz 305.12 5 ppm`. Without a column name a range and a tolerance go to the main column; a bare number is
//! found in the text or in the main column. A single number stands for all that rounds to it (`305.12` = 305.115 to 305.125).
//! A missing value never meets a condition. A condition that is not finished (`mz >`) is left out and named in `error`: the other terms still count.

use super::numeric::Cur;
use super::Fail;
use crate::error::{Error, Result};
use crate::json::{round, Value};
use crate::jsonb::{int, text, write, Obj};

/// An interval of a numeric column; an open end is not part of it.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Span {
    lo: f64,
    hi: f64,
    lo_open: bool,
    hi_open: bool,
}

impl Span {
    fn closed(a: f64, b: f64) -> Span {
        Span {
            lo: a.min(b),
            hi: a.max(b),
            lo_open: false,
            hi_open: false,
        }
    }
    /// The slack covers the last bits of a decimal end (305.115 is not a binary number).
    fn holds(&self, v: f64) -> bool {
        let e = 1e-12 * v.abs().max(1.0);
        let above = if self.lo_open {
            v > self.lo
        } else {
            v >= self.lo - e
        };
        let below = if self.hi_open {
            v < self.hi
        } else {
            v <= self.hi + e
        };
        above && below
    }
}

#[derive(Clone, Debug, PartialEq)]
enum Term {
    Word(String),
    /// Column index and interval.
    Range(usize, Span),
    /// A bare number: in the text, or in the main column.
    Number(String, Span),
}

/// Lower case without accents: the Latin letters with a mark become the plain letter, combining marks are dropped.
#[inline(never)]
fn fold(s: &str) -> String {
    const PLAIN: [(&str, &str); 24] = [
        ("àáâãäåāăą", "a"),
        ("æ", "ae"),
        ("çćĉċč", "c"),
        ("ďđð", "d"),
        ("èéêëēĕėęě", "e"),
        ("ĝğġģ", "g"),
        ("ĥħ", "h"),
        ("ìíîïĩīĭįı", "i"),
        ("ĵ", "j"),
        ("ķ", "k"),
        ("ĺļľŀł", "l"),
        ("ñńņňŉ", "n"),
        ("òóôõöøōŏő", "o"),
        ("œ", "oe"),
        ("ŕŗř", "r"),
        ("śŝşšș", "s"),
        ("ß", "ss"),
        ("ţťŧț", "t"),
        ("ùúûüũūŭůűų", "u"),
        ("ŵ", "w"),
        ("ýÿŷ", "y"),
        ("źżž", "z"),
        ("−–—‐‑", "-"),
        ("\u{a0}\u{202f}\u{2009}", " "),
    ];
    let mut out = String::with_capacity(s.len());
    for c in s.chars().flat_map(char::to_lowercase) {
        if c.is_ascii() {
            out.push(c);
        } else if !('\u{300}'..='\u{36f}').contains(&c) {
            match PLAIN.iter().find(|(from, _)| from.contains(c)) {
                Some((_, to)) => out.push_str(to),
                None => out.push(c),
            }
        }
    }
    out
}

/// A signed number and half a unit of its last typed digit.
#[inline(never)]
fn number(c: &mut Cur) -> Option<(f64, f64)> {
    let start = c.i;
    let neg = c.eat("-");
    let a = c.i;
    let Some(v) = c.number() else {
        c.i = start;
        return None;
    };
    let decimals = c.c[a..c.i]
        .iter()
        .position(|d| matches!(d, '.' | ','))
        .map_or(0, |p| c.i - a - p - 1);
    let half = 0.5 / 10f64.powi(decimals.min(15) as i32);
    Some((if neg { -v } else { v }, half))
}

/// The term ends here: a space or the end of the text.
#[inline(never)]
fn at_edge(c: &Cur) -> bool {
    c.c.get(c.i).is_none_or(|x| x.is_whitespace())
}

/// Eats the unit `min` when it is a word of its own.
#[inline(never)]
fn minutes(c: &mut Cur) {
    let i = c.i;
    c.ws();
    if !(c.eat("min") && at_edge(c)) {
        c.i = i;
    }
}

/// The column named at the cursor, or `None` (cursor unmoved): a name is followed by a digit, a sign of comparison, a space or the end.
#[inline(never)]
fn column(c: &mut Cur, cols: &[String]) -> Option<usize> {
    let i = c.i;
    let named = |c: &mut Cur, w: &str| {
        c.i = i;
        c.eat(w) && c.c.get(c.i).is_none_or(|x| !x.is_alphabetic())
    };
    let hit = (0..cols.len())
        .find(|&k| named(c, &cols[k]) || (cols[k].eq_ignore_ascii_case("mz") && named(c, "m/z")));
    if hit.is_none() {
        c.i = i;
    }
    hit
}

/// The comparison at the cursor: (keeps larger values, the end itself is left out).
#[inline(never)]
fn comparison(c: &mut Cur) -> Option<(bool, bool)> {
    for (w, larger, open) in [
        (">=", true, false),
        ("≥", true, false),
        ("<=", false, false),
        ("≤", false, false),
        (">", true, true),
        ("<", false, true),
    ] {
        if c.eat(w) {
            return Some((larger, open));
        }
    }
    None
}

/// After a first number: the second end of a range, or a tolerance. `None` leaves the cursor after the first number.
#[inline(never)]
fn second(c: &mut Cur, v: f64) -> Option<Span> {
    let i = c.i;
    c.ws();
    let sign = c.eat("±") || c.eat("+/-") || c.eat("+-");
    c.ws();
    if !sign && c.eat("-") {
        c.ws();
        if let Some((b, _)) = number(c) {
            minutes(c);
            if at_edge(c) {
                return Some(Span::closed(v, b));
            }
        }
        c.i = i;
        return None;
    }
    if let Some(t) = c.number() {
        let unit = c.unit();
        if (sign || unit.is_some()) && at_edge(c) {
            let d = match unit {
                Some("ppm") => v.abs() * t * 1e-6,
                Some("mda") => t * 1e-3,
                _ => t,
            };
            return Some(Span::closed(v - d, v + d));
        }
    }
    c.i = i;
    None
}

/// A condition at the cursor. `Ok(None)`: this is a word. `Err`: a condition that is not finished, with the cursor after it.
fn condition(c: &mut Cur, cols: &[String]) -> std::result::Result<Option<Term>, Fail> {
    let start = c.i;
    let col = column(c, cols);
    c.ws();
    let cmp = comparison(c);
    if cmp.is_none() && col.is_some() {
        let _ = c.eat("=") || c.eat(":"); // `mz = 300` and `mz: 300` say no more than `mz 300`
    }
    c.ws();
    let Some((v, half)) = number(c) else {
        if cmp.is_some() || (col.is_some() && c.at_end()) {
            return Err(Fail::span("err.read.quantity", start, c.i)
                .with("text", c.c[start..c.i].iter().collect::<String>().trim()));
        }
        c.i = start;
        return Ok(None);
    };
    let k = col.unwrap_or(0);
    if let Some((larger, open)) = cmp {
        minutes(c);
        if !at_edge(c) {
            c.i = start;
            return Ok(None);
        }
        let (lo, hi) = if larger {
            (v, f64::INFINITY)
        } else {
            (f64::NEG_INFINITY, v)
        };
        return Ok(Some(Term::Range(
            k,
            Span {
                lo,
                hi,
                lo_open: larger && open,
                hi_open: !larger && open,
            },
        )));
    }
    if let Some(s) = second(c, v) {
        return Ok(Some(Term::Range(k, s)));
    }
    let end = c.i;
    minutes(c);
    let near = Span::closed(v - half, v + half);
    if at_edge(c) && (col.is_some() || c.i > end) {
        return Ok(Some(Term::Range(k, near)));
    }
    c.i = end;
    if at_edge(c) {
        let typed: String = c.c[start..end].iter().collect();
        return Ok(Some(Term::Number(fold(&typed), near)));
    }
    c.i = start;
    Ok(None)
}

/// The terms of a filter text, and the first condition that is not finished.
fn terms(typed: &str, cols: &[String]) -> (Vec<Term>, Option<Fail>) {
    let norm: Vec<char> = typed
        .chars()
        .map(|c| match c {
            '−' | '–' | '—' => '-',
            c => c,
        })
        .collect();
    let mut c = Cur { c: &norm, i: 0 };
    let (mut out, mut fail) = (Vec::new(), None);
    loop {
        c.ws();
        if c.at_end() {
            return (out, fail);
        }
        if !cols.is_empty() {
            match condition(&mut c, cols) {
                Ok(Some(t)) => {
                    out.push(t);
                    continue;
                }
                Err(f) => {
                    fail = fail.or(Some(f));
                    continue;
                }
                Ok(None) => {}
            }
        }
        let a = c.i;
        while !at_edge(&c) {
            c.i += 1;
        }
        let w = fold(&norm[a..c.i].iter().collect::<String>());
        if !w.is_empty() {
            out.push(Term::Word(w));
        }
    }
}

#[inline(never)]
fn term_json(t: &Term, cols: &[String]) -> Value {
    let span = |o: Obj, k: usize, s: &Span| {
        let end = |v: f64| match v.is_finite() {
            true => crate::jsonb::num(round(v, 9)),
            false => Value::Null,
        };
        o.put("col", text(&cols[k]))
            .put("lo", end(s.lo))
            .put("hi", end(s.hi))
            .b("lo_open", s.lo_open)
            .b("hi_open", s.hi_open)
            .done()
    };
    let kind = |k: &str| Obj::new().put("kind", text(k));
    match t {
        Term::Word(w) => kind("word").put("word", text(w)).done(),
        Term::Range(k, s) => span(kind("range"), *k, s),
        Term::Number(w, s) => span(kind("number").put("word", text(w)), 0, s),
    }
}

/// The rows of a request: folded texts and numeric columns, all of one length.
struct Table {
    names: Vec<String>,
    texts: Vec<String>,
    cols: Vec<Vec<Option<f64>>>,
    n: usize,
}

#[inline(never)]
fn table(r: &Value) -> Result<Table> {
    let bad = |f: &str| Error::new("err.search.request").with("field", f);
    let Some(Value::Arr(rows)) = r.get("rows") else {
        return Err(bad("rows"));
    };
    let texts = rows
        .iter()
        .map(|v| v.str().map(fold).ok_or_else(|| bad("rows")))
        .collect::<Result<Vec<_>>>()?;
    let (mut names, mut cols) = (Vec::new(), Vec::new());
    match r.get("cols") {
        None | Some(Value::Null) => {}
        Some(Value::Obj(o)) => {
            for (k, v) in o {
                let col: Vec<Option<f64>> = v
                    .arr()
                    .iter()
                    .map(|x| x.f64().filter(|x| x.is_finite()))
                    .collect();
                if k.trim().is_empty() || col.len() != texts.len() {
                    return Err(bad("cols"));
                }
                names.push(k.clone());
                cols.push(col);
            }
        }
        Some(_) => return Err(bad("cols")),
    }
    let n = texts.len();
    Ok(Table {
        names,
        texts,
        cols,
        n,
    })
}

/// `{"text", "rows": [one text per row], "cols"?: {"mz": [number or null per row], ...}}` -> the `rowfilter/1` document and the number of rows kept.
/// `keep` holds the indexes of the rows that meet every term, in the order given (all of them for an empty text).
pub(super) fn filter(typed: &str, r: &Value) -> Result<(String, usize)> {
    let t = table(r)?;
    let (terms, fail) = terms(typed, &t.names);
    let meets = |i: usize, term: &Term| match term {
        Term::Word(w) => t.texts[i].contains(w.as_str()),
        Term::Range(k, s) => t.cols[*k][i].is_some_and(|v| s.holds(v)),
        Term::Number(w, s) => {
            t.texts[i].contains(w.as_str()) || t.cols[0][i].is_some_and(|v| s.holds(v))
        }
    };
    let keep: Vec<Value> = (0..t.n)
        .filter(|&i| terms.iter().all(|x| meets(i, x)))
        .map(|i| int(i as i64))
        .collect();
    let kept = keep.len();
    let mut o = Obj::new()
        .put("schema", text("rowfilter/1"))
        .put("text", text(typed))
        .put(
            "terms",
            Value::Arr(terms.iter().map(|x| term_json(x, &t.names)).collect()),
        )
        .i("rows", t.n as i64)
        .put("keep", Value::Arr(keep));
    if let Some(f) = fail {
        o.set("error", f.value());
    }
    Ok((write(&o.done()), kept))
}

#[cfg(test)]
#[path = "rowfilter_tests.rs"]
mod tests;
