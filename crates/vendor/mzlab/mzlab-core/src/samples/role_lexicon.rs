//! Multilingual blank, QC and wash words (`data/role-lexicon.json`): a SUGGESTION for a file name with the matched phrase and its span, never a role
//! written into the table. Whole tokens and phrases only (no `Blanket`, `QCloud`, `H2O2`), case and accents folded, full-width letters read as ASCII,
//! scripts without spaces (Han, kana, Hangul) matched as a whole run. An ambiguous word (`BL`, `blanco`, `blanc`) is only a note unless the name
//! corroborates it; unvalidated phrases (`candidate`) answer only on request; a name with two roles is left for review. Same bytes in the app, CLI and site.

use super::names::role_and_minutes;
use crate::error::{Error, Result};
use crate::json::{parse, Out, Value};
use std::sync::OnceLock;

#[derive(Clone, Copy, PartialEq, Debug)]
enum Class {
    Latin,
    Digit,
    Cyrillic,
    Han,
    Kana,
    Hangul,
}

struct Tok {
    text: String,
    class: Class,
    start: usize,
    end: usize,
}

struct Entry {
    lang: String,
    role: String,
    subtype: Option<String>,
    level: Option<String>,
    phrase: Vec<String>,
    candidate: bool,
    ambiguous: bool,
}

struct Lexicon {
    entries: Vec<Entry>,
    corroborate: Vec<String>,
    pooled: Vec<String>,
}

/// One answer per name; `decision` is `suggest`, `ambiguous` (a note, abstains), `review` (two roles or two kinds) or `none`.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct RoleSuggestion {
    pub file: String,
    pub decision: &'static str,
    pub reason: Option<&'static str>,
    pub role: Option<String>,
    pub subtype: Option<String>,
    pub level: Option<String>,
    pub pooled: bool,
    pub lang: Option<String>,
    pub candidate: bool,
    pub phrase: Option<String>,
    pub start: usize,
    pub end: usize,
}

/// The class and the folded text of one character: accents off, full-width to ASCII, `None` for a separator. A combining mark has no class (it
/// stays in the token before it).
fn fold(c: char) -> Option<(Class, String)> {
    let c = if ('\u{FF01}'..='\u{FF5E}').contains(&c) {
        char::from_u32(c as u32 - 0xFEE0).unwrap_or(c)
    } else {
        c
    };
    let low = c.to_lowercase().next().unwrap_or(c);
    let latin = |s: &str| Some((Class::Latin, s.to_string()));
    match low {
        'a'..='z' => latin(&low.to_string()),
        '0'..='9' => Some((Class::Digit, low.to_string())),
        'à'..='å' | 'ą' | 'ā' => latin("a"),
        'ç' | 'ć' | 'č' => latin("c"),
        'è'..='ë' | 'ę' | 'ě' | 'ē' => latin("e"),
        'ì'..='ï' | 'ī' => latin("i"),
        'ł' => latin("l"),
        'ñ' | 'ń' | 'ň' => latin("n"),
        'ò'..='ö' | 'ø' | 'ō' => latin("o"),
        'ř' => latin("r"),
        'ś' | 'š' => latin("s"),
        'ß' => latin("ss"),
        'ù'..='ü' | 'ū' | 'ů' => latin("u"),
        'ý' | 'ÿ' => latin("y"),
        'ź' | 'ż' | 'ž' => latin("z"),
        // any other Latin letter stays a letter of its word (`ă` must not cut `QCă` into `QC`)
        '\u{00C0}'..='\u{024F}' | '\u{1E00}'..='\u{1EFF}' if low.is_alphabetic() => {
            latin(&low.to_string())
        }
        'ё' => Some((Class::Cyrillic, "е".to_string())),
        '\u{0400}'..='\u{04FF}' => Some((Class::Cyrillic, low.to_string())),
        '\u{4E00}'..='\u{9FFF}' | '\u{3400}'..='\u{4DBF}' => Some((Class::Han, low.to_string())),
        '\u{3040}'..='\u{30FA}' | '\u{30FC}'..='\u{30FF}' => Some((Class::Kana, low.to_string())),
        '\u{1100}'..='\u{11FF}' | '\u{3130}'..='\u{318F}' | '\u{AC00}'..='\u{D7AF}' => {
            Some((Class::Hangul, low.to_string()))
        }
        _ => None,
    }
}

/// The tokens of `chars` (runs of one class, spans in characters from `offset`).
fn tokens(chars: &[char], offset: usize) -> Vec<Tok> {
    let mut out: Vec<Tok> = Vec::new();
    let mut open = false;
    for (i, &c) in chars.iter().enumerate() {
        let at = offset + i;
        if ('\u{0300}'..='\u{036F}').contains(&c) {
            if let (true, Some(t)) = (open, out.last_mut()) {
                t.end = at + 1;
            }
            continue;
        }
        match fold(c) {
            Some((class, s)) => match out.last_mut() {
                Some(t) if open && t.class == class => {
                    t.text.push_str(&s);
                    t.end = at + 1;
                }
                _ => {
                    out.push(Tok {
                        text: s,
                        class,
                        start: at,
                        end: at + 1,
                    });
                    open = true;
                }
            },
            None => open = false,
        }
    }
    out
}

/// The part of `name` after its last folder mark and before a plain extension (`.mzML`): the span is kept in characters of the whole name.
fn stem_span(chars: &[char]) -> (usize, usize) {
    let start = chars
        .iter()
        .rposition(|&c| c == '/' || c == '\\')
        .map_or(0, |p| p + 1);
    let end = match chars[start..].iter().rposition(|&c| c == '.') {
        Some(p) if p > 0 && chars.len() - (start + p) <= 7 => {
            let tail = &chars[start + p + 1..];
            if !tail.is_empty() && tail.iter().all(|c| c.is_ascii_alphanumeric()) {
                start + p
            } else {
                chars.len()
            }
        }
        _ => chars.len(),
    };
    (start, end)
}

fn lexicon() -> &'static Lexicon {
    static L: OnceLock<Lexicon> = OnceLock::new();
    L.get_or_init(|| {
        let v = parse(include_bytes!("../../data/role-lexicon.json"))
            .expect("role-lexicon.json is valid");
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
        let opt = |e: &Value, k: &str| e.get(k).and_then(Value::str).map(String::from);
        let mut entries: Vec<Entry> = v
            .get("entries")
            .map(|a| a.arr())
            .unwrap_or_default()
            .iter()
            .map(|e| {
                let p: Vec<char> = opt(e, "phrase").unwrap_or_default().chars().collect();
                Entry {
                    lang: opt(e, "lang").unwrap_or_default(),
                    role: opt(e, "role").unwrap_or_default(),
                    subtype: opt(e, "subtype"),
                    level: opt(e, "level"),
                    phrase: tokens(&p, 0).into_iter().map(|t| t.text).collect(),
                    candidate: opt(e, "status").as_deref() == Some("candidate"),
                    ambiguous: e.get("ambiguous").and_then(Value::bool) == Some(true),
                }
            })
            .collect();
        // the longest phrase first, so that `solvent blank` is read before `blank`
        crate::sortc::any_by_key(&mut entries, |e| std::cmp::Reverse(e.phrase.len()));
        Lexicon {
            entries,
            corroborate: list("corroborate"),
            pooled: list("pooled"),
        }
    })
}

/// A match of one entry: the entry, the tokens it took (first, one past the last).
struct Hit {
    entry: &'static Entry,
    first: usize,
    last: usize,
}

/// Matches that do not overlap, taken in the order of the entries (longest phrase first); a bounded numeric suffix is allowed, a long number glued to
/// the word (`blank2024`) is not.
fn find_hits(toks: &[Tok], with_candidates: bool) -> Vec<Hit> {
    let lex = lexicon();
    let mut taken = vec![false; toks.len()];
    let mut hits: Vec<Hit> = Vec::new();
    for e in &lex.entries {
        if (e.candidate && !with_candidates) || e.phrase.is_empty() {
            continue;
        }
        let n = e.phrase.len();
        for i in 0..toks.len().saturating_sub(n - 1) {
            let fit = (0..n).all(|k| !taken[i + k] && toks[i + k].text == e.phrase[k]);
            if !fit {
                continue;
            }
            let after = toks.get(i + n);
            let glued_long = after.is_some_and(|t| {
                t.class == Class::Digit && t.text.len() > 3 && t.start == toks[i + n - 1].end
            });
            if glued_long {
                continue;
            }
            (0..n).for_each(|k| taken[i + k] = true);
            hits.push(Hit {
                entry: e,
                first: i,
                last: i + n,
            });
        }
    }
    crate::sortc::any_by_key(&mut hits, |h| h.first);
    hits
}

/// An ambiguous word (`BL`, `blanco`) alone is a note; with a corroborating token (`pos`, `campione`) it is a suggestion; among other words
/// of the name it is nothing (`Blanco_sample` may be a surname). A single letter is never corroborated: it is a replicate mark as often as a blank.
fn settle_ambiguous(out: &mut RoleSuggestion, toks: &[Tok], h: &Hit) {
    if corroborated(toks, h) {
        return;
    }
    if others_of(toks, h).is_empty() {
        out.decision = "ambiguous";
        out.reason = Some("needs-corroboration");
    } else {
        *out = RoleSuggestion {
            file: std::mem::take(&mut out.file),
            decision: "none",
            ..Default::default()
        };
    }
}

/// The tokens of the name outside the hit, digits left out.
fn others_of<'a>(toks: &'a [Tok], h: &Hit) -> Vec<&'a Tok> {
    toks.iter()
        .enumerate()
        .filter(|(i, t)| (*i < h.first || *i >= h.last) && t.class != Class::Digit)
        .map(|(_, t)| t)
        .collect()
}

/// Whether a token beside the hit corroborates it; a single letter is never corroborated.
fn corroborated(toks: &[Tok], h: &Hit) -> bool {
    toks[h.first].text.chars().count() > 1
        && others_of(toks, h)
            .iter()
            .any(|t| lexicon().corroborate.contains(&t.text))
}

/// The suggestion for one name; `with_candidates` adds the phrases not validated yet.
pub fn suggest(name: &str, with_candidates: bool) -> RoleSuggestion {
    let chars: Vec<char> = name.chars().collect();
    let (a, b) = stem_span(&chars);
    let toks = tokens(&chars[a..b], a);
    let mut out = RoleSuggestion {
        file: name.to_string(),
        decision: "none",
        ..Default::default()
    };
    let mut hits = find_hits(&toks, with_candidates);
    // a definitive word decides: an ambiguous one beside it (`B_blank`) is only a mark
    if hits.iter().any(|h| !h.entry.ambiguous) {
        let keep: Vec<bool> = hits
            .iter()
            .map(|h| !h.entry.ambiguous || corroborated(&toks, h))
            .collect();
        let mut it = keep.into_iter();
        hits.retain(|_| it.next().unwrap_or(true));
    }
    let Some(first) = hits.first() else {
        return out;
    };
    // of hits with one role the one that names a subtype or level is the one shown (`blanco_pos_solvent_blank`)
    let h = hits
        .iter()
        .find(|x| {
            x.entry.role == first.entry.role
                && (x.entry.subtype.is_some() || x.entry.level.is_some())
        })
        .unwrap_or(first);
    let lex = lexicon();
    let roles: Vec<&str> = hits.iter().map(|h| h.entry.role.as_str()).collect();
    let (start, end) = (toks[h.first].start, toks[h.last - 1].end);
    out.role = Some(h.entry.role.clone());
    out.subtype = h.entry.subtype.clone();
    out.level = h.entry.level.clone();
    out.lang = Some(h.entry.lang.clone());
    out.candidate = h.entry.candidate;
    out.phrase = Some(chars[start..end].iter().collect());
    (out.start, out.end) = (start, end);
    if roles.iter().any(|r| *r != roles[0]) {
        out.decision = "review";
        out.reason = Some("mixed-roles");
        out.role = None;
        out.subtype = None;
        out.level = None;
        return out;
    }
    let kinds = |f: fn(&Entry) -> &Option<String>| {
        // only explicit values conflict: a hit with no subtype adds none
        let v: Vec<&String> = hits.iter().filter_map(|h| f(h.entry).as_ref()).collect();
        v.iter().any(|x| *x != v[0])
    };
    if hits.len() > 1 && (kinds(|e| &e.subtype) || kinds(|e| &e.level)) {
        out.decision = "review";
        out.reason = Some("conflicting-kinds");
        return out;
    }
    // pooled evidence from any QC hit (`QC_pool_QC`), with the span of that phrase
    let pooled = hits.iter().find(|x| {
        x.entry.role == "qc" && x.first > 0 && lex.pooled.contains(&toks[x.first - 1].text)
    });
    if let Some(x) = pooled {
        out.pooled = true;
        (out.start, out.end) = (toks[x.first - 1].start, toks[x.last - 1].end);
        out.lang = Some(x.entry.lang.clone());
        out.candidate = x.entry.candidate;
        out.phrase = Some(chars[out.start..out.end].iter().collect());
    }
    out.decision = "suggest";
    if h.entry.ambiguous {
        settle_ambiguous(&mut out, &toks, h);
    }
    out
}

/// `{"names":[...], "candidates"?:bool}` → `{"suggestions":[{decision,end,file,lang,level,phrase,pooled,reason,role,start,status,subtype}]}` (keys in
/// alphabetical order). A name that the table already gives a role through `role_and_minutes` is not touched: this is a note beside it.
pub fn route(input: &str) -> Result<String> {
    let v = parse(input.as_bytes())?;
    let names: Vec<&str> = v
        .get("names")
        .ok_or_else(|| Error::new("error.badSamples"))?
        .arr()
        .iter()
        .filter_map(Value::str)
        .collect();
    let cand = v.get("candidates").and_then(Value::bool) == Some(true);
    let mut o = Out::default();
    o.raw("{\"suggestions\":[");
    for (i, n) in names.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" });
        let s = suggest(n, cand);
        write_one(&mut o, &s, role_and_minutes(n).0);
    }
    o.raw("]}");
    Ok(o.0)
}

fn write_one(o: &mut Out, s: &RoleSuggestion, current: &str) {
    let text = |o: &mut Out, k: &str, v: Option<&str>| {
        o.raw(",\"").raw(k).raw("\":");
        match v {
            Some(x) => o.str(x),
            None => o.raw("null"),
        };
    };
    o.raw("{\"current\":").str(current);
    o.raw(",\"decision\":").str(s.decision);
    o.raw(",\"end\":").int(s.end as i64);
    o.raw(",\"file\":").str(&s.file);
    text(o, "lang", s.lang.as_deref());
    text(o, "level", s.level.as_deref());
    text(o, "phrase", s.phrase.as_deref());
    o.raw(",\"pooled\":")
        .raw(if s.pooled { "true" } else { "false" });
    text(o, "reason", s.reason);
    text(o, "role", s.role.as_deref());
    o.raw(",\"start\":").int(s.start as i64);
    o.raw(",\"status\":").str(if s.candidate {
        "candidate"
    } else {
        "validated"
    });
    text(o, "subtype", s.subtype.as_deref());
    o.raw("}");
}
