//! Short ambiguous marks in file names (`dk`, `dc`, a lone `d`, `bk`): a whole token that could be a role but is too short to propose one (a day,
//! a replicate letter, a dark control). They are listed with the file and the span as evidence; no proposed value changes, the user picks the role.

use super::positions::Proposal;
use crate::json::Out;

/// The short tokens (lower case) and the role each could mean. A token read as a role word, a time or the lone `d` of a dark mark is not listed.
const SHORT: [(&str, &str); 6] = [
    ("d", "dark"),
    ("dk", "dark"),
    ("dc", "dark"),
    ("drk", "dark"),
    ("bk", "blank"),
    ("bl", "blank"),
];

/// One short token of a name: the file, the token as written, its span in characters of the whole name (end excluded), the role it could mean
/// and the role the name was given.
#[derive(Debug, Clone, PartialEq)]
pub struct ShortToken {
    pub file: String,
    pub token: String,
    pub start: usize,
    pub end: usize,
    pub could_be: &'static str,
    pub role: String,
}

/// The short tokens of the files of `proposals`, in file order then position. Only the file stem is read (no folders, no extension); a token
/// inside the span that decided the role or the time, or one whose role the file already has, is not listed.
pub fn short_tokens_of(proposals: &[Proposal]) -> Vec<ShortToken> {
    let mut out = Vec::new();
    for p in proposals {
        let name = &p.sample.file;
        let chars: Vec<char> = name.chars().collect();
        let off = chars
            .iter()
            .rposition(|c| *c == '/' || *c == '\\')
            .map_or(0, |i| i + 1);
        let end = chars[off..]
            .iter()
            .rposition(|c| *c == '.')
            .map_or(chars.len(), |i| off + i);
        let role = p.sample.role();
        let decided = |s: usize, e: usize| {
            p.positions.iter().any(|q| {
                matches!(q.field, "kind" | "blank_kind" | "time") && s < q.end && q.start < e
            })
        };
        let mut i = off;
        while i < end {
            if !chars[i].is_ascii_alphanumeric() {
                i += 1;
                continue;
            }
            let e = i + chars[i..end]
                .iter()
                .take_while(|c| c.is_ascii_alphanumeric())
                .count();
            let tok: String = chars[i..e].iter().collect();
            let low = tok.to_ascii_lowercase();
            if let Some((_, could)) = SHORT.iter().find(|(t, _)| *t == low)
                && *could != role
                && !decided(i, e)
            {
                out.push(ShortToken {
                    file: name.clone(),
                    token: tok,
                    start: i,
                    end: e,
                    could_be: could,
                    role: role.to_string(),
                });
            }
            i = e;
        }
    }
    out
}

/// `short_tokens_of` the names alone, with the built-in rules.
pub fn short_tokens(names: &[String]) -> Vec<ShortToken> {
    let files: Vec<_> = names
        .iter()
        .map(|n| (n.clone(), String::new(), String::new()))
        .collect();
    short_tokens_of(&super::propose_explained(&files))
}

/// `[{"file","token","start","end","could_be","role"}]`, `[]` when there is none.
pub fn short_tokens_json(tokens: &[ShortToken]) -> String {
    let mut o = Out::default();
    o.raw("[");
    for (i, t) in tokens.iter().enumerate() {
        o.raw(if i > 0 { ",{\"file\":" } else { "{\"file\":" })
            .str(&t.file)
            .raw(",\"token\":")
            .str(&t.token)
            .raw(",\"start\":")
            .int(t.start as i64)
            .raw(",\"end\":")
            .int(t.end as i64)
            .raw(",\"could_be\":")
            .str(t.could_be)
            .raw(",\"role\":")
            .str(&t.role)
            .raw("}");
    }
    o.raw("]");
    o.0
}

/// One stderr line per token: `short: FILE "dk" at 4-6 could be dark (role kept: sample)`.
pub fn short_tokens_lines(tokens: &[ShortToken]) -> String {
    tokens
        .iter()
        .map(|t| {
            format!(
                "short: {} \"{}\" at {}-{} could be {} (role kept: {})\n",
                t.file, t.token, t.start, t.end, t.could_be, t.role
            )
        })
        .collect()
}
