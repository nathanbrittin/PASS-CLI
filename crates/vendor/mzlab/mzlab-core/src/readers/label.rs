//! The label of a sample of a multi-sample file (`features --sample`, the Flow, the site's names of the samples of a `.wiff`): the column of a table. The sample name, never
//! the file name, with the extension of its file kept so that every table cuts that and not a dot of the name; the characters `/ \ : * ? " < > | #` become `_` and the
//! name is cut at 120 characters; members whose names collide take `NAME (FILE #ID)`. ONE pure function for the CLI, the app and the site (`sample_labels` of the engine).

use crate::error::{Error, Result};
use crate::json::{Out, Value};

/// One member of a series taken from a multi-sample file: its file name, sample id and sample name.
pub struct Member<'a> {
    pub file: &'a str,
    pub id: u32,
    pub sample: &'a str,
}

fn extension(file: &str) -> &str {
    file.rsplit_once('.')
        .filter(|(head, _)| !head.is_empty())
        .map_or("", |(_, e)| e)
}

fn base(file: &str) -> &str {
    file.rsplit_once('.')
        .filter(|(head, _)| !head.is_empty())
        .map_or(file, |(h, _)| h)
}

fn with_extension(name: &str, file: &str) -> String {
    match extension(file) {
        "" => name.to_string(),
        e => format!("{name}.{e}"),
    }
}

/// A sample name as a label: trimmed, the characters a file name cannot hold (and a path separator, which every reader of a table takes for a folder) become `_`, at
/// most 120 characters: the rule of the site for the mzML of a sample (`wiffName` of `conversione.js`; `tests/test_label_parity.py` runs both on the same names).
pub fn clean(name: &str) -> String {
    name.trim()
        .chars()
        .map(|c| if "/\\:*?\"<>|#".contains(c) { '_' } else { c })
        .take(120)
        .collect()
}

/// The number of digits `b` starts with.
fn digits(b: &[u8]) -> usize {
    b.iter().take_while(|c| c.is_ascii_digit()).count()
}

/// Where the tie of `b` starts (its space) and where what follows it does; the brackets inside it are paired, since a file name can have its own
/// (`Run (2)`), and one with a lone bracket starts at the last ` (`.
fn tie_of(b: &[u8]) -> Option<(usize, usize)> {
    let close = b.iter().rposition(|&c| c == b')')?;
    let (mut depth, mut open, mut last) = (0, 0, 0);
    for i in (1..=close).rev() {
        match b[i] {
            b')' => depth += 1,
            b'(' => {
                depth -= 1;
                if last == 0 && b[i - 1] == b' ' {
                    last = i;
                }
                if depth == 0 {
                    open = i;
                    break;
                }
            }
            _ => {}
        }
    }
    let open = if open > 0 { open } else { last };
    // the space of the tie, after a name of at least one character
    if open < 2 || b[open - 1] != b' ' {
        return None;
    }
    let id = open + b[open..close].iter().rposition(|&c| c == b' ')? + 1;
    let n = close.checked_sub(id + 1)?;
    if !matches!(b[id], b'#' | b'_') || n == 0 || digits(&b[id + 1..close]) != n {
        return None;
    }
    let mut end = close + 1;
    if b[end..].starts_with(b" [") {
        let k = digits(&b[end + 2..]);
        if k > 0 && b.get(end + 2 + k) == Some(&b']') {
            end += k + 3;
        }
    }
    (end == b.len() || b[end] == b'.').then_some((open - 1, end))
}

/// `name` without the ` (FILE #ID)` that `labels` adds to samples of one name (` (FILE _ID)` in the mzML the site makes) and the ` [N]` of a file given
/// twice, its extension kept: the words and numbers of the container's name say nothing about the sample.
pub fn without_tie(name: &str) -> String {
    let mut out = String::from(name);
    if let Some((a, b)) = tie_of(name.as_bytes()) {
        out.truncate(a);
        out.push_str(&name[b..]);
    }
    out
}

/// How a label came about: the sample name as it is, the tie-break `NAME (FILE #ID)` (two samples have the name), or a ` [N]` number (the same file name twice).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Kind {
    Own,
    Tie,
    Numbered,
}

/// The labels of `members` (one per member, in order) and how each came about. An empty sample name is `FILE #ID`.
pub fn labels(members: &[Member]) -> Vec<(String, Kind)> {
    let plain: Vec<String> = members
        .iter()
        .map(|m| {
            let n = clean(m.sample);
            if n.is_empty() {
                format!("{} #{}", base(m.file), m.id)
            } else {
                n
            }
        })
        .collect();
    let mut out: Vec<(String, Kind)> = members
        .iter()
        .zip(&plain)
        .map(|(m, p)| {
            let clash = plain.iter().filter(|q| q.as_str() == p).count() > 1;
            if clash {
                (
                    with_extension(&format!("{p} ({} #{})", base(m.file), m.id), m.file),
                    Kind::Tie,
                )
            } else {
                (with_extension(p, m.file), Kind::Own)
            }
        })
        .collect();
    // the same file given twice (two folders): the later ones are numbered, so no two columns share a name
    for k in 1..out.len() {
        let seen = out[..k].iter().filter(|(n, _)| *n == out[k].0).count();
        if seen > 0 {
            let n = &out[k].0;
            let name = n
                .rsplit_once('.')
                .map_or(format!("{n} [{}]", seen + 1), |(h, e)| {
                    format!("{h} [{}].{e}", seen + 1)
                });
            out[k] = (name, Kind::Numbered);
        }
    }
    out
}

impl Kind {
    fn word(self) -> &'static str {
        match self {
            Kind::Own => "own",
            Kind::Tie => "tie",
            Kind::Numbered => "numbered",
        }
    }
}

/// The route `sample_labels`: `{"members":[{"file","id","sample"}]}` (in order) → `{"schema":"sample-labels/1","labels":[{"label","kind"}]}`, `kind` is `own`, `tie` or
/// `numbered` (the choice the CLI logs). The bytes the engine .wasm, the app and `mzlab-cli` give for the same members.
pub fn labels_json(input: &str) -> Result<String> {
    let v = crate::json::parse(input.as_bytes())?;
    let Some(Value::Arr(rows)) = v.get("members") else {
        return Err(Error::new("error.badSamples"));
    };
    let members: Vec<Member> = rows
        .iter()
        .map(|r| Member {
            file: r.get("file").and_then(|x| x.str()).unwrap_or(""),
            id: r.get("id").and_then(|x| x.f64()).map_or(0, |x| x as u32),
            sample: r.get("sample").and_then(|x| x.str()).unwrap_or(""),
        })
        .collect();
    let mut o = Out::default();
    o.raw("{\"schema\":\"sample-labels/1\",\"labels\":[");
    for (k, (label, kind)) in labels(&members).iter().enumerate() {
        o.raw(if k > 0 { ",{\"label\":" } else { "{\"label\":" })
            .str(label)
            .raw(",\"kind\":")
            .str(kind.word())
            .raw("}");
    }
    o.raw("]}");
    Ok(o.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_tie_is_cut_and_nothing_else() {
        for (name, want) in [
            ("MQ (Run 5ppm #7).wiff", "MQ.wiff"),
            ("MQ (Run 5ppm _7).mzML", "MQ.mzML"),
            ("T30 (a _2)", "T30"),
            ("MQ (2).mzML", "MQ (2).mzML"),
            ("MQ (day 2).mzML", "MQ (day 2).mzML"),
            ("MQ (a _7) b.mzML", "MQ (a _7) b.mzML"),
            ("(a _7).mzML", "(a _7).mzML"),
            ("é (à _7).mzML", "é.mzML"),
            ("MQ (Run (5ppm) #7).wiff", "MQ.wiff"),
            ("MQ (Run ((a) b) (2) _7).mzML", "MQ.mzML"),
            ("MQ (day 2) (Run (5ppm) #7).wiff", "MQ (day 2).wiff"),
            ("MQ (Run a) #7).wiff", "MQ.wiff"),
            ("MQ (Run #7) [2].wiff", "MQ.wiff"),
            ("MQ (Run #7) [b].wiff", "MQ (Run #7) [b].wiff"),
        ] {
            assert_eq!(without_tie(name), want);
        }
    }

    #[test]
    fn the_tie_that_labels_adds_is_the_one_cut() {
        for file in [
            "Run.wiff",
            "Run (5ppm).wiff",
            "a.b (1) (2).wiff",
            "(x).wiff",
        ] {
            for sample in ["MQ", "MQ (day 2)", "S (a) (b)"] {
                let m = |id| Member { file, id, sample };
                for (l, _) in labels(&[m(1), m(7), m(7)]) {
                    assert_eq!(without_tie(&l), format!("{sample}.wiff"), "{l}");
                }
            }
        }
    }

    #[test]
    fn the_route_gives_the_labels_and_how_they_came_about() {
        let got = labels_json(
            r#"{"members":[{"file":"a.wiff","id":1,"sample":"S"},{"file":"b.wiff","id":2,"sample":"S"},{"file":"a.wiff","id":3,"sample":"A/B"},{"file":"a.wiff","id":4,"sample":" "}]}"#,
        )
        .unwrap();
        assert_eq!(
            got,
            r#"{"schema":"sample-labels/1","labels":[{"label":"S (a #1).wiff","kind":"tie"},{"label":"S (b #2).wiff","kind":"tie"},{"label":"A_B.wiff","kind":"own"},{"label":"a #4.wiff","kind":"own"}]}"#
        );
        assert!(labels_json("{}").is_err());
    }
}
