//! The user's correction of how a Waters function was read: `lock` (a lock mass, kept out of the spectra of the sample), or `ms1` or `ms2` (scans of the sample).
//! A correction changes the type column of the rows of that function and is noted in `run.functions` of the meta beside the automatic reading, so every reader
//! of the index sees it and it can be taken back. The peaks are not touched: only the tail of the `.mzidx` (rows, meta, header) is written again.

use crate::error::{Error, Result};
use crate::idxread::{Head, ReadAt, Scan, HEADER, LOCK};
use crate::json::{self, Value};
use crate::mzidx::Output;

/// What the scans of a function are.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Reading {
    Lock,
    Ms1,
    Ms2,
}

impl Reading {
    const ALL: [(Reading, &'static str); 3] = [
        (Reading::Lock, "lock"),
        (Reading::Ms1, "ms1"),
        (Reading::Ms2, "ms2"),
    ];

    fn word(self) -> &'static str {
        Self::ALL.iter().find(|r| r.0 == self).map_or("", |r| r.1)
    }

    fn of(word: &str) -> Option<Reading> {
        Self::ALL.iter().find(|r| r.1 == word).map(|r| r.0)
    }
}

/// The reading of one function of a file.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Correction {
    /// The file it is for; `None` for every file.
    pub file: Option<String>,
    pub function: String,
    pub read: Reading,
}

/// A function of a file that a correction can change: all its scans are of one level and plain, or a lock mass.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Function {
    pub id: String,
    pub scans: usize,
    /// What its scans are when they are of the sample: `Ms1` or `Ms2`.
    pub plain: Reading,
    /// The automatic reading and the one in use.
    pub auto: Reading,
    pub read: Reading,
}

/// The Waters function of a native id (`function=2 process=0 scan=1`), without leading zeros, as `parse` keeps it.
pub(crate) fn of_native(native: &str) -> Option<&str> {
    let f = native.strip_prefix("function=")?.split(' ').next()?;
    let n = f.trim_start_matches('0');
    (!n.is_empty() && n.bytes().all(|b| b.is_ascii_digit())).then_some(n)
}

/// Reads `[FILE:]N=lock|ms1|ms2`, several separated by commas (a comma inside a file name stays in the name).
pub fn parse(text: &str) -> Result<Vec<Correction>> {
    let bad = |t: &str| Error::new("err.function.form").with("text", t.trim());
    let mut out: Vec<Correction> = Vec::new();
    let mut held = String::new();
    for piece in text.split(',') {
        if !held.is_empty() {
            held.push(',');
        }
        held.push_str(piece);
        let Some((left, reading)) = held.rsplit_once('=') else {
            continue;
        };
        let Some(read) = Reading::of(reading.trim()) else {
            continue;
        };
        let (file, n) = left
            .rsplit_once(':')
            .map_or((None, left), |(f, n)| (Some(f), n));
        let n = n.trim().trim_start_matches('0');
        if n.is_empty()
            || !n.bytes().all(|b| b.is_ascii_digit())
            || file.is_some_and(|f| f.trim().is_empty())
        {
            return Err(bad(&held));
        }
        let c = Correction {
            file: file.map(|f| f.trim().to_string()),
            function: n.to_string(),
            read,
        };
        // two readings of one function: neither is guessed
        if out
            .iter()
            .any(|o| o.file == c.file && o.function == c.function && o.read != c.read)
        {
            return Err(bad(text));
        }
        if !out.contains(&c) {
            out.push(c);
        }
        held.clear();
    }
    if held.trim().is_empty() {
        Ok(out)
    } else {
        Err(bad(&held))
    }
}

/// The corrections as `parse` reads them.
pub fn text(list: &[Correction]) -> String {
    let one = |c: &Correction| {
        let file = c.file.as_ref().map_or(String::new(), |f| format!("{f}:"));
        format!("{file}{}={}", c.function, c.read.word())
    };
    list.iter().map(one).collect::<Vec<_>>().join(",")
}

/// The corrections of the file `name`: one that names the file wins over one for every file.
pub fn for_file(list: &[Correction], name: &str) -> Vec<Correction> {
    let mut out: Vec<Correction> = Vec::new();
    for c in list
        .iter()
        .filter(|c| c.file.as_deref() == Some(name))
        .chain(list.iter().filter(|c| c.file.is_none()))
    {
        if !out.iter().any(|o| o.function == c.function) {
            out.push(Correction {
                file: None,
                ..c.clone()
            });
        }
    }
    out
}

/// The automatic reading and the one of the user for each corrected function (`run.functions` of the meta).
fn noted(run: &Value) -> Vec<(String, Reading, Reading)> {
    let entries = run.get("functions").map_or(&[][..], Value::entries);
    let word = |v: &Value, k: &str| v.get(k).and_then(Value::str).and_then(Reading::of);
    entries
        .iter()
        .filter_map(|(f, v)| Some((f.clone(), word(v, "auto")?, word(v, "set")?)))
        .collect()
}

/// The functions of a file that can be corrected, by number: those of MS2 scans, and those of MS1 scans beside the main survey (the one with the most scans).
pub fn list(scans: &[Scan], run: &Value) -> Vec<Function> {
    let noted = noted(run);
    let mut all: Vec<(Function, bool)> = Vec::new();
    for s in scans {
        let Some(id) = of_native(&s.native) else {
            continue;
        };
        let plain = if s.level == 1 {
            Reading::Ms1
        } else {
            Reading::Ms2
        };
        let read = if s.is_lock() { Reading::Lock } else { plain };
        let fits = matches!(s.level, 1 | 2) && (s.kind == 0 || s.is_lock());
        match all.iter_mut().find(|(f, _)| f.id == id) {
            Some((f, ok)) => {
                f.scans += 1;
                *ok &= fits && f.read == read && f.plain == plain;
            }
            None => {
                let auto = noted.iter().find(|n| n.0 == id).map_or(read, |n| n.1);
                let f = Function {
                    id: id.to_string(),
                    scans: 1,
                    plain,
                    auto,
                    read,
                };
                all.push((f, fits));
            }
        }
    }
    crate::sortc::slice_by_key(&mut all, |f| (f.0.id.len(), f.0.id.clone()));
    let main = all
        .iter()
        .filter(|f| f.0.plain == Reading::Ms1)
        .map(|f| f.0.scans)
        .max()
        .unwrap_or(0);
    // of two with as many scans the first one is the survey
    if let Some(at) = all
        .iter()
        .position(|f| f.0.plain == Reading::Ms1 && f.0.scans == main)
    {
        all.remove(at);
    }
    all.into_iter().filter(|x| x.1).map(|x| x.0).collect()
}

/// The corrections in force of an index, empty for the automatic reading.
pub fn corrections(run: &Value) -> Vec<Correction> {
    noted(run)
        .into_iter()
        .map(|(function, _, read)| Correction {
            file: None,
            function,
            read,
        })
        .collect()
}

/// `functions/1`: what the page and the CLI show, the automatic reading beside the one in use.
pub fn list_json(functions: &[Function]) -> String {
    let one = |f: &Function| {
        let (auto, now) = (f.auto.word(), f.read.word());
        format!(
            "{{\"function\":\"{}\",\"scans\":{},\"level\":{},\"auto\":\"{auto}\",\"read\":\"{now}\",\"by_user\":{}}}",
            f.id,
            f.scans,
            if f.plain == Reading::Ms1 { 1 } else { 2 },
            f.auto != f.read
        )
    };
    let rows: Vec<String> = functions.iter().map(one).collect();
    format!(
        "{{\"schema\":\"functions/1\",\"functions\":[{}]}}",
        rows.join(",")
    )
}

/// The spans of the elements of the JSON list that starts at `at`, and where the list ends (after its bracket).
fn elements(b: &[u8], at: usize) -> Option<(Vec<(usize, usize)>, usize)> {
    let mut out = Vec::new();
    let (mut depth, mut text, mut from, mut i) = (0usize, false, at + 1, at);
    loop {
        match *b.get(i)? {
            b'\\' if text => i += 1,
            b'"' => text = !text,
            _ if text => {}
            b'[' | b'{' => depth += 1,
            b',' if depth == 1 => {
                out.push((from, i));
                from = i + 1;
            }
            b']' | b'}' => {
                depth = depth.checked_sub(1)?;
                if depth == 0 {
                    if i > from {
                        out.push((from, i));
                    }
                    return Some((out, i + 1));
                }
            }
            _ => {}
        }
        i += 1;
    }
}

/// Columns of a row: the native id, and the scan type (absent or `null` for a plain scan).
const NATIVE: usize = 19;
const KIND: usize = 20;

/// The rows with the type of the functions of `want` set, everything else as it was: the bytes a build that read them so would write.
fn rows_with(rows: &[u8], want: &[(String, Reading)]) -> Option<Vec<u8>> {
    let mut out = Vec::with_capacity(rows.len() + 64);
    let mut done = 0;
    for (a, b) in elements(rows, 0)?.0 {
        let (cols, _) = elements(rows, a)?;
        let (na, nb) = *cols.get(NATIVE)?;
        let native = std::str::from_utf8(rows.get(na + 1..nb.checked_sub(1)?)?).ok()?;
        let Some(f) = of_native(native) else { continue };
        let Some((_, read)) = want.iter().find(|w| w.0 == f) else {
            continue;
        };
        out.extend_from_slice(rows.get(done..nb)?);
        // a later column keeps the place of the type; the last one is left out when there is none
        let rest = cols.get(KIND).map_or(b - 1, |c| c.1);
        if *read == Reading::Lock {
            out.extend_from_slice(format!(",\"{LOCK}\"").as_bytes());
        } else if cols.len() > KIND + 1 {
            out.extend_from_slice(b",null");
        }
        done = rest;
    }
    out.extend_from_slice(rows.get(done..)?);
    Some(out)
}

const RUN: &[u8] = b",\"run\":{";
const NOTE: &[u8] = b"\"functions\":{";

/// The meta with `notes` as its `run.functions` (none: the meta of the automatic reading). Every quote inside a text of the meta is escaped, so `RUN` is found only once.
fn meta_with(meta: &[u8], notes: &[(String, Reading, Reading)]) -> Option<Vec<u8>> {
    let at = meta.windows(RUN.len()).position(|w| w == RUN)? + RUN.len();
    let (head, mut tail) = meta.split_at_checked(at)?;
    if tail.starts_with(NOTE) {
        let (_, end) = elements(tail, NOTE.len() - 1)?;
        tail = tail.get(end + 1..)?;
    }
    let mut out = head.to_vec();
    if !notes.is_empty() {
        let one = |(f, auto, set): &(String, Reading, Reading)| {
            let (auto, set) = (auto.word(), set.word());
            format!("\"{f}\":{{\"auto\":\"{auto}\",\"set\":\"{set}\"}}")
        };
        let all: Vec<String> = notes.iter().map(one).collect();
        out.extend_from_slice(NOTE);
        out.extend_from_slice(all.join(",").as_bytes());
        out.extend_from_slice(b"},");
    }
    out.extend_from_slice(tail);
    Some(out)
}

/// Makes `want` the corrections of the index `f` of `size` bytes (empty: back to the automatic reading) and gives its new size: the caller cuts the file there.
/// A correction that says what the automatic reading says is none. A function that is not in
/// `list`, or is asked to be of the other level, is `err.function.unknown`, and nothing is written.
pub fn apply<F: ReadAt + Output>(f: &mut F, size: u64, want: &[Correction]) -> Result<u64> {
    let bad = || Error::new("error.badIndex");
    let head = Head::read(f, size)?;
    let index = crate::idxread::Index::open_head(Vec::<u8>::new(), &head)?;
    let have = list(&index.scans, &index.run);
    if let Some(c) = want.iter().find(|c| {
        !have
            .iter()
            .any(|h| h.id == c.function && [Reading::Lock, h.plain].contains(&c.read))
    }) {
        let ids: Vec<&str> = have.iter().map(|h| h.id.as_str()).collect();
        return Err(Error::new("err.function.unknown")
            .with("function", &c.function)
            .with(
                "have",
                if ids.is_empty() {
                    "-".into()
                } else {
                    ids.join(", ")
                },
            ));
    }
    let reading = |h: &Function| {
        want.iter()
            .find(|c| c.function == h.id)
            .map_or(h.auto, |c| c.read)
    };
    let change: Vec<(String, Reading)> = have
        .iter()
        .filter(|h| reading(h) != h.read)
        .map(|h| (h.id.clone(), reading(h)))
        .collect();
    if change.is_empty() {
        return Ok(size);
    }
    let notes: Vec<(String, Reading, Reading)> = have
        .iter()
        .filter(|h| reading(h) != h.auto)
        .map(|h| (h.id.clone(), h.auto, reading(h)))
        .collect();
    let rows = rows_with(head.rows.as_deref().ok_or_else(bad)?, &change).ok_or_else(bad)?;
    let meta = meta_with(&head.meta, &notes).ok_or_else(bad)?;
    // both are read again before anything is written
    json::parse(&meta)?;
    json::count_elements(&rows)?;
    let at = crate::idxread::u64_at(&head.h, 32);
    let meta_at = at + rows.len() as u64;
    let total = meta_at + meta.len() as u64;
    let mut h = head.h;
    for (k, v) in [meta_at, meta.len() as u64, at, rows.len() as u64, total]
        .iter()
        .enumerate()
    {
        h[16 + 8 * k..24 + 8 * k].copy_from_slice(&v.to_le_bytes());
    }
    debug_assert_eq!(h.len(), HEADER);
    f.write_at(at, &rows)?;
    f.write_at(meta_at, &meta)?;
    f.write_at(0, &h)?;
    Ok(total)
}

#[cfg(test)]
#[path = "functions_tests.rs"]
mod tests;
