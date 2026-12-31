//! Where a file was acquired: the path it had on the instrument PC (`method/1.origin.source_path`) and the privacy rule of the mzML we write.
//! A converted mzML keeps the file name only; folders, computer and user names stay out unless the caller asks (`--keep-origin`).

use crate::json::{parse, write_value, Out, Value};

/// A `userParam` of the mzML run that holds a folder, a file path, a method file or a computer (the Thermo converter writes them as `opentfraw.original_file_path`, `.original_file_name`, `.instrument_method_file`, `.processing_method_file`, `.computer_name`).
pub fn is_identity_param(k: &str) -> bool {
    k.starts_with("opentfraw.")
        && (k.ends_with("_file") || k.ends_with("_path") || k.ends_with("_name"))
}

/// The part of a path after the last `\` or `/`.
pub fn base_name(p: &str) -> &str {
    p.rsplit(['\\', '/']).next().unwrap_or(p)
}

/// A Windows drive path (`D:\Lab\x.raw`) or a share (`\\pc\x`).
pub fn is_win_path(v: &str) -> bool {
    let b = v.as_bytes();
    (b.len() > 3 && b[0].is_ascii_alphabetic() && &b[1..3] == b":\\") || v.starts_with("\\\\")
}

/// The folder of a Thermo sequence row and its file name as one path (`D:\Lab` + `a.raw`); the file name alone when the folder is empty or the name has a folder.
pub fn join_path(dir: &str, name: &str) -> String {
    if dir.is_empty() || name.contains('\\') {
        return name.to_string();
    }
    [dir.trim_end_matches('\\'), "\\", name].concat()
}

/// The drive path that ends at the first `ext` (`.wiff`, case ignored) of `text`: the path a UTF-16 string of a file holds.
pub fn path_ending(text: &str, ext: &str) -> Option<String> {
    let end = text.to_ascii_lowercase().find(ext)? + ext.len();
    let head = &text[..end];
    let at = head.rfind(":\\")?.checked_sub(1)?;
    (is_win_path(&head[at..]) && !head[at..].contains(['\0', '\n', '\r', '"']))
        .then(|| head[at..].to_string())
}

/// `t` with every drive or share path cut to its last name: a path runs to the end of the line or to a quote, `<`, `>`, `|`, `*` or `?`.
#[cfg(feature = "agilent-d")]
fn cut_paths(t: &str) -> String {
    let (b, mut out, mut at) = (t.as_bytes(), String::new(), 0);
    let mut i = 0;
    while i < b.len() {
        let drive = b[i].is_ascii_alphabetic()
            && b.get(i + 1..i + 3) == Some(b":\\")
            && (i == 0 || !b[i - 1].is_ascii_alphanumeric());
        if drive || b[i..].starts_with(b"\\\\") {
            let end = t[i..]
                .find(['\n', '\r', '"', '\'', '<', '>', '|', '*', '?'])
                .map_or(t.len(), |n| i + n);
            out += &t[at..i];
            out += base_name(&t[i..end]);
            (at, i) = (end, end);
        } else {
            i += 1;
        }
    }
    out + &t[at..]
}

/// The drive paths of the free texts of an Agilent run (`raw`, `log`) cut to their names. Only Agilent: the Thermo reader module stays under its size cap, and
/// the other readers keep their texts, the same on the site, in the app and in the CLI (their `raw` is a method, not a log of the instrument PC).
#[cfg(feature = "agilent-d")]
fn cut_raw_paths(root: &mut [(String, Value)]) {
    if !root
        .iter()
        .any(|(k, x)| k == "origin" && x.get("format").and_then(Value::str) == Some("agilent-d"))
    {
        return;
    }
    // the computer and the user the document names (3 characters or more, else a word of the text would go): out of the texts too
    let names: Vec<String> = root
        .iter()
        .filter(|(k, _)| k == "operator")
        .flat_map(|(_, o)| {
            ["user", "computer"].map(|n| o.get(n).and_then(Value::str).unwrap_or("").to_string())
        })
        .filter(|n| n.len() > 2)
        .collect();
    for (_, x) in root.iter_mut().filter(|(k, _)| k == "raw" || k == "log") {
        let Value::Arr(a) = x else { continue };
        for t in a.iter_mut() {
            if let Value::Obj(m) = t {
                for (k, v) in m.iter_mut() {
                    if let (true, Value::Str(s)) = (k == "text", v) {
                        *s = names
                            .iter()
                            .fold(cut_paths(s), |t, n| t.replace(n.as_str(), ""));
                    }
                }
            }
        }
    }
}
#[cfg(not(feature = "agilent-d"))]
fn cut_raw_paths(_: &mut [(String, Value)]) {}

/// `method/1` with the privacy rule applied: `origin.source_path` cut to the file name, `operator` and `sample.method_file` out, the
/// `fields` flagged `identity` or valued with a drive path out, and the drive paths of the free texts of `raw` cut to their file name (`cut_paths`, Agilent only).
/// A text that is not a document comes back as it was.
pub fn scrub(doc: &str) -> String {
    let Ok(mut v) = parse(doc.as_bytes()) else {
        return doc.to_string();
    };
    if let Value::Obj(root) = &mut v {
        cut_raw_paths(root);
        root.retain(|(k, _)| k != "operator");
        for (k, x) in root.iter_mut() {
            match (k.as_str(), x) {
                ("origin", Value::Obj(m)) => {
                    if let Some((_, Value::Str(s))) = m.iter_mut().find(|(k, _)| k == "source_path")
                    {
                        *s = base_name(s).to_string();
                    }
                }
                ("sample", Value::Obj(m)) => m.retain(|(k, _)| k != "method_file"),
                ("fields", Value::Arr(a)) => a.retain(|f| {
                    f.get("identity").and_then(Value::bool) != Some(true)
                        && !f.get("value").and_then(Value::str).is_some_and(is_win_path)
                }),
                _ => {}
            }
        }
    }
    let mut o = Out::default();
    write_value(&mut o, &v);
    o.0
}

#[cfg(test)]
#[path = "method_origin_tests.rs"]
mod tests;
