//! The file names of the mzML files made after the sample names (`mzlab-cli file convert --name sample`): a sample name cleaned to a safe file name and the
//! clashes settled in the order of the files, each choice with the note that says it. One function for the CLI, the app and the site (route `mzml_names`).

use crate::error::{Error, Result};

/// The longest cleaned name in bytes: a file name holds 255 on the usual file systems, and `-ID.mzML` comes after it.
const MAX_BYTES: usize = 200;

/// A sample name as a safe file name: letters, digits and `. _ - + ( )` stay, anything else (spaces, path separators, `:`, quotes) becomes `_`, runs of `_`
/// collapse, the edges lose `. _ -` (no hidden file), the length is capped in bytes on a character, and a Windows device name (`CON`, `COM1`, with or without an
/// extension) gets a `_` right after it (`CON_.txt`). None when nothing is left.
pub fn clean_sample_name(name: &str) -> Option<String> {
    let mut out = String::new();
    for c in name.trim().chars() {
        let keep = c.is_alphanumeric() || matches!(c, '.' | '-' | '+' | '(' | ')');
        let c = if keep { c } else { '_' };
        if c != '_' || !out.ends_with('_') {
            out.push(c);
        }
    }
    let edge = |c: char| matches!(c, '.' | '_' | '-');
    let out = out.trim_matches(edge);
    let mut end = out.len().min(MAX_BYTES);
    while !out.is_char_boundary(end) {
        end -= 1;
    }
    let out = out[..end].trim_end_matches(edge);
    if out.is_empty() {
        return None;
    }
    let cut = out.find('.').unwrap_or(out.len());
    let dev = out[..cut].to_ascii_uppercase();
    // COM0-9 and LPT0-9, also with a superscript 1-3 (`COM¹`): the part after the three letters is one character
    let mut tail = dev.get(3..).unwrap_or("").chars();
    let numbered = (dev.starts_with("COM") || dev.starts_with("LPT"))
        && tail
            .next()
            .is_some_and(|c| c.is_ascii_digit() || matches!(c, '¹' | '²' | '³'))
        && tail.next().is_none();
    let reserved = matches!(dev.as_str(), "CON" | "PRN" | "AUX" | "NUL") || numbered;
    Some(if reserved {
        format!("{}_{}", &out[..cut], &out[cut..])
    } else {
        out.to_string()
    })
}

/// The name of a gzip-compressed mzML without the `.gz` (`x.mzML.gz` -> `x.mzML`), any other name as it is.
fn sans_gz(name: &str) -> &str {
    name.strip_suffix(".gz")
        .filter(|n| n.to_lowercase().ends_with(".mzml"))
        .unwrap_or(name)
}

/// The default names of the mzML files of `files` (file name, sample id when its dataset has several samples): `NAME.mzML` or `NAME-ID.mzML`, NAME without its
/// extension; two that would be equal keep the extension of their input (`a.raw.mzML`, `a.D.mzML`). The one rule of the CLI, the app and the site.
pub fn default_names(files: &[(&str, Option<u32>)]) -> Vec<String> {
    let name = |n: &str, id: Option<u32>, long: bool| {
        let n = sans_gz(n);
        let base = if long {
            n
        } else {
            // `x.mzdata.xml` is one extension
            crate::runname::cut(n).unwrap_or_else(|| n.rsplit_once('.').map_or(n, |p| p.0))
        };
        id.map_or(format!("{base}.mzML"), |i| format!("{base}-{i}.mzML"))
    };
    let short: Vec<String> = files.iter().map(|(n, id)| name(n, *id, false)).collect();
    (0..files.len())
        .map(|k| {
            let clash = short.iter().filter(|s| **s == short[k]).count() > 1;
            name(files[k].0, files[k].1, clash)
        })
        .collect()
}

/// One mzML to name: `who` (`NAME` or `NAME@ID`, for the notes), the `plain` name it would get otherwise (with its `.mzML`), the sample name and its id.
pub struct Item<'a> {
    pub who: &'a str,
    pub plain: &'a str,
    pub sample: Option<&'a str>,
    pub id: Option<u32>,
}

/// The name chosen for one file (with its `.mzML`) and the line that says why it is not the plain sample name, when it is not.
pub struct Named {
    pub out: String,
    pub note: Option<String>,
}

/// The names of `items`, in order: `SAMPLE.mzML` after the cleaned sample name; a name already taken (case aside, as on Windows and macOS: one file would replace the
/// other) gets `-ID`, then `-N` until it is free; a sample name that cleans to nothing keeps its plain name. The later file always yields to the earlier one.
pub fn mzml_names(items: &[Item]) -> Vec<Named> {
    let mut seen: Vec<String> = Vec::new();
    let mut made = Vec::new();
    for it in items {
        let clean = it.sample.and_then(clean_sample_name);
        let base = clean
            .clone()
            .unwrap_or_else(|| it.plain.trim_end_matches(".mzML").to_string());
        let free = |n: &str| !seen.contains(&n.to_lowercase());
        let mut name = base.clone();
        let mut n = 1;
        while !free(&name) {
            n += 1;
            name = match (it.id, n) {
                (Some(id), 2) => format!("{base}-{id}"),
                (Some(id), _) => format!("{base}-{id}-{}", n - 1),
                (None, _) => format!("{base}-{n}"),
            };
        }
        seen.push(name.to_lowercase());
        let out = format!("{name}.mzML");
        let who = it.who;
        // every automatic rename is said, a clash included, whether or not the file has a sample name
        let note = if name != base {
            Some(format!(
                "note: {who}: the name {base} is already taken: written as {out}"
            ))
        } else if it.sample.is_none() {
            None
        } else if clean.is_none() {
            Some(format!("note: {who}: the sample name is empty or has no usable characters: written as {out}"))
        } else {
            it.sample.filter(|raw| *raw != base).map(|raw| {
                format!(
                    "note: {who}: the sample name \"{raw}\" is written as {out} (a safe file name)"
                )
            })
        };
        made.push(Named { out, note });
    }
    made
}

/// The route `mzml_names` of `route_all`: `{"files":[{"who","file","plain","sample","id"}]}` → `{"files":[{"out","note"}]}`, the names of `mzml_names` (`note` null when there is none).
/// A row with no `plain` gets the default name of its `file` (and `id`), settled with the other such rows (`default_names`).
pub fn route(input: &str) -> Result<String> {
    let v = crate::json::parse(input.as_bytes())?;
    let Some(crate::json::Value::Arr(rows)) = v.get("files") else {
        return Err(Error::new("error.badSamples"));
    };
    fn text<'a>(r: &'a crate::json::Value, k: &str) -> Option<&'a str> {
        r.get(k).and_then(|x| x.str())
    }
    let id_of = |r: &crate::json::Value| r.get("id").and_then(|x| x.f64()).map(|x| x as u32);
    let files: Vec<(&str, Option<u32>)> = rows
        .iter()
        .filter(|r| text(r, "plain").is_none())
        .map(|r| (text(r, "file").unwrap_or(""), id_of(r)))
        .collect();
    let mut made = default_names(&files).into_iter();
    let plain: Vec<String> = rows
        .iter()
        .map(|r| match text(r, "plain") {
            Some(p) => p.to_string(),
            None => made.next().unwrap_or_default(),
        })
        .collect();
    let items: Vec<Item> = rows
        .iter()
        .enumerate()
        .map(|(k, r)| Item {
            who: text(r, "who").unwrap_or(""),
            plain: &plain[k],
            sample: text(r, "sample"),
            id: id_of(r),
        })
        .collect();
    let mut j = crate::json::Out::default();
    j.raw("{\"files\":[");
    for (i, n) in mzml_names(&items).iter().enumerate() {
        j.raw(if i > 0 { ",{\"out\":" } else { "{\"out\":" })
            .str(&n.out)
            .raw(",\"note\":");
        match &n.note {
            Some(t) => j.str(t),
            None => j.raw("null"),
        };
        j.raw("}");
    }
    j.raw("]}");
    Ok(j.0)
}
