//! An archive made from what a vendor folder holds, not from the folder itself (`AcqData/…` at the root), or from a folder that lost its suffix:
//! the files get back the `.d` or `.raw` folder that every reader looks for. At the root the folder takes the name of the archive.
use super::{directory, list, safe, Entry};
use crate::error::Result;
use crate::idxread::ReadAt;

#[cfg(test)]
#[path = "bare_tests.rs"]
mod tests;

/// The folder (as path parts) whose content a file tells, with its suffix: `AcqData/` is of an Agilent `.d`, `_FUNCnnn.DAT` of a Waters `.raw`.
fn told<'a>(parts: &'a [&'a str]) -> Option<(&'a [&'a str], &'static str)> {
    let (last, dirs) = parts.split_last()?;
    let has = |suffix: &str| {
        dirs.iter()
            .any(|d| d.to_ascii_lowercase().ends_with(suffix))
    };
    if has(".d") || has(".raw") || dirs.iter().any(|d| d.eq_ignore_ascii_case("__MACOSX")) {
        return None;
    }
    if let Some(i) = dirs.iter().position(|d| d.eq_ignore_ascii_case("AcqData")) {
        return Some((&dirs[..i], ".d"));
    }
    crate::runfolder::waters_data(last).then_some((dirs, ".raw"))
}

/// The name of the archive without `.zip` and its folders.
pub(super) fn stem(archive: &str) -> &str {
    let n = archive.rsplit(['/', '\\']).next().unwrap_or("");
    let n = match n.len().checked_sub(4) {
        Some(i) if n.is_char_boundary(i) && n[i..].eq_ignore_ascii_case(".zip") => &n[..i],
        _ => n,
    };
    if safe(n) {
        n
    } else {
        "run"
    }
}

/// `name` with `suffix`, once.
fn with(name: &str, suffix: &str) -> String {
    if name.to_ascii_lowercase().ends_with(suffix) {
        name.to_string()
    } else {
        format!("{name}{suffix}")
    }
}

/// Puts the entries of a folder without its suffix back under a folder that has it.
pub(super) fn mend(entries: &mut [Entry], archive: &str) {
    let mut found: Vec<(String, &'static str)> = Vec::new();
    for e in entries.iter() {
        let parts: Vec<&str> = e.name.split('/').collect();
        if let Some((folder, suffix)) = told(&parts) {
            let folder = folder.join("/");
            if !found.iter().any(|(f, _)| *f == folder) {
                found.push((folder, suffix));
            }
        }
    }
    for e in entries.iter_mut() {
        let new = found.iter().find_map(|(folder, suffix)| {
            if folder.is_empty() {
                return Some(format!("{}/{}", with(stem(archive), suffix), e.name));
            }
            let rest = e.name.strip_prefix(folder.as_str())?.strip_prefix('/')?;
            Some(format!("{folder}{suffix}/{rest}"))
        });
        if let Some(n) = new {
            e.name = n;
        }
    }
}

impl Entry {
    /// The files of an archive under the names mzLab gives them, and where its directory starts.
    pub(crate) fn all(src: &mut dyn ReadAt, len: u64, archive: &str) -> Result<(Vec<Entry>, u64)> {
        let mut entries = list(src, len)?;
        let (.., start) = directory(src, len)?;
        mend(&mut entries, archive);
        Ok((entries, start))
    }
}
