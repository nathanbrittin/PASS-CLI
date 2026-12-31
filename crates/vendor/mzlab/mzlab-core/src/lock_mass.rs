//! The lock mass correction that a reader applies to the m/z (`Reader::leave_lock_mass`): what the index says of it (`run.lock_mass`) and the choice of the user in a
//! plan, `[FILE:]off`. Unlike a reading of `functions`, the choice changes the m/z of every peak: the index is built again.

use crate::error::{Error, Result};
use crate::json::Value;

/// The name of the run parameter of the mzML and of the scan table.
pub const PARAM: &str = "lock mass correction";
pub const APPLIED: &str = "applied";
pub const OFF: &str = "off";
const ON: &str = "on";

/// What a header or an index says, as one of the two words; `None`: the file has no correction that a reader applies.
pub(crate) fn state(word: Option<&str>) -> Option<&'static str> {
    [APPLIED, OFF].into_iter().find(|w| Some(*w) == word)
}

/// The state in the `run` object of an index.
pub fn of_run(run: &Value) -> Option<&'static str> {
    state(run.get("lock_mass").and_then(Value::str))
}

/// Whether `text` (`off`, `on` or `FILE:off`, comma-separated; empty: on) leaves the correction out of the file `name`. An entry with the name of the file wins.
pub fn off_for(text: &str, name: &str) -> Result<bool> {
    let bad = || Error::new("err.lockMass.form").with("text", text.trim());
    let (mut own, mut all) = (None, None);
    let mut held = String::new();
    for piece in text.split(',') {
        held.push_str(if held.is_empty() { "" } else { "," });
        held.push_str(piece);
        // a comma or a colon inside a file name stays in the name
        let (file, word) = match held.rsplit_once(':') {
            Some((f, w)) => (Some(f.trim()), w.trim()),
            None => (None, held.trim()),
        };
        if ![ON, OFF].contains(&word) {
            continue;
        }
        let off = Some(word == OFF);
        let place = match file {
            None => &mut all,
            Some(f) if f == name => &mut own,
            Some(_) => &mut None,
        };
        // two choices for one file: neither is guessed
        if place.is_some() && *place != off {
            return Err(bad());
        }
        *place = off;
        held.clear();
    }
    if !held.trim().is_empty() {
        return Err(bad());
    }
    Ok(own.or(all).unwrap_or(false))
}

/// The choice of a group of files (name and state) for its plan: said once when every file has it, else with the name of each file it is for.
pub(crate) fn of_files<'a>(files: impl Iterator<Item = (&'a str, &'a str)> + Clone) -> String {
    let off = files.clone().filter(|f| f.1 == OFF);
    match (off.clone().count(), files.count()) {
        (0, _) => String::new(),
        (n, all) if n == all => OFF.to_string(),
        _ => off
            .map(|f| format!("{}:{OFF}", f.0))
            .collect::<Vec<_>>()
            .join(","),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_choice_of_a_file_wins_and_a_damaged_one_is_refused() {
        for (text, name, off) in [
            ("", "a.uep", false),
            ("off", "a.uep", true),
            ("on", "a.uep", false),
            ("b.uep:off", "a.uep", false),
            ("b.uep:off", "b.uep", true),
            ("off,b.uep:on", "b.uep", false),
            ("one, two.uep@2:off", "one, two.uep@2", true),
        ] {
            assert_eq!(off_for(text, name).unwrap(), off, "{text} {name}");
        }
        for text in ["of", "off,on", "a.uep:off,a.uep:on", "off,", "a.uep:"] {
            let got = off_for(text, "a.uep");
            assert_eq!(got.is_err(), text != "off,", "{text}");
        }
    }

    #[test]
    fn a_group_names_its_files_only_when_they_differ() {
        let of = |v: &[(&'static str, &'static str)]| of_files(v.iter().copied());
        assert_eq!(of(&[("a", APPLIED), ("b", "")]), "");
        assert_eq!(of(&[("a", OFF), ("b", OFF)]), "off");
        assert_eq!(of(&[("a", OFF), ("b", APPLIED), ("c", OFF)]), "a:off,c:off");
    }
}
