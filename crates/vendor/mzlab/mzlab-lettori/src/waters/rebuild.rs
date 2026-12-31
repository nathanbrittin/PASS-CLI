//! The function list of a folder whose `_FUNCTNS.INF` is missing, empty or cut: the functions `_extern.inf` titles and whose index and points are
//! there are read with a record made from that text. Only mass functions of a time of flight: the channels of a SIR or MRM function stand in the lost file alone.

use super::cuts::{in_file, unlisted};
use super::folder::{read_error, text, Folder};
use super::functions::{self, Function};
use super::idx;
use super::inf::{self, Extern, Mode};
use super::reader::{has_data, note};
use mzlab_core::error::{Error, Result};
use mzlab_core::readers::Limits;

const FUNCTNS: &str = "_FUNCTNS.INF";

/// The last function number searched.
const FUNCTIONS_MAX: u32 = 64;

/// The functions to read, with `_extern.inf`, and what stays out of the list.
pub(super) struct Listed {
    pub(super) ext: Extern,
    pub(super) list: Vec<Function>,
    /// The refusal of the folder if nothing in the list gives data.
    pub(super) refusal: Option<Error>,
    /// Index rows of the functions left out of the list.
    pub(super) unlisted: usize,
}

/// The functions of the folder: those `_FUNCTNS.INF` lists. When it is missing, empty or cut, the ones `_extern.inf` describes are read too;
/// with none of them the folder is refused. The notices go in `warnings`.
pub(super) fn listed(c: &mut Folder, warnings: &mut Vec<(String, String)>) -> Result<Listed> {
    let ext = c
        .read("_extern.inf")?
        .map_or_else(Extern::default, |b| inf::extern_inf(&text(&b)));
    let inf = c.read(FUNCTNS)?;
    if !has_data(&c.fs) {
        return Err(read_error("no _FUNCnnn.DAT"));
    }
    let limits = c.limits;
    let (kept, lost) = match &inf {
        None => (Vec::new(), Some(("err.file.folderIncomplete", "missing"))),
        Some(b) if b.is_empty() => (Vec::new(), Some(("err.file.functionsEmpty", "empty"))),
        Some(b) => match functions::read(b, &limits)? {
            Some(list) => (list, None),
            None => {
                let whole = &b[..b.len() - b.len() % functions::RECORD];
                let list = functions::read(whole, &limits)?.unwrap_or_default();
                (list, Some(("err.file.folderFileCut", "cut")))
            }
        },
    };
    let (list, made, (more, rows), refused) = match lost {
        None => {
            let out = unlisted(c, kept.len())?;
            let e = (out.0 > 0)
                .then(|| in_file(c, "err.file.functionsCut", FUNCTNS).with("listed", kept.len()));
            (kept, Vec::new(), out, e)
        }
        Some((key, how)) => {
            let r = functions(c, &ext, kept, &limits)?;
            let e = match key {
                "err.file.functionsEmpty" => Error::new(key).with("name", &c.name),
                _ => in_file(c, key, FUNCTNS),
            };
            if r.made.is_empty() {
                return Err(e);
            }
            let made: Vec<String> = r.made.iter().map(u32::to_string).collect();
            let a = format!(
                "{FUNCTNS} {how}: function {} read from _extern.inf, without scan range or cycle time",
                made.join(", ")
            );
            note(warnings, &c.name, a);
            (r.list, r.made, r.left, Some(e))
        }
    };
    if more > 0 {
        let what = match made.is_empty() {
            true => "past the end of _FUNCTNS.INF",
            false => "that _extern.inf does not describe",
        };
        let a = format!("{more} functions {what}, {rows} scans left out");
        note(warnings, &c.name, a);
    }
    Ok(Listed {
        ext,
        list,
        refusal: refused.filter(|_| more > 0 || !made.is_empty()),
        unlisted: rows,
    })
}

pub(super) struct Rebuilt {
    pub(super) list: Vec<Function>,
    /// Numbers of the functions made from the text.
    pub(super) made: Vec<u32>,
    /// Functions with an index that nothing describes, and the rows of their indexes: left out and counted.
    pub(super) left: (usize, usize),
}

/// The functions `kept` (the whole records of `_FUNCTNS.INF`, none when it is missing or empty) and those the text describes beside them.
pub(super) fn functions(
    c: &mut Folder,
    ext: &Extern,
    kept: Vec<Function>,
    limits: &Limits,
) -> Result<Rebuilt> {
    let lock_spray = ext
        .voci
        .iter()
        .any(|e| e.section == "Lock Spray Configuration");
    let mut r = Rebuilt {
        made: Vec::new(),
        left: (0, 0),
        list: kept,
    };
    for n in r.list.len() as u32 + 1..=FUNCTIONS_MAX {
        let name = |e: &str| format!("_FUNC{n:03}.{e}");
        let Some(b) = c.read_run(&name("IDX"))? else {
            continue;
        };
        let dat_len = c.search(&name("DAT")).map_or(0, |i| c.fs.members[i].dim);
        let rows = idx::read_cut(&b, limits, dat_len)?.map(|(rows, _)| rows);
        let targeted = rows
            .as_deref()
            .and_then(|rows| idx::width(rows, dat_len))
            .is_some_and(|w| w < 6);
        let mode = ext.funzioni.get(&n).map(|x| x.mode);
        if targeted || mode.is_none_or(|m| m == Mode::Altro) || c.search(&name("DAT")).is_none() {
            r.left.0 += 1;
            r.left.1 += idx::whole_rows(&b, dat_len);
            continue;
        }
        // the mark of the reference function; a quadrupole writes it too, but has no lock spray
        let reference = mode == Some(Mode::Riferimento) || (lock_spray && b.get(7) == Some(&0x08));
        r.list.push(functions::flight(n, reference));
        r.made.push(n);
    }
    Ok(r)
}
