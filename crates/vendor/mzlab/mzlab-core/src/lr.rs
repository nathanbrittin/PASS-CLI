//! The open files of a session as the page lists them, without Python: the entry of the loading table (`App.files`) and the items of
//! `Session` (`explore.Session._open`), built from the index of the file and its mzML (`iteminfo`, `sniff`, `project`, `mzmlhead`).

use crate::error::Result;
use crate::idxread::{Index, ReadAt};
use crate::iteminfo::{file_parts, item_of, Meta, Whole};
use crate::json::{Out, Value};
use crate::mzmlhead::Mzml;
use crate::project::{guess_conc, guess_type, unit_not_known};
use crate::readers::label::without_tie;
use crate::samples::standards::guess_sample;
use crate::sniff::sniff;
use crate::upload::identity::is_same;

fn base_name(name: &str) -> &str {
    name.rsplit(['/', '\\']).next().unwrap_or(name)
}

/// One entry of the file list: `{name, size, sha256, time, type, conc, cunit}` and what the content says (`sniff`, with the hint of the name).
pub fn file_entry<R: ReadAt, M: ReadAt>(
    idx: &mut Index<R>,
    m: &mut Mzml<M>,
    name: &str,
    size: u64,
) -> Result<String> {
    let (_, t, typ) = guess_sample(name);
    let own = without_tie(name);
    let (c, unknown) = if typ == "standard" {
        (guess_conc(&own), unit_not_known(&own))
    } else {
        (None, false)
    };
    let n_chrom = idx
        .run
        .get("n_chromatograms")
        .and_then(Value::f64)
        .unwrap_or(0.0) as i64;
    let scans_end = idx.scans.last().map_or(0, |s| s.end);
    let facts = idx
        .layout
        .clone()
        .facts(m, scans_end, n_chrom, idx.scans.is_empty())?;
    let sniffed = sniff(idx, m, &facts, name)?;
    let sha = idx
        .source
        .get("sha256")
        .and_then(Value::str)
        .unwrap_or("")
        .to_string();
    let mut o = Out::default();
    o.raw("{\"name\":")
        .str(name)
        .raw(",\"size\":")
        .int(size as i64)
        .raw(",\"sha256\":")
        .str(&sha)
        .raw(",\"time\":")
        .opt(t)
        .raw(",\"type\":")
        .str(typ);
    o.raw(",\"conc\":")
        .opt(c.as_ref().map(|c| c.0))
        .raw(",\"cunit\":");
    match c.and_then(|c| c.1) {
        Some(u) => o.str(&u),
        // the name gives a concentration in a unit that is not converted: the page says it and leaves the cell empty
        None if unknown => o.str("?"),
        None => o.raw("null"),
    };
    o.raw(",").raw(sniffed.trim_start_matches('{'));
    Ok(o.0)
}

/// What the sample table (or a saved notebook) says about one file of a session; absent = guessed from the name.
#[derive(Debug, Clone, Default)]
pub struct Sample {
    pub label: Option<String>,
    pub typ: Option<String>,
    pub time: Option<f64>,
    pub conc: Option<f64>,
    pub cunit: Option<String>,
    pub rep: Option<String>,
    /// The SHA-256 a saved work knows the file by.
    pub sha256: Option<String>,
}

/// An item of the session: the JSON of `Item.info()` and whether its file is high resolution.
pub struct OpenItem {
    pub info: String,
    pub hr: bool,
}

/// The items of one file: one for a plain file, one per part for a mixed file (`Session._open`).
pub fn open_items<R: ReadAt, M: ReadAt>(
    idx: &mut Index<R>,
    m: &mut Mzml<M>,
    name: &str,
    s: &Sample,
) -> Result<Vec<OpenItem>> {
    let label0 = guess_type(base_name(name)).0;
    let (_, t0, typ0) = guess_sample(base_name(name));
    let label = s.label.clone().filter(|l| !l.is_empty()).unwrap_or(label0);
    let time = s.time.or(t0);
    let typ = s
        .typ
        .clone()
        .filter(|t| !t.is_empty())
        .unwrap_or_else(|| typ0.to_string());
    let n_chrom = idx
        .run
        .get("n_chromatograms")
        .and_then(Value::f64)
        .unwrap_or(0.0) as i64;
    let scans_end = idx.scans.last().map_or(0, |x| x.end);
    let facts = idx.layout.clone().facts(m, scans_end, n_chrom, true)?;
    // the file keeps the identity its saved work knows it by: the areas and the corrections in the work name it
    let known = s.sha256.clone().filter(|h| is_same(&idx.source, h));
    let sha = known.unwrap_or_else(|| {
        let own = idx.source.get("sha256").and_then(Value::str);
        own.unwrap_or("").to_string()
    });
    let whole = Whole::of(&idx.scans, &facts, name);
    let mut parts = file_parts(&idx.scans, facts.srm > 0);
    let one = |idx: &mut Index<R>,
               file: String,
               part: Option<&crate::iteminfo::Part>|
     -> Result<OpenItem> {
        let shown = match part {
            Some(p) => {
                let n = crate::iteminfo::label_of(p, whole.dda);
                let old = format!(" \u{b7} {}", p.tag);
                let base = label.strip_suffix(old.as_str()).unwrap_or(&label);
                if base.ends_with(&n) {
                    base.to_string()
                } else {
                    format!("{base} \u{b7} {n}")
                }
            }
            _ => label.clone(),
        };
        let meta = Meta {
            file,
            label: shown,
            sha256: sha.clone(),
            time,
            typ: typ.clone(),
            conc: s.conc,
            cunit: s.cunit.clone().filter(|u| !u.is_empty()),
            rep: s.rep.clone().filter(|r| !r.is_empty()),
        };
        let info = item_of(idx, &facts, &meta, part, &whole)?;
        Ok(OpenItem {
            info,
            hr: whole.hr(),
        })
    };
    // a mixed file whose whole is an MSn infusion stays one item
    if whole.infusion() {
        parts.clear();
    }
    if parts.is_empty() {
        return Ok(vec![one(idx, name.to_string(), None)?]);
    }
    parts
        .iter()
        .map(|p| one(idx, format!("{name}#{}", p.tag), Some(p)))
        .collect()
}
