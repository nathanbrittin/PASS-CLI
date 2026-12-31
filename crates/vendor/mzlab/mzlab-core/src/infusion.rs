//! Is a file a direct infusion (syringe, FIA) with MSn on fixed precursors rather than an LC run? Decided from the rows of the `.mzidx`
//! alone, plus two hints (the LC part of the `.raw` method, the file name). The shape of the TIC is not used: measured, it does not separate.
//!
//! - constant RT (or one scan): `constant_rt`;
//! - B, fixed precursors: at most 512 distinct MSn keys (a cascade down to MS8 at several energies has well over 64), median scans per key >= 10, keys with >= 5 scans cover >= 95 % of the MSn scans;
//! - C, long blocks: >= 80 % of the MSn scans lie in consecutive runs of the same key at least 5 long (the MS1 scans are a key of their own), with at least
//!   two distinct keys (segments of time): a single key over the whole run is a targeted MS2 of an LC run.
//!
//! Infusion = constant RT, or B and C (`blocks`), or B and a `.raw` method without LC (`method_without_lc`, unless it is a PRM: an MS2 precursor list cycling, or measured in turns, over >= 5 min), or B and a name with
//! `infus`/`fia`/`direct`/`syringe` (`name`). A targeted LC run (PRM) has B but cycles its precursors (no C); a DDA run has neither.
//! The isolation windows of a DIA cycle have B too: over a gradient only `infus` and `syringe` make an infusion of them (`fia` and `direct` are found in ordinary names).
//!
//! A file of MS1 scans only has no precursors to look at: it is an infusion when its name says so (`fia` and `direct` as whole words, or `sofia` would be one)
//! or when the `.raw` method has no LC and the run is shorter than 5 min.

use std::collections::HashMap;

use crate::error::Result;
use crate::idxread::{ReadAt, Scan};
use crate::json::Out;
use crate::mzmlhead::Mzml;

/// Why a file is an infusion, its deepest MSn level and its number of nominal MSn nodes (energies merged).
#[derive(Debug, Clone, PartialEq)]
pub struct Infusione {
    /// `constant_rt` | `blocks` | `method_without_lc` | `name`
    pub reason: &'static str,
    pub levels: u8,
    pub nodes: usize,
    /// Distinct MSn keys (energies kept), the number that `MAX_KEYS` limits.
    pub keys: usize,
}

const MAX_KEYS: usize = 512;
const MIN_MEDIAN: usize = 10;
const MIN_SCANS: usize = 5;
const MIN_COVER: f64 = 0.95;
const MIN_RUN: usize = 5;
const MIN_BLOCKS: f64 = 0.8;
/// Minutes of run time from which a cycling precursor list is a PRM on a gradient, and a survey an LC run, not an infusion.
const MIN_GRADIENT: f64 = 5.0;
const NAME_WORDS: [&str; 4] = ["infus", "syringe", "fia", "direct"];
/// The first ones of `NAME_WORDS` say infusion whatever the scans are; the others are also a part of ordinary names.
const SURE_WORDS: usize = 2;

/// Key of an MSn scan: the path of the filter at nominal m/z with activation and energy of each stage; without a path, the precursor
/// to 4 decimals. `nominal` drops activation and energy (the node of the tree with the energies merged).
fn key(s: &Scan, nominal: bool) -> String {
    let nom = |m: f64| m.round_ties_even() as i64;
    match s.path.as_deref() {
        Some(p) if !p.is_empty() => p
            .iter()
            .map(|(m, a, ce)| match nominal {
                true => nom(*m).to_string(),
                false => format!("{}@{}{}", nom(*m), a.to_lowercase(), ce),
            })
            .collect::<Vec<_>>()
            .join(">"),
        _ => match (nominal, s.precursor) {
            (true, Some(p)) => nom(p).to_string(),
            (false, Some(p)) => format!("{p:.4}"),
            _ => String::new(),
        },
    }
}

/// The keys of the MSn scans as numbers (one for each distinct `key`), with how many distinct keys and nominal nodes there are. `None` as soon as the
/// keys are more than `max`. A run can hold a million scans over a few precursors: the text of a key is made once for each precursor, not for each scan.
struct Keys {
    of: Vec<u32>,
    keys: usize,
    nodes: usize,
}

impl Keys {
    fn of(msn: &[&Scan], max: usize) -> Option<Keys> {
        let mut seen: HashMap<Option<u64>, u32> = HashMap::new(); // scans without a path: their key is the precursor alone
        let mut texts: HashMap<String, u32> = HashMap::new();
        let mut nodes = std::collections::HashSet::new();
        let mut of = Vec::with_capacity(msn.len());
        for s in msn {
            let plain = s
                .path
                .as_deref()
                .is_none_or(|p| p.is_empty())
                .then(|| s.precursor.map(f64::to_bits));
            let known = plain.and_then(|p| seen.get(&p).copied());
            let i = known.unwrap_or_else(|| {
                nodes.insert(key(s, true));
                let next = texts.len() as u32;
                let i = *texts.entry(key(s, false)).or_insert(next);
                if let Some(p) = plain {
                    seen.insert(p, i);
                }
                i
            });
            if texts.len() > max {
                return None;
            }
            of.push(i);
        }
        Some(Keys {
            of,
            keys: texts.len(),
            nodes: nodes.len(),
        })
    }
}

/// B: few keys, many scans each, the well-populated keys covering almost every MSn scan.
fn fixed_precursors(keys: &Keys) -> bool {
    if keys.keys == 0 || keys.keys > MAX_KEYS {
        return false;
    }
    let mut n = vec![0usize; keys.keys];
    for k in &keys.of {
        n[*k as usize] += 1;
    }
    crate::sortc::slice_ord(&mut n);
    let median = match n.len() % 2 {
        1 => n[n.len() / 2] as f64,
        _ => (n[n.len() / 2 - 1] + n[n.len() / 2]) as f64 / 2.0,
    };
    let covered: usize = n.iter().filter(|c| **c >= MIN_SCANS).sum();
    median >= MIN_MEDIAN as f64 && covered as f64 >= MIN_COVER * keys.of.len() as f64
}

/// C: share of the MSn scans that lie in runs (file order, MS1 = a key of its own) of the same key at least `MIN_RUN` long.
fn long_blocks(order: &[Option<u32>], n_msn: usize) -> bool {
    let (mut in_blocks, mut i) = (0usize, 0usize);
    while i < order.len() {
        let mut j = i + 1;
        while j < order.len() && order[j] == order[i] {
            j += 1;
        }
        if order[i].is_some() && j - i >= MIN_RUN {
            in_blocks += j - i;
        }
        i = j;
    }
    n_msn > 0 && in_blocks as f64 >= MIN_BLOCKS * n_msn as f64
}

/// The name of the file says infusion with one of the first `n` of `NAME_WORDS` (lower-case base name); `whole`: a word that is not sure counts only between
/// characters that are not letters.
fn name_says(name: &str, n: usize, whole: bool) -> bool {
    let base = name.rsplit(['/', '\\']).next().unwrap_or(name);
    let base = base.split('#').next().unwrap_or(base).to_lowercase();
    let words = base.split(|c: char| !c.is_alphabetic());
    NAME_WORDS[..n]
        .iter()
        .enumerate()
        .any(|(i, w)| match whole && i >= SURE_WORDS {
            true => words.clone().any(|x| x == *w),
            false => base.contains(w),
        })
}

/// The infusion the Dati view shows as one item of kind `infusion`. A file of constant RT stays what its scans are: `full`, or `ms2` (a product-ion scan of
/// a low-resolution instrument).
pub fn shown(scans: &[Scan], lc: Option<bool>, name: &str) -> Option<Infusione> {
    infusione(scans, lc, name).filter(|i| i.reason != "constant_rt")
}

/// Why a run of `minutes` with MS1 scans only is an infusion.
fn survey_only(minutes: f64, lc: Option<bool>, name: &str) -> Option<&'static str> {
    if name_says(name, NAME_WORDS.len(), true) {
        Some("name")
    } else if lc == Some(false) && minutes < MIN_GRADIENT {
        Some("method_without_lc")
    } else {
        None
    }
}

/// Whether the scans are an infusion (see the module), with `lc` = the `.raw` method has an LC part (`None`: unknown, e.g. an mzML).
pub fn infusione(scans: &[Scan], lc: Option<bool>, name: &str) -> Option<Infusione> {
    if scans.is_empty() {
        return None;
    }
    let msn: Vec<&Scan> = scans.iter().filter(|s| s.level >= 2).collect();
    let levels = scans.iter().map(|s| s.level).max().unwrap_or(1);
    let (lo, hi) = scans
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), s| {
            (a.min(s.rt), b.max(s.rt))
        });
    let constant = scans.len() == 1 || hi - lo < 1e-6;
    // more than `MAX_KEYS` keys are no infusion, unless the RT is constant: then they are counted for the answer
    let keys = Keys::of(&msn, if constant { usize::MAX } else { MAX_KEYS })?;
    let out = |reason| {
        Some(Infusione {
            reason,
            levels,
            nodes: keys.nodes,
            keys: keys.keys,
        })
    };
    if constant {
        return out("constant_rt");
    }
    if msn.is_empty() {
        return survey_only(hi - lo, lc, name).and_then(out);
    }
    if !fixed_precursors(&keys) {
        return None;
    }
    let mut it = keys.of.iter().copied();
    let order: Vec<Option<u32>> = scans
        .iter()
        .map(|s| match s.level >= 2 {
            true => it.next(),
            false => None,
        })
        .collect();
    // one key over the whole run is a targeted MS2 of an LC run (a chromatographic peak), not an infusion: blocks need at least two segments
    if keys.keys >= 2 && long_blocks(&order, msn.len()) {
        out("blocks")
    } else if srm_only(&msn, scans.len()) {
        // SRM scans cycling over transitions are an MRM run whatever the method says about the LC; only whole blocks of one precursor are an infusion
        None
    } else if lc == Some(false) && !gradient_prm(&msn) {
        out("method_without_lc")
    } else if name_says(name, words_of(&msn, msn.len() < scans.len()), false) {
        out("name")
    } else {
        None
    }
}

/// A fixed MS2 precursor list cycling over a gradient, or measured in turns inside the time window of each precursor (PRM): a method without an LC part only means the pump was not Thermo's, so it does not
/// make an infusion of a run at least `MIN_GRADIENT` minutes long.
fn gradient_prm(msn: &[&Scan]) -> bool {
    let (lo, hi) = msn
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), s| {
            (a.min(s.rt), b.max(s.rt))
        });
    let in_turns = || msn.iter().all(|s| s.level == 2) && crate::acquisition::in_turns(msn);
    hi - lo >= MIN_GRADIENT && (crate::acquisition::cycling(msn) || in_turns())
}

/// How many of `NAME_WORDS` count for these scans: a cycle of isolation windows over a gradient is a DIA run, and only the sure words say otherwise.
fn words_of(msn: &[&Scan], survey: bool) -> usize {
    let dia = || crate::acquisition::classify(survey, msn).is_some_and(|(mode, _)| mode == "DIA");
    match gradient_prm(msn) && dia() {
        true => SURE_WORDS,
        false => NAME_WORDS.len(),
    }
}

/// True when every scan of the run is an SRM/MRM scan (filter text of a triple quadrupole), with no survey scan.
fn srm_only(msn: &[&Scan], n_scans: usize) -> bool {
    msn.len() == n_scans && msn.iter().all(|s| srm_filter(&s.filter))
}

/// Whether a scan filter names a selected/multiple reaction monitoring scan.
fn srm_filter(filter: &str) -> bool {
    let f = filter.to_lowercase();
    f.contains("srm") || f.contains("mrm") || f.contains("crm")
}

/// `"msn":{reason, levels, nodes, keys}` of an infusion, else `"msn":null` (`iteminfo`, `sniff`).
pub(crate) fn json(o: &mut Out, m: Option<&Infusione>) {
    o.raw(",\"msn\":");
    match m {
        Some(m) => o
            .raw("{\"reason\":")
            .str(m.reason)
            .raw(",\"levels\":")
            .int(m.levels as i64)
            .raw(",\"nodes\":")
            .int(m.nodes as i64)
            .raw(",\"keys\":")
            .int(m.keys as i64)
            .raw("}"),
        None => o.raw("null"),
    };
}

/// Whether the `.raw` method an mzML carries (`method/1` written by the converter of a `.raw`) has an LC part: `None` when the file is
/// not a Thermo mzML, carries no such document or the `.raw` had no method.
pub(crate) fn raw_lc<M: ReadAt>(m: &mut Mzml<M>) -> Result<Option<bool>> {
    if !m.nce()? {
        return Ok(None);
    }
    let head = m.run_head(crate::method_fit::DOC_MAX as u64)?;
    let Some(doc) = crate::method::from_userparam(&head) else {
        return Ok(None);
    };
    let Ok(v) = crate::json::parse(doc.as_bytes()) else {
        return Ok(None);
    };
    let raw = v
        .get("origin")
        .and_then(|o| o.get("format"))
        .and_then(|f| f.str())
        == Some("thermo-raw");
    let no_method = doc.contains("\"meta.missing\"");
    Ok((raw && !no_method).then(|| v.get("lc").is_some()))
}

#[cfg(test)]
mod tests;
