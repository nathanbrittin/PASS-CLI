//! The facts of the files that their names do not tell, as variables of `sample-vars/1`: `instrument` (the model the header names) and `folder` (the one the
//! file is in). The caller sends them beside the name (`{"name","folder"?,"instrument"?}`). They are read, not guessed: listed even with one value, never scored out.

use super::variables::{bad, build, val, Val, Var};
use crate::error::Result;
use crate::json::Value;
use std::collections::{BTreeMap, BTreeSet};

const MAX_FACT: usize = 4096;
/// The longest group label of the page (`GROUPS_LABELS.clip`): a folder keeps its end, the part that tells it from the others.
const MAX_LABEL: usize = 40;

fn read(v: &Value, key: &str) -> Result<Vec<Option<String>>> {
    let list = v.get("files").map(|a| a.arr()).unwrap_or_default();
    list.iter()
        .map(|f| {
            let Some(x) = f.get(key).filter(|x| !x.is_null()) else {
                return Ok(None);
            };
            let s = x
                .str()
                .filter(|s| s.len() <= MAX_FACT)
                .ok_or_else(|| bad("variables"))?;
            Ok(Some(s.trim().to_string()).filter(|s| !s.is_empty()))
        })
        .collect()
}

/// The parts of a folder; one inside a dataset that is a folder itself (`run.D/AcqData`, a Waters `run.raw`, a Bruker flex sample) is the folder that holds the dataset.
fn parts(folder: &str) -> Vec<&str> {
    let dataset = |p: &&str| {
        let low = p.to_ascii_lowercase();
        low.len() > 2 && (low.ends_with(".d") || low.ends_with(".raw"))
    };
    let all: Vec<&str> = folder
        .split(['/', '\\'])
        .filter(|p| !p.is_empty())
        .collect();
    let flex = crate::flexname::sample_len(&all).map_or(all.len(), |n| n - 1);
    all.into_iter()
        .take(flex)
        .take_while(|p| !dataset(p))
        .collect()
}

/// The label of every folder: its last name, with as many parents as it takes to differ from the other folders of the same name.
fn labels<'a>(folders: &[Vec<&'a str>]) -> BTreeMap<Vec<&'a str>, String> {
    let tail = |f: &[&str], n: usize| f[f.len() - n.min(f.len())..].join("/");
    let mut used = BTreeSet::new();
    let mut out = BTreeMap::new();
    for f in folders {
        let n = (1..f.len())
            .find(|&n| folders.iter().all(|g| g == f || tail(g, n) != tail(f, n)))
            .unwrap_or(f.len());
        let whole: Vec<char> = tail(f, n).chars().collect();
        let end = |max: usize| -> String {
            if whole.len() <= max {
                return whole.iter().collect();
            }
            let kept: String = whole[whole.len() + 1 - max..].iter().collect();
            format!("\u{2026}{kept}")
        };
        let mut label = end(MAX_LABEL);
        let mut k = 2;
        while !used.insert(label.clone()) {
            let twin = format!(" ({k})");
            label = end(MAX_LABEL - twin.len()) + &twin;
            k += 1;
        }
        out.insert(f.clone(), label);
    }
    out
}

/// The `folder` and `instrument` variables of the files of the body; a fact that no file has gives none.
pub(super) fn variables(v: &Value) -> Result<Vec<Var>> {
    let instruments: Vec<Val> = read(v, "instrument")?
        .iter()
        .map(|x| x.as_ref().and_then(|s| val(s, s, None)))
        .collect();
    let folders = read(v, "folder")?;
    let split: Vec<Option<Vec<&str>>> = folders
        .iter()
        .map(|x| {
            x.as_deref()
                .map(parts)
                .filter(|p: &Vec<&str>| !p.is_empty())
        })
        .collect();
    // sorted and each once, with the sort of the module: a `BTreeSet` brings a std sort of its own (`.wasm` weight)
    let mut every: Vec<Vec<&str>> = split.iter().flatten().cloned().collect();
    crate::sortc::slice_ord(&mut every);
    every.dedup();
    let named = labels(&every);
    // the label is the key too: it is unique, and the answer never carries the whole path
    let folders: Vec<Val> = split
        .iter()
        .map(|x| {
            let l = named.get(x.as_ref()?)?;
            Some((l.clone(), l.clone(), None))
        })
        .collect();
    Ok([("instrument", instruments), ("folder", folders)]
        .into_iter()
        .filter(|(_, vals)| vals.iter().any(Option::is_some))
        .map(|(id, vals)| build(id, false, vals))
        .collect())
}
