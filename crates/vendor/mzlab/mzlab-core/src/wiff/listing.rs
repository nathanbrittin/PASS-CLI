//! What a `.wiff` says of each sample from the container and the `Idx` rows alone (`Reader::listing`): counts, times, TIC, section bytes, experiment kinds,
//! polarity and the method file. The `.wiff.scan` is never read here; a copy cut short shows as index rows lying past its end (`missing`).

use super::modes::{mode, type_label, Output};
use super::reader::{member, wiff_member, WiffReader, SCAN};
use super::Wiff;
use crate::error::{Error, Result};
use crate::ole::Ole;
use crate::readers::{FileSet, Limits, Listing, Summary};

/// Scans the index places in the data file, and the bytes of the section: the numbers the sample list holds before any block is read. A block counts as a scan
/// when its row holds points, or (IDA: the rows hold no count) when its experiment acquires scans. A sample with no scan at all but MRM or SIM blocks (one
/// block per cycle, which the index gives no point count for) counts those cycles instead, so that a SIM sample never lists as having nothing.
pub(super) fn counts(w: &Wiff) -> (usize, u64) {
    let scan = |r: &super::Record| {
        !r.cut(w.scan_len)
            && (r.points > 0.0
                || (r.points.is_nan() && r.size > 0 && w.scan_experiment(r.experiment)))
    };
    let cycle = |r: &super::Record| {
        !r.cut(w.scan_len)
            && r.size > 0
            && !w.scan_experiment(r.experiment)
            && (r.points.is_nan() || r.points <= 0.0)
    };
    let size = w.records.iter().map(|r| u64::from(r.size)).sum();
    let scans = w.records.iter().filter(|r| scan(r)).count();
    let n = if scans > 0 {
        scans
    } else {
        w.records.iter().filter(|r| cycle(r)).count()
    };
    (n, size)
}

/// The scan count and the index bytes of a sample as `open_with` lists it: the index's for a listing, the built scans' (no size) otherwise.
pub(super) fn counts_of(listing: bool, part: &super::reader::Part) -> (usize, Option<u64>) {
    if listing {
        let (n, size) = counts(&part.w);
        (n, Some(size))
    } else {
        (part.scans.len(), None)
    }
}

fn summary(w: &Wiff, method: Option<String>) -> Summary {
    let mut present = vec![false; w.experiments.len()];
    for r in &w.records {
        if let Some(p) = present.get_mut(r.experiment) {
            *p = true;
        }
    }
    let used: Vec<_> = w
        .experiments
        .iter()
        .zip(&present)
        .filter(|x| *x.1)
        .map(|x| x.0)
        .collect();
    let has = |f: &dyn Fn(&super::Experiment) -> bool| used.iter().any(|e| f(e));
    let out = |e: &super::Experiment| e.code.and_then(mode).map(|m| (m.output, m.level));
    let scan2 = |e: &super::Experiment| {
        out(e).is_some_and(|(o, l)| o == Output::Spettro && l.max(e.level) >= 2)
    };
    let kinds = [
        (
            "ms",
            has(&|e| out(e).is_none_or(|(o, _)| o == Output::Spettro) && !scan2(e)),
        ),
        ("ms2", has(&scan2)),
        ("sim", has(&|e| out(e).is_some_and(|x| x.0 == Output::Sim))),
        ("mrm", has(&|e| out(e).is_some_and(|x| x.0 == Output::Srm))),
        ("dad", w.dad.is_some()),
    ];
    // the label of every used experiment (`modes::type_label` from its scan-type code), each once in experiment order, then the detector
    let mut types: Vec<&'static str> = Vec::new();
    for e in &used {
        let t = type_label(e.code);
        if !types.contains(&t) {
            types.push(t);
        }
    }
    if w.dad.is_some() {
        types.push("DAD");
    }
    let signs: Vec<i8> = used
        .iter()
        .map(|e| w.polarity_of(e))
        .filter(|p| *p != 0)
        .collect();
    let polarity = match (signs.contains(&1), signs.contains(&-1)) {
        (true, true) => Some("both"),
        (true, false) => Some("+"),
        (false, true) => Some("-"),
        _ => None,
    };
    let rows = w.records.iter();
    let apex = rows.clone().fold(None::<(f64, f64)>, |a, r| match a {
        Some((_, t)) if t >= r.tic => a,
        _ => Some((r.time_min, r.tic)),
    });
    Summary {
        kinds: kinds.iter().filter(|k| k.1).map(|k| k.0).collect(),
        types,
        polarity,
        rt: rows.clone().map(|r| r.time_min).fold(None, |a, t| match a {
            None => Some((t, t)),
            Some((lo, hi)) => Some((lo.min(t), hi.max(t))),
        }),
        tic: apex.map(|(rt, top)| (rt, top, rows.map(|r| r.tic).sum())),
        method,
        missing: w.records.iter().filter(|r| r.cut(w.scan_len)).count(),
        empty: Some(w.records.is_empty() && w.dad.is_none()),
    }
}

/// `(id, start, end)` of every section of the index: `start` as the index gives it (`None`: nothing acquired), `end` the end of the last block its rows place (0:
/// no row places one). Samples the reader refuses are included: their rows are still the index's.
fn blocks_of(ole: &crate::ole::Ole) -> Vec<(u32, Option<u64>, u64)> {
    let table = ole
        .read(&format!("{}SampleIdxTable", super::SAMPLES))
        .map(|t| super::idx::sections(&t))
        .unwrap_or_default();
    let end = |id: u32, at: u64| {
        let rows = ole
            .read(&format!("{}Sample{id}/Idx", super::SAMPLES))
            .map(|b| super::idx::parse(&b))
            .unwrap_or_default();
        let blocks = rows
            .iter()
            .filter(|e| !e.zeroed())
            .map(|e| at + e.offset + super::scan::PAYLOAD_SKIP + u64::from(e.size));
        blocks.max().unwrap_or(0)
    };
    table
        .iter()
        .map(|&(id, at)| (id, at, at.map_or(0, |a| end(id, a))))
        .collect()
}

/// Where the data the index knows end in the `.wiff.scan`: the last block of any section, or the head of the last section when no row places a block. Bytes
/// after it are sections the index lacks (a copy made while acquiring) or padding.
fn indexed_end(blocks: &[(u32, Option<u64>, u64)]) -> u64 {
    let end = |b: &(u32, Option<u64>, u64)| Some(b.2.max(b.1? + 20 + 24));
    blocks.iter().filter_map(end).max().unwrap_or(0)
}

/// `(id, start, end)` of every sample's section in a `.wiff.scan` of `scan_len` bytes, ascending by start: a section runs to the start of the next one, the last
/// to `end_of_index`, and never ends before its own last block: the start of a section lies a few bytes before its header, inside the last block of the section
/// before it. A sample with no section (nothing acquired) gets an empty range at 0.
fn section_ranges(
    blocks: &[(u32, Option<u64>, u64)],
    scan_len: u64,
    end_of_index: u64,
) -> Vec<(u32, u64, u64)> {
    let mut starts: Vec<(u64, u32)> = blocks
        .iter()
        .map(|(id, at, _)| (at.map_or(0, |a| a.min(scan_len)), *id))
        .collect();
    crate::sortc::slice_ord(&mut starts);
    let mut out = Vec::with_capacity(starts.len());
    for (i, (at, id)) in starts.iter().enumerate() {
        let own = blocks.iter().find(|b| b.0 == *id);
        let none = own.is_none_or(|b| b.1.is_none());
        let next = starts.iter().skip(i + 1).map(|x| x.0).find(|n| n > at);
        let end = next.unwrap_or(end_of_index).max(own.map_or(0, |b| b.2));
        let end = end.min(scan_len).max(*at);
        out.push((*id, *at, if none { *at } else { end }));
    }
    out
}

impl WiffReader {
    pub(super) fn listing_of(&self) -> Listing {
        let blocks = blocks_of(&self.ole);
        let end = indexed_end(&blocks);
        let sections = self.parts.iter().map(|p| &p.w).collect::<Vec<_>>();
        // spectra inside the `.wiff`: no second file to measure or to copy in part
        let pair = !self.embedded;
        Listing {
            bytes: self.ole.byte_len() + if pair { self.scan_len } else { 0 },
            scan: pair.then_some((self.scan_len, end)),
            sections: if pair {
                section_ranges(&blocks, self.scan_len, end)
            } else {
                Vec::new()
            },
            samples: sections
                .iter()
                .map(|w| summary(w, super::method_name::dam_of(&self.ole, w.sample)))
                .collect(),
        }
    }
}

/// The name of the empty partner of a `.wiff` that came without its `.wiff.scan`.
pub(super) const LOST: &str = "lost";

/// The name of the `.wiff` of `fs`, its container read within `limits` and the index of its `.wiff.scan` member.
pub(super) fn container_of(fs: &mut FileSet, limits: &Limits) -> Result<(String, Ole, usize)> {
    let wi = wiff_member(fs).ok_or_else(|| {
        // named by what was given (its first member), never by a placeholder
        let first = fs.members.first().map_or("", |m| m.name.as_str());
        Error::new("err.file.notWiff")
            .with("name", first.rsplit(['/', '\\']).next().unwrap_or(first))
    })?;
    let name = member(fs, wi)?
        .name
        .rsplit(['/', '\\'])
        .next()
        .unwrap_or("x.wiff")
        .to_string();
    let si = fs.find(SCAN);
    let mut ole = super::container::open_member(member(fs, wi)?, &name, limits).map_err(|e| {
        if si.is_some() || e.key == "err.file.wiffTruncated" {
            e
        } else {
            no_scan(&name, None)
        }
    })?;
    // the spectra of an old file are in its own streams: they become the partner it never had, whatever `.wiff.scan` was given with it
    let si = match (super::embedded::scan_of(&mut ole, limits)?, si) {
        (Some(scan), _) => {
            fs.members.push(crate::readers::Member {
                name: String::new(),
                dim: scan.len() as u64,
                data: Box::new(scan),
                sha1: None,
            });
            fs.members.len() - 1
        }
        (None, Some(si)) => si,
        (None, None) => {
            if let Some(needed) = ole.cut_short().filter(|_| super::embedded::cut_early(&ole)) {
                return Err(super::container::truncated(&name, ole.held_len(), needed));
            }
            if spectra_in_wiff2(&ole) || super::samples(&ole).is_empty() {
                return Err(no_scan(&name, Some(&ole)));
            }
            // the traces of the `.wiff` can still be read (`Wiff::traces_alone`): an empty partner, told as a missing part (`losses.rs`)
            fs.members.push(crate::readers::Member {
                name: LOST.into(),
                dim: 0,
                data: Box::new(Vec::<u8>::new()),
                sha1: None,
            });
            fs.members.len() - 1
        }
    };
    // a copy cut so early that no sample is listed would read as an empty file: it is told as cut short, never opened with nothing
    if let Some(needed) = ole.cut_short().filter(|_| super::samples(&ole).is_empty()) {
        return Err(super::container::truncated(&name, ole.held_len(), needed));
    }
    Ok((name, ole, si))
}

/// True when a sample of the container carries the `Wiff2SampleInfo` of SCIEX OS: its spectra are in the encrypted `.wiff2`, which is never read (`LEGAL.md`).
pub fn spectra_in_wiff2(ole: &Ole) -> bool {
    super::samples(ole)
        .into_iter()
        .any(|s| super::dad::wiff2_sample_info(ole, s).is_some())
}

/// A `.wiff` with no `.wiff.scan`: a SCIEX OS one names both the `.wiff.scan` and the `.wiff2` (it does not say which of them its spectra are in);
/// any other `.wiff` (or one whose container does not open) just misses its partner.
fn no_scan(name: &str, ole: Option<&Ole>) -> Error {
    match ole.is_some_and(spectra_in_wiff2) {
        true => Error::new("err.file.wiffNeeds2"),
        false => Error::new("err.file.wiffNoScan").with("name", name),
    }
}

/// `err.file.wiffNoScan` when a `.wiff` that came alone holds no trace to show without its partner.
pub(super) fn partner_needed(needed: bool, name: &str) -> Result<()> {
    if needed {
        return Err(no_scan(name, None));
    }
    Ok(())
}
