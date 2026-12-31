//! `Item.info()` of `mzlab/explore.py`: what the page learns about an open file (counts, ranges, polarity, experiments, mass profile,
//! acquisition scheme), worked out from the scan table and the `.mzidx` alone. The few facts that only the mzML header and its chromatograms
//! hold come in through `Facts`.

use crate::cespread::{cell, one_energy};
use crate::error::Result;
use crate::idxread::{Index, ReadAt, Scan};
use crate::json::{round, Out};

mod facts;
mod parts;
mod whole;
pub(crate) use facts::{add_mrm, facts_with, scanless, total_alone};
pub use facts::{facts_from, Analog, Facts};
use parts::shifts;
pub use parts::{file_parts, matches, part_label, Part};
pub(crate) use parts::{label_of, shift_of};
pub(crate) use whole::Whole;

/// The sample-table fields of an item (they come from the session, not from the file).
#[derive(Debug, Clone, Default)]
pub struct Meta {
    pub file: String,
    pub label: String,
    pub sha256: String,
    pub time: Option<f64>,
    pub typ: String,
    pub conc: Option<f64>,
    pub cunit: Option<String>,
    pub rep: Option<String>,
}

struct Profile {
    hr: bool,
    an: String,
    dec: i64,
    tol: f64,
    unit: &'static str,
}

/// The profile a named analyzer gives by itself; `None` when only the resolving power can say.
fn profile_of(an: &str) -> Option<Profile> {
    let (hr, dec, tol, unit) = match an {
        "FTMS" => (true, 4, 5.0, "ppm"),
        "TOFMS" | "ASTMS" | crate::scantable::FROM_DATA => (true, 4, 10.0, "ppm"),
        "ITMS" => (false, 2, 0.5, "Da"),
        _ => return None,
    };
    Some(Profile {
        hr,
        an: an.to_string(),
        dec,
        tol,
        unit,
    })
}

fn write_profile(o: &mut Out, p: &Profile) {
    o.raw("{\"hr\":")
        .raw(if p.hr { "true" } else { "false" })
        .raw(",\"an\":")
        .str(&p.an)
        .raw(",\"dec\":")
        .int(p.dec)
        .raw(",\"tol\":")
        .num(p.tol)
        .raw(",\"unit\":")
        .str(p.unit)
        .raw(if p.an == crate::scantable::FROM_DATA {
            ",\"from\":\"data\"}"
        } else {
            "}"
        });
}

/// The `prof1` / `prof2` object of a file, from the analyzer its first scans name in their filter (`early_scan`).
pub(crate) fn profile_json(o: &mut Out, an: &str) {
    match profile_of(an) {
        Some(p) => write_profile(o, &p),
        None => {
            o.raw("null");
        }
    }
}

/// `reader.profile.mass_profile`: how precisely m/z values are read, from the analyzer and resolving power of a group of scans.
fn mass_profile(scans: &[&Scan]) -> Profile {
    let low = |an: &str| Profile {
        hr: false,
        an: an.to_string(),
        dec: 1,
        tol: 0.5,
        unit: "Da",
    };
    if scans.is_empty() {
        return low("?");
    }
    let mut counts: Vec<(&str, usize)> = vec![];
    for s in scans {
        let a = s.an.as_deref().filter(|a| !a.is_empty()).unwrap_or("?");
        match counts.iter_mut().find(|(k, _)| *k == a) {
            Some(c) => c.1 += 1,
            None => counts.push((a, 1)),
        }
    }
    let mut best = 0;
    for (i, c) in counts.iter().enumerate() {
        if c.1 > counts[best].1 {
            best = i;
        }
    }
    let an = counts[best].0;
    if let Some(p) = profile_of(an) {
        return p;
    }
    if an == "?" {
        let mut res: Vec<f64> = scans
            .iter()
            .filter_map(|s| s.res)
            .filter(|r| *r != 0.0)
            .collect();
        crate::sortc::by(&mut res, f64::total_cmp);
        if !res.is_empty() && res[res.len() / 2] >= 10000.0 {
            return Profile {
                hr: true,
                an: an.to_string(),
                dec: 4,
                tol: 10.0,
                unit: "ppm",
            };
        }
    }
    low(an)
}

/// The analyzer `Item.profile(level)["an"]` of the survey or of the product-ion scans (the most frequent one, `?` when unknown).
pub fn group_an(scans: &[Scan], survey: bool) -> String {
    let g: Vec<&Scan> = scans.iter().filter(|s| (s.level == 1) == survey).collect();
    mass_profile(&g).an
}

/// True when the scans of the survey (`survey`) or of the product ions are read as high resolution (`Item.profile(level)["hr"]`).
pub fn group_is_hr(scans: &[Scan], survey: bool) -> bool {
    let g: Vec<&Scan> = scans.iter().filter(|s| (s.level == 1) == survey).collect();
    mass_profile(&g).hr
}

/// The same for the scans of one level: the MS2 and the MS3 of a run can come from two analyzers.
pub(crate) fn level_is_hr(scans: &[Scan], level: u8) -> bool {
    let g: Vec<&Scan> = scans.iter().filter(|s| s.level == level).collect();
    mass_profile(&g).hr
}

/// `Item.profile(level, hr)` of the survey scans (`survey`) or of the product ions: whether they are read as high resolution (`on`), the decimals
/// of their m/z and the tolerance in ppm. `hr` = false (the page switched high resolution off) gives the low-resolution profile.
pub struct HrProfile {
    pub on: bool,
    pub dec: usize,
    pub ppm: f64,
}

pub fn hr_profile(scans: &[Scan], survey: bool, hr: bool) -> HrProfile {
    let g: Vec<&Scan> = scans.iter().filter(|s| (s.level == 1) == survey).collect();
    let p = if hr {
        mass_profile(&g)
    } else {
        mass_profile(&[])
    };
    HrProfile {
        on: p.hr,
        dec: p.dec as usize,
        ppm: if p.unit == "ppm" { p.tol } else { 0.0 },
    }
}

pub(crate) fn median(v: &mut [f64]) -> Option<f64> {
    (!v.is_empty()).then(|| crate::signal::median_or_in(v, f64::NAN))
}

/// A (precursor, CE) key of `ms2_exps` and its count.
type KeyCount = ((Option<f64>, Option<f64>), usize);

/// The bits of a key of `ms2_exps`, equal when the precursors are `==` and the energies are one (`cespread::cell`): -0.0 is 0.0; `None` for a NaN, which equals nothing.
fn same_key((p, ce): (Option<f64>, Option<f64>)) -> Option<(Option<u64>, Option<u64>)> {
    let b = |x: Option<f64>| match x {
        Some(v) if v.is_nan() => None,
        Some(v) => Some(Some(if v == 0.0 { 0 } else { v.to_bits() })),
        None => Some(None),
    };
    Some((b(p)?, b(ce.map(cell))?))
}

/// The (precursor, CE) keys of the MS2 scans and their counts, in the order each key is first seen; a map finds the key (a DDA run has thousands of
/// precursors: a scan of the list for each was quadratic).
fn count_keys(ms2: &[&Scan]) -> Vec<KeyCount> {
    let mut cnt: Vec<KeyCount> = vec![];
    let mut at: std::collections::HashMap<(Option<u64>, Option<u64>), usize> =
        std::collections::HashMap::new();
    for s in ms2 {
        let k = (
            s.precursor.filter(|p| *p != 0.0).map(|p| round(p, 1)),
            s.collision_energy,
        );
        match same_key(k).and_then(|b| at.get(&b).copied()) {
            Some(i) => cnt[i].1 += 1,
            None => {
                if let Some(b) = same_key(k) {
                    at.insert(b, cnt.len());
                }
                cnt.push((k, 1));
            }
        }
    }
    cnt
}

pub(crate) fn ms2_exps(ms2: &[&Scan]) -> Vec<(Option<f64>, Option<f64>, usize)> {
    let mut cnt = count_keys(ms2);
    let key = |k: &(Option<f64>, Option<f64>)| (k.0.unwrap_or(0.0), k.1.unwrap_or(0.0));
    crate::sortc::slice_by(&mut cnt, |a, b| {
        key(&a.0)
            .0
            .total_cmp(&key(&b.0).0)
            .then(key(&a.0).1.total_cmp(&key(&b.0).1))
    });
    let mut precs: Vec<Option<u64>> = cnt.iter().map(|(k, _)| k.0.map(f64::to_bits)).collect();
    crate::sortc::slice_ord(&mut precs);
    precs.dedup();
    if precs.len() <= 8 {
        return cnt.into_iter().map(|((p, ce), n)| (p, ce, n)).collect();
    }
    struct G {
        lo: Option<f64>,
        ce: Option<f64>,
        n: usize,
        votes: Vec<(Option<f64>, usize)>,
    }
    let mut groups: Vec<G> = vec![];
    for ((pr, ce), n) in cnt {
        match groups.last_mut() {
            Some(g)
                if pr.is_some()
                    && g.lo.is_some()
                    && pr.unwrap() - g.lo.unwrap() <= 0.5
                    && one_energy(g.ce, ce) =>
            {
                g.n += n;
                match g.votes.iter_mut().find(|v| v.0 == pr) {
                    Some(v) => v.1 += n,
                    None => g.votes.push((pr, n)),
                }
            }
            _ => groups.push(G {
                lo: pr,
                ce,
                n,
                votes: vec![(pr, n)],
            }),
        }
    }
    groups
        .into_iter()
        .map(|g| {
            let mut b = 0;
            for (i, v) in g.votes.iter().enumerate() {
                if v.1 > g.votes[b].1 {
                    b = i;
                }
            }
            (g.votes[b].0, g.ce, g.n)
        })
        .collect()
}

fn opt_str(o: &mut Out, v: &Option<String>) {
    match v {
        Some(s) => o.str(s),
        None => o.raw("null"),
    };
}

/// The sample-table fields of an item, with which its JSON begins.
fn write_meta(o: &mut Out, meta: &Meta) {
    o.raw("{\"file\":")
        .str(&meta.file)
        .raw(",\"label\":")
        .str(&meta.label)
        .raw(",\"sha256\":")
        .str(&meta.sha256)
        .raw(",\"time\":")
        .opt(meta.time);
    o.raw(",\"type\":")
        .str(&meta.typ)
        .raw(",\"conc\":")
        .opt(meta.conc)
        .raw(",\"cunit\":");
    opt_str(o, &meta.cunit);
    o.raw(",\"rep\":");
    opt_str(o, &meta.rep);
}

/// The MSn level the page shows and the m/z range of the MS1 scans and of the product ions of an item.
type Ranges = (Option<u8>, Option<(f64, f64)>, Option<(f64, f64)>);

fn ranges<R: ReadAt>(idx: &mut Index<R>, part: Option<&Part>) -> Result<Ranges> {
    let has1 = idx.scans.iter().any(|s| matches(s, part) && s.level == 1);
    // the MSn level the page shows: MS2 when the file has it, else the first deeper level (an MS3-only file has no MS2 scans)
    let msn_level = idx
        .scans
        .iter()
        .filter(|s| matches(s, part) && s.level >= 2)
        .map(|s| s.level)
        .min();
    let pol = part.and_then(|p| p.pol).filter(|p| *p == 1 || *p == -1);
    let mut ranges = [None, None];
    for (i, (level, present)) in [(1u8, has1), (msn_level.unwrap_or(2), msn_level.is_some())]
        .into_iter()
        .enumerate()
    {
        if present && let Some(si) = idx.section_of(level, pol) {
            ranges[i] = idx.mz_range(si)?;
        }
    }
    Ok((msn_level, ranges[0], ranges[1]))
}

/// The time and the precursor of each product-ion scan of a part.
fn write_events(o: &mut Out, ms2: &[&Scan], untimed: bool) {
    o.raw(",\"ms2_events\":[");
    for (i, s) in ms2.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" })
            .raw("[")
            .num(if untimed { f64::NAN } else { round(s.rt, 4) })
            .raw(",")
            .opt(s.precursor.filter(|p| *p != 0.0).map(|p| round(p, 1)))
            .raw("]");
    }
    o.raw("]");
}

/// The first and last time of the scans of an item and their polarity; without scans, those of its chromatograms.
fn span(sc: &[&Scan], facts: &Facts) -> (f64, f64, String) {
    if sc.is_empty() {
        let (a, b) = facts
            .srm_rt
            .or_else(|| crate::itemroutes::chrom_rt(facts))
            .unwrap_or((0.0, 0.0));
        return (a, b, facts.header_polarity.clone());
    }
    let (rt_min, rt_max) = sc
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), s| {
            (a.min(s.rt), b.max(s.rt))
        });
    let mut pols: Vec<i8> = sc.iter().map(|s| s.polarity).filter(|p| *p != 0).collect();
    crate::sortc::slice_ord(&mut pols);
    pols.dedup();
    let polarity = match pols.as_slice() {
        [1] => "positive",
        [-1] => "negative",
        [] => "unknown",
        _ => "mixed",
    }
    .to_string();
    (rt_min, rt_max, polarity)
}

/// The polarity of an item and, when it has both, the scans of each.
fn write_polarity(o: &mut Out, polarity: &str, sc: &[&Scan]) {
    o.raw(",\"polarity\":").str(polarity);
    let of_sign = |sign: i8| sc.iter().filter(|s| s.polarity == sign).count() as i64;
    let (up, down) = (of_sign(1), of_sign(-1));
    if up > 0 && down > 0 {
        o.raw(",\"polarity_scans\":{\"positive\":").int(up);
        o.raw(",\"negative\":").int(down).raw("}");
    }
}

/// Profile or centroid spectra, or both.
fn signal(sc: &[&Scan]) -> &'static str {
    match sc.iter().filter(|s| s.profile).count() {
        0 => "centroid",
        n if n == sc.len() => "profile",
        _ => "mixed",
    }
}

/// The maker's names of the experiment (EMS, Q1 MS, Full ms2...): of the level the kind is about, none for MRM.
fn write_names(o: &mut Out, kind: &str, sc: &[&Scan]) {
    let surveys_only = sc.iter().all(|s| s.level == 1);
    let (lo, hi) = match kind {
        "full" => (1, 1),
        "infusion" if surveys_only => (1, 1),
        "mrm" | "pda" | "analog" | "empty" => (1, 0),
        _ => (2, u8::MAX),
    };
    let named = crate::scanname::names(sc.iter().copied().filter(|s| (lo..=hi).contains(&s.level)));
    for (i, n) in named.iter().enumerate() {
        o.raw(if i > 0 { "," } else { "" }).str(n);
    }
}

/// The traces of the file give the place of its points (an MRM run of an imaging source).
fn stage(f: &Facts) -> bool {
    crate::ion_image::has_stage(f.analog.iter().map(|a| a.id.as_str()))
}

/// The JSON of one item as `Session.info()` lists it.
pub fn item_info<R: ReadAt>(
    idx: &mut Index<R>,
    facts: &Facts,
    meta: &Meta,
    part: Option<&Part>,
) -> Result<String> {
    let whole = Whole::of(&idx.scans, facts, &meta.file);
    item_of(idx, facts, meta, part, &whole)
}

/// The retention times and the m/z ranges of the survey (`r1`) and of the product ions (`r2`).
fn write_axes(o: &mut Out, rt: (f64, f64), r1: Option<(f64, f64)>, r2: Option<(f64, f64)>) {
    o.raw(",\"rt_min\":")
        .num(rt.0)
        .raw(",\"rt_max\":")
        .num(rt.1);
    o.raw(",\"mz_min\":")
        .opt(r1.map(|r| r.0))
        .raw(",\"mz_max\":")
        .opt(r1.map(|r| r.1))
        .raw(",\"mz2_min\":")
        .opt(r2.map(|r| r.0))
        .raw(",\"mz2_max\":")
        .opt(r2.map(|r| r.1));
}

/// `item_info` of a file whose `Whole` is known: the parts of a mixed file share one.
pub(crate) fn item_of<R: ReadAt>(
    idx: &mut Index<R>,
    facts: &Facts,
    meta: &Meta,
    part: Option<&Part>,
    whole: &Whole,
) -> Result<String> {
    let (msn_level, r1, r2) = ranges(idx, part)?;
    let sc: Vec<&Scan> = idx.scans.iter().filter(|s| matches(s, part)).collect();
    let ms2: Vec<&Scan> = sc.iter().copied().filter(|s| s.level >= 2).collect();
    let (mut rt_min, mut rt_max, polarity) = span(&sc, facts);
    let precs = crate::acquisition::distinct(
        ms2.iter()
            .filter_map(|s| s.precursor.filter(|p| *p != 0.0))
            .map(|p| round(p, 1)),
    );
    let kind = match part {
        Some(p) => match p.mode {
            "ms1" => "full",
            "ms2" => "ms2",
            _ => "mrm",
        },
        None => whole.kind(facts),
    };
    let mut o = Out::default();
    write_meta(&mut o, meta);
    o.raw(",\"scans\":")
        .int(sc.len() as i64)
        .raw(",\"ms1\":")
        .int(sc.iter().filter(|s| s.level == 1).count() as i64)
        .raw(",\"ms2\":")
        .int(ms2.len() as i64);
    let untimed = !sc.is_empty() && idx.no_times();
    if untimed {
        o.raw(",\"no_times\":true");
        (rt_min, rt_max) = (f64::NAN, f64::NAN);
    }
    // an imaging run: `/api/ionimage` has a picture of its ions or transitions
    if idx.run.get("pixels").is_some() || (kind == "mrm" && stage(facts)) {
        o.raw(",\"pixels\":true");
    }
    write_axes(&mut o, (rt_min, rt_max), r1, r2);
    write_polarity(&mut o, &polarity, &sc);
    o.raw(",\"precursors\":")
        .floats(&precs)
        .raw(",\"spectrum_mode\":")
        .str(signal(&sc))
        .raw(",\"ms2_exps\":[");
    crate::cespread::write_ms2_exps(&mut o, &ms2);
    o.raw("]");
    if let [Some(l)] = shifts(&ms2)[..] {
        o.raw(",\"shift\":").num(l);
    }
    o.raw(",\"chromatograms\":")
        .int(facts.n_chromatograms)
        .raw(",\"kind\":")
        .str(kind)
        .raw(",\"scan_names\":[");
    write_names(&mut o, kind, &sc);
    o.raw("],\"msn_level\":")
        .raw(&msn_level.map_or("null".into(), |l| l.to_string()))
        .raw(",\"srm\":")
        .int(facts.srm as i64)
        .raw(",\"pda\":")
        .raw(if facts.pda { "true" } else { "false" });
    crate::itemroutes::write_analog_json(&mut o, facts);
    whole.json(&mut o, facts, &idx.run, kind, part.and_then(|p| p.kind));
    if let Some(p) = part {
        o.raw(",\"part\":").str(&p.tag);
        if p.mode == "ms2" {
            write_events(&mut o, &ms2, untimed);
        }
    }
    o.raw("}");
    Ok(o.0)
}

#[cfg(test)]
#[path = "iteminfo_tests.rs"]
mod tests;
