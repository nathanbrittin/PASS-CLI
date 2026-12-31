//! The acquisition kind of the plain MSn scans of a file (DIA, PRM, DDA or plain MS2) and the rule that decided it, from the scan table alone.
//! DIA: windows that cycle (a centre seen at least 3 times, most centres over half the run if the scans are tied to a survey) and are wide (>= 5 m/z) or tile the range (centres no further apart than 1.5 widths) or come at a constant step (a file that states no width); wide
//! windows that tile the range, or as wide as MSe (>= 50 m/z), are DIA in an excerpt of a cycle too;
//! PRM: a fixed precursor list cycling over the run (level 2, >= 2 centres or one in 20 scans, 5 scans per centre, each centre spread over half the run), or a list
//! where each precursor has its own time window, when the Thermo filters say that no scan was picked from a survey scan (no flag `d`);
//! DDA: every MSn scan is tied to a survey scan, but for the first ones of a run cut in time (the Thermo data-dependent flag `d` of the filter on every scan wins over the DIA look of a dense run and the PRM look of a sparse one). The reason is a stable code a person or an agent can read in `file info` (`acq_why`).
//! SRM scans of a triple quadrupole are not product-ion scans, so they get no name here (their cycling list is not PRM).

use crate::idxread::Scan;

/// A window at least this wide (m/z) is a DIA window.
pub const DIA_WIDTH: f64 = 5.0;
/// Narrower DIA: at least this many distinct centres, no further apart than this many widths.
const TILED_CENTRES: usize = 8;
const TILED_GAP: f64 = 1.5;
/// A window this wide (m/z) isolates no single ion: MSe, AIF or a wide DIA, however few cycles the file holds.
const ALL_IONS_WIDTH: f64 = 50.0;
/// A PRM list: scans per centre, and the share of the run each centre must span.
const PRM_SCANS: f64 = 5.0;
const PRM_SPAN: f64 = 0.5;
/// One ion alone in this many scans is the ion of the method (a triple quadrupole's product-ion scan beside its full scan): picking from the survey
/// scans gives more than one.
const ONE_ION_SCANS: usize = 20;

/// Yes when a window of this width (m/z) is a DIA one (a width computed from two edges may miss the round number by a rounding).
pub fn dia_wide(width: f64) -> bool {
    width >= DIA_WIDTH - 1e-3
}

/// A selected-reaction scan: the filter says `SRM`.
pub fn is_srm(s: &Scan) -> bool {
    s.filter
        .split_whitespace()
        .any(|w| w.eq_ignore_ascii_case("srm"))
}

/// An ordinary product-ion scan: no scan type of its own and not SRM.
pub fn is_plain(s: &Scan) -> bool {
    s.kind_name().is_none() && !is_srm(s)
}

/// A Thermo scan filter with the data-dependent flag (`FTMS + p ESI d Full ms2 ...`): the instrument says this scan was picked from a survey scan.
fn data_dependent(s: &Scan) -> bool {
    s.filter.split_whitespace().any(|w| w == "d")
}

/// A Thermo scan filter without that flag: the method asked for this precursor. Another maker's scan has no such filter and states nothing.
fn stated_target(s: &Scan) -> bool {
    let analyzer = |w: &str| matches!(w, "FTMS" | "ITMS" | "ASTMS");
    s.filter.split_whitespace().next().is_some_and(analyzer) && !data_dependent(s)
}

/// The scans go from one precursor to another more often than they stay: a list measured in turns, not one ion after the other.
pub fn in_turns(sc2: &[&Scan]) -> bool {
    let nominal = |s: &Scan| s.precursor.map(|p| (p * 10.0).round() as i64);
    let changes = sc2.windows(2).filter(|w| nominal(w[0]) != nominal(w[1]));
    changes.count() * 2 > sc2.len()
}

/// Centres (rounded to 0.1) of the windows, one per scan, and the number of distinct ones.
fn centres<'a>(sc2: &'a [&Scan]) -> impl Iterator<Item = f64> + 'a {
    sc2.iter()
        .filter_map(|s| s.iso)
        .map(|(lo, hi)| ((lo + hi) / 2.0 * 10.0).round() / 10.0)
}

/// The distinct values, sorted. A run can repeat a few of them a million times: the list is cut to the distinct ones each time it doubles.
/// No `HashSet`: its code would weigh 3 kB in each .wasm module that classifies a run.
pub(crate) fn distinct(values: impl Iterator<Item = f64>) -> Vec<f64> {
    let mut v = Vec::new();
    let mut full = 4096;
    for x in values {
        v.push(x);
        if v.len() == full {
            cut(&mut v);
            full = (2 * v.len()).max(4096);
        }
    }
    cut(&mut v);
    v
}

fn cut(v: &mut Vec<f64>) {
    crate::sortc::by(v, f64::total_cmp);
    v.dedup();
}

/// The scans grouped by `key` (m/z in tenths), as `(first time, last time, scans)`; a scan without a key is left out.
type Seen = Vec<(i64, (f64, f64, usize))>;
fn seen(sc2: &[&Scan], key: fn(&Scan) -> Option<f64>) -> Seen {
    let mut by = Seen::new();
    for s in sc2 {
        let Some(k) = key(s) else { continue };
        let cell = (k * 10.0).round() as i64;
        let i = by.partition_point(|g| g.0 < cell);
        if by.get(i).is_none_or(|g| g.0 != cell) {
            by.insert(i, (cell, (s.rt, s.rt, 0)));
        }
        let e = &mut by[i].1;
        (e.0, e.1, e.2) = (e.0.min(s.rt), e.1.max(s.rt), e.2 + 1);
    }
    by
}

/// Most of the groups are seen over at least half of the run: the method asks for them, an ion of the sample comes and goes.
fn over_the_run(by: &Seen) -> bool {
    let (lo, hi) = by
        .iter()
        .map(|(_, g)| g)
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), g| {
            (a.min(g.0), b.max(g.1))
        });
    let long = by.iter().filter(|(_, g)| g.1 - g.0 >= PRM_SPAN * (hi - lo));
    long.count() * 2 > by.len()
}

/// A fixed precursor list cycling over the whole run: MS2 only, several precursors (or one in many scans), each seen often and spread over the run.
pub fn cycling(sc2: &[&Scan]) -> bool {
    let key = |s: &Scan| s.precursor.filter(|p| *p != 0.0);
    if sc2.is_empty() || sc2.iter().any(|s| s.level != 2 || key(s).is_none()) {
        return false;
    }
    let by = seen(sc2, key);
    (by.len() >= 2 || sc2.len() >= ONE_ION_SCANS)
        && sc2.len() as f64 / by.len() as f64 >= PRM_SCANS
        && over_the_run(&by)
}

/// The windows of a run tied to a survey scan follow the ions of the sample: each centre comes back for a while and is gone. A Q-TOF isolates 4 to
/// 8 m/z around the ion it picked, as wide as the windows of a DIA method, whose centres last the whole run.
fn picked_windows(sc2: &[&Scan]) -> bool {
    !over_the_run(&seen(sc2, |s| s.iso.map(|(lo, hi)| (lo + hi) / 2.0)))
}

/// Every scan is tied to a survey scan. The first ones may have lost theirs: a run cut in time (msconvert `scanTime`) starts between a survey and
/// its MS2, and two such scans made a DDA run a precursor list.
pub(crate) fn tied(sc: &[&Scan]) -> bool {
    let cut = sc.iter().take_while(|s| s.parent.is_none()).count();
    cut * 2 < sc.len() && sc[cut..].iter().all(|s| s.parent.is_some())
}

/// Centres at a constant step, a DIA method apart: its windows, when the file does not state their width. A target list is never so regular.
fn comb(uniq: &[f64]) -> bool {
    if uniq.len() < TILED_CENTRES {
        return false;
    }
    let mut steps: Vec<f64> = uniq.windows(2).map(|w| w[1] - w[0]).collect();
    let step = crate::iteminfo::median(&mut steps).unwrap_or(0.0);
    dia_wide(step) && steps.iter().all(|s| (s - step).abs() <= 0.1 * step)
}

/// `(mode, reason)` of the plain MS2+ scans; `survey` = the file has MS1 scans. `None` when there are no windows to judge (AIF) and the scans are not MSe.
pub fn classify(survey: bool, sc2: &[&Scan]) -> Option<(&'static str, &'static str)> {
    let wins: Vec<(f64, f64)> = sc2.iter().filter_map(|s| s.iso).collect();
    if wins.is_empty() {
        // the high-energy function of a Waters folder fragments the whole range at every cycle: no window, but no precursor chosen either
        let mse = |s: &&Scan| s.filter.split_whitespace().any(|w| w == "MSe");
        return (survey && !sc2.is_empty() && sc2.iter().all(mse))
            .then_some(("DIA", "mse_whole_range"));
    }
    let mut widths: Vec<f64> = wins.iter().map(|(lo, hi)| hi - lo).collect();
    let width = crate::iteminfo::median(&mut widths).unwrap_or(0.0);
    let uniq = distinct(centres(sc2));
    let per = wins.len() as f64 / uniq.len().max(1) as f64;
    let tiled = uniq.len() >= TILED_CENTRES
        && uniq
            .windows(2)
            .all(|w| w[1] - w[0] <= TILED_GAP * width.max(0.1));
    let linked = survey && tied(sc2);
    // a dense DDA run can tile the mass range like DIA windows: the instrument's data-dependent flag on every scan settles it first
    if linked && sc2.iter().all(|s| data_dependent(s)) {
        return Some(("DDA", "tied_to_survey"));
    }
    // an excerpt of one or two cycles is still DIA when its wide windows tile the range
    let cycle = || per >= 3.0 && !(linked && picked_windows(sc2));
    if width >= ALL_IONS_WIDTH || dia_wide(width) && (tiled || cycle()) {
        return Some(("DIA", "wide_windows_cycling"));
    }
    if per >= 3.0 && (tiled || cycle() && comb(&uniq)) {
        return Some(("DIA", "tiled_windows_cycling"));
    }
    if linked {
        // without the flag, a sparse DDA run (the same few ions picked every cycle) looks like a precursor list
        // a list with a time window for each precursor does not cycle over the run: there the filters tell it from DDA
        let listed = || per >= PRM_SCANS && sc2.iter().all(|s| s.level == 2 && stated_target(s));
        return Some(if cycling(sc2) || listed() {
            ("PRM", "precursor_list_cycling")
        } else {
            ("DDA", "tied_to_survey")
        });
    }
    if per >= PRM_SCANS && sc2.iter().all(|s| s.level == 2) {
        return Some(("PRM", "precursor_list_cycling"));
    }
    Some(("MS2", "no_rule"))
}

/// `(why, dda)` of a file from its physical MS1 and MS2+ scans: the rule that named the plain MS2 kind, and whether the MS2 scans are DDA (all tied
/// to a survey scan and not a DIA or PRM run, which are tied to it too).
pub fn of_file(phys1: &[&Scan], phys2: &[&Scan]) -> (Option<(&'static str, &'static str)>, bool) {
    // the lock-mass function calibrates the instrument: it says nothing about how the sample was acquired
    let all2 = phys2.len();
    let phys2: Vec<&Scan> = phys2.iter().copied().filter(|s| !s.is_lock()).collect();
    if phys2.is_empty() && all2 > 0 {
        return (
            Some((crate::idxread::LOCK, "sparse_full_range_function")),
            false,
        );
    }
    let plain: Vec<&Scan> = phys2
        .iter()
        .copied()
        .filter(|s| is_plain(s) && s.level == 2)
        .collect();
    let why = if plain.len() == phys2.len() {
        classify(!phys1.is_empty(), &plain)
    } else {
        None
    };
    // all ions fragmented together: a scan without a window was picked by nothing, though a survey comes before it
    let picked = why.is_some() || plain.len() < phys2.len();
    let linked = !phys1.is_empty() && picked && tied(&phys2);
    (why, linked && !matches!(why, Some(("DIA" | "PRM", _))))
}

/// The acquisition mode of an item, one word the same for every maker, for the side list and `file items`: `full`, `sim`, `dda`, `dia`, `prm`,
/// `mrm`, `ms2` (product ion, EPI), `scan` (precursor ion, neutral loss or gain), `msn`, `infusion`, `uv`, `analog`, `empty`.
/// From the item's `kind`, the file's `dda`, its `acq` list, whether every MS1 scan is SIM and whether its MS2 scans are high resolution; a DDA, DIA
/// or PRM file has one mode for all its parts. PRM is a high-resolution technique: a cycling precursor list on a triple quadrupole is a product-ion scan.
/// Scans with no isolation window (`AIF`) stay `ms2`.
pub fn mode(kind: &str, dda: bool, acq: &[&str], sim_only: bool, hr2: bool) -> &'static str {
    let has = |c: &str| acq.contains(&c);
    match kind {
        "mrm" => "mrm",
        "infusion" => "infusion",
        "pda" => "uv",
        "analog" => "analog",
        "full" | "ms2" if dda => "dda",
        "full" | "ms2" if has("DIA") => "dia",
        "full" | "ms2" if has("PRM") && hr2 => "prm",
        "full" if sim_only => "sim",
        "full" => "full",
        "ms2" if has("PREC") || has("NL") || has("NG") => "scan",
        "ms2" if has("MSn") || has("MS3") => "msn",
        "ms2" => "ms2",
        _ => "empty",
    }
}

/// `"acq_why":{mode, reason}` of the file info, `null` when no rule applied.
pub fn why_json(o: &mut crate::json::Out, why: Option<(&str, &str)>) {
    o.raw(",\"acq_why\":");
    match why {
        Some((mode, reason)) => o
            .raw("{\"mode\":")
            .str(mode)
            .raw(",\"reason\":")
            .str(reason)
            .raw("}"),
        None => o.raw("null"),
    };
}

#[cfg(test)]
mod tests;
