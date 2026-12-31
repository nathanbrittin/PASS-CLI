//! What two sources of the same count of a folder do not agree on, as notices of `open`: the channels of a SIR/MRM function (`_FUNCTNS.INF` against the records per scan of
//! the IDX, and scans with fewer records than the others), the functions (`_extern.inf` against `_FUNCTNS.INF`), scans past a DAT cut short, an IDX cut short and a
//! missing `_HEADER.TXT`.
//! Nothing is guessed: the notice names what is absent. `losses` counts the scans of the index that are not read, with the key of the cause (`Reader::losses`).

use super::inf::{Extern, WatersHeader};
use super::load::Fun;
use mzlab_core::readers::{Losses, MEMBER_MISSING, RECORD_WIDTH, TRUNCATED, WATERS_DAMAGED};

const KEY: &str = "meta.notDecoded";

/// Scans of the index past the end of a DAT cut short (the rows of a function without its DAT are a missing member, not a cut).
pub(super) fn cut(funs: &[Fun]) -> usize {
    funs.iter().filter(|f| f.dat.is_some()).map(|f| f.cut).sum()
}

/// Scans of a damaged block of the index of function `f`.
fn holes(f: &Fun) -> usize {
    f.righe.iter().filter(|r| r.hole()).count()
}

/// The scans of sample `c` the index lists and the `n` read: past the end of a DAT cut short, of a function without its DAT, of one whose record
/// width is not decoded, and the `damaged` ones (scans with a record no acquisition writes, functions past a cut `_FUNCTNS.INF`) with the rows of a
/// damaged block of an index, of the functions left out whole and the damaged scans of the channels. The cause is the one of the most scans (the first of that order on a tie).
/// The scans of a SIR/MRM function make chromatograms, not spectra: a folder without mass spectra counts them as cycles, read ones included.
pub(super) fn losses(funs: &[Fun], c: usize, n: usize, damaged: usize) -> Losses {
    if c != 0 {
        return Losses::complete(n);
    }
    // every row of a function without its DAT lies past its (empty) end: `cut` holds the ones `cuts` set to 0 records
    let rows = |f: &Fun| f.cut + f.righe.iter().filter(|r| r.count > 0).count();
    let gone = funs.iter().filter(|f| f.dat.is_none()).map(rows).sum();
    let width = funs.iter().filter(|f| f.dat.is_some() && !f.decoded());
    // an IDX cut short loses at least the scan of its cut row, or the records the DAT holds past its last row
    let idx_cut = funs.iter().filter(|f| f.idx_cut).count();
    let parts = [
        (cut(funs) + idx_cut, TRUNCATED),
        (gone, MEMBER_MISSING),
        (width.map(rows).sum(), RECORD_WIDTH),
        (
            damaged
                + funs
                    .iter()
                    .map(|f| f.left_out.unwrap_or(0) + f.bad_visits + holes(f))
                    .sum::<usize>(),
            WATERS_DAMAGED,
        ),
    ];
    let lost: usize = parts.iter().map(|p| p.0).sum();
    let cause = parts
        .iter()
        .rev()
        .max_by_key(|p| p.0)
        .map_or(TRUNCATED, |p| p.1);
    let has_spectra = funs
        .iter()
        .any(|f| f.f.scanning() && (rows(f) > 0 || f.idx_cut || f.left_out.is_some()));
    if !has_spectra && lost > 0 && funs.iter().any(|f| f.f.mirato()) {
        let read: usize = funs
            .iter()
            .filter(|f| f.f.mirato() && f.dat.is_some() && f.decoded())
            .map(|f| f.righe.iter().filter(|r| r.count > 0).count() - f.bad_visits)
            .sum();
        return Losses::of(read + lost, read, cause).in_cycles();
    }
    Losses::of(n + lost, n, cause)
}

/// What the channel counts of a SIR/MRM function do not agree on: scans of the index with fewer records than the others, and the channels of `_FUNCTNS.INF`
/// against the records per scan of the index (two sources of the same number).
fn channel_notes(f: &Fun) -> Vec<String> {
    let rows: Vec<_> = f.righe.iter().filter(|r| r.count > 0).collect();
    let n = rows.iter().map(|r| r.count as usize).max().unwrap_or(0);
    let (k, short) = (
        f.f.indice,
        rows.iter().filter(|r| (r.count as usize) < n).count(),
    );
    let mut v = Vec::new();
    if short > 0 {
        v.push(format!(
            "function {k}: {short} of {} scans with fewer than {n} channels",
            rows.len()
        ));
    }
    let chans = f.f.channels();
    let inf = chans.len();
    if n > 0 && inf != n {
        v.push(format!(
            "function {k}: {inf} channels in _FUNCTNS.INF, {n} in _FUNC{k:03}.IDX"
        ));
    }
    // a blank end of the record: every transition has a product
    let no_q3 = chans.iter().filter(|c| c.0 > 0.0 && c.1 == 0.0).count();
    if no_q3 > 0 && n > 0 {
        v.push(format!(
            "function {k}: {no_q3} channels without Q3 in _FUNCTNS.INF"
        ));
    }
    let bad_mz = chans
        .iter()
        .filter(|&&(q1, q3, _)| {
            !q1.is_finite() || q1 < 0.5 || !q3.is_finite() || (q3 != 0.0 && q3 < 0.5)
        })
        .count();
    if bad_mz > 0 {
        v.push(format!(
            "function {k}: {bad_mz} channels with invalid m/z in _FUNCTNS.INF"
        ));
    }
    v
}

/// The scanning functions without their line in `header`: MassLynx writes one for each function, so the header was cut at the end of a line.
fn uncalibrated(funs: &[Fun], header: &WatersHeader) -> Vec<String> {
    let raw = |f: &&Fun| f.cod.is_some() && f.righe.iter().any(|r| r.count > 0 && !r.calibrated());
    let lines = funs.iter().filter(raw).map(|f| f.f.indice);
    lines
        .filter(|k| header.get(&format!("Cal Function {k}")).is_none())
        .map(|k| {
            format!("function {k}: no calibration line in _HEADER.TXT, m/z without the calibration polynomial")
        })
        .collect()
}

/// The notices of folder `name`, as (key, where).
pub(super) fn notes(
    name: &str,
    funs: &[Fun],
    ext: &Extern,
    header: Option<&WatersHeader>,
) -> Vec<(String, String)> {
    let mut v: Vec<String> = funs
        .iter()
        .filter(|f| f.f.mirato())
        .flat_map(channel_notes)
        .collect();
    // scans of the index past the end of a DAT cut short are not read: how many, and in which function
    v.extend(
        funs.iter()
            .filter(|f| f.cut > 0 && f.dat.is_some())
            .map(|f| {
                let k = f.f.indice;
                format!(
                    "function {k}: {} of {} scans past the end of _FUNC{k:03}.DAT",
                    f.cut,
                    f.righe.len()
                )
            }),
    );
    // a damaged block of the IDX: the rows around it are read
    v.extend(funs.iter().filter(|f| holes(f) > 0).map(|f| {
        let k = f.f.indice;
        format!(
            "function {k}: {} of {} scans damaged in _FUNC{k:03}.IDX, left out",
            holes(f),
            f.righe.len()
        )
    }));
    // an IDX cut short: its whole rows are read, the scans past them are not in the folder any more
    v.extend(funs.iter().filter(|f| f.idx_cut).map(|f| {
        let k = f.f.indice;
        format!(
            "function {k}: _FUNC{k:03}.IDX cut short, {} whole scans read, the rest left out",
            f.righe.len()
        )
    }));
    // a function `_extern.inf` describes past the end of `_FUNCTNS.INF` is named; it has no data to read
    let past: Vec<String> = ext
        .funzioni
        .keys()
        .filter(|&&k| k as usize > funs.len())
        .map(u32::to_string)
        .collect();
    if !past.is_empty() {
        v.push(format!(
            "function {} in _extern.inf, {} in _FUNCTNS.INF",
            past.join(", "),
            funs.len()
        ));
    }
    // without `_HEADER.TXT` there is no calibration polynomial: the m/z of a scanning function are the uncalibrated ones of the DAT
    if header.is_none() && funs.iter().any(|f| f.cod.is_some()) {
        v.push("_HEADER.TXT missing: m/z without the calibration polynomial".into());
    }
    v.extend(header.map_or(Vec::new(), |h| uncalibrated(funs, h)));
    let mut out: Vec<(String, String)> = v
        .into_iter()
        .map(|a| (KEY.to_string(), format!("{name}: {a}")))
        .collect();
    out.extend(
        funs.iter()
            .flat_map(|f| super::idx::mark_notes(name, f.f.indice, &f.righe)),
    );
    // SONAR stores its quadrupole positions as drift bins: its functions are read summed over them
    if funs.iter().any(|f| f.ext.sonar) {
        out.push((
            KEY.to_string(),
            format!("{name}: SONAR quadrupole position"),
        ));
    }
    out
}
