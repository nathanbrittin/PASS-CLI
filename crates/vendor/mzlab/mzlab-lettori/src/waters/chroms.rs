//! The chromatograms of a folder: the TIC of all the functions (the TICs of the index, merged in the order of time), one SRM (or SIC) per channel of each SIR/MRM function, the TIC of
//! the lock mass function, the place of the stage in an imaging run, and the analog traces of the LC (`analog.rs`).

use super::idx;
use super::load::Fun;
use super::mrm;
use super::reader::WatersReader;
use super::sides::STAGE;
use mzlab_core::error::Result;
use mzlab_core::mzml::{ChromKind, Chromatogram};
use mzlab_core::scantable::{self, place};
use mzlab_core::sortc::slice_by;

const UNITS: &str = "number of detector counts";

/// The id of a channel of an SRM function: `SRM SIC Q1=277.1 Q3=71 ce=34 polarity=negative function=1 offset=0 name=ALA` (a SIR channel: `SIC 277.1 function=… offset=…`).
/// `srm` tells the two apart: see `product`.
/// Q1 and Q3 are the shortest decimals that give back the `f32` of `_FUNCTNS.INF`; `polarity=` only when `_extern.inf` says one, as in the other SRM readers.
fn channel_id(
    f: &Fun,
    j: usize,
    q: Option<(f32, f32)>,
    srm: bool,
    ce: Option<f64>,
    name: &str,
) -> String {
    let mut id = match q {
        Some((q1, q3)) if srm => format!("SRM SIC Q1={q1} Q3={q3}"),
        Some((q1, _)) => format!("SIC {q1}"),
        None => "SRM SIC".to_string(),
    };
    if let Some(ce) = ce.filter(|&x| x > 0.0) {
        id.push_str(&format!(" ce={ce}"));
    }
    match f.polarita {
        0 => {}
        p if p < 0 => id.push_str(" polarity=negative"),
        _ => id.push_str(" polarity=positive"),
    }
    id.push_str(&format!(" function={} offset={j}", f.f.indice));
    if !name.is_empty() {
        id.push_str(&format!(" name={}", name.replace(['\r', '\n'], " ")));
    }
    id
}

/// The `f32` of `_FUNCTNS.INF` as the decimal its label shows (`200.1`, not `200.10000610351562`), so the target m/z and the id agree.
pub(super) fn decimal(x: f32) -> f64 {
    x.to_string().parse().unwrap_or(f64::from(x))
}

/// The chromatograms of one SIR/MRM function and how many of its scans are damaged (`mrm::damaged`), left out of every channel; `None` when its DAT
/// cannot be read as channels.
fn channels(
    l: &mut WatersReader,
    i: usize,
    first_one: usize,
) -> Result<Option<(Vec<Chromatogram>, usize)>> {
    let f = &l.funs[i];
    let (Some(dat), Some(larg)) = (f.dat, f.larg) else {
        return Ok(None);
    };
    if f.dat_len > l.c.limits.byte / 4 || !(larg == 2 || larg == 4) {
        return Ok(None);
    }
    let rows: Vec<_> = f.righe.iter().copied().filter(|r| r.count > 0).collect();
    let n = rows.iter().map(|r| r.count as usize).max().unwrap_or(0);
    l.c.limits
        .ok_entries((n as u64).saturating_mul(rows.len() as u64))?;
    let datum = l.c.read_from(dat, 0, f.dat_len)?;
    let f = &l.funs[i];
    // a channel has a point only in the scans that hold it: a scan with fewer records than channels gives no value, not 0
    let mut col: Vec<(Vec<f64>, Vec<f64>)> = vec![(Vec::new(), Vec::new()); n];
    let mut scans = Vec::with_capacity(rows.len());
    for r in &rows {
        let (o, len) = idx::extension(std::slice::from_ref(r), 0, larg, f.dat_len)?;
        let v = mrm::values(
            &datum[o as usize..(o + len) as usize],
            larg,
            r.count as usize,
        )?;
        scans.push((v, r.tic));
    }
    let bad = mrm::damaged(&scans);
    for (r, (v, _)) in rows
        .iter()
        .zip(scans)
        .zip(&bad)
        .filter_map(|(x, bad)| (!bad).then_some(x))
    {
        for (j, x) in v.into_iter().enumerate() {
            col[j].0.push(f64::from(r.rt));
            col[j].1.push(x);
        }
    }
    let can = f.f.channels();
    // A function with a product unlike its precursor is MRM, so a channel with Q3 = Q1 there is a transition too (a parent
    // that is not fragmented). In a SIR function every Q3 is Q1 or zero.
    let mrm = can.iter().any(|c| c.1 > 0.0 && c.1 != c.0);
    let product = |c: (f32, f32)| c.1 > 0.0 && (mrm || c.1 != c.0);
    let out = col
        .into_iter()
        .enumerate()
        .map(|(j, (time, intensity))| {
            let q = can.get(j).map(|c| (c.0, c.1));
            let ce = f.ee.as_ref().and_then(|t| t.energy(j));
            let name = f.names.get(j).map_or("", String::as_str);
            Chromatogram {
                index: first_one + j,
                id: channel_id(f, j, q, q.is_some_and(product), ce, name),
                kind: if q.is_some_and(product) {
                    ChromKind::Srm
                } else {
                    ChromKind::Sic
                },
                q1: q.map(|c| decimal(c.0)),
                q3: q.filter(|&c| product(c)).map(|c| decimal(c.1)),
                unit: UNITS.into(),
                time,
                intensity,
            }
        })
        .collect();
    Ok(Some((out, bad.iter().filter(|b| **b).count())))
}

/// The TIC of the scans of a set of functions, in the order of time.
fn tic(
    funs: &[Fun],
    keep: &dyn Fn(&Fun) -> bool,
    id: &str,
    kind: ChromKind,
) -> Option<Chromatogram> {
    let mut v: Vec<(f32, f32)> = Vec::new();
    for f in funs.iter().filter(|f| keep(f)) {
        v.extend(f.righe.iter().filter(|r| !r.hole()).map(|r| (r.rt, r.tic)));
    }
    if v.is_empty() {
        return None;
    }
    slice_by(&mut v, |a, b| a.0.total_cmp(&b.0));
    Some(Chromatogram {
        index: 0,
        id: id.into(),
        kind,
        q1: None,
        q3: None,
        unit: UNITS.into(),
        time: v.iter().map(|x| f64::from(x.0)).collect(),
        intensity: v.iter().map(|x| f64::from(x.1)).collect(),
    })
}

/// Where the stage was at each scan of an imaging run (DESI): the columns `Aim X Position` and `Aim Y Position` of the `.STS`, in mm, as two traces of the function.
fn stage(f: &Fun) -> Vec<Chromatogram> {
    let Some(table) = f.sts.as_ref() else {
        return Vec::new();
    };
    let along = |i: usize| {
        let at = |(k, r): (usize, &idx::Row)| {
            let v = table.place(k)?[i];
            (!r.hole()).then(|| (f64::from(r.rt), v))
        };
        let (time, intensity) = f.righe.iter().enumerate().filter_map(at).unzip();
        Chromatogram {
            index: 0,
            id: format!("{} function={}", STAGE[i], f.f.indice),
            kind: ChromKind::Analog,
            q1: None,
            q3: None,
            unit: "mm".into(),
            time,
            intensity,
        }
    };
    let xy = vec![along(0), along(1)];
    if xy[0].time.is_empty() {
        Vec::new()
    } else {
        xy
    }
}

/// The place of scan `r` of an imaging run as its parameters; the lock mass is not a point of the sample.
pub(super) fn place_of(f: &Fun, r: usize) -> Vec<(String, String)> {
    let at = f.sts.as_ref().and_then(|t| t.place(r));
    at.filter(|_| !f.f.riferimento())
        .map_or_else(Vec::new, |[x, y]| place(scantable::STAGE, x, y).to_vec())
}

pub(super) fn all_of_them(l: &mut WatersReader) -> Result<Vec<Chromatogram>> {
    let mut out: Vec<Chromatogram> = Vec::new();
    out.extend(tic(
        &l.funs,
        &|f| !f.f.riferimento() && !f.f.optical(),
        "TIC",
        ChromKind::Tic,
    ));
    for f in l.funs.iter().filter(|f| f.f.riferimento()) {
        let id = format!("lock mass function={} TIC", f.f.indice);
        let one = |g: &Fun| g.f.indice == f.f.indice;
        out.extend(tic(&l.funs, &one, &id, ChromKind::Other));
    }
    for i in 0..l.funs.len() {
        if !l.funs[i].f.mirato() {
            continue;
        }
        // a function whose channels cannot be read is left out with its notice, the other chromatograms are read
        match channels(l, i, out.len() + 1).ok().flatten() {
            Some((v, bad)) => {
                out.extend(v);
                l.funs[i].bad_visits = bad;
                if bad > 0 {
                    let k = l.funs[i].f.indice;
                    let a = format!("{}: function {k}: {bad} damaged scans left out", l.c.name);
                    l.warnings.push(("meta.notDecoded".into(), a));
                }
            }
            None if l.funs[i].left_out.is_some() => {}
            None => {
                let f = &mut l.funs[i];
                if f.dat.is_some() && f.decoded() {
                    f.bad_visits = f.righe.iter().filter(|r| r.count > 0).count();
                }
                let a = format!("{}: function {} channels", l.c.name, l.funs[i].f.indice);
                l.warnings.push(("meta.notDecoded".into(), a));
            }
        }
    }
    for f in l.funs.iter().filter(|f| !f.f.optical()) {
        out.extend(stage(f));
    }
    // before the bands of `_CHROMS.INF`: the first UV trace of a file is its total one
    if let Some(i) = super::uv::detector(&l.funs) {
        out.push(super::uv::total(&l.funs[i]));
    }
    let (traces, notices) = super::analog::traces(&mut l.c, &l.analogiche, out.len());
    out.extend(traces);
    for a in notices {
        l.warnings
            .push(("meta.notDecoded".into(), format!("{}: {a}", l.c.name)));
    }
    for (i, h) in out.iter_mut().enumerate() {
        h.index = i;
    }
    Ok(out)
}
