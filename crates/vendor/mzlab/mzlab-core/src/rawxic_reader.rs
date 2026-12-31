//! `raw xic` answered straight from the scans of a vendor file, with no index built (`docs/agenti/xic-before-index.md`): the traces come from
//! `readerxic_par`, the probe of the ion quantum from the same scans the index probe takes, and the rows and members from the judge and the
//! writers of the index route, so the bytes are those of `Routes::raw_xic`. A question that needs the index (`ions`, a measured offset) is not
//! answered here, nor is a file read only in part: the caller builds the index as before.

use super::{judge, members_json, no_level, row_json, step_seconds, Ask, XicOut, PROBE};
use crate::error::Result;
use crate::json::round;
use crate::mzcal::{Offset, Spec};
use crate::mzidx_reader::cut;
use crate::rawinfo::{quantum_json, quantum_of, Probe};
use crate::readers::{Reader, Skips};
use crate::readerxic::{self, stored, Trace};
use crate::readerxic_par::{Job, Warm};
use crate::wiff::modes::SCAN_TYPE_PARAM;

/// `rawinfo::probe_index` on the scans of a finished trace: at most `n` of them equally spaced, their points in the order of the section
/// (stored m/z ascending over all the probed scans, equal m/z in file order). `None` when a scan of an ion trap states its fill time: only the index
/// has the times of every scan (`ionfill`).
fn probe(l: &mut dyn Reader, c: usize, t: &Trace, level: u8, n: usize) -> Result<Option<Probe>> {
    let total = t.len();
    let mut p = Probe {
        level,
        n_level: total,
        n_profile: t.profile(),
        scans: Vec::new(),
        inten: Vec::new(),
    };
    let count = n.min(total);
    let narrow = level == 1 && t.hr();
    let mut skips = Skips::default();
    let mut points: Vec<(f64, f64, usize)> = Vec::new();
    for j in 0..count {
        let k = t.at()[if count > 1 {
            j * (total - 1) / (count - 1)
        } else {
            0
        }] as usize;
        let s = l.scan(c, k);
        let s = cut(skips.take(l, (c, k), s)?)?;
        let e = l.extra_mzml(&s);
        let tag = |p: &(String, String)| p.0 == SCAN_TYPE_PARAM && matches!(&*p.1, "EMS" | "EPI");
        if e.fill_ms.is_some() && e.params.iter().any(tag) {
            return Ok(None);
        }
        points.extend((0..s.mz.len()).map(|i| {
            let (mz, y) = stored(&s, i, narrow);
            (mz, y, j)
        }));
    }
    crate::sortc::by(&mut points, |a, b| a.0.total_cmp(&b.0));
    let mut scans = vec![Vec::new(); count];
    for (mz, y, j) in points {
        scans[j].push(mz);
        p.inten.push(y);
    }
    p.scans = scans.into_iter().filter(|s| !s.is_empty()).collect();
    Ok(Some(p))
}

/// `ask` with the window its scans call for.
fn windowed(
    open: &(dyn Fn() -> Result<Box<dyn Reader>> + Sync),
    c: usize,
    ask: &Ask,
    pol: Option<i8>,
) -> Result<Ask> {
    if ask.open.is_empty() {
        return Ok(ask.clone());
    }
    let named = readerxic::first_analyzer(open()?.as_mut(), c, ask.level, pol)?;
    Ok(ask.for_analyzer(named.map(Into::into)))
}

/// The rows and members of `ask` for sample `c` (polarity `pol`) of the file `open` opens, or `None` when the question needs the index.
pub fn direct(
    open: &(dyn Fn() -> Result<Box<dyn Reader>> + Sync),
    c: usize,
    ask: &Ask,
    pol: Option<i8>,
    threads: usize,
    warm: Option<&Warm>,
) -> Result<Option<XicOut>> {
    let off = match ask.offset {
        None => None,
        Some(Spec::Zero) => Some(Offset::default()),
        Some(Spec::Fixed(da)) => Some(Offset::fixed(da)),
        Some(_) => return Ok(None),
    };
    if ask.ions.is_some() {
        return Ok(None);
    }
    let shift = off.as_ref().map_or(0.0, |o| o.da);
    let ask = &windowed(open, c, ask, pol)?;
    let job = Job::new(readerxic::Ask {
        windows: ask.windows(shift),
        level: ask.level,
        pol,
    });
    job.run(open, c, threads, warm);
    let mut state = job.state.lock().unwrap_or_else(|e| e.into_inner());
    if let Some(e) = state.error.take() {
        return Err(e);
    }
    // what a cut or damaged file lost is told by the index, with the warnings every other route gives
    if state.lost {
        return Ok(None);
    }
    let t = &state.trace;
    // each mass is then read in one type of scan or in one polarity: the index does it (`scanturn`, `polturn`)
    if t.turns().is_some() || (pol.is_none() && t.switches()) {
        return Ok(None);
    }
    let Some(probe) = probe(open()?.as_mut(), c, t, ask.level, PROBE)? else {
        return Ok(None);
    };
    let q = quantum_of(Some(&probe)).filter(|q| q.accepted).map(|q| q.q);
    let rt: Vec<f64> = t.one(0).0.iter().map(|&x| round(x, 4)).collect();
    // no mass, no sweep: the index route leaves the scan time at 0
    let dt_s = if ask.mz.is_empty() {
        0.0
    } else {
        step_seconds(&rt)
    };
    let applied = shift != 0.0;
    let rows = (0..ask.mz.len())
        .map(|i| {
            let j = if rt.is_empty() {
                no_level(ask.level)
            } else {
                let y = crate::smallint::rounded(&t.one(i).1);
                judge(&rt, &y, ask.rt, q, &ask.t)
            };
            row_json(
                ask.mz[i],
                ask.half(i),
                ask.rt,
                &j,
                (dt_s, q),
                applied,
                &ask.t.gates,
            )
        })
        .collect();
    Ok(Some(XicOut {
        members: members_json(
            ask,
            rt.len(),
            dt_s,
            &quantum_json(Some(&probe)),
            off.as_ref(),
            None,
            &t.adds(),
        ),
        rows,
    }))
}
