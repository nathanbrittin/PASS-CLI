//! The threads of `mzidx_par`: the workers decode runs of scans, one thread puts the runs back in scan order and builds the rows, this thread feeds
//! pass 1 (the groups and the spill file stay where the caller made them) and decodes again, with the caller's reader, a scan a worker could not give.
//! Whole runs cross the channels, not single scans (a handoff per scan costs more than the row it carries), and what a worker allocated goes back to
//! it to be freed: memory freed on another thread than the one that took it makes the threads of the system allocator wait for one another.
use std::sync::mpsc::{channel, sync_channel, Receiver, Sender, SyncSender};

use super::{Par, RUN, SCAN_BYTES};
use crate::error::Result;
use crate::mzidx::First;
use crate::mzidx_reader::{
    add_row, chromatograms_written, cut, empty_rows, prepare, table_row, to_first, Prep, Seen,
};
use crate::mzidx_spill::Spill;
use crate::mzml::Spectrum;
use crate::mzmlwrite::SpectrumExtra;
use crate::readers::{Losses, Reader, Skips};
use crate::scantable::{Rows, Table};

/// What a worker gives for one scan: the scan cut, its row extras and what its row is built from, or `None` to have it decoded by the caller's reader.
type Got = Option<(Spectrum, SpectrumExtra, Prep)>;

/// What goes back to a worker to be freed there.
type Spent = Box<dyn Send>;

/// What the thread of the rows sends here, in scan order.
enum Msg {
    /// Scan `k` with its row added; `here`: decoded by the caller's reader (already counted).
    Row(usize, Spectrum, Seen, bool),
    /// Scan `k` is to be decoded by the caller's reader and handed back.
    Again(usize),
}

/// `mzidx_reader::rows_before` with the scans decoded by `par.decoders` readers; the same table and groups.
pub(crate) fn rows_before<'a>(
    l: &mut dyn Reader,
    c: usize,
    budget: usize,
    spill: Option<&'a mut dyn Spill>,
    par: &Par<'_>,
) -> Result<(Table, First<'a>)> {
    let mut before = First::new(budget, spill);
    let mut rows = empty_rows(l, c)?;
    let n = l.index(c)?.len();
    let t = par.decoders.clamp(1, n.div_ceil(RUN).max(1));
    let mut skips = Skips::default();
    std::thread::scope(|sc| -> Result<()> {
        let (mut rx, mut back): (Vec<Receiver<Vec<Got>>>, Vec<Sender<Spent>>) = (vec![], vec![]);
        for i in 0..t {
            let (tx, r) = sync_channel(1);
            let (spent, bin) = channel();
            rx.push(r);
            back.push(spent);
            let open = par.open;
            std::thread::Builder::new()
                .spawn_scoped(sc, move || work(open, c, (i, t), n, &tx, &bin))
                .map_err(|e| crate::Error::work_stopped(&e.to_string()))?;
        }
        let (to_here, from_rows) = sync_channel(1);
        let (to_rows, again) = sync_channel(1);
        let rows = &mut rows;
        let back_rows = back.clone();
        std::thread::Builder::new()
            .spawn_scoped(sc, move || {
                in_order(rows, &rx, &back_rows, n, &to_here, &again)
            })
            .map_err(|e| crate::Error::work_stopped(&e.to_string()))?;
        // an early return drops both ends: the thread of the rows, then the workers, stop at their next send
        let mut done: Vec<Spectrum> = Vec::with_capacity(RUN);
        for m in from_rows.iter().flatten() {
            match m {
                Msg::Row(k, s, seen, here) => {
                    if !here {
                        l.decoded_elsewhere(c, k, &s)?;
                        skips.take(l, (c, k), Ok(Spectrum::default()))?;
                    }
                    to_first(&mut before, seen, &s)?;
                    if !here {
                        done.push(s);
                    }
                    if (k + 1) % RUN == 0 || k + 1 == n {
                        let run = std::mem::replace(&mut done, Vec::with_capacity(RUN));
                        // a worker that has ended frees nothing more: what is left is freed here
                        let _ = back.get(k / RUN % t).map(|b| b.send(Box::new(run)));
                    }
                }
                Msg::Again(k) => {
                    let s = l.scan(c, k);
                    let s = cut(skips.take(l, (c, k), s)?)?;
                    let extra = l.row_extra(c, k, &s);
                    if to_rows.send((s, extra)).is_err() {
                        break;
                    }
                }
            }
        }
        Ok(())
    })?;
    skips.end(n)?;
    Ok((rows.finish(chromatograms_written(l, c)?, None), before))
}

/// The thread of the rows: the runs of the workers taken in scan order (one from each, in turn) and their rows built; one batch sent per run.
fn in_order(
    rows: &mut Rows,
    rx: &[Receiver<Vec<Got>>],
    back: &[Sender<Spent>],
    n: usize,
    out: &SyncSender<Vec<Msg>>,
    again: &Receiver<(Spectrum, SpectrumExtra)>,
) {
    let t = rx.len().max(1);
    for run in 0..n.div_ceil(RUN) {
        let ks = run * RUN..((run + 1) * RUN).min(n);
        // a worker that stopped (its reader did not open) leaves its scans to the caller's reader
        let mut got = rx
            .get(run % t)
            .and_then(|r| r.recv().ok())
            .unwrap_or_default();
        got.resize_with(ks.len(), || None);
        let mut batch = Vec::with_capacity(ks.len());
        let mut spent = Vec::with_capacity(ks.len());
        for (k, g) in ks.zip(got) {
            let (s, seen, here) = match g {
                Some((s, extra, prep)) => {
                    let seen = add_row(rows, &s, &extra, &prep);
                    spent.push((extra, prep));
                    (s, seen, false)
                }
                None => {
                    batch.push(Msg::Again(k));
                    let Ok(()) = out.send(std::mem::take(&mut batch)) else {
                        return;
                    };
                    let Ok((s, extra)) = again.recv() else { return };
                    let seen = table_row(rows, k, &s, &extra);
                    (s, seen, true)
                }
            };
            batch.push(Msg::Row(k, s, seen, here));
        }
        let _ = back.get(run % t).map(|b| b.send(Box::new(spent)));
        if out.send(batch).is_err() {
            return;
        }
    }
}

/// Worker `i` of `t`: runs `i`, `i + t`, ... of `RUN` scans, each sent whole; it frees what comes back before each run and stops when no one listens.
fn work(
    open: &(dyn Fn() -> Result<Box<dyn Reader>> + Sync),
    c: usize,
    (i, t): (usize, usize),
    n: usize,
    tx: &SyncSender<Vec<Got>>,
    bin: &Receiver<Spent>,
) {
    let Ok(mut w) = open() else {
        return;
    };
    let mut lost = w.losses(c).ok();
    for run in (i..n.div_ceil(RUN)).step_by(t) {
        bin.try_iter().for_each(drop);
        let ks = run * RUN..((run + 1) * RUN).min(n);
        let got = ks.map(|k| one(&mut *w, c, k, &mut lost)).collect();
        if tx.send(got).is_err() {
            return;
        }
    }
    // what comes back once every run is sent, freed here until the others are done
    bin.iter().for_each(drop);
}

/// Scan `k` as a worker decodes it; `None` when it fails or the reader now counts other losses (a damaged packet): the caller's reader must see it.
fn one(w: &mut dyn Reader, c: usize, k: usize, lost: &mut Option<Losses>) -> Got {
    // Leave room for packet structures, expanded arrays and intermediate copies.
    let s = cut(w.worker_scan(c, k, SCAN_BYTES / 16)?).ok()?;
    let bytes =
        s.mz.capacity()
            .saturating_mul(8)
            .saturating_add(s.intensity.capacity().saturating_mul(4))
            .saturating_add(
                s.wide
                    .as_ref()
                    .map_or(0, |v| v.capacity().saturating_mul(8)),
            );
    if bytes > SCAN_BYTES {
        return None;
    }
    let extra = w.row_extra(c, k, &s);
    let now = w.losses(c).ok();
    if now != *lost || now.is_none() {
        *lost = now;
        return None;
    }
    let prep = prepare(k, &s, &extra);
    Some((s, extra, prep))
}
