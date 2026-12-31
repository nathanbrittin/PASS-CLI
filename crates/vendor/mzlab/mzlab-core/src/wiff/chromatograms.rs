//! The chromatogram list of a sample, the same for the engine (`run.rs`) and the readers module (`run_extended.rs`, `mzlab-cli file convert`), in the order of
//! ProteoWizard: one `TIC` and one `BPC` for the whole sample, with a point for every index row of the experiments that give a TIC (the index TIC of the
//! row, and for a row that holds no scan a zero), then one SRM / SIM chromatogram per transition, the device traces (`devices.rs`) and the DAD TWC.
use super::modes::{
    self, CODE_EMC, CODE_ER, CODE_FULL, CODE_MRM, CODE_MS3, CODE_NEUTRAL_LOSS, CODE_PRECURSOR_ION,
    CODE_PRODUCT, CODE_Q1,
};
use super::{Record, Wiff};
use crate::mzml::{ChromKind, Chromatogram};

impl Wiff {
    fn code(&self, e: usize) -> Option<u32> {
        self.experiments.get(e).and_then(|x| x.code)
    }

    /// True when the spectra of experiment `e` give rows of the TIC, as in ProteoWizard: full scan (EMS or Q1), precursor-ion, neutral-loss, MS3, enhanced
    /// product ion (EPI) and the TOF scans; the product-ion scans (code 6) give none. The MRM blocks always do.
    pub(crate) fn has_tic(&self, e: usize) -> bool {
        self.has_bpc(e) || self.code(e) == Some(CODE_MS3)
    }

    /// True when the spectra of experiment `e` also give rows of the BPC: the experiments with a TIC but MS3.
    pub(crate) fn has_bpc(&self, e: usize) -> bool {
        self.is_tof(e)
            || matches!(
                self.code(e),
                Some(
                    CODE_FULL
                        | CODE_Q1
                        | CODE_PRECURSOR_ION
                        | CODE_NEUTRAL_LOSS
                        | CODE_PRODUCT
                        | CODE_ER
                        | CODE_EMC
                )
            )
    }

    /// True when experiment `e` is a TOF scan type (TOF MS or TOF MS/MS).
    pub(crate) fn is_tof(&self, e: usize) -> bool {
        self.code(e).is_some_and(modes::is_tof)
    }

    /// True when a row of experiment `e` that holds no block (a cycle that acquired nothing) is a point of the TIC: the experiments that give rows of it and the
    /// MRM ones (an experiment that acquires nothing in a cycle is a zero, as in ProteoWizard).
    pub(crate) fn gives_rows(&self, e: usize) -> bool {
        self.has_tic(e) || !self.scan_experiment(e)
    }

    /// True when the sample has a BPC: an MRM or other BPC experiment, and no experiment that gives rows of the TIC lacks one (a sample with an MS3 scan has
    /// none, nor one of SIM scans only).
    fn lists_bpc(&self) -> bool {
        let all = 0..self.experiments.len();
        all.clone()
            .any(|e| self.has_bpc(e) || self.code(e) == Some(CODE_MRM))
            && all.into_iter().all(|e| !self.has_tic(e) || self.has_bpc(e))
    }

    /// No byte of a `.wiff.scan` is there: what the index and the other streams of the `.wiff` hold is all there is to read.
    pub(crate) fn alone(&self) -> bool {
        self.scan_len == 0
    }

    /// The row of the TIC the index gives to block `i` when its points are not there (the cycles of an MRM have no sum in the index: no row).
    pub(super) fn row_alone(&self, blocks: &mut Blocks, i: usize, r: &super::Record) {
        if self.has_tic(r.experiment) {
            match r.size {
                0 => blocks.add_empty(i, r),
                _ => blocks.add_row(i, r, None),
            }
        }
    }

    /// Without the `.wiff.scan` the sample still has a trace to show: its TIC, a device or the DAD.
    pub(super) fn traces_alone(&self, ole: &crate::ole::Ole) -> bool {
        let row = |r: &super::Record| r.size > 0 && self.has_tic(r.experiment);
        self.records.iter().any(row)
            || !self.devices.is_empty()
            || super::dad::present(ole, self.sample)
    }

    /// The `TIC` and `BPC` of the sample (one point for each row of `blocks`), one SRM chromatogram per transition that was acquired at least once, the device
    /// traces and the DAD TWC. A scheduled transition has the points of its detection window (`Experiment::trace`), as msconvert writes it.
    /// The BPC of the scan rows is known only when the scans were decoded: when it is not (`RowBase::later`), it is left out and the indexes after the TIC
    /// leave room for the reader that adds it once it has seen every scan (`WiffReader::list_bpc`).
    pub(super) fn chromatograms_of(&self, blocks: Blocks) -> (Vec<Chromatogram>, RowBase) {
        let unit = "number of detector counts";
        let mut chroms = Vec::new();
        let Rows {
            rec,
            time,
            tic,
            bpc,
        } = blocks.rows;
        let full = bpc.iter().all(Option::is_some);
        let mut base = RowBase {
            rec,
            bpc: bpc.clone(),
            later: false,
        };
        if !time.is_empty() {
            let known: Vec<f64> = bpc.iter().map(|b| b.unwrap_or(0.0)).collect();
            chroms.push(total(0, "TIC".into(), ChromKind::Tic, time.clone(), tic));
            if self.lists_bpc() && full {
                chroms.push(total(1, "BPC".into(), ChromKind::Bpc, time, known));
            } else if self.lists_bpc() && !self.alone() {
                base.later = true;
            }
        }
        let later = base.later as usize;
        for (e, ex) in blocks.experiments.into_iter().enumerate() {
            let known = self.mrm_transitions(e);
            let acquired = self.experiments.get(e).map_or(&[][..], |x| &x.acquired);
            for j in 0..ex.cols.len() {
                let t = known.get(j);
                let planned = t
                    .and_then(|t| Some((t.dwell, t.window_s? / 120.0)))
                    .filter(|(rt, half)| *rt > 0.0 && *half > 0.0)
                    .map(|(rt, half)| [rt - half, rt + half]);
                let real = acquired.get(j).filter(|w| w[0] < w[1]);
                let (time, intensity) = ex.trace(j, real.copied().or(planned));
                let (id, kind, q1, q3) = self.trace_of(e, j, t);
                chroms.push(Chromatogram {
                    index: chroms.len() + later,
                    id,
                    kind,
                    q1,
                    q3,
                    unit: unit.into(),
                    time,
                    intensity,
                });
            }
        }
        for d in &self.devices {
            chroms.push(Chromatogram {
                index: chroms.len() + later,
                ..d.clone()
            });
        }
        if let Some(dad) = &self.dad {
            chroms.push(dad.twc_chromatogram(chroms.len() + later));
        }
        (chroms, base)
    }
}

/// A TIC or BPC chromatogram (of no transition), in detector counts.
pub(super) fn total(
    index: usize,
    id: String,
    kind: ChromKind,
    time: Vec<f64>,
    intensity: Vec<f64>,
) -> Chromatogram {
    let unit = "number of detector counts".into();
    Chromatogram {
        index,
        id,
        kind,
        q1: None,
        q3: None,
        unit,
        time,
        intensity,
    }
}

/// The cycles of one MRM experiment: their times (min) and widths (transitions in the block), once for all the transitions, and per transition the
/// cycles that measured something with their cps (a written zero of a Triple Quad 7500 too). A cycle that is not in a transition's list is a zero there.
#[derive(Default)]
pub(super) struct Experiment {
    time: Vec<f64>,
    width: Vec<usize>,
    cols: Vec<(Vec<u32>, Vec<f64>)>,
}

/// The values of a dense block that are not zero, each with its transition.
pub(super) fn nonzero(v: Vec<f64>) -> impl Iterator<Item = (usize, f64)> {
    v.into_iter().enumerate().filter(|(_, x)| x.to_bits() != 0)
}

impl Experiment {
    /// A cycle of `width` transitions with its nonzero `points` (transition, cps); returns the highest cps of the cycle.
    fn add(&mut self, time: f64, width: usize, points: impl Iterator<Item = (usize, f64)>) -> f64 {
        let cycle = u32::try_from(self.time.len()).unwrap_or(u32::MAX);
        self.time.push(time);
        self.width.push(width);
        if self.cols.len() < width {
            self.cols.resize_with(width, Default::default);
        }
        let (mut top, mut n) = (f64::NEG_INFINITY, 0);
        for (j, x) in points {
            if let Some(col) = self.cols.get_mut(j) {
                col.0.push(cycle);
                col.1.push(x);
                top = top.max(x);
                n += 1;
            }
        }
        if n < width || n == 0 {
            top.max(0.0)
        } else {
            top
        }
    }

    /// Times and cps of transition `j`, a zero where the cycle measured nothing. `window`: start and end (min) of a scheduled transition,
    /// which the instrument acquires only there. The file writes a cycle out of the window as it writes a measured zero, so the trace runs from the
    /// cycle nearest to the start of the window to the one nearest to its end, and further where a cycle holds counts: no measured value is dropped.
    fn trace(&self, j: usize, window: Option<[f64; 2]>) -> (Vec<f64>, Vec<f64>) {
        let Some((cycles, cps)) = self.cols.get(j) else {
            return Default::default();
        };
        let mut lo = 0;
        let mut hi = self.time.len();
        if let Some([start, end]) = window {
            (lo, hi) = (self.nearest(start), self.nearest(end) + 1);
            if let (Some(&a), Some(&b)) = (cycles.first(), cycles.last()) {
                (lo, hi) = (lo.min(a as usize), hi.max(b as usize + 1));
            }
        }
        let (mut time, mut out) = (Vec::with_capacity(hi - lo), Vec::with_capacity(hi - lo));
        let mut held = cycles.iter().zip(cps).peekable();
        for (k, (&t, &width)) in self
            .time
            .iter()
            .zip(&self.width)
            .enumerate()
            .take(hi)
            .skip(lo)
        {
            if width > j {
                time.push(t);
                out.push(held.next_if(|h| *h.0 as usize == k).map_or(0.0, |h| *h.1));
            }
        }
        (time, out)
    }

    /// The cycle nearest in time to `rt`, the earlier one of two at the same distance.
    fn nearest(&self, rt: f64) -> usize {
        let after = self.time.partition_point(|t| *t < rt);
        let far = |k: usize| self.time.get(k).map_or(f64::INFINITY, |t| (t - rt).abs());
        match after.checked_sub(1) {
            Some(before) if far(before) <= far(after) => before,
            _ => after,
        }
    }
}

/// The rows of the sample's TIC and BPC, in record order: the index of the record, its time (min) and TIC, and its base peak intensity when known (an MRM
/// block: its largest transition; an empty row: zero; a scan: its base peak when the points were decoded).
#[derive(Default)]
pub(super) struct Rows {
    pub(super) rec: Vec<usize>,
    pub(super) time: Vec<f64>,
    pub(super) tic: Vec<f64>,
    pub(super) bpc: Vec<Option<f64>>,
}

/// What a reader needs of the rows to complete the BPC once it has seen every scan: the record and the base peak (if known) of each point of the TIC,
/// and whether the BPC is still to be added.
#[derive(Default)]
pub struct RowBase {
    pub(crate) rec: Vec<usize>,
    pub(crate) bpc: Vec<Option<f64>>,
    pub(crate) later: bool,
}

/// The blocks of the sample: the rows of its TIC and BPC, and the columns of its MRM experiments.
pub(super) struct Blocks {
    pub(super) experiments: Vec<Experiment>,
    pub(super) rows: Rows,
    pub(super) cycles: Cycles,
}
/// The MRM blocks (cycles) of a sample: read, and left out as damaged (a NaN or infinite cps, a sparse block that does not add up, zeros where the index states counts), counted by `losses`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Cycles {
    pub read: usize,
    pub damaged: usize,
}

/// An MRM block as read: not there (past the end of the file), damaged (left out and counted, never a NaN in a trace), or its values.
pub(crate) enum Mrm<T> {
    Absent,
    Damaged,
    Read(T),
}

impl<T> Mrm<T> {
    /// The block of `r`, damaged when `zero` says it holds no count and its index row states some: bytes written over with zeros (a download that
    /// left a hole), never a cycle without signal.
    pub(super) fn counted(self, r: &Record, zero: impl Fn(&T) -> bool) -> Mrm<T> {
        match self {
            Mrm::Read(v) if r.tic > 0.0 && zero(&v) => Mrm::Damaged,
            m => m,
        }
    }
}

impl Blocks {
    pub(super) fn new(experiments: usize) -> Self {
        Blocks {
            experiments: (0..experiments).map(|_| Experiment::default()).collect(),
            rows: Rows::default(),
            cycles: Cycles::default(),
        }
    }

    /// The values of an MRM block, counted as read or damaged.
    pub(super) fn take<T>(&mut self, m: Mrm<T>) -> Option<T> {
        match m {
            Mrm::Absent => None,
            Mrm::Damaged => {
                self.cycles.damaged += 1;
                None
            }
            Mrm::Read(v) => {
                self.cycles.read += 1;
                Some(v)
            }
        }
    }

    /// An MRM block: a cycle of its experiment and a row of the TIC and BPC. `points`: the nonzero cps, each with its transition, in order.
    pub(super) fn add_cycle(
        &mut self,
        rec: usize,
        r: &Record,
        width: usize,
        points: impl Iterator<Item = (usize, f64)>,
    ) {
        if let Some(e) = self.experiments.get_mut(r.experiment) {
            let top = e.add(r.time_min, width, points);
            self.add_row(rec, r, Some(top));
        }
    }

    /// A row of the TIC and BPC: record `rec` of the index, with the base peak of the block when it is known.
    pub(super) fn add_row(&mut self, rec: usize, r: &Record, base: Option<f64>) {
        let rows = &mut self.rows;
        rows.rec.push(rec);
        rows.time.push(r.time_min);
        rows.tic.push(r.tic);
        rows.bpc.push(base);
    }

    /// A row that holds no scan (a cycle with no ion): a zero in the TIC and the BPC, as ProteoWizard writes it.
    pub(super) fn add_empty(&mut self, rec: usize, r: &Record) {
        let rows = &mut self.rows;
        rows.rec.push(rec);
        rows.time.push(r.time_min);
        rows.tic.push(0.0);
        rows.bpc.push(Some(0.0));
    }
}
