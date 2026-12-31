//! The SRM chromatograms of an LC/MS run, one per transition, read from its MRM visits.

use std::collections::BTreeMap;

use super::scan::ScanRec;
use super::srm_method::{compound_in, energy_in, At, Row};
use super::{AgilentD, SCAN_SIM};
use crate::error::Result;
use crate::idxread::ReadAt;
use crate::mzml::{ChromKind, Chromatogram};

impl Srm {
    /// `polarity` is +1, -1 or 0 (the file does not say): it is part of the trace, so the two polarities of one transition stay two chromatograms.
    /// `ce` is the collision energy of a product of the visit.
    pub(crate) fn add(
        &mut self,
        r: &ScanRec,
        polarity: i8,
        mz: &[f64],
        it: &[f64],
        ce: &dyn Fn(f64) -> Option<f64>,
    ) {
        for (&q3, &y) in mz.iter().zip(it) {
            let key = (
                thousandths(r.mz_of_interest),
                thousandths(q3),
                r.method_id,
                polarity,
                r.segment,
            );
            let ce = ce(q3);
            let key = self.known(key, ce, r.time_min);
            let trace = self.traces.entry(key).or_insert_with(|| Trace {
                ce,
                ..Trace::default()
            });
            trace.segment = r.segment;
            trace.time.push(r.time_min);
            trace.intensity.push(y);
            // an energy that changes along the trace is not one energy of the transition
            trace.ce = trace.ce.filter(|_| trace.ce == ce);
        }
    }

    /// The trace a point of `key` at `time` goes on with: its own, else the one of the same Q1, method and polarity whose Q3 is nearest within `Q3_JITTER`
    /// and that has no point of this visit yet, else a new one. The stored Q3 of one transition moves by a few thousandths between the visits of a run.
    /// The methods are numbered again in every time segment: row 5 of two segments is the same transition only if the second follows the first and has its energy.
    fn known(&self, key: Key, ce: Option<f64>, time: f64) -> Key {
        if self.traces.contains_key(&key) {
            return key;
        }
        let (q1, q3, method, pol, segment) = key;
        // a damaged Q3 can lie at the end of the integers
        let (lo, hi) = (q3.saturating_sub(Q3_JITTER), q3.saturating_add(Q3_JITTER));
        let goes_on = |t: &Trace| {
            t.segment == segment || (t.segment.checked_add(1) == Some(segment) && t.ce == ce)
        };
        self.traces
            .range((q1, lo, i32::MIN, i8::MIN, i32::MIN)..=(q1, hi, i32::MAX, i8::MAX, i32::MAX))
            .filter(|(k, t)| {
                (k.2, k.3) == (method, pol)
                    && goes_on(t)
                    && t.time.last().is_some_and(|l| *l < time)
            })
            .min_by_key(|(k, t)| (t.segment != segment, (k.1 - q3).abs()))
            .map_or(key, |(k, _)| *k)
    }

    /// The chromatograms, numbered from `first`; the id is `SRM SIC Q1=<q1> Q3=<q3>`, with ` method=<n>` added when two rows of the method share both, ` segment=<n>` when
    /// they are the same row of two time segments, ` ce=<eV>`
    /// and ` polarity=positive|negative` when the visits say them, and ` name=<compound>` when the method names the transition.
    pub(crate) fn finish(self, first: usize, rows: &[Row]) -> Vec<Chromatogram> {
        let mut shared: BTreeMap<(i64, i64, i8), usize> = BTreeMap::new();
        let mut again: BTreeMap<(i64, i64, i32, i8), usize> = BTreeMap::new();
        for (q1, q3, method, pol, _) in self.traces.keys() {
            *shared.entry((*q1, *q3, *pol)).or_default() += 1;
            *again.entry((*q1, *q3, *method, *pol)).or_default() += 1;
        }
        self.traces
            .into_iter()
            .enumerate()
            .map(|(k, ((q1, q3, method, pol, segment), t))| {
                let mut id = format!("SRM SIC Q1={} Q3={}", plain(q1), plain(q3));
                if shared.get(&(q1, q3, pol)).is_some_and(|n| *n > 1) {
                    id += &format!(" method={method}");
                }
                if again.get(&(q1, q3, method, pol)).is_some_and(|n| *n > 1) {
                    id += &format!(" segment={segment}");
                }
                if let Some(ce) = t.ce {
                    id += &format!(" ce={ce}");
                }
                // the polarity as the `.wiff` ids spell it: the mzML writer turns it into the scan polarity term
                id += polarity_term(pol);
                let span = t.time.first().copied().zip(t.time.last().copied());
                let compound = span.and_then(|s| {
                    compound_in(rows, ((q1, q3, pol), At { segment, method }), t.ce, s)
                });
                if let Some(name) = compound {
                    id += &format!(" name={name}");
                }
                Chromatogram {
                    index: first + k,
                    id,
                    kind: ChromKind::Srm,
                    q1: Some(q1 as f64 / 1000.0),
                    q3: Some(q3 as f64 / 1000.0),
                    unit: "number of detector counts".into(),
                    time: t.time,
                    intensity: t.intensity,
                }
            })
            .collect()
    }
}

impl AgilentD {
    /// The collision energy of the product `q3` of an MRM visit: the one of the record, unless its products have energies of their own
    /// (`IsCollisionEnergyDynamic`, the record then says 0). Theirs is the one of the method.
    fn srm_energy(&self, r: &ScanRec, q3: f64, polarity: i8) -> Option<f64> {
        if self.energy_varies(r) {
            energy_in(
                &self.transitions,
                (r.mz_of_interest, q3, polarity),
                At {
                    segment: r.segment,
                    method: r.method_id,
                },
            )
        } else {
            r.collision_energy.map(f64::abs)
        }
    }

    /// The record says that the energy changes within the scan: its `CollisionEnergy` is then no energy.
    pub(crate) fn energy_varies(&self, r: &ScanRec) -> bool {
        self.extra_of_record(r, "IsCollisionEnergyDynamic")
            .is_some_and(|v| v != 0.0)
    }

    /// All the SRM chromatograms of the run, read from the MRM visits, and how many visits were left out because their points do not decode (`err.file.*`).
    pub(crate) fn srm_chromatograms<R: ReadAt>(
        &self,
        peak: &mut R,
        first: usize,
    ) -> Result<(Vec<Chromatogram>, usize)> {
        let mut srm = Srm::default();
        let mut left_out = 0;
        for r in self
            .records
            .iter()
            .filter(|r| self.is_mrm(r) && r.points > 0)
        {
            match self.points_of(peak, r) {
                Ok((mz, it)) => {
                    let polarity = self.polarity_of(r);
                    let ce = |q3| self.srm_energy(r, q3, polarity);
                    srm.add(r, polarity, &mz, &it, &ce)
                }
                Err(e) if crate::readers::damages_one(&e) => left_out += 1,
                Err(e) => return Err(e),
            }
        }
        let mut out = srm.finish(first, &self.transitions);
        if self.quad_sim() {
            out.extend(self.sim_traces(peak, first + out.len())?);
        }
        Ok((out, left_out))
    }

    /// An LC run whose SIM scans each hold the one ion they name (`MzOfInterest`), as a triple quadrupole records them: its SIM traces are by ion set, not by
    /// the m/z of the point, which moves. A GC run, or a scan that holds several ions, keeps the traces of the points.
    pub(crate) fn quad_sim(&self) -> bool {
        let mut sim = self.records.iter().filter(|r| r.scan_type == SCAN_SIM);
        let one = |r: &ScanRec| r.mz_of_interest > 0.0 && r.points <= 1;
        sim.next().is_some_and(one) && sim.all(one) && !self.is_gc()
    }

    /// One `SIM SIC Q1=<m/z>` chromatogram per ion and polarity, as msconvert names them.
    fn sim_traces<R: ReadAt>(&self, peak: &mut R, first: usize) -> Result<Vec<Chromatogram>> {
        let mut traces: BTreeMap<(i64, i8), (Vec<f64>, Vec<f64>)> = BTreeMap::new();
        for r in self.records.iter().filter(|r| r.scan_type == SCAN_SIM) {
            match self.points_of(peak, r) {
                Ok((_, it)) => {
                    let key = (thousandths(r.mz_of_interest), self.polarity_of(r));
                    let t = traces.entry(key).or_default();
                    t.0.push(r.time_min);
                    t.1.push(it.iter().sum());
                }
                // counted where its spectrum is read (`readers::Skips`)
                Err(e) if crate::readers::damages_one(&e) => {}
                Err(e) => return Err(e),
            }
        }
        let each = traces.into_iter().enumerate();
        Ok(each
            .map(|(k, ((q1, pol), (time, intensity)))| Chromatogram {
                index: first + k,
                id: format!("SIM SIC Q1={}{}", plain(q1), polarity_term(pol)),
                kind: ChromKind::Sic,
                q1: Some(q1 as f64 / 1000.0),
                q3: None,
                unit: "number of detector counts".into(),
                time,
                intensity,
            })
            .collect())
    }
}

pub(super) fn thousandths(v: f64) -> i64 {
    (v * 1000.0).round() as i64
}

fn polarity_term(pol: i8) -> &'static str {
    match pol {
        1 => " polarity=positive",
        -1 => " polarity=negative",
        _ => "",
    }
}

fn plain(k: i64) -> String {
    format!("{}", k as f64 / 1000.0)
}

/// How far (in thousandths of m/z) the stored Q3 of one transition may move between two visits.
pub(super) const Q3_JITTER: i64 = 5;

/// Q1 and Q3 in thousandths, `ScanMethodID`, polarity, the first `TimeSegmentID`.
type Key = (i64, i64, i32, i8, i32);

/// The points of one SRM chromatogram and the collision energy of its visits, when they all have the same one.
#[derive(Default)]
struct Trace {
    time: Vec<f64>,
    intensity: Vec<f64>,
    ce: Option<f64>,
    /// The time segment of the last point.
    segment: i32,
}

/// The SRM chromatograms of the MRM visits: one per (Q1, Q3, `ScanMethodID`, polarity) and run of time segments that goes on (`known`), the Q1 being `MzOfInterest` and the Q3 the m/z of a point of the visit.
#[derive(Default)]
pub(crate) struct Srm {
    traces: BTreeMap<Key, Trace>,
}

#[cfg(test)]
#[path = "srm_tests.rs"]
mod tests;
