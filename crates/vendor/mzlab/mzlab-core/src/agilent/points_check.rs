//! Are the points of a scan the ones its record speaks of? `MSScan.bin` states for every scan the sum of its intensities (`TIC`) and
//! its first and last m/z (`MinX`, `MaxX`). A block of `MSPeak.bin` or `MSProfile.bin` with damaged bytes decodes to numbers that look like a
//! spectrum: these two statements tell it apart, and the scan is then refused (left out and counted) instead of shown.
//!
//! A kind of scan is held to a statement only when most of a few of them, spread over the run, keep it (`AgilentD::learn`): a variant that writes these fields in another
//! way is read as before. A position of zero or less (a sector of zeros in the copy) is no m/z in any variant and needs no such proof (`positions`).

use super::lcprofile::bad;
use super::scan::ScanRec;
use super::AgilentD;
use crate::error::Result;
use std::collections::BTreeMap;

type Points = (Vec<f64>, Vec<f64>);

/// The scans of each kind read to learn what their records state.
const LEARN: usize = 9;

/// What the records of one kind of scan (its `ScanType`, and whether it is a profile) are seen to keep.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Rule {
    kind: (i32, bool),
    /// The intensities add up to `TIC`.
    totals: bool,
    /// They do so with nothing lost to rounding (a profile: `to_the_count`).
    exact: bool,
    /// The m/z ascend from `MinX` to `MaxX`.
    ends: bool,
}

fn kind_of(r: &ScanRec) -> (i32, bool) {
    (r.scan_type, AgilentD::is_profile(r))
}

/// The highest abundance `data.ms` can store (`datams`): a saturated point reads this, and the total counted what the detector gave.
const CEILING: f64 = (0x3FFF << 9) as f64;

/// The intensities add up to the `TIC` of the record, to the rounding of the programs that write one of the two in whole numbers or with a short mantissa:
/// one count for each point of a scan in whole numbers, which in a weak scan of many points is more than a share of the total. A total larger than the sum
/// is no damage when a point is saturated.
fn adds_up(r: &ScanRec, y: &[f64]) -> bool {
    let sum: f64 = y.iter().sum();
    let cut = y.iter().all(|v| v.fract() == 0.0);
    let slack = 2.0 + 0.005 * r.tic.abs() + if cut { y.len() as f64 } else { 0.0 };
    (sum - r.tic).abs() <= slack || (r.tic > sum && y.contains(&CEILING))
}

/// The intensities of a profile add up to its `TIC` with no rounding, as in the runs of every program but the first MassHunter ones for a TOF, whose totals are a
/// few counts higher in half the scans: two such scans among those read to learn, and the kind is not held to this (`learn`). A profile has thousands of points,
/// so the slack of `adds_up` would let through the junk that takes away or adds a few counts (four points of 0x00 or 0xFF in a triple quadrupole block). Half a count, and the rounding of a total written as `f32`.
fn to_the_count(r: &ScanRec, y: &[f64]) -> bool {
    AgilentD::is_profile(r) && (y.iter().sum::<f64>() - r.tic).abs() <= 0.5 + 6e-8 * r.tic.abs()
}

/// The points as an m/z axis: every position above zero (`x` as stored: an m/z, or a flight time).
pub(super) fn positions(r: &ScanRec, x: &[f64]) -> Result<()> {
    match x.iter().find(|v| **v <= 0.0) {
        Some(v) => Err(bad(format!(
            "scan {}: a point at position {v} (damaged bytes)",
            r.id
        ))),
        None => Ok(()),
    }
}

/// The records are written in order of time: those outside the longest ascending run of times are damaged, and are taken out and counted. When they are more
/// than one in four the file has another order, and all stay.
pub(super) fn leave_out_of_time(records: &mut Vec<ScanRec>) -> usize {
    if records.windows(2).all(|w| w[0].time_min <= w[1].time_min) {
        return 0;
    }
    // `ends[k]`: the record that ends, at the smallest time, an ascending run of `k + 1` records; `before[i]`: the one before `i` in its run
    let (mut ends, mut before) = (Vec::<usize>::new(), Vec::with_capacity(records.len()));
    for (i, r) in records.iter().enumerate() {
        let k = ends.partition_point(|&e| records[e].time_min <= r.time_min);
        before.push(k.checked_sub(1).map(|p| ends[p]));
        if k == ends.len() {
            ends.push(i);
        } else {
            ends[k] = i;
        }
    }
    let astray = records.len() - ends.len();
    if 4 * astray > records.len() {
        return 0;
    }
    let mut keep = vec![false; records.len()];
    let mut at = ends.last().copied();
    while let Some(i) = at {
        keep[i] = true;
        at = before[i];
    }
    let mut kept = keep.into_iter();
    records.retain(|_| kept.next().unwrap_or(true));
    astray
}

impl AgilentD {
    /// The first and last m/z are the ones the record states, `None` when it states none. The GC/MS software writes them divided by 20; a Q-TOF one with the
    /// default calibration, some tens of ppm away from the calibrated m/z.
    fn ends_fit(&self, r: &ScanRec, x: &[f64]) -> Option<bool> {
        let (lo, hi) = (
            self.extra_of_record(r, "MinX")?,
            self.extra_of_record(r, "MaxX")?,
        );
        let (first, last) = (*x.first()?, *x.last()?);
        if !(lo > 0.0 && hi >= lo) {
            return None;
        }
        let near = |a: f64, b: f64| (a - b).abs() <= 0.5 + 5e-4 * b;
        Some(
            [1.0, 20.0]
                .iter()
                .any(|k| near(lo * k, first) && near(hi * k, last)),
        )
    }

    /// The points (as stored, `x` already in m/z) are the ones of the record, as far as its kind of scan is held to it.
    pub(super) fn check_points(&self, r: &ScanRec, x: &[f64], y: &[f64]) -> Result<()> {
        let Some(rule) = self.rules.iter().find(|q| q.kind == kind_of(r)) else {
            return Ok(());
        };
        if (rule.exact && !to_the_count(r, y)) || (rule.totals && !adds_up(r, y)) {
            return Err(bad(format!(
                "scan {}: its points add up to {} and its record says {} (damaged bytes)",
                r.id,
                y.iter().sum::<f64>(),
                r.tic
            )));
        }
        let ascending = || x.windows(2).all(|w| w[0] <= w[1]);
        if rule.ends && (self.ends_fit(r, x) == Some(false) || !ascending()) {
            return Err(bad(format!(
                "scan {}: its m/z do not run between the two its record says (damaged bytes)",
                r.id
            )));
        }
        Ok(())
    }

    /// Reads a few scans of each kind spread over the run (`read`: the stored points of a record) and holds the kind to the statements that more than half of
    /// them keep, and to the exact total only when at most one (a damaged one) is off by a few counts: to lose
    /// whole scans is worse than to miss small damage.
    pub(crate) fn learn(&mut self, mut read: impl FnMut(&AgilentD, &ScanRec) -> Result<Points>) {
        let mut kinds: BTreeMap<(i32, bool), Vec<&ScanRec>> = BTreeMap::new();
        for r in self.records.iter().filter(|r| r.points > 0) {
            kinds.entry(kind_of(r)).or_default().push(r);
        }
        let mut rules = Vec::new();
        for (kind, scans) in kinds {
            let step = scans.len().div_ceil(LEARN);
            let (mut seen, mut totals, mut exact, mut ends) = (0, 0, 0, 0);
            for r in scans.into_iter().skip(step / 2).step_by(step) {
                let Ok((x, y)) = read(self, r) else { continue };
                seen += 1;
                totals += usize::from(adds_up(r, &y));
                exact += usize::from(to_the_count(r, &y));
                ends += usize::from(self.ends_fit(r, &x) == Some(true));
            }
            rules.push(Rule {
                kind,
                totals: 2 * totals > seen,
                exact: 2 * exact > seen && exact + 1 >= totals,
                ends: 2 * ends > seen,
            });
        }
        self.rules = rules;
    }
}
