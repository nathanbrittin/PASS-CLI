//! What a file does not declare and its scans show: the functions of a Waters file and its lock mass.
//! msconvert writes a Waters file with the generic term `Waters instrument model` and no analyzer, the lock-mass function as MS2 scans when the file has two
//! functions, and every function after the second as MS1 scans.
//! Both rules are strict: a file they do not fit stays as it was read (`crate::lockmass` says when a function is a lock mass).

use std::sync::Arc;

use super::{Row, Source, Table};
use crate::idxread::{ReadAt, LOCK};
use crate::lockmass::{function, Head, Scans};
use crate::mzml::Item;

/// A larger scan is not read.
const SCAN_BYTES: u64 = 1 << 18;

/// Names the scans of the lock-mass function `LOCK`. A sparse MSe function has a high energy and follows the sample, so it stays MS2, and so does a
/// function that does not prove both.
pub(super) fn mark_lock_mass<R: ReadAt>(src: &mut Source<'_, R>, t: &mut Table) {
    let rows = &t.rows;
    let head = |k: usize| Head {
        function: function(&rows[k].native),
        level: rows[k].level,
        typed: rows[k].kind.is_some(),
        rt: rows[k].rt,
        iso: rows[k].d().iso,
        ce: rows[k].d().ce,
    };
    let scans = Scans {
        n: rows.len(),
        head: &head,
        window: t.window,
    };
    let found: Vec<String> = scans
        .lock_functions(&mut |k| tallest(src, (rows[k].start, rows[k].end)))
        .into_iter()
        .map(String::from)
        .collect();
    for r in &mut t.rows {
        if function(&r.native).is_some_and(|f| found.iter().any(|x| x == f)) {
            r.kind = Some(LOCK);
        }
    }
}

/// Names the MS1 scans of a file with more than one MS1 function in one polarity over the same stretch of the run: the filter, which the header
/// leaves empty, says `function N MS` as it does when mzLab reads the folder, so each function is a channel of its own. Functions that follow each other in time stay one survey.
pub(super) fn name_functions(rows: &mut [Row]) {
    let mut spans: Vec<(&str, i8, f64, f64)> = Vec::new();
    for r in rows.iter().filter(|r| r.level == 1) {
        let Some(f) = function(&r.native).filter(|_| r.filter.trim().is_empty()) else {
            return;
        };
        match spans.iter_mut().find(|e| e.0 == f && e.1 == r.polarity) {
            Some(s) => (s.2, s.3) = (s.2.min(r.rt), s.3.max(r.rt)),
            None => spans.push((f, r.polarity, r.rt, r.rt)),
        }
    }
    let together = |p: (f64, f64), q: (f64, f64)| {
        let shorter = (p.1 - p.0).min(q.1 - q.0);
        shorter > 0.0 && 2.0 * (p.1.min(q.1) - p.0.max(q.0)) >= shorter
    };
    let mixed = spans.iter().any(|&(f, p, a0, a1)| {
        spans
            .iter()
            .any(|&(g, q, b0, b1)| f != g && p == q && together((a0, a1), (b0, b1)))
    });
    if !mixed {
        return;
    }
    let names: Vec<(String, Arc<str>)> = spans
        .iter()
        .map(|&(f, _, _, _)| (f.to_string(), Arc::from(format!("function {f} MS"))))
        .collect();
    for r in rows.iter_mut().filter(|r| r.level == 1) {
        if let Some(n) = function(&r.native).and_then(|f| names.iter().find(|n| n.0 == f)) {
            r.filter = n.1.clone();
        }
    }
}

/// The m/z of the tallest peak of the scan at the bytes `(a, b)`; `None` when it cannot be read.
fn tallest<R: ReadAt>(src: &mut Source<'_, R>, (a, b): (u64, u64)) -> Option<f64> {
    if b - a > SCAN_BYTES {
        return None;
    }
    let bytes = src.read(a, b).ok()?;
    let mut top = None;
    let _ = crate::mzml::parse_one(&bytes, |item| {
        if let Item::Spectrum(s) = item {
            let peaks = s.mz.iter().zip(&s.intensity);
            top = peaks.max_by(|x, y| x.1.total_cmp(y.1)).map(|p| *p.0);
        }
    });
    src.give(bytes);
    top
}
