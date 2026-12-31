//! The lock mass correction as a function of the retention time: true m/z of the reference over the measured one, on the straight line between two
//! measures and the nearest one before the first and after the last. Used by the Waters folders (`waters::lockmass`) and UNIFI packages (`uep::lock`).
#![cfg(any(feature = "uep", feature = "waters", feature = "tutte"))]

#[derive(Debug, Clone)]
pub(crate) struct Ratios(Vec<(f64, f64)>);

impl Ratios {
    /// `None` without a measure; `rows` are (minutes, true over measured).
    pub(crate) fn new(mut all: Vec<(f64, f64)>) -> Option<Ratios> {
        mzlab_core::sortc::slice_by(&mut all, |a, b| a.0.total_cmp(&b.0));
        // two references measured together count as one, their mean
        let rows: Vec<(f64, f64)> = all
            .chunk_by(|a, b| a.0 == b.0)
            .map(|same| {
                let sum: f64 = same.iter().map(|m| m.1).sum();
                (same[0].0, sum / same.len() as f64)
            })
            .collect();
        (!rows.is_empty()).then_some(Ratios(rows))
    }

    /// What an m/z at `rt` is multiplied by.
    pub(crate) fn at(&self, rt: f64) -> f64 {
        let i = self.0.partition_point(|m| m.0 <= rt);
        let (Some(b), Some(a)) = (self.0.get(i), i.checked_sub(1).map(|i| self.0[i])) else {
            return self.0[i.min(self.0.len() - 1)].1;
        };
        a.1 + (b.1 - a.1) * ((rt - a.0) / (b.0 - a.0))
    }

    pub(crate) fn measures(&self) -> usize {
        self.0.len()
    }
}

/// The correction in parts per million, as the header of a scan gives it.
pub(crate) fn ppm(ratio: f64) -> f64 {
    ((ratio - 1.0) * 1e10).round() / 1e4
}
