//! The unit of a retention time term (`unitAccession` or `unitName`), shared by every mzML read path through `spechead`.

use super::Term;

/// The unit of a retention time (`MS:1000016` requires one; a missing unit is read as minutes and said so).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RtUnit {
    Minute,
    Second,
    Millisecond,
    Hour,
    Missing,
}

impl RtUnit {
    #[cfg_attr(target_arch = "wasm32", inline(never))]
    pub fn of(t: &Term) -> RtUnit {
        match (t.unit_acc.as_str(), t.unit_name.as_str()) {
            ("UO:0000031", _) | (_, "minute") => RtUnit::Minute,
            ("UO:0000010", _) | (_, "second") => RtUnit::Second,
            ("UO:0000028", _) | (_, "millisecond") => RtUnit::Millisecond,
            ("UO:0000032", _) | (_, "hour") => RtUnit::Hour,
            _ => RtUnit::Missing,
        }
    }
    /// Minutes per unit.
    pub fn minutes(self) -> f64 {
        match self {
            RtUnit::Minute | RtUnit::Missing => 1.0,
            RtUnit::Second => 1.0 / 60.0,
            RtUnit::Millisecond => 1.0 / 60_000.0,
            RtUnit::Hour => 60.0,
        }
    }
}
