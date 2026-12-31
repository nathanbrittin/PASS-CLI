//! Dwell time of an SRM or SIM chromatogram id (ms), which the mzML writer turns into the `MS_dwell_time` userParam (seconds, as msconvert writes it)
//! that `mzmlhead` reads back; and what the header of a chromatogram says besides its ions (`ChromTerms`), for the ids that spell none of it.

use crate::json::{Out, Value};
use crate::spechead::{Head, Stage};

/// The dwell time (ms) an SRM chromatogram id spells (`dwell=...`).
pub fn id_dwell(id: &str) -> Option<f64> {
    id.split_whitespace()
        .find_map(|w| w.strip_prefix("dwell=")?.parse().ok())
}

/// The `MS_dwell_time` userParam of the dwell the terms give or, without one, the id spells, in seconds (rounded off the float noise of the division);
/// empty when neither says it.
pub fn dwell_param(id: &str, terms: &ChromTerms) -> String {
    let seconds = terms.dwell.or_else(|| id_dwell(id).map(|ms| ms / 1000.0));
    seconds.map_or(String::new(), |s| {
        format!(
            "<userParam name=\"MS_dwell_time\" value=\"{}\"/>",
            crate::json::round(s, 7)
        )
    })
}

/// What the header of a chromatogram says besides its kind, its ions and its unit. A reader that finds these terms hands them over with the entry of
/// the chromatogram; one whose ids spell them (the vendor files) leaves them out, and the writer takes them from the id.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct ChromTerms {
    /// +1 or -1, 0 when the file does not say.
    pub polarity: i8,
    /// `MS:1000045` collision energy, eV.
    pub ce: Option<f64>,
    /// `MS_dwell_time`, seconds.
    pub dwell: Option<f64>,
    /// Lower and upper offsets (`MS:1000828`, `MS:1000829`) of the isolation windows of Q1 and Q3.
    pub q1: [Option<f64>; 2],
    pub q3: [Option<f64>; 2],
}

impl ChromTerms {
    pub(crate) fn of(h: &Head) -> ChromTerms {
        let offsets = |s: Option<&Stage>| {
            ["MS:1000828", "MS:1000829"].map(|a| s.and_then(|s| s.window.float(a)))
        };
        ChromTerms {
            polarity: h.polarity(),
            ce: h.precursors.first().and_then(Stage::energy),
            dwell: h.named("MS_dwell_time"),
            q1: offsets(h.precursors.first()),
            q3: offsets(h.products.first()),
        }
    }

    pub fn is_empty(&self) -> bool {
        *self == ChromTerms::default()
    }

    /// `[polarity, ce, dwell, q1 lower, q1 upper, q3 lower, q3 upper]`: how a readers module of the site gives them to the engine.
    pub fn json(&self, o: &mut Out) {
        o.raw("[").int(i64::from(self.polarity));
        let [a, b] = self.q1;
        let [c, d] = self.q3;
        for v in [self.ce, self.dwell, a, b, c, d] {
            o.raw(",").opt(v);
        }
        o.raw("]");
    }

    /// The terms `json` wrote; none for a missing value.
    pub fn from_json(v: Option<&Value>) -> ChromTerms {
        let n = |i: usize| v.and_then(|v| v.at(i)).and_then(Value::f64);
        ChromTerms {
            polarity: n(0).unwrap_or(0.0) as i8,
            ce: n(1),
            dwell: n(2),
            q1: [n(3), n(4)],
            q3: [n(5), n(6)],
        }
    }
}

#[cfg(test)]
#[path = "mzmlsrm_tests.rs"]
mod tests;
