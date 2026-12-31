//! Which MS1 scans of a Waters file can be the parent of an MS2: neither the folder nor msconvert writes the reference, so an MS2 follows the last survey scan
//! before it. A second MS1 function over the same stretch of the run (the lock mass above all) is no survey: the ion was not chosen there.

use super::super::Row;

/// One MS1 function in one polarity: its scans and the time they cover.
struct Survey<'a> {
    function: &'a str,
    polarity: i8,
    scans: usize,
    from: f64,
    to: f64,
}

impl Survey<'_> {
    /// Both run over at least half of the shorter one; functions that follow each other in time do not.
    fn beside(&self, o: &Survey) -> bool {
        let shorter = (self.to - self.from).min(o.to - o.from);
        self.to.min(o.to) - self.from.max(o.from) >= 0.5 * shorter
    }
}

/// The MS1 functions, by name and polarity, that run beside one with more scans (the first of the file when they have the same number).
pub(super) fn beside_the_survey(rows: &[Row]) -> Vec<(&str, i8)> {
    let mut all: Vec<Survey> = Vec::new();
    for r in rows.iter().filter(|r| r.level == 1) {
        let Some(f) = crate::functions::of_native(&r.native) else {
            continue;
        };
        let known = all
            .iter_mut()
            .find(|s| s.function == f && s.polarity == r.polarity);
        if let Some(s) = known {
            s.scans += 1;
            (s.from, s.to) = (s.from.min(r.rt), s.to.max(r.rt));
        } else {
            all.push(Survey {
                function: f,
                polarity: r.polarity,
                scans: 1,
                from: r.rt,
                to: r.rt,
            });
        }
    }
    let more = |k: usize, s: &Survey, j: usize, o: &Survey| {
        o.polarity == s.polarity && (o.scans > s.scans || (o.scans == s.scans && j < k))
    };
    let out = all.iter().enumerate().filter(|(k, s)| {
        all.iter()
            .enumerate()
            .any(|(j, o)| more(*k, s, j, o) && s.beside(o))
    });
    out.map(|(_, s)| (s.function, s.polarity)).collect()
}
