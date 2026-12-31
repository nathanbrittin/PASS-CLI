//! Which functions of a Waters file hold the reference scans of the lock mass, from what the scans say. One rule for the scan table
//! (`scantable::undeclared`) and for the steps that decode a whole mzML (`spectra.ms2` with `dia_pseudo`).
//! The rule is strict: a sparse MSe function is as rare as a lock mass, so its energy and its peaks are looked at.

/// A lock-mass function has at most one scan for this many survey scans (an MSe function has about one for each).
const LOCK_SHARE: usize = 10;
/// Its window covers at least this share of the survey window, or this width (m/z) when the survey declares none.
const LOCK_COVER: f64 = 0.8;
const LOCK_WIDTH: f64 = 300.0;
/// Up to this collision energy (eV) the ions pass whole; the high-energy function of MSe starts above it.
const LOCK_ENERGY: f64 = 10.0;
/// Scans looked at, and how far the reference ion may move between them (m/z).
const LOCK_LOOKS: usize = 12;
const LOCK_DRIFT: f64 = 0.05;
/// A lock-mass function written as MS1 has no energy to prove it, but its spray may stop before the run ends: this many looks may show another ion.
const LOCK_MISSES: usize = 2;

/// The Waters function of a native id (`function=2 process=0 scan=1`).
pub fn function(native: &str) -> Option<&str> {
    native.strip_prefix("function=")?.split(' ').next()
}

/// What the header of a scan says for the rule.
#[derive(Clone, Copy)]
pub struct Head<'a> {
    pub function: Option<&'a str>,
    pub level: u8,
    /// The scan already has a type of its own.
    pub typed: bool,
    pub rt: f64,
    /// Isolation window `(low, high)`.
    pub iso: Option<(f64, f64)>,
    /// Collision energy (eV).
    pub ce: Option<f64>,
}

/// The scans of a run: `n` of them and the head of each.
pub struct Scans<'a, 'f> {
    pub n: usize,
    pub head: &'f dyn Fn(usize) -> Head<'a>,
    /// Scan window of the survey, when the file declares one.
    pub window: Option<(f64, f64)>,
}

impl<'a> Scans<'a, '_> {
    fn iter(&self) -> impl Iterator<Item = Head<'a>> + '_ {
        (0..self.n).map(self.head)
    }

    /// The lock-mass functions: a sparse full-range MS2 function at a transmission energy, or a sparse MS1 function beside the survey, whose tallest peak
    /// is always the same ion. `top` is the m/z of the tallest peak of a scan (`None`: it cannot be read and proves nothing).
    pub fn lock_functions(&self, top: &mut dyn FnMut(usize) -> Option<f64>) -> Vec<&'a str> {
        let mut found = self.sparse();
        found.retain(|f| {
            let own: Vec<usize> = (0..self.n)
                .filter(|&k| (self.head)(k).function == Some(f))
                .collect();
            let ms1 = own.iter().any(|&k| (self.head)(k).level == 1);
            same_tallest_ion(&own, top, if ms1 { LOCK_MISSES } else { 0 })
        });
        found
    }

    /// The functions whose headers fit a lock mass: one full-range window, few scans over the whole run, one declared energy that breaks no ion.
    fn sparse(&self) -> Vec<&'a str> {
        let surveys = self.iter().filter(|r| r.level == 1).count();
        let survey = self.main_survey();
        let need = self
            .window
            .map_or(LOCK_WIDTH, |(a, b)| LOCK_COVER * (b - a));
        let (from, to) = span(self.iter());
        let (mut found, mut seen): (Vec<&str>, Vec<&str>) = (Vec::new(), Vec::new());
        for r in self.iter().filter(|r| r.level <= 2 && !r.typed) {
            let Some(f) = r.function.filter(|f| !seen.contains(f)) else {
                continue;
            };
            seen.push(f);
            let own = || self.iter().filter(|q| q.function == Some(f));
            let n = own().count();
            let (a, b) = span(own());
            if 2.0 * (b - a) < to - from {
                continue;
            }
            // the most frequent MS1 function is the survey: a sparse one beside it is measured against that alone
            let fits = if r.level == 1 {
                n >= LOCK_LOOKS && n * LOCK_SHARE <= survey
            } else {
                n >= 3
                    && n * LOCK_SHARE <= surveys
                    && r.iso.is_some_and(|(lo, hi)| hi - lo >= need)
                    && r.ce.is_some_and(|v| v <= LOCK_ENERGY)
                    && own().all(|q| q.level == 2 && q.iso == r.iso && q.ce == r.ce)
            };
            if fits {
                found.push(f);
            }
        }
        found
    }

    /// The scans of the MS1 function that has the most.
    fn main_survey(&self) -> usize {
        let mut count: Vec<(&str, usize)> = Vec::new();
        for f in self
            .iter()
            .filter(|r| r.level == 1)
            .filter_map(|r| r.function)
        {
            match count.iter_mut().find(|e| e.0 == f) {
                Some((_, n)) => *n += 1,
                None => count.push((f, 1)),
            }
        }
        count.into_iter().map(|(_, n)| n).max().unwrap_or(0)
    }
}

/// Whether the tallest peak of `LOCK_LOOKS` scans, spread over the function, is one ion: the reference compound.
/// Up to `misses` looks may show another ion.
fn same_tallest_ion(
    scans: &[usize],
    top: &mut dyn FnMut(usize) -> Option<f64>,
    mut misses: usize,
) -> bool {
    let looks = scans.len().min(LOCK_LOOKS);
    let mut ion: Option<f64> = None;
    for k in 0..looks {
        let Some(mz) = top(scans[k * (scans.len() - 1) / (looks - 1).max(1)]) else {
            return false;
        };
        if (mz - *ion.get_or_insert(mz)).abs() > LOCK_DRIFT {
            if misses == 0 {
                return false;
            }
            misses -= 1;
        }
    }
    looks > 0
}

fn span<'a>(heads: impl Iterator<Item = Head<'a>>) -> (f64, f64) {
    heads.fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), r| {
        (a.min(r.rt), b.max(r.rt))
    })
}
