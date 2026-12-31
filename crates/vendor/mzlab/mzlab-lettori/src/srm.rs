//! SRM/MRM stored as scans: a level-2 scan with an SRM (or CRM) filter whose points are the products of one precursor becomes, per transition, a chromatogram
//! with the id `SRM SIC Q1=<q1> Q3=<q3>` (`mzmlhead::srm_id` reads it), followed by ` ce=<eV>` when the collision energy is known and ` polarity=positive`
//! or ` polarity=negative` when the polarity is known, then ` name=<compound>` when the method names it. The Q3 of a point is its m/z (the centre of the product window; ProteoWizard writes the same),
//! or the centre of its window where that is wide (`WIDE`). The collision energy comes from the
//! `@cid25.0` of the filter or, when the filter has none (the TSQ filters never have), from the transition table of `method/1` (`ms…transitions`), which also
//! gives the polarity of the transition (a TSQ scan carries a fixed polarity) and the name of its compound.
use mzlab_core::error::Result;
use mzlab_core::mzml::{ChromKind, Chromatogram, Spectrum};
use mzlab_core::mzmlwrite::{Header, SpectrumExtra};
use mzlab_core::readers::{
    damages_one, ChromatogramEntry, Field, Format, Losses, Reader, Sample, ScanEntry,
};

/// A row of the method table closer than this (m/z) to the Q3 of a transition describes it.
pub const Q3_TOLERANCE: f64 = 0.005;
/// A row of the method table closer than this (m/z) to the Q1 of a transition describes it.
pub const Q1_TOLERANCE: f64 = 0.005;
/// Rows of the method table this close (m/z) to the nearest one are the same transition listed again.
const SAME_ROW: f64 = 2e-4;
/// A product window wider than this (m/z) was scanned: the m/z of its point moves from scan to scan, so the window names the transition.
const WIDE: f64 = 0.01;
/// The scans of a `.wiff` have no filter, so the module of the site that reads only those files leaves the traces from the scans out.
const FILTERS: bool = cfg!(not(feature = "sciex")) || cfg!(feature = "tutte");
const UNITS: &str = "number of detector counts";

pub(crate) fn srm_filter(f: &str) -> bool {
    let f = f.to_ascii_lowercase();
    f.contains("srm") || f.contains("mrm") || f.contains("crm")
}

/// The collision energy of a filter: the number after `@cid` (or `@hcd`, …) of the first reaction.
fn ce_of_the_filter(f: &str) -> Option<f64> {
    let after = f.get(f.find('@')? + 1..)?;
    let n = after.trim_start_matches(|c: char| c.is_ascii_alphabetic());
    let fine = n
        .find(|c: char| !(c.is_ascii_digit() || c == '.'))
        .unwrap_or(n.len());
    n.get(..fine)?.parse().ok().filter(|v: &f64| *v > 0.0)
}

/// A transition of the table of the method: `(q1, q3, collision energy, polarity, compound)`.
type FromMethod = (f64, f64, Option<f64>, i8, String);

/// The string after `"name":` in `seg`, its escapes undone; blanks for control characters (the id of a chromatogram is one line). Empty when absent.
fn name_of(seg: &str) -> String {
    let mut out = String::new();
    let Some(rest) = seg
        .find("\"name\":")
        .and_then(|k| seg.get(k + 7..)?.trim_start().strip_prefix('"'))
    else {
        return out;
    };
    let mut c = rest.chars();
    while let Some(x) = c.next() {
        out.push(match x {
            '"' => return out.trim().to_string(),
            '\\' => match c.next() {
                Some('u') => {
                    let hex: String = c.by_ref().take(4).collect();
                    u32::from_str_radix(&hex, 16)
                        .ok()
                        .and_then(char::from_u32)
                        .filter(|v| !v.is_control())
                        .unwrap_or(' ')
                }
                Some(e @ ('"' | '\\' | '/')) => e,
                _ => ' ',
            },
            x => x,
        });
    }
    String::new()
}

/// The number after `"key":` in `seg` (the document is written by `method.rs`, so keys are quoted and followed by a colon and, at most, one blank).
fn number_of(seg: &str, key: &str) -> Option<f64> {
    let k = seg.find(key)?;
    let rest = seg.get(k + key.len()..)?.trim_start();
    let end = rest
        .find(|c: char| !(c.is_ascii_digit() || matches!(c, '.' | '-' | '+' | 'e' | 'E')))
        .unwrap_or(rest.len());
    rest.get(..end)?
        .parse()
        .ok()
        .filter(|v: &f64| v.is_finite())
}

/// The transitions of the `method/1` document `m` (`ms.periods[].experiments[].transitions[]`), read without a JSON parser (the module is size-capped): every
/// `"q1":` opens a transition that goes on to the next one. Nothing when `m` has none or cannot be read.
fn transitions_of_the_method(m: &str) -> Vec<FromMethod> {
    let Some(from) = m.find("\"transitions\"") else {
        return Vec::new();
    };
    let mut out = Vec::new();
    let mut starts: Vec<usize> = m
        .match_indices("\"q1\":")
        .map(|(i, _)| i)
        .filter(|i| *i > from && m.get(i.saturating_sub(1)..*i) != Some("\\"))
        .collect();
    starts.push(m.len());
    for w in starts.windows(2) {
        let Some(seg) = m.get(w[0]..w[1]) else {
            continue;
        };
        let (Some(q1), Some(q3)) = (number_of(seg, "\"q1\":"), number_of(seg, "\"q3\":")) else {
            continue;
        };
        let pol = match seg.find("\"polarity\":").and_then(|k| seg.get(k + 11..)) {
            Some(r) if r.trim_start().starts_with("\"positive\"") => 1,
            Some(r) if r.trim_start().starts_with("\"negative\"") => -1,
            _ => 0,
        };
        out.push((q1, q3, number_of(seg, "\"ce_eV\":"), pol, name_of(seg)));
    }
    out
}

struct Transition {
    q1: f64,
    q3: f64,
    ce: Option<f64>,
    polarity: i8,
    name: String,
    time: Vec<f64>,
    intensity: Vec<f64>,
}

/// A reader that also gives the SRM traces of the scans of the reader it wraps (unless that one has SRM chromatograms of its own).
pub struct SrmFromScans {
    inner: Box<dyn Reader>,
    /// The traces of each sample asked for so far (a few at most: a list is enough).
    cache: Vec<(usize, Vec<Chromatogram>)>,
}

impl SrmFromScans {
    pub fn new(inner: Box<dyn Reader>) -> Self {
        SrmFromScans {
            inner,
            cache: Vec::new(),
        }
    }

    fn traces(&mut self, c: usize) -> Result<&Vec<Chromatogram>> {
        let i = match self.cache.iter().position(|(k, _)| *k == c) {
            Some(i) => i,
            None => {
                let t = self.build(c)?;
                self.cache.push((c, t));
                self.cache.len() - 1
            }
        };
        Ok(&self.cache[i].1)
    }

    fn build(&mut self, c: usize) -> Result<Vec<Chromatogram>> {
        if !FILTERS
            || self
                .inner
                .chromatograms(c)?
                .iter()
                .any(|v| v.tipo == ChromKind::Srm)
        {
            return Ok(Vec::new());
        }
        // a copy of the SRM scans only: the whole index of a run of a million scans weighs hundreds of MB
        let index = self.inner.index_without_tic(c)?.iter().enumerate();
        let rows: Vec<(usize, ScanEntry)> = index
            .filter(|(_, r)| scan_srm(r))
            .map(|(k, r)| (k, r.clone()))
            .collect();
        let mut tr = transitions_from_the_scans(&mut *self.inner, c, &rows)?;
        if !tr.is_empty()
            && let Ok(m) = self.inner.method(c)
        {
            complete_from_method(&m, &mut tr);
        }
        Ok(tr.into_iter().enumerate().map(chromatogram_of).collect())
    }
}

/// `v` in thousandths of m/z, the precision of the labels.
fn milli(v: f64) -> i64 {
    (v * 1e3).round() as i64
}

/// One transition for every distinct (Q1, Q3, polarity, collision energy) of `rows`, the SRM scans with their numbers.
fn transitions_from_the_scans(
    inner: &mut dyn Reader,
    c: usize,
    rows: &[(usize, ScanEntry)],
) -> Result<Vec<Transition>> {
    let mut tr: Vec<Transition> = Vec::new();
    let mut short = Vec::new();
    for (k, r) in rows {
        let q1 = as_written(r.precursore.unwrap_or(0.0));
        let s = match inner.scan(c, *k) {
            Ok(s) => s,
            // a scan whose data do not decode is counted by the read, the transitions keep the others
            Err(e) if damages_one(&e) => continue,
            Err(e) => return Err(e),
        };
        let ce = ce_of_the_filter(&r.filtro);
        let points = match counts_of_the_windows(&r.filtro, &s) {
            Some(p) => p,
            None => {
                if s.mz.len() < ranges_of_the_filter(&r.filtro).count() {
                    short.push((r, q1, ce, s.mz.clone()));
                }
                let y = (0..s.mz.len()).map(|i| s.intensity_f64(i));
                s.mz.iter().copied().zip(y).collect()
            }
        };
        for (q3, y) in points {
            // one trace per label as it is written (3 decimals): two transitions 0.001 apart stay two, as in the method
            let j = match tr.iter().position(|t| {
                milli(t.q1) == milli(q1)
                    && milli(t.q3) == milli(q3)
                    && t.polarity == r.polarita
                    && t.ce == ce
            }) {
                Some(j) => j,
                None => {
                    tr.push(Transition {
                        q1,
                        // the m/z of a point is stored as f32: 246.108 would otherwise print as 246.10800170898438
                        q3: (q3 * 1e3).round() / 1e3,
                        ce,
                        polarity: r.polarita,
                        name: String::new(),
                        time: Vec::new(),
                        intensity: Vec::new(),
                    });
                    tr.len() - 1
                }
            };
            tr[j].time.push(r.rt);
            tr[j].intensity.push(y);
        }
    }
    for (r, q1, ce, mz) in short {
        for (lo, hi) in ranges_of_the_filter(&r.filtro) {
            let inside = |v: f64| (lo - 1e-3..=hi + 1e-3).contains(&v);
            if !mz.iter().any(|v| inside(*v)) {
                let same = |t: &&mut Transition| {
                    milli(t.q1) == milli(q1) && t.polarity == r.polarita && t.ce == ce
                };
                let mut fit = tr.iter_mut().filter(same).filter(|t| inside(t.q3));
                // two traces in one range: the scan does not say which one it measured
                if let (Some(t), None) = (fit.next(), fit.next()) {
                    let at = t.time.partition_point(|v| *v < r.rt);
                    t.time.insert(at, r.rt);
                    t.intensity.insert(at, 0.0);
                }
            }
        }
    }
    Ok(tr)
}

/// (centre, counts) of each product window of a scan that has a wide one: its points added up, zero with none. `None` when no window is wide.
fn counts_of_the_windows(filter: &str, s: &Spectrum) -> Option<Vec<(f64, f64)>> {
    if !ranges_of_the_filter(filter).any(|(lo, hi)| hi - lo > WIDE) {
        return None;
    }
    let counts = |(lo, hi): (f64, f64)| {
        let inside = |(_, v): &(usize, &f64)| (lo - 1e-3..=hi + 1e-3).contains(*v);
        let points = s.mz.iter().enumerate().filter(inside);
        // the sum of nothing is -0.0
        let sum = points.fold(0.0, |y, (i, _)| y + s.intensity_f64(i));
        (f64::midpoint(lo, hi), sum)
    };
    Some(ranges_of_the_filter(filter).map(counts).collect())
}

/// The product ranges of a filter: `[76.039-76.041, 115.229-115.231]`. A scan with no signal in one holds no point for it: the detector counted zero.
fn ranges_of_the_filter(f: &str) -> impl Iterator<Item = (f64, f64)> + '_ {
    let list = f.split_once('[').and_then(|(_, r)| r.split_once(']'));
    list.map_or("", |(r, _)| r).split(',').filter_map(|t| {
        let (lo, hi) = t.split_once('-')?;
        Some((lo.trim().parse().ok()?, hi.trim().parse().ok()?))
    })
}

fn chromatogram_of((index, t): (usize, Transition)) -> Chromatogram {
    Chromatogram {
        index,
        id: id_di(&t),
        kind: ChromKind::Srm,
        q1: Some(t.q1),
        q3: Some(t.q3),
        unit: UNITS.into(),
        time: t.time,
        intensity: t.intensity,
    }
}

/// The collision energy, the polarity and the name of the transitions that the scans do not give, from the rows of the method table nearest to each: two transitions
/// 0.001 apart take their own row, and a transition the table lists several times takes what all its rows say. Where they differ the scans' own values stay.
fn complete_from_method(m: &str, tr: &mut [Transition]) {
    let table = transitions_of_the_method(m);
    for t in tr.iter_mut() {
        let gap = |r: &FromMethod| {
            let (a, b) = ((r.0 - t.q1).abs(), (r.1 - t.q3).abs());
            (a <= Q1_TOLERANCE && b <= Q3_TOLERANCE).then_some(a + b)
        };
        let best = table.iter().filter_map(gap).fold(f64::INFINITY, f64::min);
        let mut found: Option<(Option<f64>, i8, &str)> = None;
        for r in &table {
            if gap(r).is_some_and(|g| g <= best + SAME_ROW) {
                found = Some(match found {
                    None => (r.2, r.3, r.4.as_str()),
                    Some((ce, pol, name)) => (
                        ce.filter(|v| r.2 == Some(*v)),
                        if r.3 == pol { pol } else { 0 },
                        if r.4 == name { name } else { "" },
                    ),
                });
            }
        }
        let Some((ce, pol, name)) = found else {
            continue;
        };
        t.name = name.to_string();
        t.ce = t.ce.or(ce);
        if pol != 0 {
            t.polarity = pol;
        }
    }
}

/// `v` with the fewest decimals that give its single-precision value back: 89.113, not 89.11299896240234 (the older TSQ events hold Q1 so).
fn as_written(v: f64) -> f64 {
    let single = v as f32;
    if f64::from(single) != v {
        return v;
    }
    let mut unit = 1.0;
    for _ in 0..8 {
        let short = (v * unit).round() / unit;
        if short as f32 == single {
            return short;
        }
        unit *= 10.0;
    }
    v
}

/// `SRM SIC Q1=… Q3=…`, then ` ce=…` and ` polarity=positive` or ` polarity=negative` when they are known (msconvert writes both),
/// then ` name=…`, last because it runs to the end of the line.
fn id_di(t: &Transition) -> String {
    let mut id = format!("SRM SIC Q1={} Q3={}", t.q1, t.q3);
    if let Some(ce) = t.ce {
        id.push_str(&format!(" ce={ce}"));
    }
    match t.polarity.signum() {
        -1 => id.push_str(" polarity=negative"),
        1 => id.push_str(" polarity=positive"),
        _ => {}
    }
    if !t.name.is_empty() {
        id.push_str(" name=");
        id.push_str(&t.name);
    }
    id
}

fn scan_srm(v: &ScanEntry) -> bool {
    v.livello == 2 && v.precursore.is_some() && srm_filter(&v.filtro)
}

impl Reader for SrmFromScans {
    fn format(&self) -> Format {
        self.inner.format()
    }
    fn samples(&self) -> &[Sample] {
        self.inner.samples()
    }
    #[rustfmt::skip]    fn unindexed(&self) -> (usize, usize) { self.inner.unindexed() }
    #[rustfmt::skip]    fn listing(&mut self) -> mzlab_core::readers::Listing { self.inner.listing() }
    fn missing(&mut self, c: usize) -> usize {
        self.inner.missing(c)
    }
    fn refused(&mut self, c: usize) -> Option<mzlab_core::Error> {
        self.inner.refused(c)
    }
    fn losses(&mut self, c: usize) -> Result<Losses> {
        self.inner.losses(c)
    }
    fn join_moving_windows(&mut self, c: usize) -> Result<Option<(usize, usize)>> {
        self.inner.join_moving_windows(c)
    }
    fn leave_lock_mass(&mut self, c: usize) -> Result<bool> {
        self.cache.clear();
        self.inner.leave_lock_mass(c)
    }
    // The account `conversion/1` gives of the mzML is the reader's own: the wrapper adds traces, not gaps.
    fn leave_profiles(&mut self) -> usize {
        // the numbers of the scans change with it
        self.cache.clear();
        self.inner.leave_profiles()
    }
    fn not_carried(&self) -> &'static [(&'static str, &'static str)] {
        self.inner.not_carried()
    }
    fn index(&mut self, c: usize) -> Result<&[ScanEntry]> {
        self.inner.index(c)
    }
    fn index_without_tic(&mut self, c: usize) -> Result<&[ScanEntry]> {
        self.inner.index_without_tic(c)
    }
    fn worker_cache_bytes(&self) -> usize {
        self.inner.worker_cache_bytes()
    }
    fn worker_scan(&mut self, c: usize, k: usize, limit: usize) -> Option<Spectrum> {
        self.inner.worker_scan(c, k, limit)
    }
    fn decoded_elsewhere(&mut self, c: usize, k: usize, s: &Spectrum) -> Result<()> {
        self.inner.decoded_elsewhere(c, k, s)
    }
    fn scan(&mut self, c: usize, k: usize) -> Result<Spectrum> {
        self.inner.scan(c, k)
    }
    fn scan_data(&mut self, c: usize, k: usize) -> Result<Spectrum> {
        self.inner.scan_data(c, k)
    }
    // the profile points of a Thermo scan: without this the wrapper answers `None` and `--peaks profile` refuses a file that has them
    fn scan_profile(&mut self, c: usize, k: usize) -> Result<Option<Spectrum>> {
        self.inner.scan_profile(c, k)
    }
    fn scan_header(&mut self, c: usize, k: usize) -> Result<Vec<Field>> {
        self.inner.scan_header(c, k)
    }
    fn chromatograms(&mut self, c: usize) -> Result<Vec<ChromatogramEntry>> {
        let mut v = self.inner.chromatograms(c)?;
        let extra = self.traces(c)?;
        v.extend(extra.iter().map(|t| ChromatogramEntry {
            id: t.id.clone(),
            tipo: t.kind,
            unita: t.unit.clone(),
            terms: Default::default(),
        }));
        Ok(v)
    }
    fn chromatogram(&mut self, c: usize, id: &str) -> Result<Chromatogram> {
        if let Some(t) = self.traces(c)?.iter().find(|t| t.id == id) {
            return Ok(t.clone());
        }
        self.inner.chromatogram(c, id)
    }
    fn dad_map(&mut self, c: usize) -> Result<Option<String>> {
        self.inner.dad_map(c)
    }
    fn dad_spectrum(&mut self, c: usize, rt0: f64, rt1: f64) -> Result<Option<String>> {
        self.inner.dad_spectrum(c, rt0, rt1)
    }
    fn dad_wavelength(&mut self, c: usize, nm0: f64, nm1: f64) -> Result<Option<String>> {
        self.inner.dad_wavelength(c, nm0, nm1)
    }
    fn dad_propose(&mut self, c: usize, rt0: f64, rt1: f64) -> Result<Option<String>> {
        self.inner.dad_propose(c, rt0, rt1)
    }
    #[cfg(any(
        not(target_family = "wasm"),
        feature = "agilent",
        feature = "sciex",
        feature = "thermo",
        feature = "waters",
        feature = "shimadzu",
        feature = "bruker",
        feature = "brukerbaf",
        feature = "aperti",
        feature = "misc",
        feature = "traces",
        feature = "hdf5",
        feature = "mzpeak"
    ))]
    fn dad_data(&mut self, c: usize) -> Result<Option<mzlab_core::wiff::dad::DadData>> {
        self.inner.dad_data(c)
    }
    fn method(&mut self, c: usize) -> Result<String> {
        self.inner.method(c)
    }
    fn mzml_header(&mut self, c: usize) -> Result<Option<Header>> {
        self.inner.mzml_header(c)
    }
    // the light header of the scan table (a Thermo `.raw` does not hash the whole file for it)
    fn table_header(&mut self, c: usize) -> Result<Option<Header>> {
        self.inner.table_header(c)
    }
    fn extra_mzml(&self, s: &Spectrum) -> SpectrumExtra {
        self.inner.extra_mzml(s)
    }
    fn scan_extra(&mut self, c: usize, k: usize, s: &Spectrum) -> SpectrumExtra {
        let mut e = self.inner.scan_extra(c, k, s);
        #[cfg(feature = "thermo")]
        if let Ok(t) = self.traces(c) {
            energy::fill(&mut e, s, t);
        }
        e
    }
    fn row_extra(&mut self, c: usize, k: usize, s: &Spectrum) -> SpectrumExtra {
        self.inner.row_extra(c, k, s)
    }
    #[cfg(feature = "sciex")]
    fn variant(&mut self, c: usize) -> bool {
        self.inner.variant(c)
    }
}

/// True when sample `c` of `l` has scans that are SRM transitions.
pub fn has_srm_scans(l: &mut dyn Reader, c: usize) -> bool {
    l.index_without_tic(c)
        .map(|i| i.iter().any(scan_srm))
        .unwrap_or(false)
}

#[cfg(feature = "thermo")]
#[path = "srm_energy.rs"]
mod energy;

#[cfg(test)]
#[path = "srm_tests.rs"]
mod tests;
