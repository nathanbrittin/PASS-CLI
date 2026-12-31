//! An index with profile scans as an index of centroids, in memory: the engine of `spectra.centroid` (`estimate`, `reduce`) applied to the peaks of the
//! index instead of an mzML, so a detection can centroid first without a file in between. The scans are the ones of the source with the profile
//! flag cleared; the arrays of the sections are those the ordinary builder makes (`mzidx::in_memory`), so the result reads like an index made from the
//! centroid mzML.

use std::sync::Arc;

use super::{estimate, Buf, Estimate, Over};
use crate::error::{Error, Result};
use crate::idxread::{Index, ReadAt, Scan};
use crate::json::Value;
use crate::layout::Layout;
use crate::mzidx::{self, ScanTable};
use crate::mzml::Spectrum;

/// The index of the centroids of `index` and the estimate they were made with.
pub struct Centroided {
    pub index: Index<Box<dyn ReadAt>>,
    pub estimate: Estimate,
    /// Centroids flagged merged and saturated.
    pub flagged: (usize, usize),
}

/// How many scans of `level` are profile, of the first `probe` ones (`(scans, profile)`).
pub fn profile_share<R: ReadAt>(index: &Index<R>, level: u8, probe: usize) -> (usize, usize) {
    index
        .scans
        .iter()
        .filter(|s| s.level == level)
        .take(probe)
        .fold((0, 0), |(n, p), s| (n + 1, p + usize::from(s.profile)))
}

/// The section of each scan and its position in it (scans of one level and polarity, in table order). A scan that does not say its polarity is in the
/// sections of both, as the index builder puts it there: one section when no scan of the level says it.
fn places(index: &Index<impl ReadAt>) -> Result<Vec<(usize, usize)>> {
    let missing = || Error::new("err.file.index").with("detail", "section");
    let mut count = vec![0usize; index.sections.len()];
    let mut out = Vec::with_capacity(index.scans.len());
    for s in index.scans.iter() {
        let signs: &[i8] = match s.polarity {
            1 => &[1],
            -1 => &[-1],
            _ => &[1, -1],
        };
        let (mut place, mut last) = (None, None);
        for &p in signs {
            let si = index.section_of(s.level, Some(p)).ok_or_else(missing)?;
            if last.replace(si) != Some(si) {
                place.get_or_insert((si, count[si]));
                count[si] += 1;
            }
        }
        out.push(place.ok_or_else(missing)?);
    }
    if count
        .iter()
        .zip(index.sections.iter())
        .enumerate()
        .any(|(i, (&c, s))| {
            s.n_scans != c
                && index
                    .keys
                    .iter()
                    .any(|(n, k)| *k == i && !n.ends_with("/all"))
        })
    {
        return Err(missing());
    }
    Ok(out)
}

/// The scans of `index` as those of a file of centroids: no profile, and no place in the source.
fn scans_without_profile<R: ReadAt>(index: &Index<R>) -> Vec<Scan> {
    let one = |s: &Scan| Scan {
        start: 0,
        end: 0,
        position: None,
        k: None,
        profile: false,
        ..s.clone()
    };
    index.scans.iter().map(one).collect()
}

/// The peaks of every section by position: `(m/z, intensity)` of each scan, the stream of `each_peak` gathered scan by scan.
type Peaks = Vec<Vec<(Vec<f64>, Vec<f64>)>>;

fn peaks_by_section<R: ReadAt>(index: &mut Index<R>) -> Result<Peaks> {
    let mut by_section: Peaks = vec![Vec::new(); index.sections.len()];
    let keyed: Vec<usize> = index
        .keys
        .iter()
        .filter(|(n, _)| !n.ends_with("/all"))
        .map(|(_, i)| *i)
        .collect();
    for si in keyed {
        let (n_scans, n_peaks) = (index.sections[si].n_scans, index.sections[si].n_peaks);
        let mut scans = vec![(Vec::new(), Vec::new()); n_scans];
        index.each_peak(si, 0, n_peaks, |pos, mz, y| {
            if let Some(s) = scans.get_mut(pos) {
                s.0.push(mz);
                s.1.push(y);
            }
        })?;
        by_section[si] = scans;
    }
    Ok(by_section)
}

/// Every scan as a spectrum, the profile ones reduced to their centroids with the estimate `e`; with the counts of centroids flagged merged and saturated.
fn reduced<R: ReadAt>(
    index: &Index<R>,
    places: &[(usize, usize)],
    by_section: &Peaks,
    e: &Estimate,
) -> (Vec<Spectrum>, (usize, usize)) {
    let mut flagged = (0, 0);
    let mut buf = Buf::default();
    let mut spectra: Vec<Spectrum> = Vec::with_capacity(index.scans.len());
    for (k, s) in index.scans.iter().enumerate() {
        let (si, pos) = places[k];
        let (mz, y) = by_section[si].get(pos).cloned().unwrap_or_default();
        let mut sp = Spectrum {
            index: k,
            level: s.level,
            rt: s.rt,
            polarity: s.polarity,
            profile: s.profile,
            intensity: y.iter().map(|&v| v as f32).collect(),
            wide: Some(y),
            mz,
            ..Spectrum::default()
        };
        if s.profile {
            super::convert::reduce(&mut sp, &e.params, &mut buf, &mut flagged);
        }
        spectra.push(sp);
    }
    (spectra, flagged)
}

/// The fallback peak width (Da) of a high-resolution file whose width could not be measured (`Estimate::peaks` 0).
pub const HR_FALLBACK_FWHM: f64 = 0.02;

/// The profile scans of `index` reduced to their centroids (`None` when it has no profile scan). `over` replaces the width and the threshold the
/// estimate finds, as in the `spectra.centroid` step. The scans that are centroids already, and every other scan, keep their points.
pub fn centroid_index<R: ReadAt>(index: &mut Index<R>, over: Over) -> Result<Option<Centroided>> {
    if !index.scans.iter().any(|s| s.profile) {
        return Ok(None);
    }
    let places = places(index)?;
    let by_section = peaks_by_section(index)?;
    // the estimate is made on at most 64 profile scans spread over the run, the way the conversion of an mzML does it
    let profile: Vec<usize> = (0..index.scans.len())
        .filter(|&k| index.scans[k].profile)
        .collect();
    let every = profile.len().div_ceil(64).max(1);
    let picked: Vec<&(Vec<f64>, Vec<f64>)> = profile
        .iter()
        .step_by(every)
        .filter_map(|&k| by_section[places[k].0].get(places[k].1))
        .filter(|s| !s.0.is_empty())
        .collect();
    if picked.is_empty() {
        return Ok(None);
    }
    let refs: Vec<(&[f64], &[f64])> = picked
        .iter()
        .map(|s| (s.0.as_slice(), s.1.as_slice()))
        .collect();
    // the fallback width when too few isolated peaks give one: 0.7 Da for a unit-resolution file; a high-resolution one at that width would melt
    // every ion of a Da into one centroid, so it falls back to the width of a 40 ppm peak at m/z 500
    let fallback = if index.hr1() { HR_FALLBACK_FWHM } else { 0.7 };
    let mut e = estimate(&refs, fallback);
    if let Some(w) = over.fwhm {
        e.params.w = w;
        e.params.wm = None;
    }
    e.params.k = over.threshold.unwrap_or(e.params.k);
    let (spectra, flagged) = reduced(index, &places, &by_section, &e);
    drop(by_section);
    e.merged = flagged.0;
    e.saturated = flagged.1;
    Ok(Some(Centroided {
        index: index_of(index, &spectra)?,
        estimate: e,
        flagged,
    }))
}

/// The index of `spectra`, the scans of `index` in order.
pub(super) fn index_of<R: ReadAt>(
    index: &Index<R>,
    spectra: &[Spectrum],
) -> Result<Index<Box<dyn ReadAt>>> {
    let table = ScanTable {
        level: index.scans.iter().map(|s| s.level).collect(),
        polarity: index.scans.iter().map(|s| s.polarity).collect(),
        rt: index.scans.iter().map(|s| s.rt).collect(),
        tic: index.scans.iter().map(|s| s.tic).collect(),
        // a high-resolution file stays one: its centroids keep the f32 MS1 sections and the ppm axis the recipe reads from `hr1`
        hr1: index.hr1(),
        ..ScanTable::default()
    };
    let made = mzidx::in_memory(&table, spectra)?;
    let scans = scans_without_profile(index);
    let run = run_with_chroms(&index.run);
    let layout = Layout::of_index(&index.source, &scans);
    layout
        .seed(&run, false)
        .ok_or_else(|| Error::new("error.badIndex"))?;
    // the tables of the source are replaced one by one; what it found in its own peaks is not kept
    let mut out = Index::of_tables(
        Box::new(made.bytes) as Box<dyn ReadAt>,
        (Arc::new(scans), made.keys, made.sections),
        if made.shared.is_empty() { 5 } else { 6 },
        (index.source.clone(), run),
        layout,
    );
    out.crcs = made.crcs;
    for one in made.shared {
        out.share(one, f64::NAN)?;
    }
    Ok(out)
}

/// `run` as an mzML index keeps it: the index of a vendor file has no chromatogram list, and the rebuilt one (read as an mzML index) needs one. The
/// centroids are for untargeted detection, which does not read chromatograms, so the list is empty.
fn run_with_chroms(run: &Value) -> Value {
    let mut o = match run {
        Value::Obj(o) => o.clone(),
        _ => Vec::new(),
    };
    if !o.iter().any(|(k, _)| k == "chromatograms") {
        o.push(("chromatograms".into(), Value::Arr(Vec::new())));
    }
    Value::Obj(o)
}
