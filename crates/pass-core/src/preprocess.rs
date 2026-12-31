//! Per-spectrum cleaning and run-wide filters.
//!
//! Output invariants, relied on by [`crate::similarity`]: within a spectrum,
//! peaks are m/z-ascending, have finite intensity > 0, and are more than
//! `2 * tolerance.at(mz)` apart (closer peaks are merged, intensities summed,
//! m/z intensity-weighted).
//!
//! Per-spectrum order: centroid (profile only) -> drop non-positive -> merge ->
//! precursor removal (MS2) -> noise_factor, min_intensity, min_relative ->
//! top_n. Run-wide, in `finish`: blank subtraction (MS1), then background (MS1).

use crate::features::BlankRun;
use crate::raw::RawStore;
use crate::similarity::within;
use crate::{
    input::RunSource, Error, Params, PrecursorRemoval, RawSpectrum, Result, SpectrumMeta, SpectrumSet, Tolerance,
};
use serde::Serialize;

/// Below this many spectra, "present in a fraction of the run" means nothing.
const MIN_BACKGROUND_SPECTRA: usize = 10;

#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize)]
pub struct LevelSummary {
    pub spectra: u32,
    pub peaks_in: u64,
    pub peaks_kept: u64,
    /// Spectra left with fewer than `network.min_matched` peaks.
    pub sparse_spectra: u32,
    pub centroided_profile: u32,
    pub blank_peaks_removed: u64,
    pub background_peaks_removed: u64,
}

#[derive(Debug, Clone, Default)]
pub struct Dataset {
    pub ms1: SpectrumSet,
    pub ms2: SpectrumSet,
    pub ms1_summary: LevelSummary,
    pub ms2_summary: LevelSummary,
    /// Human-readable notes (skipped spectra, missing precursors, ...).
    pub warnings: Vec<String>,
}

impl Dataset {
    pub fn level(&self, ms_level: u8) -> &SpectrumSet {
        if ms_level == 1 {
            &self.ms1
        } else {
            &self.ms2
        }
    }

    pub fn summary(&self, ms_level: u8) -> &LevelSummary {
        if ms_level == 1 {
            &self.ms1_summary
        } else {
            &self.ms2_summary
        }
    }
}

/// `(m/z, intensity)`.
type Peak = (f32, f32);

/// Accumulates cleaned spectra one at a time, so the raw file is never held.
pub struct Preparer {
    params: Params,
    dataset: Dataset,
    ms2_without_precursor: u32,
    /// Set for a blank run: only its MS1 spectra are ever subtracted.
    ms1_only: bool,
    // Per-spectrum work buffers.
    peaks: Vec<Peak>,
    merged: Vec<Peak>,
    order: Vec<u32>,
    mz: Vec<f32>,
    intensity: Vec<f32>,
}

impl Preparer {
    pub fn new(params: &Params) -> Self {
        Self {
            params: params.clone(),
            dataset: Dataset::default(),
            ms2_without_precursor: 0,
            ms1_only: false,
            peaks: Vec::new(),
            merged: Vec::new(),
            order: Vec::new(),
            mz: Vec::new(),
            intensity: Vec::new(),
        }
    }

    /// Preparer for a blank run. Every filter that drops weak or common peaks
    /// is off (intensity floors, noise factor, top N, background): those are
    /// the contaminants a blank has to subtract. MS2 spectra are not retained,
    /// because subtraction is MS1 only.
    pub fn for_blank(params: &Params) -> Self {
        let mut preparer = Self::new(params);
        let ms1 = &mut preparer.params.ms1;
        ms1.min_relative = 0.0;
        ms1.min_intensity = 0.0;
        ms1.noise_factor = None;
        ms1.top_n = None;
        ms1.background_fraction = None;
        preparer.ms1_only = true;
        preparer
    }

    pub fn push(&mut self, spectrum: RawSpectrum) {
        let (level, set, summary) = match spectrum.ms_level {
            1 => (&self.params.ms1, &mut self.dataset.ms1, &mut self.dataset.ms1_summary),
            2 if !self.ms1_only => (&self.params.ms2, &mut self.dataset.ms2, &mut self.dataset.ms2_summary),
            _ => return,
        };
        let peaks = &mut self.peaks;
        peaks.clear();
        if spectrum.profile && self.params.centroid_profile {
            centroid(&spectrum.mz, &spectrum.intensity, peaks);
            summary.centroided_profile += 1;
        } else {
            peaks.extend(
                spectrum
                    .mz
                    .iter()
                    .zip(&spectrum.intensity)
                    .map(|(&m, &h)| (m as f32, h)),
            );
        }
        peaks.retain(|&(m, h)| m > 0.0 && m.is_finite() && h > 0.0 && h.is_finite());
        if !peaks.is_sorted_by(|a, b| a.0 <= b.0) {
            peaks.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        }
        merge(peaks, &mut self.merged, &mut self.order, level.tolerance);

        let precursor = if spectrum.ms_level == 2 && spectrum.precursor_mz > 0.0 && spectrum.precursor_mz.is_finite() {
            spectrum.precursor_mz
        } else {
            0.0
        };
        if spectrum.ms_level == 2 && precursor == 0.0 {
            self.ms2_without_precursor += 1;
        }
        if precursor > 0.0 {
            let window = level.precursor_window_da;
            let near = |m: f32| (m - precursor).abs() <= window;
            match level.precursor_removal {
                PrecursorRemoval::Off => {}
                PrecursorRemoval::Auto if spectrum.charge <= 1 => peaks.retain(|p| p.0 <= precursor - window),
                PrecursorRemoval::Auto | PrecursorRemoval::Window => peaks.retain(|p| !near(p.0)),
            }
        }

        let base = peaks.iter().map(|p| p.1).fold(0.0, f32::max);
        let mut floor = level
            .min_intensity
            .max((f64::from(level.min_relative) * f64::from(base)) as f32);
        if let Some(factor) = level.noise_factor {
            let lowest = spectrum
                .intensity
                .iter()
                .copied()
                .filter(|&h| h > 0.0)
                .fold(f32::INFINITY, f32::min);
            if lowest.is_finite() {
                floor = floor.max(factor * lowest);
            }
        }
        peaks.retain(|p| p.1 >= floor);

        if let Some(n) = level.top_n.map(|n| n as usize) {
            if peaks.len() > n {
                peaks.sort_unstable_by(|a, b| b.1.total_cmp(&a.1).then(a.0.total_cmp(&b.0)));
                peaks.truncate(n);
                peaks.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
            }
        }

        self.mz.clear();
        self.intensity.clear();
        self.mz.extend(peaks.iter().map(|p| p.0));
        self.intensity.extend(peaks.iter().map(|p| p.1));
        let raw_peaks = spectrum.mz.len() as u32;
        summary.spectra += 1;
        summary.peaks_in += u64::from(raw_peaks);
        set.push(
            SpectrumMeta {
                scan: spectrum.scan,
                rt_s: spectrum.rt_s,
                precursor_mz: precursor,
                charge: spectrum.charge,
                tic: spectrum.tic,
                bpi: spectrum.bpi,
                raw_peaks,
                polarity: spectrum.polarity,
            },
            &self.mz,
            &self.intensity,
        );
    }

    /// Apply run-wide filters and return the dataset.
    pub fn finish(self, blank: Option<&Dataset>) -> Dataset {
        let Preparer {
            params,
            mut dataset,
            ms2_without_precursor,
            ..
        } = self;
        let tolerance = params.ms1.tolerance;

        if let Some(blank) = blank {
            if dataset.ms1.is_empty() {
                dataset
                    .warnings
                    .push("Blank subtraction was not applied: it works on MS1 spectra and this run has none.".into());
            } else if blank.ms1.is_empty() {
                dataset
                    .warnings
                    .push("Blank subtraction was not applied: the blank file has no MS1 spectra.".into());
            } else {
                dataset.ms1_summary.blank_peaks_removed =
                    subtract_blank(&mut dataset.ms1, &blank.ms1, tolerance, params.blank_fold);
            }
        }

        if let Some(fraction) = params.ms1.background_fraction {
            let spectra = dataset.ms1.len();
            if spectra >= MIN_BACKGROUND_SPECTRA {
                dataset.ms1_summary.background_peaks_removed = remove_background(&mut dataset.ms1, tolerance, fraction);
            } else if spectra > 0 {
                dataset.warnings.push(format!(
                    "Background removal was skipped: it needs at least {MIN_BACKGROUND_SPECTRA} MS1 spectra and this run has {spectra}."
                ));
            }
        }

        if ms2_without_precursor > 0 {
            dataset.warnings.push(format!(
                "MS2 spectra without a precursor m/z: {ms2_without_precursor}. Precursor removal and shifted (modified) matching are not applied to them."
            ));
        }

        let min_peaks = params.network.min_matched as usize;
        for (set, summary) in [
            (&dataset.ms1, &mut dataset.ms1_summary),
            (&dataset.ms2, &mut dataset.ms2_summary),
        ] {
            summary.peaks_kept = set.mz.len() as u64;
            summary.sparse_spectra = (0..set.len()).filter(|&i| set.range(i).len() < min_peaks).count() as u32;
        }
        let has = |polarity| {
            let mut meta = dataset.ms1.meta.iter().chain(&dataset.ms2.meta);
            meta.any(|m| m.polarity == polarity)
        };
        if has(1) && has(-1) {
            dataset.warnings.push(
                "The run mixes positive and negative mode spectra. Spectra of opposite polarity score 0 against each other."
                    .into(),
            );
        }
        dataset
    }
}

/// Validate `params`, read and prepare a run, with an optional blank run.
pub fn load<R: RunSource, B: RunSource>(reader: R, blank: Option<B>, params: &Params) -> Result<Dataset> {
    load_into(reader, blank, params, None)
}

/// As [`load`], also keeping every unprocessed spectrum of the run and, with a
/// blank, what [`crate::features::find`] compares of its raw MS1 spectra.
pub fn load_with_raw<R: RunSource, B: RunSource>(
    reader: R,
    blank: Option<B>,
    params: &Params,
) -> Result<(Dataset, RawStore)> {
    let mut raw = RawStore::default();
    let dataset = load_into(reader, blank, params, Some(&mut raw))?;
    Ok((dataset, raw))
}

fn load_into<R: RunSource, B: RunSource>(
    reader: R,
    blank: Option<B>,
    params: &Params,
    mut raw: Option<&mut RawStore>,
) -> Result<Dataset> {
    params.validate().map_err(Error::InvalidParams)?;
    let mut preparer = Preparer::new(params);
    let info = reader.read_into(params.read_partial, &mut |s| {
        if let Some(raw) = raw.as_deref_mut() {
            raw.push(&s)?;
        }
        if !s.mz.is_empty() {
            preparer.push(s);
        }
        Ok(())
    })?;
    // The blank is read second: which of its raw peaks are kept depends on the precursors of the run.
    let blank = match blank {
        Some(blank_reader) => {
            let mut blank_preparer = Preparer::for_blank(params);
            let mut kept = raw.as_deref().map(|raw| BlankRun::new(raw, params.ms1.tolerance));
            let info = blank_reader
                .read_into(params.read_partial, &mut |s| {
                    if let Some(kept) = &mut kept {
                        kept.push(&s)?;
                    }
                    if !s.mz.is_empty() {
                        blank_preparer.push(s);
                    }
                    Ok(())
                })
                .map_err(|e| match e {
                    Error::Format(message) => Error::Format(format!("blank file: {message}")),
                    other => other,
                })?;
            let warnings = &mut preparer.dataset.warnings;
            if let Some(reason) = info.cut {
                warnings.push(format!("Only part of the blank file was read: {reason}."));
            }
            warnings.extend(info.notes.into_iter().map(|note| format!("Blank file: {note}")));
            if let (Some(raw), Some(kept)) = (raw.as_deref_mut(), kept) {
                raw.blank = Some(Box::new(kept.finish()));
            }
            Some(blank_preparer.finish(None))
        }
        None => None,
    };
    if let Some(raw) = raw {
        raw.instrument = info.instrument;
        raw.compressed = info.gzip;
    }
    let stats = info.stats;
    let warnings = &mut preparer.dataset.warnings;
    if let Some(reason) = info.cut {
        warnings.push(format!("Only part of this run was read: {reason}."));
    }
    warnings.extend(info.notes);
    if stats.empty > 0 {
        warnings.push(format!("{} spectra without peaks were skipped.", stats.empty));
    }
    if stats.other_level > 0 {
        warnings.push(format!(
            "{} spectra that are neither MS1 nor MS2 were skipped.",
            stats.other_level
        ));
    }
    Ok(preparer.finish(blank.as_ref()))
}

/// One centroid per local maximum (a flat top counts once).
pub(crate) fn centroid<M: Copy + Into<f64>>(mz: &[M], intensity: &[f32], out: &mut Vec<(f32, f32)>) {
    let n = mz.len().min(intensity.len());
    let height = |i: usize| {
        let h = intensity[i];
        if h > 0.0 && h.is_finite() {
            h
        } else {
            0.0
        }
    };
    let mut start = 0;
    while start < n {
        let apex = height(start);
        let mut end = start;
        while end + 1 < n && height(end + 1) == apex {
            end += 1;
        }
        if apex > 0.0 && (start == 0 || height(start - 1) < apex) && (end + 1 == n || height(end + 1) < apex) {
            let mut left = start;
            while left > 0 && height(left - 1) > 0.0 && height(left - 1) < height(left) {
                left -= 1;
            }
            let mut right = end;
            while right + 1 < n && height(right + 1) > 0.0 && height(right + 1) < height(right) {
                right += 1;
            }
            let (mut weighted, mut sum) = (0.0f64, 0.0f64);
            for (i, &peak_mz) in (left..).zip(&mz[left..=right]) {
                let h = height(i);
                if h >= 0.5 * apex {
                    weighted += peak_mz.into() * f64::from(h);
                    sum += f64::from(h);
                }
            }
            out.push(((weighted / sum) as f32, apex));
        }
        start = end + 1;
    }
}

/// Merge peaks closer than twice the tolerance, most intense first (as
/// `clean_spectrum` in ms_entropy), until none are left that close.
pub(crate) fn merge(peaks: &mut Vec<Peak>, merged: &mut Vec<Peak>, order: &mut Vec<u32>, tolerance: Tolerance) {
    let twice = Tolerance {
        da: 2.0 * tolerance.da,
        ppm: 2.0 * tolerance.ppm,
    };
    while peaks.windows(2).any(|w| within(w[0].0, w[1].0, twice)) {
        order.clear();
        order.extend(0..peaks.len() as u32);
        order.sort_unstable_by(|&a, &b| peaks[b as usize].1.total_cmp(&peaks[a as usize].1).then(a.cmp(&b)));
        merged.clear();
        for &i in order.iter() {
            let i = i as usize;
            let (center, height) = peaks[i];
            // Zero marks a peak that an earlier, more intense one absorbed.
            if height == 0.0 {
                continue;
            }
            let mut first = i;
            while first > 0 && within(peaks[first - 1].0, center, twice) {
                first -= 1;
            }
            let mut end = i + 1;
            while end < peaks.len() && within(peaks[end].0, center, twice) {
                end += 1;
            }
            let (mut weighted, mut sum) = (0.0f64, 0.0f64);
            for p in &mut peaks[first..end] {
                weighted += f64::from(p.0) * f64::from(p.1);
                sum += f64::from(p.1);
                p.1 = 0.0;
            }
            merged.push(((weighted / sum) as f32, sum.min(f64::from(f32::MAX)) as f32));
        }
        merged.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        std::mem::swap(peaks, merged);
    }
}

/// Drop peaks for which `keep(mz, intensity)` is false, compacting in place.
/// Returns the number removed.
fn retain_peaks(set: &mut SpectrumSet, mut keep: impl FnMut(f32, f32) -> bool) -> u64 {
    let (mut read, mut write) = (0, 0);
    for offset in &mut set.offsets[1..] {
        let end = *offset as usize;
        for k in read..end {
            let (m, h) = (set.mz[k], set.intensity[k]);
            if keep(m, h) {
                set.mz[write] = m;
                set.intensity[write] = h;
                write += 1;
            }
        }
        read = end;
        *offset = write as u32;
    }
    let removed = set.mz.len() - write;
    set.mz.truncate(write);
    set.intensity.truncate(write);
    removed as u64
}

fn subtract_blank(sample: &mut SpectrumSet, blank: &SpectrumSet, tolerance: Tolerance, fold: f32) -> u64 {
    let mut pooled: Vec<Peak> = blank.mz.iter().copied().zip(blank.intensity.iter().copied()).collect();
    pooled.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
    let n = pooled.len();
    let mz: Vec<f32> = pooled.iter().map(|p| p.0).collect();
    // Range-maximum tree: leaves at n.., node k covers nodes 2k and 2k + 1.
    let mut tree = vec![0.0f32; n];
    tree.extend(pooled.iter().map(|p| p.1));
    drop(pooled);
    for k in (1..n).rev() {
        tree[k] = tree[2 * k].max(tree[2 * k + 1]);
    }
    retain_peaks(sample, |m, h| {
        let mut low = n + mz.partition_point(|&b| b < m && !within(b, m, tolerance));
        let mut high = n + mz.partition_point(|&b| b <= m || within(b, m, tolerance));
        let mut strongest = 0.0f32;
        while low < high {
            if low & 1 == 1 {
                strongest = strongest.max(tree[low]);
                low += 1;
            }
            if high & 1 == 1 {
                high -= 1;
                strongest = strongest.max(tree[high]);
            }
            low >>= 1;
            high >>= 1;
        }
        h >= fold * strongest
    })
}

fn remove_background(set: &mut SpectrumSet, tolerance: Tolerance, fraction: f32) -> u64 {
    let spectra = set.len();
    let mut pooled: Vec<(f32, u32)> = Vec::with_capacity(set.mz.len());
    for s in 0..spectra {
        pooled.extend(set.peaks(s).0.iter().map(|&m| (m, s as u32)));
    }
    pooled.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));

    // Slide the tolerance window over the pooled peaks, counting how many
    // different spectra it covers.
    let threshold = fraction * spectra as f32;
    let mut in_window = vec![0u32; spectra];
    let mut distinct = 0u32;
    let (mut low, mut high) = (0, 0);
    let mut common: Vec<f32> = Vec::new();
    for &(m, _) in &pooled {
        while high < pooled.len() && (pooled[high].0 <= m || within(pooled[high].0, m, tolerance)) {
            let count = &mut in_window[pooled[high].1 as usize];
            distinct += u32::from(*count == 0);
            *count += 1;
            high += 1;
        }
        while pooled[low].0 < m && !within(pooled[low].0, m, tolerance) {
            let count = &mut in_window[pooled[low].1 as usize];
            *count -= 1;
            distinct -= u32::from(*count == 0);
            low += 1;
        }
        if distinct as f32 >= threshold {
            common.push(m);
        }
    }
    drop(pooled);
    // The decision depends only on m/z, and `common` is ascending.
    retain_peaks(set, |m, _| common.binary_search_by(|c| c.total_cmp(&m)).is_err())
}
