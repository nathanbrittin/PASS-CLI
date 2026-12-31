/// mzML export for Thermo RAW files.
///
/// Writes a valid mzML 1.1.0 document to any `Write` sink. Produces one
/// `<spectrum>` element per scan. Binary arrays (m/z and intensity) are
/// stored as little-endian raw bytes encoded with standard Base64 - no
/// additional compression is applied, keeping this module dependency-free.
///
/// # Usage
/// ```no_run
/// use opentfraw::{RawFileReader, mzml::write_mzml};
/// let raw = RawFileReader::open_path("run.raw").unwrap();
/// let mut out = std::fs::File::create("run.mzML").unwrap();
/// let mut src = std::fs::File::open("run.raw").unwrap();
/// write_mzml(&raw, &mut src, &mut out, "run.raw", false).unwrap();
/// ```
use std::io::{Read, Seek, Write};

use crate::error::Result;
use crate::extra::{scan_extras_with, ExtraFields};
use crate::scan_event::ScanEvent;
use crate::types::{Activation, MsPower, Polarity, ScanType};
use crate::{DeviceFamily, RawFileReader};

// -- Structured spectrum record (vendor-neutral, no mzML) --

/// Precursor metadata for an MS2+ spectrum.
///
/// Built from the per-scan parameter table and/or the scan-event reaction
/// list. `target_mz` is the isolation-window center; `selected_mz` is the
/// monoisotopic-resolved precursor (when available). `collision_energy` is
/// either an absolute eV value or, when `ce_is_nce == true`, a normalized
/// collision energy.
#[derive(Debug, Clone, Default)]
pub struct PrecursorInfo {
    pub target_mz: Option<f64>,
    pub selected_mz: Option<f64>,
    pub isolation_width: Option<f64>,
    pub charge: Option<i32>,
    pub collision_energy: Option<f64>,
    pub ce_is_nce: bool,
    pub master_scan_number: Option<u32>,
    pub activation: Option<Activation>,
    /// Analyzer used for the precursor scan; needed by mzML CV mapping to
    /// disambiguate CID vs beam-type CID on FTMS instruments.
    pub analyzer: Option<crate::Analyzer>,
    /// The whole chain of reactions (MS2: one, MS3: two, ... ), `collision_energy` and `activation` above being those of the final one.
    pub reactions: Vec<crate::ReactionInfo>,
    /// SPS-MS3 synchronous precursors (`SPS Mass N` of the trailer), in channel order; empty when the scan has none.
    pub sps_mz: Vec<f64>,
}

/// The SPS-MS3 synchronous precursors of a scan: the comma lists `SPS Masses` and `SPS Masses Continued` of the trailer when it has them, else
/// `SPS Mass 1..N` in channel order, up to the first channel the trailer does not have.
pub fn sps_masses(p: &crate::ScanParams<'_>) -> Vec<f64> {
    let listed: Vec<f64> = ["SPS Masses:", "SPS Masses Continued:"]
        .iter()
        .filter_map(|l| p.0.get_string(l))
        .flat_map(|t| t.split(',').filter_map(|x| x.trim().parse::<f64>().ok()))
        .filter(|x| x.is_finite() && *x > 0.0)
        .collect();
    if !listed.is_empty() {
        return listed;
    }
    (0..64)
        .map_while(|c| p.sps_mass(c))
        .map(f64::from)
        .filter(|&x| x > 0.0)
        .collect()
}

/// One fully-decoded spectrum with all metadata needed to emit mzML or
/// populate an in-memory record set.
///
/// Returned by [`extract_spectrum`] / [`iter_spectra`]. The mzML writer in
/// this crate is implemented on top of these records; downstream crates that
/// want to ingest Thermo data into their own column store should use
/// `extract_spectrum` directly to avoid the XML-then-parse round trip.
#[derive(Debug, Clone)]
pub struct SpectrumRecord {
    pub index: usize,
    pub scan_number: u32,
    /// `None` when the file does not say it (a scan without a readable event, or an undefined MS power).
    pub ms_level: Option<u32>,
    pub is_ms1: bool,
    /// Whether this MS2+ scan uses data-independent acquisition.
    pub is_dia: bool,
    /// Whether broadband isolation is enabled for this scan.
    pub is_wideband: bool,
    pub polarity: Option<Polarity>,
    /// What `mz`/`intensity` really hold: `Profile` only when they are profile points, `Centroid` when they are the file's centroid list.
    pub scan_mode: Option<crate::ScanMode>,
    pub filter: Option<String>,
    /// Retention time in minutes.
    pub retention_time_min: f64,
    pub total_ion_current: f64,
    pub base_peak_mz: f64,
    pub base_peak_intensity: f64,
    pub low_mz: f64,
    pub high_mz: f64,
    pub ion_injection_time_ms: Option<f64>,
    pub faims_cv: Option<f64>,
    pub precursor: Option<PrecursorInfo>,
    pub mz: Vec<f64>,
    pub intensity: Vec<f32>,
}

/// Per-scan metadata: every field of a [`SpectrumRecord`] except the peak
/// arrays, plus the scan-index fields that locate the scan in the method.
///
/// Returned by [`scan_metadata`]. Reading it touches no scan data packet, so
/// it is cheap enough to build for every scan in a file.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct ScanMetadata {
    pub index: usize,
    pub scan_number: u32,
    /// Scan event index, as stored in the scan index. Some files store
    /// `0xFFFF` here.
    pub scan_event: u16,
    /// Scan segment index, as stored in the scan index. Some files store
    /// `0xFFFF` here.
    pub scan_segment: u16,
    /// Size of the scan data packet in bytes, as stored in the scan index.
    pub data_size: u32,
    /// `None` when the file does not say it (a scan without a readable event, or an undefined MS power).
    pub ms_level: Option<u32>,
    pub is_ms1: bool,
    /// Whether this MS2+ scan uses data-independent acquisition.
    pub is_dia: bool,
    /// Whether broadband isolation is enabled for this scan.
    pub is_wideband: bool,
    pub polarity: Option<Polarity>,
    /// Scan mode as recorded in the scan event.
    pub scan_mode: Option<crate::ScanMode>,
    /// Mass analyzer of this scan.
    pub analyzer: Option<crate::Analyzer>,
    pub filter: Option<String>,
    /// Retention time in minutes.
    pub retention_time_min: f64,
    pub total_ion_current: f64,
    pub base_peak_mz: f64,
    pub base_peak_intensity: f64,
    pub low_mz: f64,
    pub high_mz: f64,
    pub ion_injection_time_ms: Option<f64>,
    pub faims_cv: Option<f64>,
    /// The source fragmentation voltage (V) of the event, when it is on (`sid=` of the filter).
    pub source_offset: Option<f64>,
    pub precursor: Option<PrecursorInfo>,
    /// Whether the scan has a readable scan event (level, polarity and filter come from it).
    pub has_event: bool,
    /// Whether the trailer named a monoisotopic m/z that lies outside the isolation window, so the selected ion is the target instead.
    pub selected_ion_rejected: bool,
    /// Whether this SRM scan's Q1 and energy come from the run's transition table, its event naming no reaction.
    pub srm_from_table: bool,
    /// Whether the event names an MS order the reader does not decode: the level is absent, yet the filter text says `ms`.
    pub ms_order_unknown: bool,
    /// A precursor-ion or neutral-loss scan: level 2, no precursor, its fixed mass in the filter.
    pub parent_scan: Option<crate::ParentScan>,
    /// Whether the event was found by the index's event number in a table cut short (`ScanEvents` skipped): not checked to be this scan's own.
    pub event_by_class: bool,
    /// Whether the event's calibration has a count of coefficients no known conversion uses: its profile is refused, not given in frequency units.
    pub calibration_unknown: bool,
}

/// Extract the metadata of the scan at scan-index `idx` (zero-based offset
/// from the first scan), without reading its peak arrays.
///
/// This is the single place where per-scan fields are derived from the scan
/// index, scan event and trailer. [`extract_spectrum`], the mzML writer, the
/// `openmassspec_core` adapter and the Python bindings all build on it, so a
/// field wired here reaches every output. Returns `None` if `idx` is out of
/// range.
pub fn scan_metadata<R: Read + Seek>(raw: &RawFileReader, source: &mut R, idx: u32) -> Option<ScanMetadata> {
    if idx >= raw.num_scans {
        return None;
    }
    // only the trailer fields the metadata reads (`scan_params_known`): the same metadata as with the whole record
    let params = raw.scan_params_known(source, raw.run_header.sample_info.first_scan_number + idx);
    scan_metadata_with(raw, idx, params)
}

/// [`scan_metadata`] with the trailer record of the scan already read (`RawFileReader::scan_params`), for a caller that needs it again.
pub fn scan_metadata_with(
    raw: &RawFileReader,
    idx: u32,
    params: Option<crate::reader::ScanParams<'_>>,
) -> Option<ScanMetadata> {
    if idx >= raw.num_scans {
        return None;
    }
    let first_scan = raw.run_header.sample_info.first_scan_number;
    let scan_number = first_scan + idx;
    let entry = &raw.scan_index[idx as usize];
    let event = raw.scan_event(idx as usize);
    let event = event.as_ref();

    let (is_srm, level) = scan_level(raw.flat_peaks, raw.srm_run(), event);
    // an SRM run without scan events says its polarity in the transition table (v66) or not at all: unknown then, not positive
    let polarity = event
        .and_then(|e| e.preamble.polarity())
        .or_else(|| raw.srm_polarity_by_event.get(&entry.scan_event).copied())
        .or(raw.method_scan.as_ref().map(|m| m.polarity));
    let scan_mode = if is_srm {
        Some(crate::ScanMode::Centroid)
    } else {
        event.and_then(|e| e.preamble.scan_mode())
    };
    let filter = match event {
        Some(e) => raw.scan_filter_of(idx as usize, Some(e), params.as_ref()),
        None => raw
            .scan_filter_with(scan_number, params.as_ref())
            .or_else(|| raw.method_scan_filter(entry)),
    };
    let is_ms1 = !is_srm && level == Some(1);
    // a transition is not an acquisition window, though the event of an older TSQ is not marked dependent
    let is_dia = !is_srm && event.is_some_and(|e| e.preamble.is_dia());
    let is_wideband = event.is_some_and(|e| e.preamble.is_wideband());
    // the reaction of the final step: the last one with a precursor (an MS3 names its MS2 precursor first)
    let final_reaction = event.and_then(|e| e.final_reaction());
    // the Q1 and energy of an SRM scan are its event's own reaction; the transition table is the source only for a run without events
    let srm_from_table = is_srm
        && (raw.method_events || final_reaction.is_none() && raw.srm_q1_by_event.contains_key(&entry.scan_event));
    let (srm_q1, srm_ce) = if is_srm {
        srm_transition(
            final_reaction,
            raw.srm_q1_by_event.get(&entry.scan_event).copied(),
            raw.srm_ce_by_event.get(&entry.scan_event).copied(),
        )
    } else {
        (None, None)
    };

    let mut selected_ion_rejected = false;
    let precursor = if !is_ms1 && event.is_none_or(|e| e.preamble.parent_scan().is_none()) {
        let info = if let Some(q1) = srm_q1 {
            PrecursorInfo {
                target_mz: Some(q1),
                selected_mz: Some(q1),
                // the Q1 resolution is not in the file: no width rather than an assumed 0.7
                isolation_width: None,
                charge: None,
                collision_energy: srm_ce,
                ce_is_nce: false,
                master_scan_number: None,
                // the reactions of a run without scan events are those of a triple quadrupole, whose cell only does CID
                activation: event
                    .and_then(|e| e.activation())
                    .or(srm_from_table.then_some(Activation::CID)),
                analyzer: event.and_then(|e| e.preamble.analyzer()),
                reactions: Vec::new(),
                sps_mz: Vec::new(),
            }
        } else {
            let reaction = final_reaction;
            // the isolation target is the precursor the event isolated; the trailer's `Target M/Z` only when the event has none
            let tm = isolation_target(reaction, params.as_ref().and_then(|p| p.isolation_target_mz()));
            // an older file's plain MS2 without a width of its own: the method's (msconvert's window is half of it on each side)
            let n_steps = event.map_or(0, |e| e.isolations().count());
            let single = n_steps == 1;
            let iw = params
                .as_ref()
                .and_then(|p| p.isolation_width_mz())
                .or(raw.method_ms2_width.filter(|_| single && level == Some(2)));
            let in_reaction = raw.version >= 66;
            let ch = params.as_ref().and_then(|p| p.charge_state()).filter(|&z| z > 0);
            let mono = params.as_ref().and_then(|p| p.monoisotopic_mz()).filter(|&mz| mz > 0.0);
            let ae_from_params = params
                .as_ref()
                .and_then(|p| p.activation_energy_with(event))
                .filter(|&e| e > 0.0);
            let ae_is_nce =
                ae_from_params.is_some() && params.as_ref().map(|p| p.activation_energy_is_nce()).unwrap_or(false);
            // the number of an ETD, proton transfer or UVPD step is a time, not an energy
            let timed = |a: Option<Activation>| a.is_some_and(Activation::energy_is_time);
            let own_energy = reaction
                .filter(|r| !timed(r.activation()))
                .map(|r| r.energy)
                .filter(|&e| e > 0.0);
            // with several steps each keeps its own energy; the trailer's one value only for a step without one
            let hcd = event.and_then(|e| e.activation()) == Some(Activation::HCD);
            let (ae, ae_is_nce) = set_energy(own_energy, ae_from_params, ae_is_nce, n_steps >= 2, hcd);
            let master = params
                .as_ref()
                .and_then(|p| p.master_scan_number())
                .filter(|&n| n > 0)
                .map(|n| n as u32);
            let mut reactions = event.map_or_else(Vec::new, |e| {
                crate::reaction::chain(
                    e,
                    &crate::reaction::FinalReaction {
                        isolation_width: iw,
                        width_in_reaction: in_reaction,
                        energy: ae_from_params,
                        energy_is_nce: ae_is_nce,
                        energy_steps: params.as_ref().map_or_else(Vec::new, |p| p.activation_energy_steps()),
                        supplemental_energy: params.as_ref().and_then(|p| p.supplemental_activation_energy()),
                    },
                )
            });
            // of two activations of one precursor (EThcD) the first, whatever the final reaction says
            let first = reactions.last().filter(|r| r.supplemental.is_some());
            let activation = first.map_or_else(|| event.and_then(|e| e.activation()), |r| r.activation);
            // what is left of the energy of such a scan is the supplemental collision's (EThcD), or nothing
            let ae = if timed(activation) {
                reactions.last().and_then(|r| r.supplemental_energy)
            } else {
                ae
            };
            // an MSn chain (two or more steps, not simultaneous): the trailer's charge is the final step's (in MS3 runs it differs from the charge the
            // MS2 of the first step has), unless its monoisotopic m/z fits only the first step
            let msn_chain = reactions.len() >= 2 && !reactions.iter().any(|r| r.multiple);
            // Use the same window to validate the selected ion and to report the isolation width.
            let width = if reactions.len() >= 2 {
                reactions.last().and_then(|r| r.isolation_width)
            } else {
                single_window_width(iw, reaction, in_reaction && single)
            };
            let (sm, final_charge, rejected) = place_ion(&mut reactions, msn_chain, mono, ch, tm, width);
            selected_ion_rejected = rejected;
            PrecursorInfo {
                target_mz: tm,
                selected_mz: sm,
                isolation_width: width,
                charge: final_charge,
                collision_energy: ae,
                ce_is_nce: ae_is_nce,
                master_scan_number: master,
                activation,
                analyzer: event.and_then(|e| e.preamble.analyzer()),
                reactions,
                sps_mz: params.as_ref().map_or_else(Vec::new, sps_masses),
            }
        };
        Some(info)
    } else {
        None
    };

    let ion_injection_time_ms = params.as_ref().and_then(|p| p.ion_injection_time_ms());
    let faims_cv = params.as_ref().and_then(|p| p.faims_cv());

    Some(ScanMetadata {
        index: idx as usize,
        scan_number,
        scan_event: entry.scan_event,
        scan_segment: entry.scan_segment,
        data_size: entry.data_size,
        ms_level: level,
        is_ms1,
        is_dia,
        is_wideband,
        polarity,
        scan_mode,
        analyzer: event.and_then(|e| e.preamble.analyzer()),
        filter,
        retention_time_min: entry.start_time,
        total_ion_current: entry.total_current,
        base_peak_mz: entry.base_mz,
        base_peak_intensity: entry.base_intensity,
        low_mz: entry.low_mz,
        high_mz: entry.high_mz,
        ion_injection_time_ms,
        faims_cv,
        source_offset: event
            .filter(|e| e.preamble.source_fragmentation())
            .and_then(|e| e.voltages.first().copied()),
        precursor,
        has_event: event.is_some(),
        selected_ion_rejected,
        srm_from_table,
        ms_order_unknown: event.is_some_and(|e| e.preamble.ms_power_unknown()),
        parent_scan: event.and_then(|e| e.preamble.parent_scan()),
        event_by_class: event.is_some() && raw.events_by_class(),
        calibration_unknown: event.is_some_and(|e| !crate::scan_data::calibration_known(&e.coefficients)),
    })
}

/// Q1 and collision energy of an SRM scan: its event's final reaction when it has one (an energy of 0 is no energy), else the run's transition table
/// for that event.
pub fn srm_transition(
    reaction: Option<&crate::scan_event::Reaction>,
    table_q1: Option<f64>,
    table_ce: Option<f64>,
) -> (Option<f64>, Option<f64>) {
    match reaction {
        Some(r) => (Some(r.precursor_mz), Some(r.energy).filter(|&e| e > 0.0)),
        None => (table_q1, table_ce),
    }
}

/// The collision energy of a scan and whether it is an NCE. Several steps keep their own energy. A beam-type (HCD) scan whose trailer gives only an
/// eV value (Q Exactive family) takes the NCE its event holds, as the scan filter and msconvert show it; elsewhere the trailer wins, its NCE or
/// eV, and the event's energy fills a missing one.
pub(crate) fn set_energy(
    own: Option<f64>,
    trailer: Option<f64>,
    trailer_is_nce: bool,
    several_steps: bool,
    hcd: bool,
) -> (Option<f64>, bool) {
    if several_steps && own.is_some() {
        return (own, trailer_is_nce);
    }
    if hcd && !trailer_is_nce && own.is_some() {
        return (own, true);
    }
    (trailer.or(own), trailer_is_nce)
}

/// The isolation target: the precursor of the event's final reaction, else the trailer's `Target M/Z` when it is a real m/z.
pub fn isolation_target(reaction: Option<&crate::scan_event::Reaction>, trailer_target: Option<f64>) -> Option<f64> {
    reaction
        .map(|r| r.precursor_mz)
        .or_else(|| trailer_target.filter(|&mz| mz > 0.0))
}

/// A plain MS2 on a v66 or newer ion trap can have a width only in its reaction record.
fn single_window_width(
    width: Option<f64>,
    reaction: Option<&crate::scan_event::Reaction>,
    width_in_reaction: bool,
) -> Option<f64> {
    width.or_else(|| {
        reaction
            .map(|r| r.unknown_double)
            .filter(|&w| width_in_reaction && w > 0.0 && w.is_finite())
    })
}

/// Whether the trailer's monoisotopic m/z `mono` can be the selected ion of a window centred on `target`: inside the half width, or below it by at
/// most the isotopes (up to 3) a window of charge `z` may have caught above the monoisotopic peak; any m/z when the target is not known.
pub fn plausible_selected_ion(mono: f64, target: Option<f64>, width: Option<f64>, z: Option<i32>) -> bool {
    let Some(t) = target else {
        return true;
    };
    let half = width.filter(|w| w.is_finite() && *w > 0.0).map_or(0.0, |w| w / 2.0);
    let isotopes = 3.0 * 1.003_355 / f64::from(z.unwrap_or(1).max(1));
    let d = mono - t;
    d.abs() <= half + 0.01 || (d < 0.0 && -d <= half + isotopes + 0.01)
}

/// Gives the trailer's monoisotopic m/z `mono` and charge `ch` to the step of `steps` they belong to: the final one, or the first of a `chain` when the
/// m/z fits only that. Returns the selected ion and the charge of the final step, and whether `mono` fits no step.
fn place_ion(
    steps: &mut [crate::reaction::ReactionInfo],
    chain: bool,
    mono: Option<f64>,
    ch: Option<i32>,
    target: Option<f64>,
    width: Option<f64>,
) -> (Option<f64>, Option<i32>, bool) {
    let kept = mono.filter(|&m| plausible_selected_ion(m, target, width, ch));
    let rejected = mono.is_some() && kept.is_none();
    if let (true, [first, .., last]) = (chain, steps) {
        let (t, w) = (Some(first.precursor_mz), first.isolation_width);
        let fits = |&m: &f64| plausible_selected_ion(m, t, w, ch);
        if let Some(m) = mono.filter(|_| rejected).filter(fits) {
            first.selected_mz = Some(m);
            first.charge = ch;
            return (target, None, false);
        }
        last.selected_mz = kept;
        last.charge = ch;
    }
    (kept.or(target), ch, rejected)
}

/// Extract a single spectrum's record from `raw` at scan-index `idx`
/// (zero-based offset from the first scan).
///
/// Returns `None` if the scan's peak arrays cannot be read (matches the
/// silent-skip behaviour of [`write_mzml`]). `include_profile` controls
/// whether profile-mode scans return the raw profile signal or the
/// centroided peak list, matching [`write_mzml`].
pub fn extract_spectrum<R: Read + Seek>(
    raw: &RawFileReader,
    source: &mut R,
    idx: u32,
    include_profile: bool,
) -> Option<SpectrumRecord> {
    let (meta, mz, intensity, effective_scan_mode) = extract_parts(raw, source, idx, include_profile)?;
    Some(record(meta, mz, intensity, effective_scan_mode))
}

/// [`extract_spectrum`] with the metadata and the trailer fields it reads (`scan_params_known`) the spectrum was built from, for a caller that reads them for the same scan next
/// (a scan table takes the extra fields of each scan right after its points: one trailer decoding and one filter instead of two).
pub fn extract_spectrum_kept<R: Read + Seek>(
    raw: &RawFileReader,
    source: &mut R,
    idx: u32,
    include_profile: bool,
) -> Option<(SpectrumRecord, ScanMetadata, Option<crate::reader::ScanParams<'static>>)> {
    let ((meta, mz, intensity, mode), params) = extract_parts_with_params(raw, source, idx, include_profile, true)?;
    Some((record(meta.clone(), mz, intensity, mode), meta, params))
}

fn record(
    meta: ScanMetadata,
    mz: Vec<f64>,
    intensity: Vec<f32>,
    effective_scan_mode: Option<crate::ScanMode>,
) -> SpectrumRecord {
    SpectrumRecord {
        index: meta.index,
        scan_number: meta.scan_number,
        ms_level: meta.ms_level,
        is_ms1: meta.is_ms1,
        is_dia: meta.is_dia,
        is_wideband: meta.is_wideband,
        polarity: meta.polarity,
        scan_mode: effective_scan_mode,
        filter: meta.filter,
        retention_time_min: meta.retention_time_min,
        total_ion_current: meta.total_ion_current,
        base_peak_mz: meta.base_peak_mz,
        base_peak_intensity: meta.base_peak_intensity,
        low_mz: meta.low_mz,
        high_mz: meta.high_mz,
        ion_injection_time_ms: meta.ion_injection_time_ms,
        faims_cv: meta.faims_cv,
        precursor: meta.precursor,
        mz,
        intensity,
    }
}

/// A scan's metadata, its peak arrays and the scan mode those arrays are in.
type ScanParts = (ScanMetadata, Vec<f64>, Vec<f32>, Option<crate::ScanMode>);

fn extract_parts<R: Read + Seek>(
    raw: &RawFileReader,
    source: &mut R,
    idx: u32,
    include_profile: bool,
) -> Option<ScanParts> {
    extract_parts_with_params(raw, source, idx, include_profile, true).map(|(p, _)| p)
}

/// [`extract_parts`] and the trailer record of the scan (read once for the metadata and the extra fields); `known`: only the fields the metadata
/// reads (`scan_params_known`, the same metadata), for a caller that does not list the whole record.
fn extract_parts_with_params<R: Read + Seek>(
    raw: &RawFileReader,
    source: &mut R,
    idx: u32,
    include_profile: bool,
    known: bool,
) -> Option<(ScanParts, Option<crate::reader::ScanParams<'static>>)> {
    if idx >= raw.num_scans {
        return None;
    }
    let number = raw.run_header.sample_info.first_scan_number + idx;
    let params = if known {
        raw.scan_params_known(source, number)
    } else {
        raw.scan_params(source, number)
    };
    let meta = scan_metadata_with(raw, idx, params.as_ref().map(|p| p.borrowed()))?;
    let event = raw.scan_event(idx as usize);
    let (mz, intensity, effective_scan_mode) = resolve_scan_arrays(
        raw,
        source,
        meta.scan_number,
        include_profile,
        event.as_ref(),
        meta.scan_mode,
    )?;
    Some(((meta, mz, intensity, effective_scan_mode), params))
}

/// The peak arrays of scan `idx` and the mode they are in, exactly as [`extract_spectrum`] gives them (without profile data), but without reading the trailer of the scan or
/// building its filter, precursors and the rest of its metadata: for a caller that has them already (the index). `None` when the scan cannot be read.
pub fn extract_arrays<R: Read + Seek>(
    raw: &RawFileReader,
    source: &mut R,
    idx: u32,
) -> Option<(Vec<f64>, Vec<f32>, Option<crate::ScanMode>)> {
    if idx >= raw.num_scans {
        return None;
    }
    let event = raw.scan_event(idx as usize);
    let nominal = if raw.flat_peaks {
        Some(crate::ScanMode::Centroid)
    } else {
        event.as_ref().and_then(|e| e.preamble.scan_mode())
    };
    resolve_scan_arrays(
        raw,
        source,
        raw.run_header.sample_info.first_scan_number + idx,
        false,
        event.as_ref(),
        nominal,
    )
}

/// Iterate every scan in `raw` as a [`SpectrumRecord`].
///
/// Skipped scans (those for which the peak arrays cannot be decoded) are
/// dropped silently, matching [`write_mzml`]. The returned iterator borrows
/// both `raw` and `source` for its lifetime.
pub fn iter_spectra<'a, R: Read + Seek>(
    raw: &'a RawFileReader,
    source: &'a mut R,
    include_profile: bool,
) -> impl Iterator<Item = SpectrumRecord> + 'a {
    let n = raw.num_scans;
    let mut idx: u32 = 0;
    std::iter::from_fn(move || {
        while idx < n {
            let cur = idx;
            idx += 1;
            if let Some(rec) = extract_spectrum(raw, source, cur, include_profile) {
                return Some(rec);
            }
        }
        None
    })
}
// -- Helpers used by extract_spectrum --

/// Whether a scan is SRM, and its MS level, from the run's layout (`flat_peaks`), whether that run measures transitions (`srm_run`, see
/// [`RawFileReader::srm_run`]) and its event: the one rule of [`scan_metadata`] and of [`crate::reader::ScanHead`].
pub fn scan_level(
    flat_peaks: bool,
    srm_run: bool,
    event: Option<&crate::scan_event::ScanEvent>,
) -> (bool, Option<u32>) {
    // the event's own word (full, zoom, SIM) wins: a triple quadrupole writes its full scans in the same flat layout as its transitions
    let scanning = event.is_some_and(|e| {
        matches!(
            e.preamble.scan_type(),
            Some(ScanType::Full | ScanType::Zoom | ScanType::Sim | ScanType::Q1 | ScanType::Q3)
        )
    });
    // SRM is MS2 by construction; any other flat scan is MS1 unless its event says more, as RawFileReader reports it; the rest says its level only
    // through its event
    let event_level = event.and_then(|e| {
        let parent = e.preamble.parent_scan().map(|_| 2);
        parent.or_else(|| e.preamble.ms_power().and_then(ms_level))
    });
    let is_srm = flat_peaks && srm_run && !scanning;
    let level = if is_srm {
        Some(2)
    } else if flat_peaks {
        event_level.or(Some(1))
    } else {
        event_level
    };
    (is_srm, level)
}

fn ms_level(power: MsPower) -> Option<u32> {
    Some(match power {
        MsPower::Undefined => return None,
        MsPower::Ms1 => 1,
        MsPower::Ms2 => 2,
        MsPower::Ms3 => 3,
        MsPower::Ms4 => 4,
        MsPower::Ms5 => 5,
        MsPower::Ms6 => 6,
        MsPower::Ms7 => 7,
        MsPower::Ms8 => 8,
    })
}

/// Resolve the m/z and intensity arrays for a single scan.
///
/// When `include_profile=true` AND the scan packet contains profile data, the
/// profile signal is decoded and returned as the primary arrays (with
/// `effective_scan_mode = Some(ScanMode::Profile)`). Otherwise the centroid
/// peak list is used.
///
/// Returns `None` when the scan cannot be read (caller should skip it).
fn resolve_scan_arrays<R: Read + Seek>(
    raw: &RawFileReader,
    source: &mut R,
    scan_number: u32,
    include_profile: bool,
    event: Option<&ScanEvent>,
    nominal_scan_mode: Option<crate::ScanMode>,
) -> Option<(Vec<f64>, Vec<f32>, Option<crate::ScanMode>)> {
    if include_profile && !raw.flat_peaks {
        if let Some(arrays) = profile_arrays(raw, source, scan_number, event)? {
            return Some(arrays);
        }
        let packet = raw.read_scan(source, scan_number).ok()?;
        let mz: Vec<f64> = packet.peaks.iter().map(|p| p.mz).collect();
        let int: Vec<f32> = packet.peaks.iter().map(|p| p.abundance).collect();
        return Some((mz, int, Some(crate::ScanMode::Centroid)));
    }
    let (mut mz, mut int) = (Vec::new(), Vec::new());
    raw.read_peaks_only_into(source, scan_number, &mut mz, &mut int).ok()?;
    if mz.is_empty() && !raw.flat_peaks && nominal_scan_mode == Some(crate::ScanMode::Profile) {
        // A profile scan without a centroid list: the profile is all the file holds (msconvert's default).
        if let Some(arrays) = profile_arrays(raw, source, scan_number, event)? {
            return Some(arrays);
        }
    }
    Some((mz, int, Some(crate::ScanMode::Centroid)))
}

/// The profile points of a scan (m/z > 0) and the mode they are in; `Some(None)`: the packet has no profile; `None`: it cannot be read.
#[allow(clippy::type_complexity)]
fn profile_arrays<R: Read + Seek>(
    raw: &RawFileReader,
    source: &mut R,
    scan_number: u32,
    event: Option<&ScanEvent>,
) -> Option<Option<(Vec<f64>, Vec<f32>, Option<crate::ScanMode>)>> {
    let coeffs = event.map(|e| e.coefficients.as_slice()).unwrap_or(&[]);
    let (mut mz, mut int) = (Vec::new(), Vec::new());
    let con_profilo = raw
        .read_profile_into(source, scan_number, coeffs, &mut mz, &mut int)
        .ok()?;
    Some(con_profilo.then_some((mz, int, Some(crate::ScanMode::Profile))))
}

// -- Adapter / canonical writer wrappers --
//
// The mzML emission machinery itself lives in `openmassspec_core`. Here we
// define a `SpectrumSource` adapter that pulls Thermo scans through
// `extract_spectrum` and converts each opentfraw `SpectrumRecord` into the
// vendor-neutral `openmassspec_core::SpectrumRecord` the canonical writer
// consumes. This keeps opentfraw's public mzML API stable and byte-identical
// to the pre-migration output, while sharing the writer with the other
// vendors.

use openmassspec_core as msc;

const SOFTWARE_NAME: &str = "opentfraw";
// Pinned for byte-identical output across crate version bumps. The mzML
// `<software version=...>` is informational; downstream tools do not key off
// it. If you change this, also update the conformance baseline.
const SOFTWARE_VERSION: &str = "0.1.0";

/// PSI-MS CV term for the source file format (Thermo RAW).
fn source_file_format_cv() -> msc::CvTerm {
    msc::CvTerm::new("MS:1000563", "Thermo RAW format")
}

/// PSI-MS CV term for the native ID format used by Thermo.
fn native_id_format_cv() -> msc::CvTerm {
    msc::CvTerm::new("MS:1000768", "Thermo nativeID format")
}

/// The PSI-MS term of each model the registry of `device` can name: (model, accession, term name). A registry model with no term of its own
/// (a family name such as "Orbitrap Exploris", "LCQ", "LCQ Deca XP", "LCQ DUO", "TSQ Quantum Discovery", "Orbitrap Exploris MX") is absent.
const MODEL_TERMS: &[(&str, &str, &str)] = &[
    ("Orbitrap Astral Zoom", "MS:1003442", "Orbitrap Astral Zoom"),
    ("Orbitrap IQ-X", "MS:1003411", "Orbitrap IQ-X"),
    ("Orbitrap ID-X", "MS:1003112", "Orbitrap ID-X"),
    ("Orbitrap Astral", "MS:1003378", "Orbitrap Astral"),
    ("Orbitrap Ascend", "MS:1003356", "Orbitrap Ascend"),
    ("Orbitrap Fusion Lumos", "MS:1002732", "Orbitrap Fusion Lumos"),
    ("Orbitrap Eclipse", "MS:1003029", "Orbitrap Eclipse"),
    ("Orbitrap Fusion", "MS:1002416", "Orbitrap Fusion"),
    ("Orbitrap Exploris 480", "MS:1003028", "Orbitrap Exploris 480"),
    ("Orbitrap Exploris 240", "MS:1003094", "Orbitrap Exploris 240"),
    ("Orbitrap Exploris 120", "MS:1003095", "Orbitrap Exploris 120"),
    ("Orbitrap Exploris GC 240", "MS:1003423", "Orbitrap Exploris GC 240"),
    ("Q Exactive HF-X", "MS:1002877", "Q Exactive HF-X"),
    ("Q Exactive UHMR", "MS:1003245", "Q Exactive UHMR"),
    ("Q Exactive Plus", "MS:1002634", "Q Exactive Plus"),
    ("Q Exactive HF", "MS:1002523", "Q Exactive HF"),
    ("Q Exactive GC", "MS:1003395", "Q Exactive GC Orbitrap"),
    ("Q Exactive Focus", "MS:1002993", "Q Exactive Focus"),
    ("Q Exactive", "MS:1001911", "Q Exactive"),
    ("Exactive Plus", "MS:1002526", "Exactive Plus"),
    ("Exactive", "MS:1000649", "Exactive"),
    ("LXQ", "MS:1000450", "LXQ"),
    ("ITQ 700", "MS:1000635", "ITQ 700"),
    ("ITQ 900", "MS:1000636", "ITQ 900"),
    ("ITQ 1100", "MS:1000637", "ITQ 1100"),
    ("ITQ", "MS:1003501", "ITQ"),
    ("PolarisQ", "MS:1000185", "PolarisQ"),
    ("DSQ II", "MS:1000641", "DSQ II"),
    ("DSQ", "MS:1000634", "DSQ"),
    ("Velos Plus", "MS:1001909", "Velos Plus"),
    ("Velos Pro", "MS:1003495", "Velos Pro"),
    ("TSQ Quantum XLS", "MS:1003502", "TSQ Quantum XLS"),
    ("TSQ Certis", "MS:1003800", "TSQ Certis"),
    ("Orbitrap Excedion Pro", "MS:1002994", "Orbitrap Excedion Pro"),
    ("Orbitrap Excedion", "MS:1003990", "Orbitrap Excedion"),
    ("Orbitrap Tribrid Apex", "MS:1003987", "Orbitrap Tribrid Apex"),
    ("Orbitrap Exploris GC-MS", "MS:1002992", "Orbitrap Exploris GC-MS"),
    ("LTQ Orbitrap Velos Pro", "MS:1003096", "Orbitrap Velos Pro"),
    ("LTQ Orbitrap Velos ETD", "MS:1003499", "LTQ Orbitrap Velos/ETD"),
    ("LTQ Orbitrap Velos", "MS:1001742", "LTQ Orbitrap Velos"),
    ("LTQ Orbitrap Elite", "MS:1001910", "Orbitrap Elite"),
    ("LTQ Orbitrap Discovery", "MS:1000555", "LTQ Orbitrap Discovery"),
    ("LTQ Orbitrap XL ETD", "MS:1000639", "LTQ Orbitrap XL ETD"),
    ("LTQ Orbitrap XL", "MS:1000556", "LTQ Orbitrap XL"),
    ("LTQ Orbitrap", "MS:1000449", "LTQ Orbitrap"),
    ("Orbitrap Elite", "MS:1001910", "Orbitrap Elite"),
    ("Orbitrap Velos Pro", "MS:1003096", "Orbitrap Velos Pro"),
    ("Orbitrap Velos", "MS:1001742", "LTQ Orbitrap Velos"),
    ("Orbitrap Discovery", "MS:1000555", "LTQ Orbitrap Discovery"),
    ("Orbitrap XL", "MS:1000556", "LTQ Orbitrap XL"),
    ("LTQ FT Ultra", "MS:1000557", "LTQ FT Ultra"),
    ("LTQ FT", "MS:1000448", "LTQ FT"),
    ("LTQ Velos Pro", "MS:1003495", "Velos Pro"),
    ("LTQ Velos ETD", "MS:1000856", "LTQ Velos/ETD"),
    ("LTQ Velos", "MS:1000855", "LTQ Velos"),
    ("LTQ XL ETD", "MS:1000638", "LTQ XL ETD"),
    ("LTQ XL", "MS:1000854", "LTQ XL"),
    ("LTQ", "MS:1000447", "LTQ"),
    ("LCQ Fleet", "MS:1000578", "LCQ Fleet"),
    ("LCQ Advantage", "MS:1000167", "LCQ Advantage"),
    ("LCQ Deca XP Plus", "MS:1000169", "LCQ Deca XP Plus"),
    ("LCQ Deca", "MS:1000554", "LCQ Deca"),
    ("LCQ Classic", "MS:1000168", "LCQ Classic"),
    ("TSQ Quantiva", "MS:1002418", "TSQ Quantiva"),
    ("TSQ Quantum Ultra AM", "MS:1000743", "TSQ Quantum Ultra AM"),
    ("TSQ Quantum Ultra", "MS:1000751", "TSQ Quantum Ultra"),
    ("TSQ Quantum Access MAX", "MS:1003498", "TSQ Quantum Access MAX"),
    ("TSQ Quantum Access", "MS:1000644", "TSQ Quantum Access"),
    ("TSQ Quantum", "MS:1000199", "TSQ Quantum"),
    ("TSQ Vantage", "MS:1001510", "TSQ Vantage"),
    ("TSQ Endura", "MS:1002419", "TSQ Endura"),
    ("TSQ Altis Plus", "MS:1003292", "TSQ Altis Plus"),
    ("TSQ Altis", "MS:1002874", "TSQ Altis"),
    ("TSQ 8000 Evo", "MS:1002525", "TSQ 8000 Evo"),
    ("TSQ 9000", "MS:1002876", "TSQ 9000"),
    ("TSQ 8000", "MS:1003503", "TSQ 8000"),
    ("TSQ Quantis", "MS:1002875", "TSQ Quantis"),
    ("TSQ", "MS:1000750", "TSQ"),
    ("ISQ 7000", "MS:1003449", "ISQ 7000"),
    ("ISQ LT", "MS:1003500", "ISQ LT"),
    ("ISQ", "MS:1001908", "ISQ"),
];

/// The term of the exact model `model`, when the vocabulary has one.
pub(crate) fn model_term(model: &str) -> Option<(&'static str, &'static str)> {
    MODEL_TERMS
        .iter()
        .find(|(m, _, _)| *m == model)
        .map(|(_, acc, name)| (*acc, *name))
}

/// The instrument CV term of `raw`: the term of the model the file names, else the generic Thermo term.
fn instrument_cv(raw: &RawFileReader) -> msc::CvTerm {
    match raw.instrument_model.and_then(model_term) {
        Some((acc, name)) => msc::CvTerm::new(acc, name),
        None => msc::CvTerm::new("MS:1000483", "Thermo Fisher Scientific instrument model"),
    }
}

/// Acquisition start timestamp (RFC 3339), when the RAW file's info
/// preamble carries a valid date. See
/// [`crate::raw_file_info::RawFileInfoPreamble::acquisition_date_rfc3339`]
/// for the instrument-local-time-with-no-timezone caveat this carries.
fn start_timestamp(raw: &RawFileReader) -> Option<String> {
    raw.raw_file_info.preamble.acquisition_date_rfc3339()
}

fn convert_polarity(p: Option<Polarity>) -> Option<msc::Polarity> {
    p.map(|p| match p {
        Polarity::Negative => msc::Polarity::Negative,
        Polarity::Positive => msc::Polarity::Positive,
    })
}

fn convert_scan_mode(m: Option<crate::ScanMode>) -> Option<msc::ScanMode> {
    m.map(|m| match m {
        crate::ScanMode::Centroid => msc::ScanMode::Centroid,
        crate::ScanMode::Profile => msc::ScanMode::Profile,
    })
}

/// None for ASTMS: `openmassspec-core` has no such analyzer (its PSI-MS term is given by [`run_terms`]).
fn convert_analyzer(a: Option<crate::Analyzer>) -> Option<msc::Analyzer> {
    Some(match a? {
        crate::Analyzer::ITMS => msc::Analyzer::ITMS,
        crate::Analyzer::TQMS => msc::Analyzer::TQMS,
        crate::Analyzer::SQMS => msc::Analyzer::SQMS,
        crate::Analyzer::TOFMS => msc::Analyzer::TOFMS,
        crate::Analyzer::FTMS => msc::Analyzer::FTMS,
        crate::Analyzer::Sector => msc::Analyzer::Sector,
        crate::Analyzer::ASTMS => return None,
    })
}

/// None for the reactions PSI-MS and msconvert give no term (proton transfer and the negative-mode ones: msconvert writes an empty activation).
fn convert_activation(a: Option<Activation>) -> Option<msc::Activation> {
    a.and_then(|a| {
        Some(match a {
            Activation::HCD => msc::Activation::HCD,
            Activation::MPID => msc::Activation::MPID,
            Activation::ETD => msc::Activation::ETD,
            Activation::CID => msc::Activation::CID,
            Activation::ECD => msc::Activation::ECD,
            Activation::IRMPD => msc::Activation::IRMPD,
            Activation::PD => msc::Activation::PD,
            Activation::PQD => msc::Activation::PQD,
            Activation::UVPD => msc::Activation::UVPD,
            Activation::SID => msc::Activation::SID,
            Activation::EThcD => msc::Activation::EThcD,
            Activation::PTR | Activation::NETD | Activation::NPTR => return None,
        })
    })
}

/// Thermo native ID string for `scan_number`.
fn native_id_for(scan_number: u32) -> String {
    format!("controllerType=0 controllerNumber=1 scan={scan_number}")
}

fn to_msc_record(parts: ScanParts, extra: ::std::collections::BTreeMap<String, String>) -> msc::SpectrumRecord {
    let (meta, mz, intensity, scan_mode) = parts;
    let precursor = meta.precursor.map(|p| msc::PrecursorInfo {
        target_mz: p.target_mz,
        selected_mz: p.selected_mz,
        isolation_width: p.isolation_width,
        charge: p.charge,
        intensity: None,
        collision_energy: p.collision_energy,
        ce_is_nce: p.ce_is_nce,
        precursor_native_id: p.master_scan_number.map(native_id_for),
        activation: convert_activation(p.activation),
        // The writer renders CID on an FTMS precursor as beam-type CID; a CID the event reports as such stays CID.
        analyzer: if p.activation == Some(Activation::CID) {
            None
        } else {
            convert_analyzer(p.analyzer)
        },
        ccs: None,
    });
    msc::SpectrumRecord {
        extra,
        // 0xFFFF is a "no event" sentinel some files store.
        acquisition_event_id: (meta.scan_event != u16::MAX).then_some(u32::from(meta.scan_event)),
        index: meta.index,
        scan_number: meta.scan_number,
        native_id: native_id_for(meta.scan_number),
        // openmassspec-core has no optional level: 0 stands for «not said», never a guessed 1
        ms_level: meta.ms_level.unwrap_or(0),
        polarity: convert_polarity(meta.polarity),
        scan_mode: convert_scan_mode(scan_mode),
        analyzer: convert_analyzer(meta.analyzer),
        filter: meta.filter,
        retention_time_sec: meta.retention_time_min * 60.0,
        total_ion_current: Some(meta.total_ion_current),
        base_peak_mz: Some(meta.base_peak_mz),
        base_peak_intensity: Some(meta.base_peak_intensity),
        low_mz: Some(meta.low_mz),
        high_mz: Some(meta.high_mz),
        ion_injection_time_ms: meta.ion_injection_time_ms,
        inv_mobility: None,
        faims_cv: meta.faims_cv,
        precursor,
        mz,
        intensity,
        inv_mobility_per_peak: None,
    }
}

// -- Chromatogram records (TIC / BPC / SRM) --
//
// These map already-decoded per-scan fields into vendor-neutral
// `openmassspec_core::ChromatogramRecord`s. No new binary parsing happens
// here: the TIC/BPC series come straight from the scan index
// (`total_current`, `base_intensity`), and SRM transitions are formed by
// grouping the same scans by their `scan_event` using the Q1/Q3 maps the
// reader already builds. Following the sibling Waters wiring
// (Sigilweaver/OpenWRaw#9), a trace is only emitted when it can be labeled
// with a real PSI-MS chromatogram-type term and its defining fields resolve;
// anything ambiguous is omitted rather than guessed.

/// Build the total-ion-current chromatogram from `(rt_min, total_current)`
/// pairs, or `None` when the file has no scans.
///
/// `ChromatogramRecord::time_sec` is seconds; the reader reports retention
/// time in minutes, hence the `* 60.0`.
fn tic_record(tic: &[(f64, f64)]) -> Option<msc::ChromatogramRecord> {
    if tic.is_empty() {
        return None;
    }
    Some(msc::ChromatogramRecord {
        index: 0,
        id: "TIC".to_string(),
        chromatogram_type: Some(msc::CvTerm::new("MS:1000235", "total ion current chromatogram")),
        precursor_mz: None,
        product_mz: None,
        time_sec: tic.iter().map(|&(rt, _)| (rt * 60.0) as f32).collect(),
        intensity: tic.iter().map(|&(_, i)| i as f32).collect(),
    })
}

/// Build the base-peak chromatogram from `(rt_min, base_intensity, base_mz)`
/// triples, or `None` when the file has no scans. `base_mz` is not carried on
/// a chromatogram record, so only the intensity trace is emitted.
fn bpc_record(bpc: &[(f64, f64, f64)]) -> Option<msc::ChromatogramRecord> {
    if bpc.is_empty() {
        return None;
    }
    Some(msc::ChromatogramRecord {
        index: 0,
        id: "BPC".to_string(),
        chromatogram_type: Some(msc::CvTerm::new("MS:1000628", "basepeak chromatogram")),
        precursor_mz: None,
        product_mz: None,
        time_sec: bpc.iter().map(|&(rt, _, _)| (rt * 60.0) as f32).collect(),
        intensity: bpc.iter().map(|&(_, bpi, _)| bpi as f32).collect(),
    })
}

/// Group SRM/flat-peak scans into one chromatogram per transition.
///
/// `scans` is `(scan_event, rt_min, total_current)` in scan (time) order.
/// Each `scan_event` is one Q1->Q3 transition; its points are the summed
/// product-ion current (`total_current`) already decoded per scan, so no
/// re-summing of peaks is needed. A transition is emitted only when its Q1
/// precursor is known (`q1_by_event`); the product m/z is filled in only when
/// exactly one Q3 window resolves unambiguously, and left unset otherwise
/// rather than guessed. Events are visited in sorted order for deterministic
/// output.
///
/// Two transitions can legitimately share the same Q1/Q3 (e.g. a scheduled
/// method re-monitoring the same pair across separate retention-time
/// windows, each its own `scan_event`), which would otherwise collide on the
/// same `Q1={..} Q3={..}` id - `mzML`'s chromatogram `id` is a plain
/// `xsd:string`, not `xsd:ID`, so nothing upstream would catch a duplicate,
/// but the indexed-mzML writer keys its offset index by `id`
/// (`openmassspec_core::mzml::write_indexed_mzml`), so a collision there
/// would make one of the two transitions unreachable by id-based lookup.
/// Disambiguate any repeat by appending its `scan_event`.
fn srm_chromatograms(
    scans: &[(u16, f64, f64)],
    q1_by_event: &std::collections::HashMap<u16, f64>,
    q3_windows: &std::collections::HashMap<u16, Vec<(f32, f32)>>,
) -> Vec<msc::ChromatogramRecord> {
    let mut points_by_event: std::collections::BTreeMap<u16, Vec<(f32, f32)>> = std::collections::BTreeMap::new();
    for &(event, rt_min, current) in scans {
        points_by_event
            .entry(event)
            .or_default()
            .push(((rt_min * 60.0) as f32, current as f32));
    }

    let mut out = Vec::new();
    let mut seen_ids: std::collections::HashSet<String> = std::collections::HashSet::new();
    for (event, points) in points_by_event {
        let Some(&q1) = q1_by_event.get(&event) else {
            continue;
        };
        let product_mz = match q3_windows.get(&event) {
            Some(windows) if windows.len() == 1 => {
                let (lo, hi) = windows[0];
                Some(((lo + hi) / 2.0) as f64)
            }
            _ => None,
        };
        let base_id = match product_mz {
            Some(q3) => format!("SRM Q1={q1:.4} Q3={q3:.4}"),
            None => format!("SRM Q1={q1:.4}"),
        };
        let id = if seen_ids.insert(base_id.clone()) {
            base_id
        } else {
            format!("{base_id} event={event}")
        };
        out.push(msc::ChromatogramRecord {
            index: 0,
            id,
            chromatogram_type: Some(msc::CvTerm::new(
                "MS:1001473",
                "selected reaction monitoring chromatogram",
            )),
            precursor_mz: Some(q1),
            product_mz,
            time_sec: points.iter().map(|&(t, _)| t).collect(),
            intensity: points.iter().map(|&(_, i)| i).collect(),
        });
    }
    out
}

/// Assemble every chromatogram trace `raw` can supply: always a TIC and BPC
/// (when the file has scans), plus one SRM chromatogram per transition for
/// flat-peak SRM files. Records are indexed sequentially in emission order.
fn build_chromatograms<R: Read + Seek>(raw: &RawFileReader, source: &mut R) -> Vec<msc::ChromatogramRecord> {
    let mut out = Vec::new();
    out.extend(tic_record(&raw.tic_chromatogram()));
    out.extend(bpc_record(&raw.bpc_chromatogram()));

    // one trace per transition from the events; the transition table only for a run whose events do not name them
    let traces = raw.srm_traces(source);
    if traces.is_empty() && raw.flat_peaks && !raw.srm_q1_by_event.is_empty() {
        let scans: Vec<(u16, f64, f64)> = raw
            .scan_index
            .iter()
            .map(|e| (e.scan_event, e.start_time, e.total_current))
            .collect();
        out.extend(srm_chromatograms(&scans, &raw.srm_q1_by_event, &raw.srm_q3_windows));
    }

    out.extend(traces.iter().map(srm_trace_record));

    for (i, rec) in out.iter_mut().enumerate() {
        rec.index = i;
    }
    out
}

/// The record of one transition of a TSQ run.
fn srm_trace_record(t: &crate::SrmTrace) -> msc::ChromatogramRecord {
    msc::ChromatogramRecord {
        index: 0,
        id: t.id(),
        chromatogram_type: Some(msc::CvTerm::new(
            "MS:1001473",
            "selected reaction monitoring chromatogram",
        )),
        precursor_mz: Some(t.q1),
        product_mz: Some(t.q3),
        time_sec: t.time_min.iter().map(|&m| (m * 60.0) as f32).collect(),
        intensity: t.intensity.clone(),
    }
}

/// Pascals in one unit of a pressure channel (`psi`, `bar`, ...); `None` when the unit is not a pressure.
fn pascal_per(unit: &str) -> Option<f64> {
    match unit.to_ascii_lowercase().as_str() {
        "psi" => Some(6894.757_293_168),
        "bar" => Some(1e5),
        "mbar" => Some(1e2),
        "pa" => Some(1.0),
        "kpa" => Some(1e3),
        "mpa" => Some(1e6),
        _ => None,
    }
}

/// The pressure channels of the analog controllers as `pressure chromatogram` records (MS:1003019) in pascal, which is the unit the mzML
/// states for them; `first` is the index of the first record. Channels in another unit are not written (they stay in `method/1.fields`).
fn analog_records(traces: &[crate::AnalogTrace], first: usize) -> Vec<msc::ChromatogramRecord> {
    let mut out = Vec::new();
    for t in traces {
        let Some(k) = pascal_per(&t.unit) else {
            continue;
        };
        out.push(msc::ChromatogramRecord {
            index: first + out.len(),
            id: format!("{} {}", t.name.replace('_', " "), out.len() + 1),
            chromatogram_type: Some(msc::CvTerm::new("MS:1003019", "pressure chromatogram")),
            precursor_mz: None,
            product_mz: None,
            time_sec: t.time_min.iter().map(|m| (m * 60.0) as f32).collect(),
            intensity: t.values.iter().map(|v| (v * k) as f32).collect(),
        });
    }
    out
}

/// `SpectrumSource` adapter over a Thermo RAW reader.
///
/// Use this when you want to feed Thermo data into any
/// `openmassspec_core`-shaped consumer (the canonical mzML writer, a column
/// store ingester, future Arrow bridge, ...). For the common case of "I just
/// want mzML out", call [`write_mzml`] or [`write_indexed_mzml`] directly.
pub struct OpenTfRawSource<'a, R: Read + Seek> {
    raw: &'a RawFileReader,
    source: &'a mut R,
    raw_filename: &'a str,
    include_profile: bool,
    extra_fields: ExtraFields,
}

impl<'a, R: Read + Seek> OpenTfRawSource<'a, R> {
    pub fn new(raw: &'a RawFileReader, source: &'a mut R, raw_filename: &'a str, include_profile: bool) -> Self {
        Self {
            raw,
            source,
            raw_filename,
            include_profile,
            extra_fields: ExtraFields::All,
        }
    }

    /// Choose which `opentfraw.*` values go into each spectrum's `extra`
    /// map (and so into mzML `<userParam>`s). Defaults to
    /// [`ExtraFields::All`]; see [`crate::extra::extra_field_keys`] for the keys.
    pub fn with_extra_fields(mut self, fields: ExtraFields) -> Self {
        self.extra_fields = fields;
        self
    }
}

/// Distinct analyzers across the file's scan events, in first-seen order; when none names one (TSQ, ISQ and LCQ files), the one of the family.
fn run_analyzer_kinds(raw: &RawFileReader) -> Vec<crate::Analyzer> {
    let mut out = Vec::new();
    for event in raw.scan_events.iter() {
        if let Some(a) = event.preamble.analyzer() {
            if !out.contains(&a) {
                out.push(a);
            }
        }
    }
    if out.is_empty() {
        out.extend(match raw.device_family {
            DeviceFamily::TripleQuad => Some(crate::Analyzer::TQMS),
            DeviceFamily::SingleQuad => Some(crate::Analyzer::SQMS),
            DeviceFamily::LcqIonTrap => Some(crate::Analyzer::ITMS),
            _ => None,
        });
    }
    out
}

/// [`run_analyzer_kinds`] as `openmassspec-core` analyzers (the ones it has).
fn run_analyzers(raw: &RawFileReader) -> Vec<msc::Analyzer> {
    run_analyzer_kinds(raw)
        .into_iter()
        .filter_map(|a| convert_analyzer(Some(a)))
        .collect()
}

/// The run-level `opentfraw.*` values (file version, sequence row, injection, labels) that go into the `<run>` of the mzML.
fn run_extra(raw: &RawFileReader) -> ::std::collections::BTreeMap<String, String> {
    let mut extra = ::std::collections::BTreeMap::new();
    // the version the file writes, and apart from it the layout it is read with (the two differ for a verified alias such as 50 read as 57)
    extra.insert("opentfraw.raw_version".into(), raw.header.found_version.to_string());
    extra.insert("opentfraw.raw_layout".into(), raw.version.to_string());
    extra.insert("opentfraw.scan_format".into(), format!("{:?}", raw.scan_format));
    extra.insert("opentfraw.device_family".into(), format!("{:?}", raw.device_family));
    extra.insert(
        "opentfraw.controller_count".into(),
        raw.raw_file_info.preamble.controller_count.to_string(),
    );
    extra.insert(
        "opentfraw.computer_name".into(),
        raw.raw_file_info.computer_name.clone(),
    );
    let row = &raw.seq_row;
    extra.insert("opentfraw.sample_id".into(), row.id.clone());
    extra.insert("opentfraw.sample_comment".into(), row.comment.clone());
    extra.insert("opentfraw.sample_vial".into(), row.vial.clone());
    extra.insert(
        "opentfraw.injection_row_number".into(),
        row.injection.row_number.to_string(),
    );
    extra.insert("opentfraw.injection_vial".into(), row.injection.vial.clone());
    extra.insert(
        "opentfraw.injection_volume".into(),
        row.injection.injection_volume.to_string(),
    );
    extra.insert(
        "opentfraw.sample_weight".into(),
        row.injection.sample_weight.to_string(),
    );
    extra.insert(
        "opentfraw.sample_volume".into(),
        row.injection.sample_volume.to_string(),
    );
    extra.insert("opentfraw.istd_amount".into(), row.injection.istd_amount.to_string());
    extra.insert(
        "opentfraw.dilution_factor".into(),
        row.injection.dilution_factor.to_string(),
    );
    extra.insert("opentfraw.instrument_method_file".into(), row.inst_method.clone());
    extra.insert("opentfraw.processing_method_file".into(), row.proc_method.clone());
    extra.insert("opentfraw.original_file_name".into(), row.file_name.clone());
    extra.insert("opentfraw.original_file_path".into(), row.path.clone());
    for (i, (heading, value)) in raw
        .raw_file_info
        .label_headings
        .iter()
        .zip(&row.user_labels)
        .enumerate()
    {
        extra.insert(format!("opentfraw.user_label.{i}.heading"), heading.clone());
        extra.insert(format!("opentfraw.user_label.{i}.value"), value.clone());
    }
    extra
}

/// What the header of an mzML says about the run, for writers other than `write_mzml` (the readers of `mzlab-core`).
pub struct RunTerms {
    /// (accession, name) of the instrument model.
    pub instrument: (String, String),
    /// Acquisition start (RFC 3339) when the file carries a valid date.
    pub start_timestamp: Option<String>,
    /// (accession, name) of each analyzer the scan events use, in first-seen order.
    pub analyzers: Vec<(&'static str, &'static str)>,
    /// How many analyzers of its one kind the instrument has in a row: 3 for a triple quadrupole, else 1.
    pub stages: usize,
    /// The `opentfraw.*` values of the run.
    pub extra: Vec<(String, String)>,
}

/// The run terms of `raw`: what `write_mzml` puts in the header of the file.
pub fn run_terms(raw: &RawFileReader) -> RunTerms {
    let cv = instrument_cv(raw);
    let mut analyzers: Vec<(&'static str, &'static str)> = Vec::new();
    for a in run_analyzer_kinds(raw) {
        let t = match a {
            // the LCQ is the three-dimensional trap; the others are linear, named by the general term
            crate::Analyzer::ITMS if raw.device_family == DeviceFamily::LcqIonTrap => {
                ("MS:1000082", "quadrupole ion trap")
            }
            crate::Analyzer::ITMS => ("MS:1000264", "ion trap"),
            crate::Analyzer::TQMS | crate::Analyzer::SQMS => ("MS:1000081", "quadrupole"),
            crate::Analyzer::TOFMS => ("MS:1000084", "time-of-flight"),
            // the FT of an LTQ FT is an ion cyclotron resonance cell, not an Orbitrap
            crate::Analyzer::FTMS if raw.device_family == DeviceFamily::LtqFt => {
                ("MS:1000079", "fourier transform ion cyclotron resonance")
            }
            crate::Analyzer::FTMS => ("MS:1000484", "orbitrap"),
            crate::Analyzer::Sector => ("MS:1000080", "magnetic sector"),
            crate::Analyzer::ASTMS => ("MS:1003379", "asymmetric track lossless time-of-flight analyzer"),
        };
        // TQMS and SQMS share the quadrupole term
        if !analyzers.contains(&t) {
            analyzers.push(t);
        }
    }
    RunTerms {
        instrument: (cv.accession.to_string(), cv.name),
        start_timestamp: start_timestamp(raw),
        stages: if raw.device_family == DeviceFamily::TripleQuad {
            3
        } else {
            1
        },
        analyzers,
        extra: run_extra(raw).into_iter().collect(),
    }
}

impl<'a, R: Read + Seek> msc::SpectrumSource for OpenTfRawSource<'a, R> {
    fn run_metadata(&self) -> msc::RunMetadata {
        let extra = run_extra(self.raw);
        msc::RunMetadata {
            extra,
            source_file_name: self.raw_filename.to_string(),
            source_file_format: source_file_format_cv(),
            native_id_format: native_id_format_cv(),
            instrument: instrument_cv(self.raw),
            instrument_serial_number: None,
            software_name: SOFTWARE_NAME.into(),
            software_version: SOFTWARE_VERSION.into(),
            acquisition_software_name: None,
            acquisition_software_version: None,
            start_timestamp: start_timestamp(self.raw),
            mobility_array_kind: None,
            analyzers: run_analyzers(self.raw),
        }
    }

    fn iter_spectra<'s>(&'s mut self) -> Box<dyn Iterator<Item = msc::SpectrumRecord> + 's> {
        let n = self.raw.num_scans;
        let raw = self.raw;
        let source = &mut *self.source;
        let include_profile = self.include_profile;
        let extra_fields = &self.extra_fields;
        let mut idx: u32 = 0;
        Box::new(std::iter::from_fn(move || {
            while idx < n {
                let cur = idx;
                idx += 1;
                if let Some((parts, params)) = extract_parts_with_params(raw, source, cur, include_profile, false) {
                    let extra = scan_extras_with(raw, params, &parts.0, extra_fields);
                    return Some(to_msc_record(parts, extra));
                }
            }
            None
        }))
    }

    fn spectrum_count_hint(&self) -> Option<usize> {
        Some(self.raw.num_scans as usize)
    }

    fn iter_chromatograms<'s>(&'s mut self) -> Box<dyn Iterator<Item = msc::ChromatogramRecord> + 's> {
        let mut recs = build_chromatograms(self.raw, &mut *self.source);
        let traces = self.raw.analog_traces(&mut *self.source).unwrap_or_default();
        recs.extend(analog_records(&traces, recs.len()));
        Box::new(recs.into_iter())
    }
}

// -- Public mzML entry points (unchanged signatures) --

/// Write the contents of `raw` as mzML 1.1.0 to `out`.
///
/// * `source` - an open handle to the original `.raw` file (needed to read
///   scan data packets).
/// * `raw_filename` - the file name used for the `<sourceFile>` element.
/// * `include_profile` - when `true`, profile-mode scans export the raw
///   profile signal instead of the centroid peak list.
///
/// All spectra are written; no filtering is applied. Scans for which peak
/// data cannot be read are skipped silently.
pub fn write_mzml<R, W>(
    raw: &RawFileReader,
    source: &mut R,
    out: &mut W,
    raw_filename: &str,
    include_profile: bool,
) -> Result<()>
where
    R: Read + Seek,
    W: Write,
{
    let mut src = OpenTfRawSource::new(raw, source, raw_filename, include_profile);
    msc::write_mzml(&mut src, out)?;
    Ok(())
}

/// Write the contents of `raw` as an indexed mzML 1.1.0 document.
///
/// Indexed mzML adds a `<indexList>` element after all spectra with the byte
/// offset of each `<spectrum>` element, enabling random-access parsing by
/// tools such as pyteomics and pymzml without a full file scan. The
/// `<fileChecksum>` element contains the SHA-1 hash of the file content up
/// to and including `</indexList>`.
pub fn write_indexed_mzml<R, W>(
    raw: &RawFileReader,
    source: &mut R,
    out: &mut W,
    raw_filename: &str,
    include_profile: bool,
) -> Result<()>
where
    R: Read + Seek,
    W: Write,
{
    let mut src = OpenTfRawSource::new(raw, source, raw_filename, include_profile);
    msc::write_indexed_mzml(&mut src, out)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashMap;

    #[test]
    fn the_trailer_charge_goes_to_the_final_step_unless_its_ion_is_the_first() {
        let steps = |isolation_width| {
            [800.0, 500.0].map(|precursor_mz| crate::reaction::ReactionInfo {
                precursor_mz,
                isolation_width,
                ..Default::default()
            })
        };
        let place_in = |width, mono| {
            let mut s = steps(width);
            let got = place_ion(&mut s, true, mono, Some(2), Some(500.0), Some(2.0));
            (got, s.map(|r| (r.selected_mz, r.charge)))
        };
        let place = |mono| place_in(Some(2.0), mono);
        let last = Some(2);
        assert_eq!(place(None), ((Some(500.0), last, false), [(None, None), (None, last)]));
        assert_eq!(
            place(Some(499.5)),
            ((Some(499.5), last, false), [(None, None), (Some(499.5), last)])
        );
        assert_eq!(
            place(Some(799.5)),
            ((Some(500.0), None, false), [(Some(799.5), last), (None, None)])
        );
        // above the target of the first step: only its own width says that the ion is inside its window
        assert_eq!(
            place(Some(800.5)),
            ((Some(500.0), None, false), [(Some(800.5), last), (None, None)])
        );
        assert!(place_in(None, Some(800.5)).0 .2);
        // an ion of neither step is dropped and said
        assert!(place(Some(650.0)).0 .2);
    }

    #[test]
    fn every_registry_model_has_its_own_term_or_is_a_listed_family_name() {
        // Models the vocabulary has no term for: they keep the generic Thermo term.
        const NO_TERM: [&str; 11] = [
            "Stellar",
            "Orbitrap Exploris MX",
            "Orbitrap Exploris",
            "LCQ Deca XP",
            "LCQ DUO",
            "LCQ",
            "TSQ Quantum Discovery",
            "Exactive Plus EMR",
            "TSQ Fortis",
            "TSQ Fortis Plus",
            "TSQ 9610",
        ];
        for model in crate::device::registry_models() {
            assert_eq!(model_term(model).is_none(), NO_TERM.contains(&model), "{model}");
        }
        // A longer name is never answered with the term of its prefix.
        assert_eq!(model_term("Q Exactive Focus"), Some(("MS:1002993", "Q Exactive Focus")));
        assert_eq!(model_term("Q Exactive"), Some(("MS:1001911", "Q Exactive")));
        assert_eq!(model_term("Orbitrap Elite"), Some(("MS:1001910", "Orbitrap Elite")));
        assert_eq!(
            model_term("Orbitrap Velos Pro"),
            Some(("MS:1003096", "Orbitrap Velos Pro"))
        );
        assert_eq!(model_term("TSQ Altis Plus"), Some(("MS:1003292", "TSQ Altis Plus")));
        assert_eq!(model_term("TSQ 9000"), Some(("MS:1002876", "TSQ 9000")));
        // Accessions are unique per term name.
        let mut seen: HashMap<&str, &str> = HashMap::new();
        for (_, acc, name) in MODEL_TERMS {
            assert_eq!(*seen.entry(*acc).or_insert(*name), *name, "{acc}");
        }
    }

    fn trailer(values: &[(&str, crate::generic_data::GenericValue)]) -> crate::ScanParams<'static> {
        crate::ScanParams(std::borrow::Cow::Owned(crate::generic_data::GenericRecord {
            values: values
                .iter()
                .map(|(l, v)| (std::sync::Arc::from(*l), v.clone()))
                .collect(),
            index: None,
        }))
    }

    #[test]
    fn a_beam_type_scan_with_an_ev_trailer_takes_the_nce_of_its_event() {
        // Q Exactive: trailer 15.61 eV, event NCE 35
        assert_eq!(
            set_energy(Some(35.0), Some(15.61), false, false, true),
            (Some(35.0), true)
        );
        // a trailer NCE stays; ion-trap CID keeps its eV; no event energy keeps the trailer
        assert_eq!(
            set_energy(Some(35.0), Some(28.0), true, false, true),
            (Some(28.0), true)
        );
        assert_eq!(
            set_energy(Some(35.0), Some(12.5), false, false, false),
            (Some(12.5), false)
        );
        assert_eq!(set_energy(None, Some(15.61), false, false, true), (Some(15.61), false));
        // several steps keep the energy of their own reaction
        assert_eq!(
            set_energy(Some(30.0), Some(40.0), false, true, false),
            (Some(30.0), false)
        );
    }

    #[test]
    fn sps_precursors_and_faims_cv_come_from_the_trailer() {
        use crate::generic_data::GenericValue::Float32;
        let p = trailer(&[
            ("SPS Mass 1:", Float32(400.25)),
            ("SPS Mass 2:", Float32(512.5)),
            ("SPS Mass 3:", Float32(0.0)),
            ("FAIMS CV:", Float32(-45.0)),
        ]);
        assert_eq!(sps_masses(&p), vec![400.25, 512.5]);
        assert_eq!(p.faims_cv(), Some(-45.0));
        assert!(sps_masses(&trailer(&[])).is_empty());
        // the comma lists win over the numbered channels
        use crate::generic_data::GenericValue::String as Text;
        let p = trailer(&[
            ("SPS Masses:", Text("410.21,520.33,".into())),
            ("SPS Masses Continued:", Text("633.40".into())),
            ("SPS Mass 1:", Float32(400.25)),
        ]);
        assert_eq!(sps_masses(&p), vec![410.21, 520.33, 633.40]);
        assert_eq!(trailer(&[]).faims_cv(), None);
        // an instrument without FAIMS writes the voltage off and a compensation voltage of 0: no voltage
        use crate::generic_data::GenericValue::Bool;
        let cv = |on: bool| trailer(&[("FAIMS Voltage On:", Bool(on)), ("FAIMS CV:", Float32(0.0))]).faims_cv();
        assert_eq!((cv(false), cv(true)), (None, Some(0.0)));
    }

    #[test]
    fn a_reaction_only_window_counts_when_placing_the_selected_ion() {
        let mut r = rx(500.0, 30.0);
        r.unknown_double = 2.0;
        let place = |mono, width, modern| {
            let window = single_window_width(width, Some(&r), modern);
            place_ion(&mut [], false, Some(mono), Some(2), Some(500.0), window)
        };
        assert_eq!(place(500.5, None, true), (Some(500.5), Some(2), false));
        assert_eq!(place(498.0, None, true), (Some(498.0), Some(2), false));
        let rejected = (Some(500.0), Some(2), true);
        assert_eq!(place(497.0, None, true), rejected);
        assert_eq!(place(500.5, Some(0.4), true), rejected);
        assert_eq!(place(500.5, None, false), rejected);
    }

    #[test]
    fn a_selected_ion_outside_the_isolation_window_is_not_plausible() {
        // inside the half width, or below it by the isotopes a 2+ window may have caught
        assert!(plausible_selected_ion(500.2, Some(500.0), Some(1.0), Some(1)));
        assert!(plausible_selected_ion(499.0, Some(500.0), Some(1.0), Some(2)));
        // a monoisotopic m/z of another ion: far from the window on either side
        assert!(!plausible_selected_ion(620.3, Some(500.0), Some(1.0), Some(1)));
        assert!(!plausible_selected_ion(501.0, Some(500.0), Some(1.0), Some(1)));
        assert!(!plausible_selected_ion(495.0, Some(500.0), Some(1.0), Some(1)));
        // no target: nothing to check against
        assert!(plausible_selected_ion(620.3, None, None, None));
        // an unknown width is treated as a point window
        assert!(!plausible_selected_ion(500.2, Some(500.0), None, Some(1)));
        assert!(plausible_selected_ion(498.0, Some(500.0), None, Some(1)));
    }

    fn rx(mz: f64, energy: f64) -> crate::scan_event::Reaction {
        crate::scan_event::Reaction {
            precursor_mz: mz,
            unknown_double: 1.0,
            energy,
            unknown_long1: 1,
            unknown_long2: 0,
        }
    }

    #[test]
    fn an_srm_scan_takes_q1_and_energy_from_its_own_event() {
        let r = rx(301.1, 22.0);
        // the event wins over the transition table, even when the table differs
        assert_eq!(
            srm_transition(Some(&r), Some(999.0), Some(5.0)),
            (Some(301.1), Some(22.0))
        );
        // an energy of 0 in the event is no energy, not the table's
        assert_eq!(
            srm_transition(Some(&rx(301.1, 0.0)), Some(999.0), Some(5.0)),
            (Some(301.1), None)
        );
        // without an event: the table, or nothing
        assert_eq!(srm_transition(None, Some(450.2), Some(18.0)), (Some(450.2), Some(18.0)));
        assert_eq!(srm_transition(None, None, None), (None, None));
    }

    #[test]
    fn the_isolation_target_is_the_reaction_before_the_trailer() {
        let r = rx(612.33, 30.0);
        assert_eq!(isolation_target(Some(&r), Some(612.5)), Some(612.33));
        assert_eq!(isolation_target(None, Some(612.5)), Some(612.5));
        assert_eq!(isolation_target(None, Some(0.0)), None);
        assert_eq!(isolation_target(None, None), None);
    }

    #[test]
    fn the_isolation_target_and_offset_are_separate_trailer_fields() {
        use crate::generic_data::GenericValue::Float32;
        let p = trailer(&[("MS2 Isolation Offset:", Float32(0.25))]);
        assert_eq!(p.isolation_target_mz(), None);
        assert_eq!(p.isolation_offset(), Some(0.25));
        let p = trailer(&[("Target M/Z:", Float32(445.12))]);
        assert!((p.isolation_target_mz().unwrap() - 445.12).abs() < 1e-3);
        assert_eq!(p.isolation_offset(), None);
    }

    #[test]
    fn tic_record_maps_pairs_and_converts_minutes_to_seconds() {
        // (rt_min, total_current)
        let tic = [(0.0, 100.0), (0.5, 250.0), (1.0, 175.0)];
        let rec = tic_record(&tic).expect("non-empty TIC");
        assert_eq!(rec.id, "TIC");
        let cv = rec.chromatogram_type.as_ref().unwrap();
        assert_eq!(cv.accession, "MS:1000235");
        assert_eq!(cv.name, "total ion current chromatogram");
        assert!(rec.precursor_mz.is_none());
        assert!(rec.product_mz.is_none());
        assert_eq!(rec.time_sec, vec![0.0, 30.0, 60.0]); // rt_min * 60
        assert_eq!(rec.intensity, vec![100.0, 250.0, 175.0]);
    }

    #[test]
    fn bpc_record_uses_base_intensity_and_drops_base_mz() {
        // (rt_min, base_intensity, base_mz)
        let bpc = [(0.0, 90.0, 500.0), (0.5, 220.0, 501.0)];
        let rec = bpc_record(&bpc).expect("non-empty BPC");
        assert_eq!(rec.id, "BPC");
        let cv = rec.chromatogram_type.as_ref().unwrap();
        assert_eq!(cv.accession, "MS:1000628");
        assert_eq!(cv.name, "basepeak chromatogram");
        assert_eq!(rec.time_sec, vec![0.0, 30.0]);
        assert_eq!(rec.intensity, vec![90.0, 220.0]); // base_mz not carried
    }

    #[test]
    fn tic_and_bpc_records_are_none_when_no_scans() {
        assert!(tic_record(&[]).is_none());
        assert!(bpc_record(&[]).is_none());
    }

    #[test]
    fn srm_groups_scans_by_event_and_sets_precursor_and_product() {
        // Two transitions interleaved in scan order, one scan_event each.
        let scans = [
            (1u16, 0.0f64, 10.0f64),
            (2u16, 0.0, 20.0),
            (1, 0.5, 12.0),
            (2, 0.5, 22.0),
        ];
        let mut q1 = HashMap::new();
        q1.insert(1u16, 500.0);
        q1.insert(2u16, 600.0);
        let mut q3 = HashMap::new();
        q3.insert(1u16, vec![(100.0f32, 101.0f32)]); // single window -> product m/z
        q3.insert(2u16, vec![(200.0f32, 201.0f32)]);

        let recs = srm_chromatograms(&scans, &q1, &q3);
        assert_eq!(recs.len(), 2);

        // BTreeMap order: event 1 first.
        let r1 = &recs[0];
        assert_eq!(r1.precursor_mz, Some(500.0));
        assert_eq!(r1.product_mz, Some(100.5)); // (100 + 101) / 2
        assert_eq!(r1.id, "SRM Q1=500.0000 Q3=100.5000");
        let cv = r1.chromatogram_type.as_ref().unwrap();
        assert_eq!(cv.accession, "MS:1001473");
        assert_eq!(cv.name, "selected reaction monitoring chromatogram");
        assert_eq!(r1.time_sec, vec![0.0, 30.0]);
        assert_eq!(r1.intensity, vec![10.0, 12.0]);

        let r2 = &recs[1];
        assert_eq!(r2.precursor_mz, Some(600.0));
        assert_eq!(r2.product_mz, Some(200.5));
        assert_eq!(r2.intensity, vec![20.0, 22.0]);
    }

    #[test]
    fn srm_skips_events_without_a_known_q1_and_omits_ambiguous_product() {
        let scans = [
            (1u16, 0.0f64, 10.0f64), // no Q1 -> skipped
            (2u16, 0.0, 20.0),       // Q1 known, two Q3 windows -> product omitted
        ];
        let mut q1 = HashMap::new();
        q1.insert(2u16, 600.0);
        let mut q3 = HashMap::new();
        q3.insert(2u16, vec![(200.0f32, 201.0f32), (300.0f32, 301.0f32)]);

        let recs = srm_chromatograms(&scans, &q1, &q3);
        assert_eq!(recs.len(), 1, "event without a Q1 must be skipped");
        assert_eq!(recs[0].precursor_mz, Some(600.0));
        assert!(
            recs[0].product_mz.is_none(),
            "ambiguous multi-window Q3 must not be guessed"
        );
        assert_eq!(recs[0].id, "SRM Q1=600.0000");
    }

    #[test]
    fn srm_disambiguates_ids_when_two_events_share_the_same_q1_and_q3() {
        // Scheduled method re-monitoring the same transition in two separate
        // time windows: same Q1/Q3, different scan_event.
        let scans = [(1u16, 0.0f64, 10.0f64), (2u16, 5.0, 15.0)];
        let mut q1 = HashMap::new();
        q1.insert(1u16, 500.0);
        q1.insert(2u16, 500.0);
        let mut q3 = HashMap::new();
        q3.insert(1u16, vec![(100.0f32, 101.0f32)]);
        q3.insert(2u16, vec![(100.0f32, 101.0f32)]);

        let recs = srm_chromatograms(&scans, &q1, &q3);
        assert_eq!(recs.len(), 2);
        assert_eq!(recs[0].id, "SRM Q1=500.0000 Q3=100.5000");
        assert_eq!(
            recs[1].id, "SRM Q1=500.0000 Q3=100.5000 event=2",
            "second event with an identical Q1/Q3 must get a disambiguated id"
        );
        assert_ne!(
            recs[0].id, recs[1].id,
            "ids feed the indexed-mzML offset index and must stay unique"
        );
    }
}
