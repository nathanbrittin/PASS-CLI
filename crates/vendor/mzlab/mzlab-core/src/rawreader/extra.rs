//! What the mzML of a `.raw` says of a scan besides its points: precursor chain, activation, the maker's totals, injection time, FAIMS and the trailer.

use opentfraw::extra::scan_extras_with;
use opentfraw::mzml::scan_metadata_with;
use opentfraw::{Activation, ExtraFields, ScanParams};

use super::damage::{damaged_known, empty_fields, screen, DAMAGED_HEADER};
use super::{header_fields, raw_error, Field, RawReader};
use crate::error::Result;
use crate::mzml::Spectrum;
use crate::mzmlwrite::{CvPar, Precursore, SpectrumExtra};
use crate::readers::ScanEntry;
use opentfraw::RawFileReader;

/// The dissociation terms the Thermo activation maps to, the same as the mzML writer of `opentfraw` (`to_msc_record`): CID is ion-trap CID on any
/// analyzer, since `ScanEvent::activation` already names the beam-type collisions HCD; none for the ones PSI-MS has no term for.
fn activation_terms(a: Activation) -> Vec<(String, String)> {
    const BEAM: (&str, &str) = ("MS:1000422", "beam-type collision-induced dissociation");
    const ETD: (&str, &str) = ("MS:1000598", "electron transfer dissociation");
    let t: &[(&str, &str)] = match a {
        Activation::HCD => &[BEAM],
        Activation::ETD => &[ETD],
        Activation::EThcD => &[
            ETD,
            (
                "MS:1002631",
                "electron-transfer/higher-energy collision dissociation",
            ),
        ],
        Activation::CID => &[("MS:1000133", "collision-induced dissociation")],
        Activation::MPID => &[("MS:1000435", "photodissociation")],
        Activation::ECD => &[("MS:1000250", "electron capture dissociation")],
        Activation::IRMPD => &[("MS:1000262", "infrared multiphoton dissociation")],
        Activation::PQD => &[("MS:1000599", "pulsed q dissociation")],
        Activation::UVPD => &[("MS:1003246", "ultraviolet photodissociation")],
        Activation::SID => &[("MS:1000136", "surface-induced dissociation")],
        Activation::NETD => &[("MS:1003247", "negative electron transfer dissociation")],
        // msconvert writes an empty activation for these (PSI-MS has proton transfer only as an ionization)
        Activation::PD | Activation::PTR | Activation::NPTR => &[],
    };
    t.iter()
        .map(|(a, n)| (a.to_string(), n.to_string()))
        .collect()
}

/// The terms of a step and of the collision added to its electron transfer (EThcD, ETciD), named as msconvert names it.
fn step_terms(a: Option<Activation>, added: Option<Activation>) -> Vec<(String, String)> {
    let mut out = a.map(activation_terms).unwrap_or_default();
    let (term, name) = match added {
        Some(Activation::HCD) => (
            "MS:1002678",
            "supplemental beam-type collision-induced dissociation",
        ),
        Some(Activation::CID) => ("MS:1002679", "supplemental collision-induced dissociation"),
        _ => return out,
    };
    out.push((term.to_string(), name.to_string()));
    out
}

/// The energy of a step as msconvert writes it: `MS:1000045` collision energy, also when Thermo gives it normalized (owner's choice, 9 Dec 2026: the
/// tools that read Thermo mzML expect the term msconvert uses).
fn energy_term(v: f64) -> (String, f64) {
    ("MS:1000045".to_string(), v)
}

/// The precursor of one reaction: its m/z is the target, the selected ion the step's own when known (else the target), its window, activation and
/// energy its own (absent when the file does not give them for this step).
fn reaction_precursor(r: &opentfraw::ReactionInfo, spectrum_ref: Option<String>) -> Precursore {
    let half = r.isolation_width.map(|w| w / 2.0);
    Precursore {
        selected_mz: r.selected_mz.or(Some(r.precursor_mz)),
        charge: r.charge.filter(|&z| z > 0),
        intensity: None,
        iso_target: Some(r.precursor_mz),
        iso_lower: half,
        iso_upper: half,
        activation: step_terms(r.activation, r.supplemental),
        energy: r.energy.or(r.supplemental_energy).map(energy_term),
        spectrum_ref,
        ms_level: None,
    }
}

/// How far the two-decimal SPS list of the trailer can sit from the final target it repeats.
const SPS_ROUNDING: f64 = 0.006;

/// The precursors of a scan. Several isolated together (MSX, multi-band): one per reaction, each with its own target, window and energy. An MSn
/// chain, laid out as msconvert does: the SPS ions of the final step from the last the trailer lists to the first, the final step, then the earlier
/// steps back to the MS2 precursor, each with the level it was isolated at (`ms level`) and its own width; the trailer's selected ion and charge
/// on the step they belong to, never on the other SPS ions. The SPS ion that is the final target itself is written once, as the final step with the target's own digits (msconvert drops the first of
/// the list instead, which loses an ion when the list is sorted by m/z). A single step: the trailer's selected ion (`fallback`: the spectrum's own
/// when the trailer gives none).
fn precursors(
    p: &opentfraw::PrecursorInfo,
    fallback: Option<f64>,
    spectrum_ref: Option<String>,
) -> Vec<Precursore> {
    if p.reactions.iter().any(|r| r.multiple) {
        return p
            .reactions
            .iter()
            .map(|r| reaction_precursor(r, spectrum_ref.clone()))
            .collect();
    }
    if let [earlier @ .., last] = p.reactions.as_slice()
        && !earlier.is_empty()
    {
        let step = |r: &opentfraw::ReactionInfo, i: usize, from: Option<String>| Precursore {
            ms_level: u8::try_from(i + 1).ok(),
            ..reaction_precursor(r, from)
        };
        let end = step(last, earlier.len(), spectrum_ref);
        let own = p
            .sps_mz
            .iter()
            .position(|&mz| (mz - last.precursor_mz).abs() <= SPS_ROUNDING);
        let mut out = Vec::with_capacity(p.sps_mz.len() + p.reactions.len());
        for (i, &mz) in p.sps_mz.iter().enumerate().rev() {
            if Some(i) != own {
                out.push(Precursore {
                    selected_mz: Some(mz),
                    iso_target: Some(mz),
                    charge: None,
                    ..end.clone()
                });
            }
        }
        out.push(end);
        out.extend(
            earlier
                .iter()
                .enumerate()
                .rev()
                .map(|(i, r)| step(r, i, None)),
        );
        return out;
    }
    let half = p.isolation_width.map(|w| w / 2.0);
    vec![Precursore {
        selected_mz: p.selected_mz.or(p.target_mz).or(fallback),
        charge: p.charge.filter(|&z| z > 0),
        intensity: None,
        iso_target: p.target_mz,
        iso_lower: half,
        iso_upper: half,
        activation: step_terms(
            p.activation,
            p.reactions.last().and_then(|r| r.supplemental),
        ),
        energy: p.collision_energy.map(energy_term),
        spectrum_ref,
        ms_level: None,
    }]
}

/// A header field of a scan.
pub(super) fn field(
    name: &str,
    value: impl ToString,
    unita: Option<&str>,
    cv: Option<&str>,
) -> Field {
    Field {
        name: name.into(),
        valore: value.to_string(),
        unita: unita.map(str::to_string),
        cv: cv.map(str::to_string),
    }
}

/// `Lettore::scan_extra` of the `.raw`: nothing when the sample cannot be opened, the plain precursor of the spectrum when the scan cannot be read.
/// `row`: `Lettore::row_extra`, the same without the userParams no row of the scan table reads.
pub(super) fn di_scansione(
    l: &mut RawReader,
    c: usize,
    k: usize,
    s: &Spectrum,
    row: bool,
) -> SpectrumExtra {
    if l.one(c).is_err() {
        return SpectrumExtra::default();
    }
    scan_extra(l, k, s, row).unwrap_or_default()
}

/// The trailer labels past which a row is read from the whole header: `spechead` keeps a bounded number of terms, so a header that long could lose
/// a term the row reads, and only the whole of it says which.
const ROW_TRAILER_MAX: usize = 1024;

/// The userParams of a scan. For a row of the scan table (`row`) only the one a row reads, `opentfraw.resolution`, from the trailer value
/// `scan_extras_with` takes it from: the trailer of an Orbitrap scan has dozens of labels, each a text built and never read.
fn user_params(
    raw: &RawFileReader,
    params: Option<ScanParams<'_>>,
    m: &opentfraw::mzml::ScanMetadata,
    row: bool,
) -> Vec<(String, String)> {
    let short = params
        .as_ref()
        .is_none_or(|p| p.record().values.len() <= ROW_TRAILER_MAX);
    if row && short {
        // a row reads one value, but a junk float among the fields it did read (`scan_params_known`) still says the trailer of this scan is damaged
        let bad = params.as_ref().map(damaged_known).unwrap_or_default();
        let mut out: Vec<(String, String)> = params
            .and_then(|p| p.orbitrap_resolution())
            .map(|v| ("opentfraw.resolution".to_string(), v.to_string()))
            .into_iter()
            .collect();
        if !bad.is_empty() {
            out.push((DAMAGED_HEADER.to_string(), bad.join(",")));
        }
        return out;
    }
    let empty = params.as_ref().map(empty_fields).unwrap_or_default();
    let all = scan_extras_with(raw, params, m, &ExtraFields::All);
    screen(all.into_iter().filter(|(k, _)| {
        !k.strip_prefix("opentfraw.")
            .is_some_and(|n| empty.iter().any(|e| e == n))
    }))
}

/// The row of the parent of every row: the last row before it whose level is one below (none for level 1 or when no such row came before). One pass,
/// the last row seen per level, so the lookup costs nothing per scan even on a run with no scan of the level above.
pub(super) fn parents(index: &[ScanEntry]) -> Vec<Option<u32>> {
    let mut last = [None::<u32>; 256];
    index
        .iter()
        .enumerate()
        .map(|(k, r)| {
            let p = (r.livello >= 2)
                .then(|| last[usize::from(r.livello) - 1])
                .flatten();
            // a zoom scan looks at the ion picked from the survey before it: it is no parent of the MS2 that follows
            if !zoom(r) {
                last[usize::from(r.livello)] = Some(k as u32);
            }
            p
        })
        .collect()
}

/// The cvParams of `<scan>` msconvert writes for a Thermo scan: the resolving power the trailer gives (an FT scan; none for an ion trap), the scan
/// event of the method (`preset scan configuration`, one-based; none when the scan has no readable event or the index stores 0xFFFF, where msconvert
/// writes 0 on some files and nothing on others), the injection time, the FAIMS voltage and the source fragmentation voltage.
fn scan_terms(
    resolution: Option<i32>,
    event: Option<u16>,
    injection_ms: Option<f64>,
    faims_cv: Option<f64>,
    source_offset: Option<f64>,
) -> Vec<CvPar> {
    let mut out = Vec::new();
    if let Some(r) = resolution.filter(|&r| r > 0) {
        out.push(CvPar::new("MS:1000800", "mass resolving power", r));
    }
    if let Some(e) = event.filter(|&e| e != u16::MAX) {
        out.push(CvPar::new(
            "MS:1000616",
            "preset scan configuration",
            u32::from(e) + 1,
        ));
    }
    if let Some(v) = injection_ms {
        out.push(
            CvPar::new("MS:1000927", "ion injection time", v)
                .with_unit("UO:0000028", "millisecond"),
        );
    }
    if let Some(v) = faims_cv {
        out.push(
            CvPar::new("MS:1001581", "FAIMS compensation voltage", v)
                .with_unit("UO:0000218", "volt"),
        );
    }
    if let Some(v) = source_offset {
        out.push(
            CvPar::new("MS:1001879", "source offset voltage", v).with_unit("UO:0000218", "volt"),
        );
    }
    out
}

/// The row of the scan the trailer of row `k` names as its master (`master`, a scan number; `first` is the number of row 0): only an earlier row of
/// a lower level, else none (the number is absent, zero on a scan with no master, or names a scan that cannot be a parent).
pub(super) fn named_parent(
    index: &[ScanEntry],
    k: usize,
    master: Option<i32>,
    first: u32,
) -> Option<usize> {
    usize::try_from(i64::from(master?) - i64::from(first))
        .ok()
        .filter(|&j| j < k && index[j].livello < index[k].livello)
}

fn zoom(r: &ScanEntry) -> bool {
    r.filtro.contains(" Z ")
}

/// The charge a zoom scan measured for the ion of the MS2 right after it: an ion trap leaves 0 in the trailer of the MS2, and msconvert gives the zoom's.
fn zoom_charge(l: &mut RawReader, k: usize, mz: Option<f64>) -> Option<i32> {
    let j = k.checked_sub(1).filter(|&j| zoom(&l.indice[j]))?;
    let idx = l.row(j).ok()?;
    let entry = l.raw.scan_index.get(idx as usize)?;
    if !(entry.low_mz..=entry.high_mz).contains(&mz?) {
        return None;
    }
    let scan = l.raw.run_header.sample_info.first_scan_number + idx;
    l.raw
        .scan_params(&mut l.src, scan)?
        .charge_state()
        .filter(|&z| z > 0)
}

/// Half the window msconvert sums the parent scan over for the intensity of a selected ion (`MS:1000042`), whatever the isolation window says
/// (checked against its output on ion trap and Orbitrap files, profile and centroid parents).
const PRECURSOR_SUM_HALF: f64 = 1.5;

/// The survey scans kept for the MS2 that name them, and the points they may hold together. An instrument that runs its analyzers side by side writes the
/// MS2 of some twenty cycles interleaved: with one survey kept each was decoded, and on the site read from the disk, again and again.
const PARENTS_KEPT: usize = 32;
const PARENT_POINTS: usize = 1 << 19;
/// Row, m/z and intensity of each, oldest first.
pub(super) type Parents = std::collections::VecDeque<(usize, Vec<f64>, Vec<f32>)>;

/// Keeps the points of the survey scan `j`; the oldest ones leave past the two limits.
pub(super) fn keep_parent(kept: &mut Parents, j: usize, x: Vec<f64>, y: Vec<f32>) {
    if kept.iter().any(|(row, ..)| *row == j) {
        return;
    }
    kept.push_back((j, x, y));
    while kept.len() > PARENTS_KEPT
        || (kept.len() > 1 && kept.iter().map(|p| p.1.len()).sum::<usize>() > PARENT_POINTS)
    {
        kept.pop_front();
    }
}

/// `MS:1000042` of the plain MS2 scan `k`: the sum of the intensities of the points of its parent survey scan `j` within 1.5 m/z of the isolation `target`,
/// as msconvert writes it; not of the selected ion, the monoisotopic peak of the trailer, which can lie an isotope or more below. The last parents read are
/// kept: the MS2 scans of one cycle share theirs. `None` for a parent that is not a survey scan or cannot be read.
fn precursor_intensity(l: &mut RawReader, j: usize, k: usize, target: Option<f64>) -> Option<f64> {
    let mz = target?;
    if l.indice.get(j)?.livello != 1 || l.indice.get(k)?.livello != 2 || l.damaged.contains(&j) {
        return None;
    }
    if l.parent_points.iter().all(|(row, ..)| *row != j) {
        let idx = l.row(j).ok()?;
        let (x, y, _) = opentfraw::mzml::extract_arrays(&l.raw, &mut l.src, idx)?;
        keep_parent(&mut l.parent_points, j, x, y);
    }
    let (_, x, y) = l.parent_points.iter().find(|(row, ..)| *row == j)?;
    window_sum(x, y, mz)
}

/// The intensities of the points of an ascending m/z array within `PRECURSOR_SUM_HALF` of `mz` (both ends included), added;
/// `None` when there is no signal there (the parent shows nothing of the ion), where msconvert writes no peak intensity.
fn window_sum(x: &[f64], y: &[f32], mz: f64) -> Option<f64> {
    let lo = x.partition_point(|&v| v < mz - PRECURSOR_SUM_HALF);
    let sum: f64 = x[lo..]
        .iter()
        .zip(&y[lo..])
        .take_while(|(v, _)| **v <= mz + PRECURSOR_SUM_HALF)
        .map(|(_, &i)| f64::from(i))
        .sum();
    (sum > 0.0).then_some(sum)
}

#[cfg(test)]
mod window_tests {
    use super::{keep_parent, window_sum, Parents, PARENTS_KEPT, PARENT_POINTS};

    #[test]
    fn the_last_surveys_stay_within_both_limits() {
        let rows = |p: &Parents| p.iter().map(|s| s.0).collect::<Vec<_>>();
        let mut p = Parents::new();
        for j in 0..PARENTS_KEPT + 2 {
            keep_parent(&mut p, j, vec![1.0], vec![1.0]);
        }
        keep_parent(&mut p, 5, vec![2.0], vec![2.0]); // already there
        assert_eq!(rows(&p), (2..PARENTS_KEPT + 2).collect::<Vec<_>>());
        // large surveys push the old ones out, and one over the limit alone stays
        let half = PARENT_POINTS / 2;
        keep_parent(&mut p, 100, vec![0.0; half], vec![0.0; half]);
        keep_parent(&mut p, 101, vec![0.0; half], vec![0.0; half]);
        assert_eq!(rows(&p), [100, 101]);
        let big = PARENT_POINTS + 1;
        keep_parent(&mut p, 102, vec![0.0; big], vec![0.0; big]);
        assert_eq!(rows(&p), [102]);
    }

    #[test]
    fn the_window_is_1_5_each_side_ends_included() {
        let x = [99.0, 100.0, 101.0, 101.5, 101.75, 150.0];
        let y = [1.0, 2.0, 4.0, 8.0, 16.0, 32.0];
        // 100.0 and 101.0 and 101.5 lie within 1.5 of 100.0; 98.5 .. 101.5
        assert_eq!(window_sum(&x, &y, 100.0), Some(1.0 + 2.0 + 4.0 + 8.0));
        assert_eq!(window_sum(&x, &y, 120.0), None);
        assert_eq!(window_sum(&[], &[], 100.0), None);
    }
}

/// What the mzML says of scan `k` besides its points. The parent of an MSn scan is the scan its trailer names ("Master Scan Number", when that is an
/// earlier scan of a lower level), else the last scan of the level above that came before it (the "Master Index" of older trailers is not a scan
/// number). `None` when the scan cannot be read: the writer then falls back to the plain precursor of the spectrum.
fn scan_extra(l: &mut RawReader, k: usize, s: &Spectrum, row: bool) -> Option<SpectrumExtra> {
    let idx = l.row(k).ok()?;
    let first = l.raw.run_header.sample_info.first_scan_number;
    // a scan table decodes the scan just before: its metadata are taken as they are, and the trailer fields they read are all a row reads unless the
    // trailer is too long for the short way of `user_params`; the mzML lists the whole trailer
    let known = row && l.raw.scan_parameters.width() <= ROW_TRAILER_MAX;
    let kept = l.kept.take().filter(|(j, _)| *j == k).map(|(_, x)| x);
    let (m, params) = match kept {
        Some((m, p)) if known => (m, p),
        Some((m, _)) => (m, l.raw.scan_params(&mut l.src, first + idx)),
        None => {
            // the site decodes the points alone (`scan_data`): the trailer is read here, as short as after `scan`
            let p = if known {
                l.raw.scan_params_known(&mut l.src, first + idx)
            } else {
                l.raw.scan_params(&mut l.src, first + idx)
            };
            (
                scan_metadata_with(&l.raw, idx, p.as_ref().map(|p| p.borrowed()))?,
                p,
            )
        }
    };
    let mut e = SpectrumExtra {
        tic: Some(m.total_ion_current),
        base_peak: Some((m.base_peak_mz, m.base_peak_intensity)),
        window: (m.high_mz > m.low_mz).then_some((m.low_mz, m.high_mz)),
        observed: true,
        ..SpectrumExtra::default()
    };
    // from the metadata: the site hands over a scan without its filter (`scan_data`)
    e.ic = super::header::config_of(l, m.filter.as_deref().unwrap_or(&s.filter));
    e.scan_params = scan_terms(
        params.as_ref().and_then(|p| p.orbitrap_resolution()),
        m.has_event.then_some(m.scan_event),
        m.ion_injection_time_ms,
        m.faims_cv,
        m.source_offset,
    );
    if let Some(p) = &m.precursor {
        let master = params
            .as_ref()
            .and_then(|t| t.0.get_i32("Master Scan Number:"));
        let parent_row =
            named_parent(&l.indice, k, master, first).or(l.parents.get(k)?.map(|j| j as usize));
        let parent = parent_row.map(|j| l.indice[j].id.clone());
        e.precursors = precursors(p, s.precursor, parent);
        if let [one] = e.precursors.as_mut_slice()
            && one.charge.is_none()
        {
            one.charge = zoom_charge(l, k, one.selected_mz);
        }
        if let (Some(j), [one]) = (parent_row, e.precursors.as_mut_slice()) {
            one.intensity = precursor_intensity(l, j, k, one.iso_target.or(one.selected_mz));
        }
    }
    if let Some(kind) = m.parent_scan {
        let (accession, name) = super::header::parent_term(kind.filter_word());
        e.cv_params.push(CvPar::new(accession, name, ""));
    }
    e.params = user_params(&l.raw, params, &m, row);
    if !row && !s.profile {
        e.arrays
            .extend(super::labels::charges(l, first + idx, s.mz.len()));
    }
    if e.params.iter().any(|(n, _)| n == DAMAGED_HEADER) {
        l.headers.insert(k);
    }
    Some(e)
}

/// `Lettore::scan_header` of the `.raw`: the header fields of scan `k`, its noise nodes and the resolution of its peaks.
pub(super) fn scan_header(l: &mut RawReader, c: usize, k: usize) -> Result<Vec<Field>> {
    l.one(c)?;
    let idx = l.row(k)?;
    let first = l.raw.run_header.sample_info.first_scan_number;
    let params = l.raw.scan_params(&mut l.src, first + idx);
    let m = scan_metadata_with(&l.raw, idx, params.as_ref().map(|p| p.borrowed()))
        .ok_or_else(|| raw_error("scan metadata"))?;
    let mut out = header_fields(&l.raw, params, &m);
    out.extend(super::labels::fields(l, first + idx));
    Ok(out)
}

#[cfg(test)]
#[path = "extra_tests.rs"]
mod tests;
