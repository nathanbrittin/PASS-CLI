//! Thermo `.raw` files, read by the vendored OpenTFRaw (`crates/vendor/opentfraw`).
//!
//! Peaks are the centroids the instrument's software stored; scans stored only
//! as profiles are handed on as profiles.

use super::{format_error, Output};
use crate::{Error, RawSpectrum, Result};
use opentfraw::{mzml::extract_spectrum_kept, Analyzer, Polarity, RawFileReader, ScanMode, Warning};
use std::io::{Read, Seek, SeekFrom};

/// Every `.raw` file starts with this: 0xA101 and `Finnigan` in UTF-16.
pub(super) const MAGIC: &[u8] = b"\x01\xa1F\0i\0n\0n\0i\0g\0a\0n\0";

/// Reads from the start of `source`, whatever its position.
pub(super) fn read<R: Read + Seek>(mut source: R, output: &mut Output) -> Result<Option<String>> {
    source.seek(SeekFrom::Start(0))?;
    let raw = RawFileReader::open(&mut source).map_err(|e| match e {
        opentfraw::Error::Truncated { .. } => format_error(
            "the .raw file is cut off before the index of its scans, which is stored near the end; without it the peaks cannot be given times or precursors, so copy the file again from the instrument computer",
        ),
        e => Error::Format(format!("this Thermo .raw file cannot be read: {e}")),
    })?;
    // The reader opens what it can of a damaged file.
    for warning in &raw.warnings {
        match warning {
            Warning::Truncated { .. } => return Err(format_error("the .raw file is truncated")),
            Warning::VersionGuessed { found, .. } => {
                return Err(Error::Format(format!(
                    ".raw file version {found} has not been verified; convert the file to mzML with msconvert"
                )))
            }
            Warning::Skipped {
                stage: stage @ ("ScanData" | "ScanEvents"),
                ..
            } => return Err(Error::Format(format!("the .raw file is damaged ({stage})"))),
            _ => {}
        }
    }
    if !raw.damaged.is_empty() {
        return Err(Error::Format(format!(
            "the .raw file is damaged: {} scans cannot be read",
            raw.damaged.len()
        )));
    }
    output.instrument = raw.instrument_model.map(str::to_owned);

    // The scan parameters are the last table of the file: a cut there takes them
    // from every scan after some point, and nothing else.
    let mut without = 0u32;
    for index in 0..raw.num_scans {
        let number = raw.run_header.sample_info.first_scan_number + index;
        let damaged = || Error::Format(format!("scan {number} of the .raw file cannot be read"));
        let (record, meta, params) = extract_spectrum_kept(&raw, &mut source, index, false).ok_or_else(damaged)?;
        if params.is_none() {
            without += 1;
        } else if without > 0 {
            return Err(Error::Format(format!(
                "the .raw file is damaged: scans before {number} have no scan parameters"
            )));
        }
        let ms_level = match meta.ms_level.ok_or_else(damaged)? {
            level @ (1 | 2) => level as u8,
            _ => {
                output.skip();
                continue;
            }
        };
        let mut spectrum = RawSpectrum {
            index,
            scan: number,
            ms_level,
            profile: record.scan_mode == Some(ScanMode::Profile),
            rt_s: (record.retention_time_min * 60.0) as f32,
            ion_trap: meta.analyzer == Some(Analyzer::ITMS),
            polarity: match record.polarity {
                Some(Polarity::Positive) => 1,
                Some(Polarity::Negative) => -1,
                _ => 0,
            },
            tic: f32::NAN,
            bpi: f32::NAN,
            mz: record.mz,
            intensity: record.intensity,
            ..Default::default()
        };
        if let (2, Some(precursor)) = (ms_level, &record.precursor) {
            let positive = |v: &f64| v.is_finite() && *v > 0.0;
            let target = precursor.target_mz.filter(positive);
            let width = precursor.isolation_width.filter(positive);
            let monoisotopic = params.as_ref().and_then(|p| p.monoisotopic_mz()).filter(positive);
            let selected = match target {
                Some(target) => Some(selected_mz(monoisotopic, target, width.unwrap_or(0.0))),
                None => precursor.selected_mz.filter(positive),
            };
            spectrum.precursor_mz = selected.unwrap_or(0.0) as f32;
            spectrum.charge = precursor
                .charge
                .and_then(|z| u8::try_from(z.unsigned_abs()).ok())
                .unwrap_or(0);
            spectrum.isolation = target
                .zip(width)
                .map(|(t, w)| [(t - w / 2.0) as f32, (t + w / 2.0) as f32]);
        }
        output.emit(spectrum)?;
    }
    Ok((without > 0).then(|| {
        format!(
            "the .raw file is cut off near its end: {without} of {} scans have lost their charge and monoisotopic m/z, so their precursor m/z is the centre of the isolation window",
            raw.num_scans
        )
    }))
}

/// The precursor m/z as ThermoRawFileParser (`CalculateSelectedIonMz`) reports
/// it: the instrument's monoisotopic m/z when it is plausible for the isolation
/// window, else the window's centre.
fn selected_mz(monoisotopic: Option<f64>, target: f64, width: f64) -> f64 {
    let half = width / 2.0;
    let (below, above) = if half <= 2.0 { (3.0, 2.5) } else { (half, half) };
    match monoisotopic {
        Some(mz) if mz >= target - below && mz <= target + above => mz,
        _ => target,
    }
}

#[cfg(test)]
mod tests {
    use super::selected_mz;

    #[test]
    fn monoisotopic_mz_is_taken_only_near_the_window() {
        // Five isotopes of a triply charged peptide below the window centre.
        assert_eq!(selected_mz(Some(492.5812), 494.2722, 0.6), 492.5812);
        // Three isotopes below: more than 3 Da, so not this ion.
        assert_eq!(selected_mz(Some(283.0915), 286.0928, 1.0), 286.0928);
        assert_eq!(selected_mz(Some(503.0), 500.0, 1.0), 500.0);
        // A wide window holds whatever lies inside it.
        assert_eq!(selected_mz(Some(490.0), 500.0, 25.0), 490.0);
        assert_eq!(selected_mz(Some(480.0), 500.0, 25.0), 500.0);
        assert_eq!(selected_mz(None, 500.0, 1.0), 500.0);
    }
}
