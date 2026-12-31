//! Runs stored as a folder or a set of files. Bruker `.d` (timsTOF TDF and TSF,
//! and BAF) and Agilent MassHunter `.d` are read here by the vendored
//! OpenReadout readers (`crates/vendor/openreadout`); Waters `.raw` folders and
//! SCIEX file pairs by [`super::vendor`].
//!
//! Peaks are the centroids the instrument stored; a scan stored only as a
//! profile is handed on as one. A timsTOF MS2 spectrum is the sum over the
//! frames of one precursor. What did not agree with conversions made with the
//! vendors' libraries is refused: targeted and other non-PASEF MS2 of timsTOF
//! TDF runs, whose frames would be summed whole, and Agilent ion-mobility runs.

use super::{format_error, vendor, Output, ReadStats, RunInfo};
use crate::{Error, RawSpectrum, Result};
use openreadout_agilent_ms::AgilentMsReader;
use openreadout_bruker_tims::{BrukerBafReader, BrukerTimsReader};
use openreadout_core::{
    reader::{FormatReader, SpectrumView},
    source::{Fs, Input, MemFs},
};
use std::{collections::BTreeSet, sync::Arc};

pub use openreadout_core::source::{ByteSource, CachedSource, CallbackSource, LocalFile};

/// A run that is a folder of files, or files that belong together.
pub struct Folder {
    /// Name of the folder, such as `sample.d`, or of the run.
    pub name: String,
    /// Each file's path below the folder, with `/`, and its bytes.
    pub files: Vec<(String, Arc<dyn ByteSource>)>,
}

/// A file that marks a run, and lies at this place below its folder.
const MARKERS: [&str; 4] = ["analysis.tdf", "analysis.tsf", "analysis.baf", "acqdata/msscan.bin"];

/// `ScanType` of Agilent scans that are not spectra of one precursor: selected
/// ion, multiple reaction monitoring and neutral loss.
const NOT_SPECTRA: [i64; 3] = [2, 256, 2048];

pub(super) fn read(folder: Folder, partial: bool, sink: &mut dyn FnMut(RawSpectrum) -> Result<()>) -> Result<RunInfo> {
    if vendor::claims(&folder) {
        return vendor::read_folder(folder, partial, sink);
    }
    // The run may be the folder chosen, or one inside it.
    let mut runs = BTreeSet::new();
    for (path, _) in &folder.files {
        let lower = path.to_ascii_lowercase();
        for marker in MARKERS {
            if let Some(above) = lower.strip_suffix(marker) {
                if above.is_empty() || above.ends_with('/') {
                    runs.insert((path[..above.len()].to_owned(), marker));
                }
            }
        }
    }
    let mut runs = runs.into_iter();
    let Some((root, marker)) = runs.next() else {
        return Err(format_error(
            "this folder holds no run PASS can read: it reads Bruker (timsTOF or BAF) and Agilent MassHunter .d folders, Waters .raw folders and SCIEX .wiff with .wiff.scan; convert others with msconvert",
        ));
    };
    if runs.any(|(other, _)| other != root) {
        return Err(format_error("this folder holds several runs; choose one .d folder"));
    }

    // The readers look for their files below a folder of this name.
    let name = root.trim_end_matches('/').rsplit('/').next().filter(|n| !n.is_empty());
    let name = name.unwrap_or(&folder.name);
    let mut fs = MemFs::new();
    let mut ion_mobility = false;
    for (path, source) in folder.files {
        if let Some(inside) = path.strip_prefix(&root) {
            ion_mobility |= inside.eq_ignore_ascii_case("acqdata/imsframe.bin");
            fs.insert(format!("{name}/{inside}"), source);
        }
    }
    let (reader, vendor): (&dyn FormatReader, &str) = match marker {
        "analysis.baf" => (&BrukerBafReader, "Bruker"),
        "acqdata/msscan.bin" => {
            if ion_mobility {
                return Err(format_error(
                    "Agilent ion-mobility runs are not read yet; convert the run with msconvert",
                ));
            }
            (&AgilentMsReader, "Agilent")
        }
        _ => (&BrukerTimsReader, "Bruker"),
    };
    let fail = |e: openreadout_core::Error| Error::Format(format!("this {vendor} run cannot be read: {e}"));

    let input = Input::new(name, Fs::new(Arc::new(fs)));
    let mut dataset = reader.open_input(&input).map_err(fail)?;
    let instrument = dataset
        .info()
        .map_err(fail)?
        .spectra
        .into_iter()
        .find_map(|series| series.instrument.and_then(|i| i.model))
        .filter(|model| !model.is_empty());
    let count = dataset.spectrum_ms_levels(0).map_err(fail)?.map_or(0, |all| all.len());

    let mut output = Output {
        sink,
        stats: ReadStats::default(),
        instrument,
        notes: Vec::new(),
    };
    let (mut independent, mut summed) = (false, false);
    for index in 0..count {
        let spectrum = dataset
            .read_spectrum_view(0, index as u64, SpectrumView::Centroid)
            .map_err(fail)?;
        let extra = |key: &str| spectrum.extra.get(key).and_then(serde_json::Value::as_i64);
        match extra("msms_type") {
            // 10 is prm-PASEF; 2 is fragmentation without PASEF, as in older
            // targeted runs. TSF, without ion mobility, uses 2 for ordinary MS2.
            Some(msms @ (2 | 10)) if msms == 10 || marker == "analysis.tdf" => return Err(format_error(
                "targeted (prm-PASEF or MRM) timsTOF runs are not read correctly yet; convert the run with msconvert",
            )),
            Some(9) => independent = true,
            Some(8) => summed = true,
            _ => {}
        }
        let ms_level = spectrum.ms_level;
        if !matches!(ms_level, 1 | 2) || extra("scan_type").is_some_and(|t| NOT_SPECTRA.contains(&t)) {
            output.skip();
            continue;
        }
        let mut raw = RawSpectrum {
            index: index as u32,
            scan: u32::try_from(spectrum.scan_number).unwrap_or(u32::MAX),
            ms_level: ms_level as u8,
            profile: !spectrum.centroided,
            rt_s: spectrum.rt_s.unwrap_or(0.0) as f32,
            polarity: match spectrum.polarity.as_str() {
                "positive" => 1,
                "negative" => -1,
                _ => 0,
            },
            tic: f32::NAN,
            bpi: f32::NAN,
            ..Default::default()
        };
        if ms_level == 2 {
            raw.precursor_mz = spectrum.precursor_mz.unwrap_or(0.0) as f32;
            raw.charge = spectrum
                .precursor_charge
                .and_then(|z| u8::try_from(z.unsigned_abs()).ok())
                .unwrap_or(0);
            raw.isolation = spectrum.isolation_window_mz.map(|w| [w[0] as f32, w[1] as f32]);
        }
        raw.mz = spectrum.mz;
        raw.intensity = spectrum.intensity;
        output.emit(raw)?;
    }
    if summed {
        output.notes.push(
            "Each timsTOF MS2 spectrum is summed over the frames of its precursor; msconvert writes one per scan or frame."
                .to_owned(),
        );
    }
    if independent {
        output.notes.push(
            "This timsTOF run is data-independent (diaPASEF); PASS has not checked its reading of such runs against the vendor's converter."
                .to_owned(),
        );
    }
    Ok(RunInfo {
        stats: output.stats,
        instrument: output.instrument,
        gzip: false,
        cut: None,
        notes: output.notes,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use openreadout_core::source::MemSource;

    fn refusal(paths: &[&str]) -> String {
        let files = paths
            .iter()
            .map(|&path| {
                (
                    path.to_owned(),
                    Arc::new(MemSource::new(path, b"")) as Arc<dyn ByteSource>,
                )
            })
            .collect();
        let folder = Folder {
            name: "chosen".to_owned(),
            files,
        };
        read(folder, false, &mut |_| Ok(())).unwrap_err().to_string()
    }

    #[test]
    fn a_folder_that_is_not_one_run_is_refused() {
        assert!(refusal(&["notes.txt", "x.d/analysis.tdf_bin"]).contains("holds no run"));
        assert!(refusal(&["a.d/analysis.tdf", "b.d/AcqData/MSScan.bin"]).contains("several runs"));
        assert!(refusal(&["AcqData/MSScan.bin", "AcqData/IMSFrame.bin"]).contains("ion-mobility"));
        assert!(refusal(&["analysis.baf"]).contains("Bruker run cannot be read"));
    }
}
