//! Streaming mzML reading.
//!
//! `mzdata` parses the XML, but it reports a truncated file as a shorter one and
//! panics on an undecodable zlib stream. This module therefore
//! - leaves binary arrays undecoded in `mzdata` and decodes them here, and
//! - accepts a file only if it ends with the closing root tag and yields exactly
//!   the number of spectra its `spectrumList` declares.

use super::{format_error, inflate, numbers, Output, BUFFER_BYTES};
use crate::{Error, RawSpectrum, Result};
use mzdata::{
    io::{
        mzml::{MzMLParserState, MzMLReader},
        DetailLevel,
    },
    meta::{ComponentType, MSDataFileMetadata},
    params::ControlledVocabulary,
    spectrum::{
        bindata::BinaryCompressionType, ArrayType, BinaryDataArrayType, DataArray, IsolationWindow, MultiLayerSpectrum,
        ScanPolarity, SignalContinuity, SpectrumDescription,
    },
};
use std::{
    borrow::Cow,
    io::Read,
    panic::{catch_unwind, AssertUnwindSafe},
};

/// `mzdata` panics on some malformed attribute values. This turns that into an
/// error where unwinding is available (not on WebAssembly, where it traps).
fn guard<T>(parse: impl FnOnce() -> T) -> Result<T> {
    catch_unwind(AssertUnwindSafe(parse)).map_err(|panic| {
        let detail = panic
            .downcast_ref::<String>()
            .map(String::as_str)
            .or_else(|| panic.downcast_ref::<&str>().copied())
            .unwrap_or("unreadable element");
        Error::Format(format!("the mzML is damaged ({detail})"))
    })
}

/// What the spectrum list declared and yielded.
pub(super) struct SpectrumList {
    /// `spectrumList` count attribute.
    declared: Option<u64>,
    /// Spectra read, including skipped ones.
    found: u32,
    /// The parser error that ended the loop, if any.
    stopped: Option<String>,
}

impl SpectrumList {
    /// `closed`: the input ends with the closing root tag.
    pub(super) fn verify(self, closed: bool) -> Result<Option<String>> {
        if !closed {
            return Ok(Some(
                "the file does not end with the closing </mzML> tag; it is truncated or damaged".to_owned(),
            ));
        }
        // A document without a spectrum list is valid and declares nothing.
        if self.declared.unwrap_or(0) != u64::from(self.found) {
            let declared = match self.declared {
                Some(n) => format!("declares {n} spectra"),
                None => "has no spectrum count".to_owned(),
            };
            let detail = self
                .stopped
                .map(|d| format!(" ({})", d.chars().take(200).collect::<String>()))
                .unwrap_or_default();
            return Err(Error::Format(format!(
                "the file is truncated or damaged: the spectrum list {declared} but {} could be read{detail}",
                self.found
            )));
        }
        Ok(None)
    }
}

/// Model name of the default instrument configuration, else of the first one
/// that names a model.
fn instrument_model(metadata: &impl MSDataFileMetadata) -> Option<String> {
    let configurations = metadata.instrument_configurations();
    let default = metadata.run_description().and_then(|run| run.default_instrument_id);
    let mut ids: Vec<u32> = configurations.keys().copied().collect();
    ids.sort_unstable_by_key(|&id| (Some(id) != default, id));
    ids.into_iter().find_map(|id| {
        configurations[&id].params.iter().find_map(|param| {
            let value = param.value.to_string();
            // MS:1000031 is the generic "instrument model" term; a specific
            // model is a term of its own, named after it and without a value.
            let generic = param.accession == Some(1000031)
                || param.name.eq_ignore_ascii_case("instrument model")
                || param.name.eq_ignore_ascii_case("instrument name");
            let name = if generic {
                value.trim()
            } else if value.is_empty() && param.controlled_vocabulary == Some(ControlledVocabulary::MS) {
                param.name.trim()
            } else {
                return None;
            };
            (!name.is_empty()).then(|| name.to_owned())
        })
    })
}

/// Instrument configurations whose last mass analyzer, the one that records the
/// spectrum, is an ion trap.
fn ion_trap_configurations(metadata: &impl MSDataFileMetadata) -> Vec<u32> {
    // Ion trap and its narrower terms: linear, quadrupole, axial and radial ejection.
    const ION_TRAPS: [u32; 5] = [1_000_078, 1_000_082, 1_000_083, 1_000_264, 1_000_291];
    metadata
        .instrument_configurations()
        .iter()
        .filter(|(_, configuration)| {
            configuration
                .components
                .iter()
                .filter(|c| c.component_type == ComponentType::Analyzer)
                .max_by_key(|c| c.order)
                .is_some_and(|c| {
                    c.params.iter().any(|p| {
                        p.controlled_vocabulary == Some(ControlledVocabulary::MS)
                            && p.accession.is_some_and(|a| ION_TRAPS.contains(&a))
                    })
                })
        })
        .map(|(&id, _)| id)
        .collect()
}

/// Thermo names the analyzer in the filter string (`ITMS`, `FTMS`); otherwise
/// the instrument configuration of the scan says what recorded it.
fn ion_trap(description: &SpectrumDescription, traps: &[u32]) -> bool {
    let scan = description.acquisition.first_scan();
    let scan_params = scan.and_then(|s| s.params.as_deref()).into_iter().flatten();
    let filter = description
        .params
        .iter()
        .chain(scan_params)
        .find(|p| p.name == "filter string")
        .map(|p| p.value.to_string());
    match filter {
        Some(filter) if filter.contains("ITMS") => true,
        Some(filter) if filter.contains("FTMS") => false,
        _ => scan.is_some_and(|s| traps.contains(&s.instrument_configuration_id)),
    }
}

/// Bounds of the isolation window, if the file gives a usable one.
fn isolation_bounds(window: &IsolationWindow) -> Option<[f32; 2]> {
    let (target, low, high) = (window.target, window.lower_bound, window.upper_bound);
    if !(target > 0.0 && low > 0.0 && high > low && high.is_finite()) {
        return None;
    }
    // Some converters write the limits themselves where the offsets belong,
    // which arrives here as `target - limit` and `target + limit`.
    let (below, above) = (target - low, high - target);
    if below > target / 2.0 && below <= target && above >= target {
        Some([below, above])
    } else {
        Some([low, high])
    }
}

pub(super) fn read<R: Read>(input: R, output: &mut Output) -> Result<SpectrumList> {
    let mut reader: MzMLReader<R> =
        guard(|| MzMLReader::with_buffer_capacity_and_detail_level(input, BUFFER_BYTES, DetailLevel::Lazy))?;
    if reader.state == MzMLParserState::ParserError {
        return Err(format_error("the mzML header is damaged or incomplete"));
    }
    let declared = reader.spectrum_count_hint();
    output.instrument = instrument_model(&reader);
    let traps = ion_trap_configurations(&reader);

    let mut found = 0u32;
    let stopped = loop {
        let mut spectrum: MultiLayerSpectrum = MultiLayerSpectrum::default();
        match guard(|| reader.read_into(&mut spectrum))? {
            Ok(_) if reader.state == MzMLParserState::SpectrumDone => {}
            // A chromatogram: the spectrum list is over.
            Ok(_) => break None,
            Err(e) => break Some(e.to_string()),
        }
        let index = found;
        found += 1;

        let ms_level = spectrum.description.ms_level;
        if !matches!(ms_level, 1 | 2) {
            output.skip();
            continue;
        }
        output.emit(convert(index, spectrum, &traps).map_err(Error::Format)?)?;
    };
    Ok(SpectrumList {
        declared,
        found,
        stopped,
    })
}

/// A spectrum without peaks has empty `mz` and `intensity`.
fn convert(index: u32, spectrum: MultiLayerSpectrum, traps: &[u32]) -> std::result::Result<RawSpectrum, String> {
    let description = spectrum.description;
    let fail = |reason: String| format!("spectrum {index} ({}): {reason}", description.id);

    let mut arrays = spectrum.arrays.unwrap_or_default();
    let mz: Vec<f64> = decode(arrays.get_mut(&ArrayType::MZArray), |v| v).map_err(fail)?;
    let intensity: Vec<f32> = decode(arrays.get_mut(&ArrayType::IntensityArray), |v| v as f32).map_err(fail)?;

    let declared = |name: &str| {
        description
            .params
            .iter()
            .find(|p| p.name == name)
            .and_then(|p| p.value.to_f64().ok())
            .map(|v| v as f32)
            .filter(|v| v.is_finite())
    };
    let tic = declared("total ion current").unwrap_or(f32::NAN);
    let bpi = declared("base peak intensity").unwrap_or(f32::NAN);

    let precursor = description.precursor.first();
    let ion = precursor.and_then(|p| p.ions.first());
    let usable = |v: &f64| v.is_finite() && *v > 0.0;
    let precursor_mz = ion
        .map(|i| i.mz)
        .filter(usable)
        .or_else(|| precursor.map(|p| f64::from(p.isolation_window.target)).filter(usable))
        .unwrap_or(0.0) as f32;
    let charge = ion
        .and_then(|i| i.charge)
        .and_then(|z| u8::try_from(z.unsigned_abs()).ok())
        .unwrap_or(0);

    let polarity = match description.polarity {
        ScanPolarity::Positive => 1,
        ScanPolarity::Negative => -1,
        ScanPolarity::Unknown => 0,
    };

    Ok(RawSpectrum {
        index,
        scan: scan_number(&description.id).unwrap_or(index + 1),
        ms_level: description.ms_level,
        profile: description.signal_continuity == SignalContinuity::Profile,
        // mzdata reports scan start times in minutes.
        rt_s: (description.acquisition.start_time() * 60.0) as f32,
        precursor_mz,
        charge,
        isolation: precursor.and_then(|p| isolation_bounds(&p.isolation_window)),
        ion_trap: ion_trap(&description, traps),
        polarity,
        tic,
        bpi,
        mz,
        intensity,
    })
}

fn scan_number(native_id: &str) -> Option<u32> {
    native_id
        .split_ascii_whitespace()
        .find_map(|field| field.strip_prefix("scan=")?.parse().ok())
}

/// Decodes a `binaryDataArray` that `mzdata` left as base64 text.
fn decode<T>(array: Option<&mut DataArray>, cast: impl Fn(f64) -> T) -> std::result::Result<Vec<T>, String> {
    use BinaryCompressionType as C;

    let Some(array) = array else {
        return Ok(Vec::new());
    };
    if array.data().is_empty() {
        return Ok(Vec::new());
    }
    let compression = array.compression;
    if compression == C::Decoded {
        return Err("a binary array has a missing or unrecognised compression term".to_owned());
    }
    // With this term `decode` only undoes the base64 layer.
    array.compression = C::NoCompression;
    let text_decoded = array
        .decode()
        .map_err(|_| "a binary array is not valid base64".to_owned())?
        .into_owned();
    let bytes = match compression {
        C::NoCompression => text_decoded,
        C::Zlib => inflate(&text_decoded)?,
        C::NumpressLinear | C::NumpressSLOF | C::NumpressPIC => numpress(array, compression, text_decoded)?,
        C::NumpressLinearZlib => numpress(array, C::NumpressLinear, inflate(&text_decoded)?)?,
        C::NumpressSLOFZlib => numpress(array, C::NumpressSLOF, inflate(&text_decoded)?)?,
        C::NumpressPICZlib => numpress(array, C::NumpressPIC, inflate(&text_decoded)?)?,
        other => return Err(format!("unsupported binary array compression ({other:?})")),
    };
    match array.dtype {
        BinaryDataArrayType::Float64 => numbers(&bytes, |b| cast(f64::from_le_bytes(b))),
        BinaryDataArrayType::Float32 => numbers(&bytes, |b| cast(f64::from(f32::from_le_bytes(b)))),
        BinaryDataArrayType::Int64 => numbers(&bytes, |b| cast(i64::from_le_bytes(b) as f64)),
        BinaryDataArrayType::Int32 => numbers(&bytes, |b| cast(f64::from(i32::from_le_bytes(b)))),
        _ => Err("a binary array has a missing or unsupported number type".to_owned()),
    }
}

/// Decodes an MS-Numpress payload through `mzdata`, which only accepts it as
/// base64 text.
fn numpress(array: &DataArray, codec: BinaryCompressionType, payload: Vec<u8>) -> std::result::Result<Vec<u8>, String> {
    let corrupt = || "a binary array has truncated or corrupt numpress data".to_owned();
    if payload.is_empty() {
        return Ok(payload);
    }
    // The numpress decoder panics on payloads shorter than its header and on an
    // odd number of SLOF bytes.
    let well_formed = match codec {
        BinaryCompressionType::NumpressLinear => payload.len() >= 8,
        BinaryCompressionType::NumpressSLOF => payload.len() >= 8 && payload.len().is_multiple_of(2),
        _ => true,
    };
    if !well_formed {
        return Err(corrupt());
    }
    let mut packed = DataArray::wrap(&array.name, array.dtype, payload);
    packed
        .store_compressed(BinaryCompressionType::NoCompression)
        .map_err(|_| corrupt())?;
    packed.compression = codec;
    packed.decode().map(Cow::into_owned).map_err(|_| corrupt())
}
