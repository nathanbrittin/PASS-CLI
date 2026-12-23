//! Streaming mzML reading (plain or gzip-compressed).
//!
//! `mzdata` parses the XML, but it reports a truncated file as a shorter one and
//! panics on an undecodable zlib stream. This module therefore
//! - leaves binary arrays undecoded in `mzdata` and decodes them here, and
//! - accepts a file only if it has an mzML root element, ends with the closing
//!   root tag and yields exactly the number of spectra its `spectrumList` declares.

use crate::{Error, RawSpectrum, Result};
use flate2::{read::MultiGzDecoder, Decompress, FlushDecompress, Status};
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
    io::{self, Read},
    panic::{catch_unwind, AssertUnwindSafe},
};

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct ReadStats {
    /// Spectra with peaks.
    pub spectra: u32,
    /// MS1 and MS2 spectra without peaks.
    pub empty: u32,
    /// Spectra that are neither MS1 nor MS2 (never handed to a sink).
    pub other_level: u32,
}

const GZIP_MAGIC: [u8; 2] = [0x1f, 0x8b];
/// Bytes inspected to find the root element.
const HEAD_BYTES: usize = 16 * 1024;
const BUFFER_BYTES: usize = 64 * 1024;
/// Trailing non-whitespace bytes kept; must hold `</indexedmzML>`.
const TAIL_BYTES: usize = 32;

/// What the file says about the run as a whole.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct RunInfo {
    pub stats: ReadStats,
    /// Instrument model named in the file; never empty.
    pub instrument: Option<String>,
    /// The input was gzip-compressed.
    pub gzip: bool,
}

/// Calls `sink` once per non-empty MS1 or MS2 spectrum, in file order.
///
/// Returns `Error::Format` for anything that would otherwise yield silently
/// wrong or partial data: not mzML, truncated file, undecodable binary array,
/// unequal m/z and intensity lengths, non-finite m/z.
///
/// Truncation is only detectable at the end of the input, so the sink may have
/// received spectra before an error is returned; discard them in that case.
pub fn read_mzml<R: Read>(reader: R, sink: &mut dyn FnMut(RawSpectrum)) -> Result<ReadStats> {
    let info = read_run(reader, &mut |spectrum| {
        if !spectrum.mz.is_empty() {
            sink(spectrum);
        }
        Ok(())
    })?;
    Ok(info.stats)
}

/// As [`read_mzml`], but `sink` also receives MS1 and MS2 spectra without
/// peaks, and may stop the reading with an error.
pub fn read_run<R: Read>(mut reader: R, sink: &mut dyn FnMut(RawSpectrum) -> Result<()>) -> Result<RunInfo> {
    let magic = read_prefix(&mut reader, GZIP_MAGIC.len())?;
    let gzip = magic == GZIP_MAGIC;
    let source = io::Cursor::new(magic).chain(reader);
    let parsed = if gzip {
        read_document(Tracked::new(MultiGzDecoder::new(source), true), sink)
    } else {
        read_document(Tracked::new(source, false), sink)
    }?;
    Ok(RunInfo {
        stats: parsed.stats,
        instrument: parsed.instrument,
        gzip,
    })
}

fn read_prefix(reader: &mut impl Read, len: usize) -> io::Result<Vec<u8>> {
    let mut prefix = Vec::with_capacity(len);
    reader.take(len as u64).read_to_end(&mut prefix)?;
    Ok(prefix)
}

fn read_document<R: Read>(mut source: Tracked<R>, sink: &mut dyn FnMut(RawSpectrum) -> Result<()>) -> Result<Parsed> {
    let head = read_prefix(&mut source, HEAD_BYTES);
    source.check()?;
    let head = head?;
    check_root(&head)?;

    // The parser turns read failures into XML errors (or end of input), so the
    // recorded I/O error takes precedence over whatever it reports.
    let parsed = parse_spectra(io::Cursor::new(head).chain(&mut source), sink);
    source.check()?;
    let parsed = parsed?;

    let rest = io::copy(&mut source, &mut io::sink());
    source.check()?;
    rest?;

    if !source.ends_with_root_tag() {
        return Err(format_error(
            "the file does not end with the closing </mzML> tag; it is truncated or damaged",
        ));
    }
    // A document without a spectrum list is valid and declares nothing.
    if parsed.declared.unwrap_or(0) != u64::from(parsed.found) {
        let declared = match parsed.declared {
            Some(n) => format!("declares {n} spectra"),
            None => "has no spectrum count".to_owned(),
        };
        let detail = parsed
            .stopped
            .map(|d| format!(" ({})", d.chars().take(200).collect::<String>()))
            .unwrap_or_default();
        return Err(Error::Format(format!(
            "the file is truncated or damaged: the spectrum list {declared} but {} could be read{detail}",
            parsed.found
        )));
    }
    Ok(parsed)
}

fn format_error(message: &str) -> Error {
    Error::Format(message.to_owned())
}

/// Accepts only a document whose root element is `mzML` or `indexedmzML`.
fn check_root(head: &[u8]) -> Result<()> {
    if head.is_empty() {
        return Err(format_error("the file is empty"));
    }
    let mut rest = head.strip_prefix(b"\xef\xbb\xbf").unwrap_or(head);
    loop {
        rest = rest.trim_ascii_start();
        let end: &[u8] = if rest.starts_with(b"<?") {
            b"?>"
        } else if rest.starts_with(b"<!--") {
            b"-->"
        } else if rest.starts_with(b"<!") {
            b">"
        } else {
            break;
        };
        match rest.windows(end.len()).position(|w| w == end) {
            Some(at) => rest = &rest[at + end.len()..],
            None => break,
        }
    }
    let is_element = |name: &[u8]| {
        rest.strip_prefix(name)
            .and_then(|after| after.first())
            .is_some_and(|&b| b == b'>' || b.is_ascii_whitespace())
    };
    if is_element(b"<mzML") || is_element(b"<indexedmzML") {
        Ok(())
    } else if is_element(b"<mzXML") || is_element(b"<msRun") {
        Err(format_error(
            "this is an mzXML file, which is not supported; convert it to mzML with msconvert",
        ))
    } else {
        Err(format_error("this is not an mzML file"))
    }
}

/// Records what the parser cannot report: read errors and how the input ends.
struct Tracked<R> {
    inner: R,
    gzip: bool,
    error: Option<io::Error>,
    /// Last non-whitespace bytes seen, right-aligned.
    tail: [u8; TAIL_BYTES],
}

impl<R: Read> Tracked<R> {
    fn new(inner: R, gzip: bool) -> Self {
        Tracked {
            inner,
            gzip,
            error: None,
            tail: [0; TAIL_BYTES],
        }
    }

    fn check(&mut self) -> Result<()> {
        let Some(error) = self.error.take() else {
            return Ok(());
        };
        let corrupt = matches!(
            error.kind(),
            io::ErrorKind::InvalidData | io::ErrorKind::InvalidInput | io::ErrorKind::UnexpectedEof
        );
        Err(if self.gzip && corrupt {
            Error::Format(format!("the gzip data is truncated or corrupt ({error})"))
        } else {
            Error::Io(error)
        })
    }

    fn ends_with_root_tag(&self) -> bool {
        self.tail.ends_with(b"</mzML>") || self.tail.ends_with(b"</indexedmzML>")
    }
}

impl<R: Read> Read for Tracked<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        match self.inner.read(buf) {
            Ok(n) => {
                let mut fresh = [0; TAIL_BYTES];
                let mut start = TAIL_BYTES;
                let last = buf[..n].iter().rev().filter(|b| !b.is_ascii_whitespace());
                for &b in last.take(TAIL_BYTES) {
                    start -= 1;
                    fresh[start] = b;
                }
                self.tail.copy_within(TAIL_BYTES - start.., 0);
                self.tail[start..].copy_from_slice(&fresh[start..]);
                Ok(n)
            }
            Err(e) if e.kind() == io::ErrorKind::Interrupted => Err(e),
            Err(e) => {
                let kind = e.kind();
                self.error = Some(e);
                Err(kind.into())
            }
        }
    }
}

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

struct Parsed {
    stats: ReadStats,
    /// `spectrumList` count attribute.
    declared: Option<u64>,
    /// Spectra read, including skipped ones.
    found: u32,
    /// The parser error that ended the loop, if any.
    stopped: Option<String>,
    instrument: Option<String>,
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

fn parse_spectra<R: Read>(input: R, sink: &mut dyn FnMut(RawSpectrum) -> Result<()>) -> Result<Parsed> {
    let mut reader: MzMLReader<R> =
        guard(|| MzMLReader::with_buffer_capacity_and_detail_level(input, BUFFER_BYTES, DetailLevel::Lazy))?;
    if reader.state == MzMLParserState::ParserError {
        return Err(format_error("the mzML header is damaged or incomplete"));
    }
    let declared = reader.spectrum_count_hint();
    let instrument = instrument_model(&reader);
    let traps = ion_trap_configurations(&reader);

    let mut stats = ReadStats::default();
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
            stats.other_level += 1;
            continue;
        }
        let raw = convert(index, spectrum, &traps).map_err(Error::Format)?;
        if raw.mz.is_empty() {
            stats.empty += 1;
        } else {
            stats.spectra += 1;
        }
        sink(raw)?;
    };
    Ok(Parsed {
        stats,
        declared,
        found,
        stopped,
        instrument,
    })
}

/// A spectrum without peaks has empty `mz` and `intensity`.
fn convert(index: u32, spectrum: MultiLayerSpectrum, traps: &[u32]) -> std::result::Result<RawSpectrum, String> {
    let description = spectrum.description;
    let fail = |reason: String| format!("spectrum {index} ({}): {reason}", description.id);

    let mut arrays = spectrum.arrays.unwrap_or_default();
    let mut mz: Vec<f64> = decode(arrays.get_mut(&ArrayType::MZArray), |v| v).map_err(&fail)?;
    let mut intensity: Vec<f32> = decode(arrays.get_mut(&ArrayType::IntensityArray), |v| v as f32).map_err(&fail)?;
    if mz.len() != intensity.len() {
        return Err(fail(format!(
            "{} m/z values but {} intensities",
            mz.len(),
            intensity.len()
        )));
    }
    if !mz.iter().all(|v| v.is_finite()) {
        return Err(fail("an m/z value is not a finite number".to_owned()));
    }
    if !intensity.iter().all(|v| v.is_finite()) {
        return Err(fail("an intensity is not a finite number".to_owned()));
    }
    if !mz.is_sorted() {
        let mut peaks: Vec<(f64, f32)> = mz.iter().copied().zip(intensity).collect();
        peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
        (mz, intensity) = peaks.into_iter().unzip();
    }

    let declared = |name: &str| {
        description
            .params
            .iter()
            .find(|p| p.name == name)
            .and_then(|p| p.value.to_f64().ok())
            .map(|v| v as f32)
            .filter(|v| v.is_finite())
    };
    let tic =
        declared("total ion current").unwrap_or_else(|| intensity.iter().map(|&v| f64::from(v)).sum::<f64>() as f32);
    let bpi = declared("base peak intensity").unwrap_or_else(|| intensity.iter().copied().fold(0.0, f32::max));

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

fn numbers<const N: usize, T>(bytes: &[u8], value: impl Fn([u8; N]) -> T) -> std::result::Result<Vec<T>, String> {
    let (chunks, rest) = bytes.as_chunks::<N>();
    if !rest.is_empty() {
        return Err("a binary array ends in the middle of a number".to_owned());
    }
    Ok(chunks.iter().map(|&chunk| value(chunk)).collect())
}

/// Inflates a complete zlib stream; a truncated one is an error.
fn inflate(data: &[u8]) -> std::result::Result<Vec<u8>, String> {
    let corrupt = || "a binary array has truncated or corrupt zlib data".to_owned();
    let mut decoder = Decompress::new(true);
    let mut out = Vec::with_capacity(data.len() * 2 + 64);
    loop {
        let before = (decoder.total_in(), decoder.total_out());
        let status = decoder
            .decompress_vec(&data[before.0 as usize..], &mut out, FlushDecompress::None)
            .map_err(|_| corrupt())?;
        if status == Status::StreamEnd {
            return Ok(out);
        }
        if out.len() == out.capacity() {
            out.reserve(out.len());
        } else if (decoder.total_in(), decoder.total_out()) == before {
            return Err(corrupt());
        }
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
