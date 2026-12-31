//! Thermo `.raw` reader (OpenTFRaw, Apache-2.0) over any `Read + Seek`: the browser seeks in a `File` (blocks), the desktop in a file.
//! `read` gives the same `Spectrum` values as the mzML reader; `to_mzml` writes the mzML that the rest of the program already reads.
//! Spectra are what the file holds, as in msconvert's default: the centroid peak list of a scan, or its profile when it has no other (`Spectrum::profile`);
//! nothing is peak-picked here.

use std::io::{Read, Seek, SeekFrom};

use opentfraw::{Polarity, RawFileReader, ScanMode, SpectrumRecord};

use crate::error::{Error, Result};
use crate::mzml::{Run, Spectrum};

/// What the metadata of a run's scans leave to a notice: how many have their scan event, how many had the trailer's monoisotopic m/z put aside (outside
/// the isolation window), how many SRM scans take Q1 and energy from the method's transition table, how many name an MS order not decoded, how many
/// found their event by number in a table cut short, how many have a profile calibration no known conversion uses.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct ScanNotes {
    pub scans: usize,
    pub with_event: usize,
    pub ion_rejected: usize,
    pub srm_from_table: usize,
    pub order_unknown: usize,
    pub event_by_class: usize,
    pub calibration_unknown: usize,
}

impl ScanNotes {
    pub fn add(&mut self, m: &opentfraw::mzml::ScanMetadata) {
        self.scans += 1;
        self.with_event += usize::from(m.has_event);
        self.ion_rejected += usize::from(m.selected_ion_rejected);
        self.srm_from_table += usize::from(m.srm_from_table);
        self.order_unknown += usize::from(m.ms_order_unknown);
        self.event_by_class += usize::from(m.event_by_class);
        self.calibration_unknown += usize::from(m.calibration_unknown);
    }
    /// The notes of every scan of `raw`, read from its scan index, events and trailer.
    pub fn of<R: Read + Seek>(raw: &RawFileReader, source: &mut R) -> ScanNotes {
        let mut n = ScanNotes::default();
        for k in 0..raw.num_scans {
            if let Some(m) = opentfraw::mzml::scan_metadata(raw, source, k) {
                n.add(&m);
            }
        }
        n
    }
}

/// Whether the open refused the table of scan events (or stopped inside it): the scans after that point have no event.
pub(crate) fn events_refused(raw: &RawFileReader) -> bool {
    raw.warnings.iter().any(|w| {
        matches!(
            w,
            opentfraw::Warning::Skipped {
                stage: "ScanEvents",
                ..
            }
        )
    })
}

/// Whether the run header was made again from the scan index: its numbers are not the ones the file writes.
pub(crate) fn header_rebuilt(raw: &RawFileReader) -> bool {
    raw.warnings
        .iter()
        .any(|w| matches!(w, opentfraw::Warning::RunHeaderRebuilt { .. }))
}

/// Whether the trailer records of a file that is not cut could not be read: every scan then lacks its trailer values.
pub(crate) fn trailer_refused(raw: &RawFileReader) -> bool {
    cut_scans(raw) == 0
        && raw.warnings.iter().any(|w| {
            matches!(
                w,
                opentfraw::Warning::Skipped {
                    stage: "ScanTrailer",
                    ..
                }
            )
        })
}

/// Whether the run counts a trailer record per scan and none could be read: the scans then lack their selected ion, charge and parameters.
pub(crate) fn trailer_lost(raw: &RawFileReader) -> bool {
    raw.trailer_cut
}

/// Scans the index lists that the file is too short to hold (a cut copy).
pub(crate) fn cut_scans(raw: &RawFileReader) -> usize {
    raw.warnings
        .iter()
        .map(|w| match w {
            opentfraw::Warning::Truncated {
                scans_declared,
                scans_readable,
                ..
            } => scans_declared.saturating_sub(*scans_readable) as usize,
            _ => 0,
        })
        .sum()
}

/// Maps an OpenTFRaw error to the key the page shows: a format version the reader does not know has its own message (`err.file.rawVersion`), so has a file that
/// stops before its scans (`err.file.rawTruncated`) and one with no finished run (`err.file.rawUnfinished`); anything else keeps the generic `err.file.raw` with the reader's text, which names the structure, the
/// format version and the file size.
pub fn thermo_error(e: &opentfraw::Error) -> Error {
    match e {
        opentfraw::Error::UnsupportedVersion(v) => {
            Error::new("err.file.rawVersion").with("version", v)
        }
        // a version nobody verified, read with the nearest layout, that the file does not bear out: the number and the check that failed
        opentfraw::Error::VersionGuess {
            found,
            read_as,
            check,
        } => Error::new("err.file.rawVersion")
            .with("version", found)
            .with("read_as", read_as)
            .with("check", check),
        opentfraw::Error::Truncated {
            stage,
            file_len,
            needed,
            readable,
            declared,
        } => Error::new("err.file.rawTruncated")
            .with("stage", stage)
            .with("size", file_len)
            .with("needed", needed)
            .with("readable", readable)
            .with("declared", declared),
        opentfraw::Error::NoRun { reason, file_len } => Error::new("err.file.rawUnfinished")
            .with("detail", reason)
            .with("size", file_len),
        opentfraw::Error::Stage { stage, source, .. } if damage(source) => {
            Error::new("err.file.rawDamaged")
                .with("stage", stage)
                .with("detail", e)
        }
        e if damage(e) => Error::new("err.file.rawDamaged").with("detail", e),
        _ => Error::new("err.file.raw").with("detail", e),
    }
}

/// A count or an address of the file that points past its end, or bytes that cannot be the value they stand for: damage, not a format the reader lacks.
fn damage(e: &opentfraw::Error) -> bool {
    matches!(
        e,
        opentfraw::Error::AllocationTooLarge { .. }
            | opentfraw::Error::AddressOutOfRange(_)
            | opentfraw::Error::UnexpectedEof { .. }
            | opentfraw::Error::InvalidUtf16(_)
            | opentfraw::Error::InvalidTypeCode(_)
            | opentfraw::Error::RunHeaderMisfit { .. }
    )
}

pub(crate) fn spectrum(r: SpectrumRecord) -> Spectrum {
    let precursor = r
        .precursor
        .as_ref()
        .and_then(|p| p.selected_mz.or(p.target_mz));
    Spectrum {
        index: r.index,
        id: format!("controllerType=0 controllerNumber=1 scan={}", r.scan_number),
        level: r.ms_level.map_or(0, |l| l.min(255) as u8),
        rt: r.retention_time_min,
        polarity: match r.polarity {
            Some(Polarity::Positive) => 1,
            Some(Polarity::Negative) => -1,
            None => 0,
        },
        profile: r.scan_mode == Some(ScanMode::Profile),
        filter: r.filter.unwrap_or_default(),
        precursor,
        mz: r.mz,
        intensity: r.intensity,
        wide: None,
    }
}

/// The spectrum of a scan whose packet cannot be read (`RawFileReader::damaged`, or a decode that fails): its row from the metadata, with no points.
/// It is counted, never a refusal of the file (`Reader::losses`, cause `warn.raw.damaged`).
pub(crate) fn without_points(m: &opentfraw::mzml::ScanMetadata) -> Spectrum {
    Spectrum {
        index: m.index,
        id: format!("controllerType=0 controllerNumber=1 scan={}", m.scan_number),
        level: m.ms_level.map_or(0, |l| l.min(255) as u8),
        rt: m.retention_time_min,
        polarity: match m.polarity {
            Some(Polarity::Positive) => 1,
            Some(Polarity::Negative) => -1,
            None => 0,
        },
        profile: false,
        filter: m.filter.clone().unwrap_or_default(),
        precursor: m
            .precursor
            .as_ref()
            .and_then(|p| p.selected_mz.or(p.target_mz)),
        mz: Vec::new(),
        intensity: Vec::new(),
        wide: None,
    }
}

/// Scan `idx` decoded, or its row without points (`without_points`) and `true` when its packet cannot be read; `None` only past the end of the index.
pub(crate) fn scan_or_row<R: Read + Seek>(
    raw: &RawFileReader,
    source: &mut R,
    idx: u32,
    profile: bool,
) -> Option<(Spectrum, bool)> {
    scan_or_row_kept(raw, source, idx, profile).map(|(s, bad, _)| (s, bad))
}

/// The metadata of a decoded scan and the trailer fields they read (`scan_params_known`): what a row of the scan table reads (`rawreader::extra`).
pub(crate) type Kept = (
    opentfraw::mzml::ScanMetadata,
    Option<opentfraw::ScanParams<'static>>,
);

/// [`scan_or_row`] with the [`Kept`] of a scan whose packet was read.
pub(crate) fn scan_or_row_kept<R: Read + Seek>(
    raw: &RawFileReader,
    source: &mut R,
    idx: u32,
    profile: bool,
) -> Option<(Spectrum, bool, Option<Kept>)> {
    if raw.damaged.binary_search(&idx).is_err()
        && let Some((rec, m, p)) = opentfraw::mzml::extract_spectrum_kept(raw, source, idx, profile)
        && !(rec.mz.is_empty() && raw.blank_packet(source, idx))
    {
        return Some((spectrum(rec), false, Some((m, p))));
    }
    opentfraw::mzml::scan_metadata(raw, source, idx).map(|m| (without_points(&m), true, None))
}

/// Opens the container (indexes only: no scan is read).
pub fn open<R: Read + Seek>(mut source: R) -> Result<RawFileReader> {
    RawFileReader::open(&mut source).map_err(|e| open_error(&e, &mut source))
}

/// [`thermo_error`] of a file that did not open: one refused for its version carries its header (`version_guess::head`), for the user who wants to share it.
pub(crate) fn open_error<R: Read + Seek>(e: &opentfraw::Error, source: &mut R) -> Error {
    let out = thermo_error(e);
    match out.key {
        "err.file.rawVersion" => out.with("head", crate::version_guess::head::thermo(source)),
        _ => out,
    }
}

/// The text of the instrument method stored in the `.raw` (the Chromeleon script with the gradient), or `None` when the file has none.
/// Only the first ~500 kB are read; the text goes to `mzlab.analog.parse_chromeleon` in the page.
pub fn instrument_method_text<R: Read + Seek>(mut source: R) -> Result<Option<String>> {
    let raw = open(&mut source)?;
    Ok(raw.instrument_method_text(&mut source))
}

/// The `method/1` document of a `.raw` (`method_raw.rs`); `name` is the file name.
pub fn method<R: Read + Seek>(mut source: R, name: &str) -> Result<String> {
    let raw = open(&mut source)?;
    let notes = ScanNotes::of(&raw, &mut source);
    Ok(method_sha1(&raw, &mut source, name, None, &notes))
}

/// The `method/1` document of an open `.raw`, with the SHA-1 of the file when the caller has it and the notes of its scans (`ScanNotes`).
pub(crate) fn method_sha1<R: Read + Seek>(
    raw: &RawFileReader,
    source: &mut R,
    name: &str,
    sha1: Option<String>,
    notes: &ScanNotes,
) -> String {
    let bytes = source.seek(SeekFrom::End(0)).unwrap_or(0);
    let src = crate::method::Source {
        format: "thermo-raw",
        files: vec![crate::method::SrcFile {
            name: name.to_string(),
            sha1,
            bytes,
        }],
        sample: None,
    };
    crate::method_raw::from_raw(raw, source, &src, notes)
}

/// Streams the spectra one at a time (centroids); `on` gets each before the next is read.
pub fn parse<R: Read + Seek>(mut source: R, mut on: impl FnMut(Spectrum)) -> Result<()> {
    let raw = open(&mut source)?;
    // a scan whose packet cannot be read keeps its row without points, as in the reader (`rawreader.rs`): the same spectra
    for idx in 0..raw.num_scans {
        if let Some((s, _)) = scan_or_row(&raw, &mut source, idx, false) {
            on(s);
        }
    }
    Ok(())
}

/// Reads the whole file into memory (as `mzml::read` does).
pub fn read<R: Read + Seek>(source: R) -> Result<Run> {
    let mut run = Run::default();
    parse(source, |s| run.spectra.push(s))?;
    Ok(run)
}
