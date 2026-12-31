use std::collections::HashMap;
use std::io::{Read, Seek, SeekFrom};

use crate::error::{Error, Result};
use crate::error_log::{read_log, ErrorEntry};
use crate::generic_data::{GenericDataHeader, GenericRecord, GenericRecordStream, GenericValue};
use crate::header::FileHeader;
use crate::raw_file_info::RawFileInfo;
use crate::robust::{self, Warning};
use crate::run_header::RunHeader;
use crate::sample_info::SampleInfo;
use crate::scan_data::{read_flat_peaks, read_scan_srm_v66, search_v63_transition, Peak, ScanDataPacket};
use crate::scan_event::{ScanEvent, ScanEventPreamble, ScanEventTable};
use crate::scan_index::ScanIndexEntry;
use crate::seq_row::SeqRow;

mod blank;
mod coherence;
mod device_log;
mod first;
mod guess;
mod head;
mod pda;
mod run_check;
mod templates;
mod tune;
pub use device_log::{DeviceLog, DeviceLogs};
pub use head::ScanHead;
pub use pda::PdaField;

/// Low-level binary reading helpers.
pub(crate) struct BinaryReader<R> {
    inner: R,
    pos: u64,
    /// Cached total stream length, populated on first call to [`Self::length`]
    /// or [`Self::remaining`]. The underlying stream is never written to
    /// while parsing, so this is safe to cache for the reader's lifetime and
    /// avoids repeated end-of-stream seeks in allocation-size checks that can
    /// run once per record in a large loop.
    total_len: Option<u64>,
    /// No byte is read from here on ([`Self::stop_at`]).
    stop: Option<u64>,
}

impl<R: Read + Seek> BinaryReader<R> {
    pub fn new(inner: R) -> Self {
        Self {
            inner,
            pos: 0,
            total_len: None,
            stop: None,
        }
    }

    pub fn into_inner(self) -> R {
        self.inner
    }

    #[allow(dead_code)]
    pub(crate) fn position(&self) -> u64 {
        self.pos
    }

    pub fn seek_to(&mut self, offset: u64) -> Result<()> {
        self.inner.seek(SeekFrom::Start(offset))?;
        self.pos = offset;
        Ok(())
    }

    pub fn read_bytes(&mut self, n: usize) -> Result<Vec<u8>> {
        // Guard against a crafted/corrupt file declaring an implausible
        // length-prefix: verify the bytes could actually exist in the
        // remaining input before allocating a buffer for them.
        self.check_count(n as u64, 1)?;
        let mut buf = vec![0u8; n];
        self.inner.read_exact(&mut buf).map_err(|e| {
            if e.kind() == std::io::ErrorKind::UnexpectedEof {
                Error::UnexpectedEof {
                    offset: self.pos,
                    needed: n,
                }
            } else {
                Error::Io(e)
            }
        })?;
        self.pos += n as u64;
        Ok(buf)
    }

    /// The file is read as if it stopped at byte `end` (`blank`).
    pub(crate) fn stop_at(&mut self, end: u64) {
        self.total_len = Some(end);
        self.stop = Some(end);
    }

    pub fn read_bytes_into(&mut self, buf: &mut [u8]) -> Result<()> {
        let n = buf.len();
        if self.stop.is_some_and(|end| self.pos + n as u64 > end) {
            return Err(Error::UnexpectedEof {
                offset: self.pos,
                needed: n,
            });
        }
        self.inner.read_exact(buf).map_err(|e| {
            if e.kind() == std::io::ErrorKind::UnexpectedEof {
                Error::UnexpectedEof {
                    offset: self.pos,
                    needed: n,
                }
            } else {
                Error::Io(e)
            }
        })?;
        self.pos += n as u64;
        Ok(())
    }

    pub fn skip(&mut self, n: usize) -> Result<()> {
        self.inner.seek(SeekFrom::Current(n as i64))?;
        self.pos += n as u64;
        Ok(())
    }

    pub fn length(&mut self) -> Result<u64> {
        if let Some(len) = self.total_len {
            return Ok(len);
        }
        // Query and restore the *true* underlying position (not `self.pos`):
        // some callers construct a fresh `BinaryReader` over a source that
        // was already seeked to a nonzero offset, so `self.pos` (which starts
        // at 0 for every new reader) would not agree with where the
        // underlying stream actually is.
        let cur = self.inner.stream_position()?;
        let end = self.inner.seek(SeekFrom::End(0))?;
        self.inner.seek(SeekFrom::Start(cur))?;
        self.total_len = Some(end);
        Ok(end)
    }

    /// Bytes remaining between the stream's true current position and its end.
    pub(crate) fn remaining(&mut self) -> Result<u64> {
        let cur = self.inner.stream_position()?;
        let end = self.length()?;
        Ok(end.saturating_sub(cur))
    }

    /// Verify that `count` items of at least `min_item_bytes` bytes each
    /// could plausibly still be read from the stream, before any allocation
    /// proportional to `count` is attempted.
    ///
    /// Crafted or corrupt RAW files can declare implausible counts (a scan
    /// count derived from a bogus header field, a peak count with no
    /// relation to the file's actual size, etc). Without this check, code
    /// like `Vec::with_capacity(count)` would allocate memory proportional
    /// to an attacker-controlled value rather than to what the input could
    /// actually contain - a memory-exhaustion vector reachable before a
    /// single byte of the declared payload is read.
    pub(crate) fn check_count(&mut self, count: u64, min_item_bytes: u64) -> Result<()> {
        let remaining = self.remaining()?;
        let needed = count.saturating_mul(min_item_bytes.max(1));
        if needed > remaining {
            return Err(Error::AllocationTooLarge {
                offset: self.pos,
                requested: needed,
                available: remaining,
            });
        }
        Ok(())
    }

    /// [`Self::check_count`], and the size in bytes of `count` items of `item_bytes` as a `usize` (an error where it does not fit the address space).
    pub(crate) fn block_len(&mut self, count: u64, item_bytes: u64) -> Result<usize> {
        self.check_count(count, item_bytes)?;
        let needed = count.saturating_mul(item_bytes.max(1));
        usize::try_from(needed).map_err(|_| Error::AllocationTooLarge {
            offset: self.pos,
            requested: needed,
            available: usize::MAX as u64,
        })
    }

    pub fn read_u8(&mut self) -> Result<u8> {
        let mut buf = [0u8; 1];
        self.read_bytes_into(&mut buf)?;
        Ok(buf[0])
    }

    pub fn read_u16(&mut self) -> Result<u16> {
        let mut buf = [0u8; 2];
        self.read_bytes_into(&mut buf)?;
        Ok(u16::from_le_bytes(buf))
    }

    pub fn read_i16(&mut self) -> Result<i16> {
        let mut buf = [0u8; 2];
        self.read_bytes_into(&mut buf)?;
        Ok(i16::from_le_bytes(buf))
    }

    pub fn read_u32(&mut self) -> Result<u32> {
        let mut buf = [0u8; 4];
        self.read_bytes_into(&mut buf)?;
        Ok(u32::from_le_bytes(buf))
    }

    pub fn read_i32(&mut self) -> Result<i32> {
        let mut buf = [0u8; 4];
        self.read_bytes_into(&mut buf)?;
        Ok(i32::from_le_bytes(buf))
    }

    pub fn read_u64(&mut self) -> Result<u64> {
        let mut buf = [0u8; 8];
        self.read_bytes_into(&mut buf)?;
        Ok(u64::from_le_bytes(buf))
    }

    pub fn read_f32(&mut self) -> Result<f32> {
        let mut buf = [0u8; 4];
        self.read_bytes_into(&mut buf)?;
        Ok(f32::from_le_bytes(buf))
    }

    pub fn read_f64(&mut self) -> Result<f64> {
        let mut buf = [0u8; 8];
        self.read_bytes_into(&mut buf)?;
        Ok(f64::from_le_bytes(buf))
    }

    pub fn read_i8(&mut self) -> Result<i8> {
        let mut buf = [0u8; 1];
        self.read_bytes_into(&mut buf)?;
        Ok(buf[0] as i8)
    }

    /// Read a fixed-width UTF-16-LE string of `byte_len` bytes, stripping null padding.
    pub fn read_utf16_fixed(&mut self, byte_len: usize) -> Result<String> {
        let pos = self.pos;
        let raw = self.read_bytes(byte_len)?;
        if byte_len % 2 != 0 {
            return Err(Error::InvalidUtf16(pos));
        }
        let units: Vec<u16> = raw.chunks_exact(2).map(|c| u16::from_le_bytes([c[0], c[1]])).collect();
        // Find null terminator
        let end = units.iter().position(|&u| u == 0).unwrap_or(units.len());
        String::from_utf16(&units[..end]).map_err(|_| Error::InvalidUtf16(pos))
    }

    /// Read a PascalStringWin32: UInt32 char count, then that many UTF-16-LE code units.
    pub fn read_pascal_string(&mut self) -> Result<String> {
        let pos = self.pos;
        let char_count = self.read_u32()? as usize;
        if char_count == 0 {
            return Ok(String::new());
        }
        let byte_len = char_count.checked_mul(2).ok_or(Error::InvalidUtf16(pos))?;
        let raw = self.read_bytes(byte_len)?;
        let units: Vec<u16> = raw.chunks_exact(2).map(|c| u16::from_le_bytes([c[0], c[1]])).collect();
        // Strip trailing nulls
        let end = units.iter().position(|&u| u == 0).unwrap_or(units.len());
        String::from_utf16(&units[..end]).map_err(|_| Error::InvalidUtf16(pos))
    }

    /// Read a Windows FILETIME and return Unix timestamp as f64 seconds.
    pub fn read_windows_filetime(&mut self) -> Result<f64> {
        let ft = self.read_u64()?;
        if ft == 0 {
            return Ok(0.0);
        }
        Ok((ft as f64 / 10_000_000.0) - 11_644_473_600.0)
    }
}

/// Position in the event table of scan `idx`: its own when there is one event per scan, else the one its index row names (`row_event`).
pub(crate) fn event_slot(n_events: usize, n_scans: usize, idx: usize, row_event: u16) -> usize {
    if n_events == n_scans {
        idx
    } else {
        row_event as usize
    }
}

/// Whether [`event_slot`] finds the events by number in a table the open stopped inside (`cut`): one event per scan is each scan's own, checked or not.
pub(crate) fn by_class_in_cut_table(n_events: usize, n_scans: usize, cut: bool) -> bool {
    cut && n_events != n_scans
}

/// Model strings from the InstID block that follows the MS controller's
/// RunHeader (`docs/docs/format/03-raw-file-info.md` section 11), most
/// specific first: `model[2]` always names the model, while `model[1]` is
/// sometimes empty or a longer label.
fn read_inst_id_models<R: Read + Seek>(r: &mut BinaryReader<R>, addr: u64) -> Result<Vec<String>> {
    // Model names are short; a larger count means this is not an InstID block.
    const MAX_MODEL_CHARS: u32 = 256;
    r.seek_to(addr)?;
    for _ in 0..3 {
        r.read_u32()?;
    }
    let mut models = Vec::with_capacity(2);
    for _ in 0..2 {
        let start = r.position();
        if r.read_u32()? > MAX_MODEL_CHARS {
            return Ok(Vec::new());
        }
        r.seek_to(start)?;
        models.push(r.read_pascal_string()?);
    }
    models.reverse();
    Ok(models)
}

/// The pascal strings of the InstID block (after three `u32`) in file order, up to the first implausible length or `max` strings:
/// model (twice), instrument name, serial number, software and hardware versions (positions measured on v66, `MODIFICHE-MZLAB.md`).
fn read_inst_id_strings<R: Read + Seek>(r: &mut BinaryReader<R>, addr: u64, max: usize) -> Vec<String> {
    const MAX_CHARS: u32 = 256;
    let mut out = Vec::new();
    if r.seek_to(addr).is_err() {
        return out;
    }
    for _ in 0..3 {
        if r.read_u32().is_err() {
            return out;
        }
    }
    for _ in 0..max {
        let start = r.position();
        match r.read_u32() {
            Ok(n) if n <= MAX_CHARS => {}
            _ => break,
        }
        if r.seek_to(start).is_err() {
            break;
        }
        match r.read_pascal_string() {
            Ok(t) => out.push(t),
            Err(_) => break,
        }
    }
    out
}

/// Compute the number of scans from the run header's declared first/last
/// scan numbers.
///
/// Both inputs are untrusted u32 values read straight from the file, so
/// `last_scan - first_scan` can be as large as `u32::MAX` (e.g.
/// `first_scan == 0`, `last_scan == u32::MAX`); the `+ 1` therefore
/// saturates rather than wrapping or panicking. Any resulting oversized
/// value is caught by `BinaryReader::check_count` before it can drive an
/// allocation.
fn compute_num_scans(first_scan: u32, last_scan: u32) -> u32 {
    if last_scan >= first_scan {
        (last_scan - first_scan).saturating_add(1)
    } else {
        0
    }
}

/// Convert a 1-based scan number to a `scan_index` array offset, or `None`
/// if `scan_number` is below `first_scan_number` (a plain subtraction here
/// would underflow rather than simply being "out of range" - both
/// `scan_number` and `first_scan_number` can be arbitrary/untrusted values).
fn scan_number_to_index(scan_number: u32, first_scan_number: u32) -> Option<usize> {
    scan_number.checked_sub(first_scan_number).map(|v| v as usize)
}

/// The autosampler block (ASInfo): its 24-byte preamble (meaning not decoded) and its text.
#[derive(Debug, Clone, Default)]
pub struct AsInfo {
    pub preamble: Vec<u8>,
    pub text: String,
}

/// A parsed Thermo Fisher RAW file.
pub struct RawFileReader {
    pub header: FileHeader,
    pub seq_row: SeqRow,
    /// The autosampler block that follows the sequence row.
    pub as_info: AsInfo,
    pub raw_file_info: RawFileInfo,
    pub run_header: RunHeader,
    pub scan_index: Vec<ScanIndexEntry>,
    pub scan_events: ScanEventTable,
    pub scan_parameters_header: GenericDataHeader,
    /// The trailer records, left in the file (read when asked: [`Self::scan_parameters`], `GenericRecordStream::for_each`).
    pub scan_parameters: GenericRecordStream,
    /// The trailer has a schema but its records are not in the file (cut, or never written).
    pub trailer_cut: bool,
    /// The positions in the trailer of the fields [`ScanParams`] reads (`SCAN_PARAM_LABELS`), for [`Self::scan_params_known`].
    scan_param_fields: Vec<usize>,
    pub error_log: Vec<ErrorEntry>,
    // Instrument log uses same structure
    pub inst_log_header: GenericDataHeader,
    pub inst_log: std::sync::Arc<[GenericRecord]>,
    /// The status log as the file stores it (temperatures, voltages, vacuum...); `None` when no schema is found or the records do not fit.
    pub status_log: Option<crate::status_log::StatusLog>,
    /// Where the schemas after the error log start (the trailer, then the tune data), for [`Self::tune_data`]; 0 when none was found.
    schemas_addr: u64,
    /// The format version in the file header, one of `robust::VERIFIED_VERSIONS`.
    pub version: u32,
    /// What `open` left out (a cut file, a structure that could not be read); empty for a sound file.
    pub warnings: Vec<Warning>,
    /// Positions in `scan_index` of the scans whose own entry points past the end of the file among sound ones (`robust::kept_prefix`): in the index, never read.
    pub damaged: Vec<u32>,
    /// Where a copy that was not written to its end stops (`blank`).
    copy_end: Option<u64>,
    /// Number of scans read into `scan_index` (after truncation).
    pub num_scans: u32,
    /// Number of scans declared in the RunHeader before truncation.
    pub declared_scans: u32,
    /// Number of scan events declared before a partial or skipped ScanEvents table.
    pub declared_events: u32,
    /// The scan events are those of the method, one per kind of scan: the file writes none per scan (TSQ from the Quantum XLS on, ISQ, DSQ, ITQ).
    pub method_events: bool,
    /// One of these events measures a transition: they say it, not the transition table (`srm_run`).
    method_srm: bool,
    /// Data stream base address (for computing absolute scan offsets).
    pub data_addr: u64,
    /// True if scan data uses flat-peak format (TSQ/SRM) instead of PacketHeader.
    pub flat_peaks: bool,
    /// Detected scan-data encoding (the format used by [`Self::read_scan_peaks`]).
    pub scan_format: crate::scan_format::ScanDataFormat,
    /// Detected device family (informational).
    pub device_family: crate::device::DeviceFamily,
    /// Canonical instrument model name if one was detected in the file's
    /// metadata region (e.g. `"Orbitrap Fusion Lumos"`). `None` means only
    /// the coarse family could be inferred.
    pub instrument_model: Option<&'static str>,
    /// The strings of the InstID block in file order (model, model, instrument name, serial number, software and hardware versions,
    /// as far as the file has them). Empty for files older than v57.
    pub inst_id_strings: Vec<String>,
    /// For SRM (flat-peak) files: maps scan_event index → Q1 precursor mass (m/z).
    ///
    /// Populated at open time by scanning the method/transition table stored
    /// in the pre-scan-data header region. Empty for non-SRM instruments.
    pub srm_q1_by_event: HashMap<u16, f64>,
    /// For SRM (flat-peak) files: maps scan_event index → Q3 isolation window pairs (lo, hi) in m/z.
    ///
    /// Populated at open time by reading the Q3 window table from the first scan record
    /// of each unique scan event class. Empty for non-SRM instruments.
    pub srm_q3_windows: HashMap<u16, Vec<(f32, f32)>>,
    /// For SRM (flat-peak) files: maps scan_event index → collision energy (eV).
    ///
    /// Populated from the v63 transition table at open time.  For v66 files the
    /// collision energy is read from per-scan parameters instead, so this map is
    /// empty for v66/TSQ Altis files.
    pub srm_ce_by_event: HashMap<u16, f64>,
    /// For the SRM events of a v66 run without scan events (TSQ Quantiva, Quantis, Altis): the polarity its transition table gives; an event it does
    /// not settle is left out.
    pub srm_polarity_by_event: HashMap<u16, crate::Polarity>,
    /// The ion source of the same runs, from the method text, as the word of a scan filter (`ESI`, `NSI`).
    pub srm_source: Option<&'static str>,
    /// The filter text of each SRM event with a Q1 and Q3 windows, formatted once at open (it only depends on the event, not on the scan).
    srm_filters: HashMap<u16, String>,
    /// The MS2 isolation width of the instrument method of a file older than version 66, whose MS2 scans carry no width of their own (msconvert's
    /// isolation window of such a scan is half of it on each side). `None` for newer files and for methods that do not name it.
    pub(crate) method_ms2_width: Option<f64>,
    /// The single full scan of the instrument method, for a run that declares no scan events (GC TSQ 9000) and has no transition table.
    pub method_scan: Option<crate::method_scan::MethodScan>,
}

// -- Multi-controller metadata --

/// The kind of a controller, from the device word of the file info (0 MS, 1 analog, 2 A/D card, 3 diode array, 4 UV, 5 other).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ControllerType {
    Ms,
    Analog,
    Adc,
    Pda,
    Uv,
    Other,
}

impl ControllerType {
    /// `word` is the device word of the controller's entry. A controller that is not the MS one but says 0 (older writers leave the words empty) is `Other`.
    fn of(word: u32, is_ms: bool) -> Self {
        match word {
            _ if is_ms => Self::Ms,
            1 => Self::Analog,
            2 => Self::Adc,
            3 => Self::Pda,
            4 => Self::Uv,
            _ => Self::Other,
        }
    }
}

/// One trace of an analog controller (pump pressure, ...), see [`RawFileReader::analog_traces`].
#[derive(Debug, Clone)]
pub struct AnalogTrace {
    /// Index of the controller in the file.
    pub controller: usize,
    /// Channel name as the file gives it (`Pump_Pressure`).
    pub name: String,
    /// Unit as the file gives it (`psi`, `bar`); empty when the file has none.
    pub unit: String,
    /// Driver, model and serial number of the device; empty when the file has none.
    pub driver: String,
    pub model: String,
    pub serial: String,
    /// Time of each sample in minutes.
    pub time_min: Vec<f64>,
    /// Value of each sample, in `unit`.
    pub values: Vec<f64>,
}

/// Minimal metadata about one controller in a multi-controller RAW file.
#[derive(Debug, Clone)]
pub struct ControllerInfo {
    /// Zero-based controller index (position in `run_header_addrs`).
    pub index: usize,
    /// File offset to this controller's RunHeader.
    pub run_header_addr: u64,
    /// Whether this controller is the primary MS controller.
    pub is_ms_controller: bool,
    /// Kind of the controller.
    pub controller_type: ControllerType,
    /// First scan number.
    pub first_scan: u32,
    /// Last scan number.
    pub last_scan: u32,
    /// Acquisition start time (minutes).
    pub start_time: f64,
    /// Acquisition end time (minutes).
    pub end_time: f64,
}

impl RawFileReader {
    /// Open and parse a RAW file from a reader.
    ///
    /// A version that no real file has verified (`robust::VERIFIED_VERSIONS`) is `Error::UnsupportedVersion` with the number written. A file that stops
    /// inside the scan data opens with the scans that are whole (`Warning::Truncated`); one that stops before its scan index is `Error::Truncated`. Every
    /// other error names the structure, the version and the file size.
    pub fn open<R: Read + Seek>(source: R) -> Result<Self> {
        let mut r = BinaryReader::new(source);
        let mut head = head::read(&mut r)?;
        // after the head, not in it: a caller that wants only the head and the index (`scan_head`) reads no more than they hold. A mismatch is a hint:
        // the file is read whatever it says, and a head that cannot be read again gives no warning.
        let at = r.position();
        if let Ok(len) = r.length() {
            if let Ok(computed) = crate::head_checksum::compute(&mut r, len) {
                let stored = head.header.audit_start.checksum;
                // the versions before 50 leave the field empty
                if computed != stored && !(stored == 0 && head.header.found_version < 50) {
                    head.warnings.push(Warning::HeaderChecksum { stored, computed });
                }
            }
        }
        r.seek_to(at)?;
        Self::rest(head, r)
    }

    /// Steps 9 on of [`Self::open`], from the head and the reader where the head stopped.
    fn rest<R: Read + Seek>(head: head::ScanHead, mut r: BinaryReader<R>) -> Result<Self> {
        let head::ScanHead {
            mut warnings,
            header,
            seq_row,
            as_info,
            raw_file_info,
            run_header,
            run_header_end,
            scan_index,
            damaged,
            num_scans,
            declared_scans,
            data_addr,
            flat_peaks,
            scan_format,
            scan_events,
            declared_events,
            method_events,
            row_parameters,
            end_pos: _,
            copy_end,
        } = head;
        let version = header.version;

        // 9-11. Error log, Scan parameters (trailer extra), Instrument/Status log (MS runs only).
        let mut trailer_cut = false;
        let (
            error_log,
            (scan_parameters_header, scan_parameters),
            (inst_log_header, inst_log),
            status_log,
            schemas_addr,
        ) = if num_scans == 0 || row_parameters.is_some() {
            let parameters = row_parameters.unwrap_or_else(GenericRecordStream::empty);
            (
                Vec::new(),
                (parameters.header().clone(), parameters),
                (
                    GenericDataHeader { fields: Vec::new() },
                    std::sync::Arc::<[GenericRecord]>::from(Vec::new()),
                ),
                None,
                0,
            )
        } else {
            let n_errors = run_header.sample_info.error_log_length;
            let error_log = read_log(&mut r, version, run_header.error_log_addr, n_errors).unwrap_or_else(|e| {
                skipped(&mut warnings, "ErrorLog", run_header.error_log_addr, &e);
                let _ = r.seek_to(run_header.error_log_addr);
                Vec::new()
            });
            let after_error_log = r.position();
            let mut schemas_addr = 0;
            let trailer = (|| -> Result<(GenericDataHeader, GenericRecordStream)> {
                if version >= 64 && !run_check::trailer_schema_fits(&run_header) {
                    return Err(Error::RunHeaderMisfit {
                        check: "the error log starts after the scan events".into(),
                    });
                }
                // every version keeps the schema of the trailer after the error log (a real file of 50, 57, 60, 62, 63, 64 and 66 read)
                let scan_distance = run_header.scan_trailer_addr.saturating_sub(after_error_log);
                let file_size = r.length()?;
                let tail = file_size.saturating_sub(run_header.scan_params_addr);
                let expected_record_size = if num_scans > 0 && tail > 0 {
                    let per_scan = tail / num_scans as u64;
                    (per_scan >= 4).then_some(per_scan as usize)
                } else {
                    None
                };
                let one = GenericDataHeader::find_one_field(&mut r, scan_distance, tail, num_scans)?;
                let found = match one {
                    Some(hdr) => Some(hdr),
                    None => GenericDataHeader::find_forward(&mut r, scan_distance, expected_record_size)?,
                };
                if found.is_some() {
                    schemas_addr = r.position();
                }
                Ok(match found {
                    Some(hdr) if !trailer_records_fit(tail, num_scans, hdr.fixed_record_size()) => {
                        // only a schema of the trailer says so: a short file can also be a schema found in another log
                        trailer_cut = hdr.fields.iter().any(|f| is_scan_param_label(&f.label));
                        // PASS: records have one size, so a file cut among them still holds the earlier ones.
                        let size = hdr.fixed_record_size();
                        let whole = tail.checked_div(size as u64).unwrap_or(0).min(u64::from(num_scans)) as usize;
                        if trailer_cut && whole > 0 {
                            let params = GenericRecordStream::new(&mut r, &hdr, run_header.scan_params_addr, whole)?;
                            (hdr, params)
                        } else {
                            (GenericDataHeader { fields: Vec::new() }, GenericRecordStream::empty())
                        }
                    }
                    Some(hdr) => {
                        let size = hdr.fixed_record_size();
                        // the zeros of a copy that was not written to its end are no values
                        if blank::blank_record(&mut r, run_header.scan_params_addr, num_scans, size)? {
                            trailer_cut = true;
                            return Err(Error::UnexpectedEof {
                                offset: run_header.scan_params_addr,
                                needed: size * num_scans as usize,
                            });
                        }
                        let params =
                            GenericRecordStream::new(&mut r, &hdr, run_header.scan_params_addr, num_scans as usize)?;
                        (hdr, params)
                    }
                    None => (GenericDataHeader { fields: Vec::new() }, GenericRecordStream::empty()),
                })
            })();
            let trailer_pair = trailer.unwrap_or_else(|e| {
                skipped(&mut warnings, "ScanTrailer", run_header.scan_params_addr, &e);
                (GenericDataHeader { fields: Vec::new() }, GenericRecordStream::empty())
            });
            let inst = (|| -> Result<(GenericDataHeader, Vec<GenericRecord>)> {
                if version < 64 {
                    return Ok((GenericDataHeader { fields: Vec::new() }, Vec::new()));
                }
                r.seek_to(run_header.inst_log_addr)?;
                Ok(match GenericDataHeader::try_read(&mut r)? {
                    Some(hdr) => {
                        let n_inst = run_header.sample_info.inst_log_length;
                        r.check_count(n_inst as u64, hdr.fixed_record_size().max(1) as u64)?;
                        let mut log = Vec::with_capacity(n_inst as usize);
                        for _ in 0..n_inst {
                            log.push(GenericRecord::read(&mut r, &hdr)?);
                        }
                        (hdr, log)
                    }
                    None => (GenericDataHeader { fields: Vec::new() }, Vec::new()),
                })
            })();
            let (inst_log_header, inst_log) = inst.unwrap_or_else(|e| {
                skipped(&mut warnings, "InstrumentLog", run_header.inst_log_addr, &e);
                (GenericDataHeader { fields: Vec::new() }, Vec::new())
            });
            let inst_log: std::sync::Arc<[GenericRecord]> = inst_log.into();
            let status_log =
                Self::read_status_log(&mut r, &run_header, &inst_log_header, &inst_log).unwrap_or_else(|e| {
                    skipped(&mut warnings, "StatusLog", run_header.inst_log_addr, &e);
                    None
                });
            (
                error_log,
                trailer_pair,
                (inst_log_header, inst_log),
                status_log,
                schemas_addr,
            )
        };

        // Classify the device family.
        let first_analyzer = scan_events.first().and_then(|e| e.preamble.analyzer());

        // For SRM (flat-peak) files, read the entire pre-scan-data region so that
        // we can extract Q1 values from the method/transition table stored there.
        // For other instruments, read only 64 KB for instrument model detection.
        let scan_window_cap = if flat_peaks { data_addr } else { 64 * 1024u64 };
        let window_len = scan_window_cap.min(data_addr);
        let metadata_window = if window_len > 0 {
            r.seek_to(0)?;
            r.read_bytes(window_len as usize).unwrap_or_default()
        } else {
            Vec::new()
        };
        // A failed read leaves the model to the metadata window.
        // Layout confirmed on v57, v64, and v66 files.
        let inst_id_strings = if version >= 57 {
            read_inst_id_strings(&mut r, run_header_end, 12)
        } else {
            Vec::new()
        };
        let inst_id_models = if version >= 57 {
            read_inst_id_models(&mut r, run_header_end).unwrap_or_default()
        } else {
            Vec::new()
        };
        // All BinaryReader operations are complete; reclaim the underlying source so
        // it can be used for on-demand reads (e.g. Q3 window table from scan records).
        let mut source = r.into_inner();
        let detected = crate::device::DeviceFamily::detect_instrument(
            &metadata_window,
            &header.audit_start.tag2,
            &seq_row.inst_method,
            first_analyzer,
        );
        let detected = crate::device::DeviceFamily::choose(
            detected,
            crate::device::DeviceFamily::detect_from_model_strings(&inst_id_models),
        );
        let device_family = detected.family;
        let instrument_model = detected.model;

        // For SRM files: extract Q1 masses, Q3 window pairs, and (for v63) collision energies
        // from the pre-scan-data header region and/or the scan data records.
        //
        // v66 (TSQ Quantiva / TSQ Altis, FlatV66):
        //   Transition table layout: [Q1: f64][Q3_lo: f64][Q3_hi: f64] per channel.
        //   Anchor: scan_index.high_mz equals the Q3_hi of the highest-Q3 channel for each
        //   event class.  Q3 window pairs come from the per-scan record header.
        //
        // v63 (TSQ Quantum / TSQ Vantage, FlatV63):
        //   Transition table layout: 72-byte records; Q1 at [+16], Q3_center at [+24],
        //   Q3_width at [+32], CE at [+48].  scan_index.low_mz/high_mz hold the instrument
        //   scan range (not per-transition values), so the high_mz anchor does not apply.
        //   Q3 centers come from the first scan's peak list; Q3 windows are computed as
        //   Q3_center ± Q3_width/2.
        let mut srm_polarity_by_event = HashMap::new();
        let (srm_q1_by_event, srm_q3_windows, srm_ce_by_event) = {
            use crate::scan_format::ScanDataFormat;
            // a single quadrupole has no transitions: a match in its header would be chance
            let transitions = flat_peaks && device_family != crate::device::DeviceFamily::SingleQuad;
            match (transitions, scan_format) {
                (true, ScanDataFormat::FlatV66) if metadata_window.len() >= 24 => {
                    // --- v66 Q1 extraction: anchor on scan_index.high_mz ---
                    let mut event_q3_hi: HashMap<u16, f64> = HashMap::new();
                    for entry in &scan_index {
                        if entry.high_mz > 10.0 && entry.high_mz < 2000.0 {
                            event_q3_hi.entry(entry.scan_event).or_insert(entry.high_mz);
                        }
                    }
                    // --- v66 Q3 window extraction: read per-scan record header ---
                    let mut seen: HashMap<u16, bool> = HashMap::new();
                    let mut q3_map: HashMap<u16, Vec<(f32, f32)>> = HashMap::new();
                    for entry in &scan_index {
                        if seen.contains_key(&entry.scan_event) {
                            continue;
                        }
                        seen.insert(entry.scan_event, true);
                        if let Ok(windows) =
                            crate::scan_data::read_scan_srm_v66_windows(&mut source, data_addr, entry.offset)
                        {
                            if !windows.is_empty() {
                                q3_map.insert(entry.scan_event, windows);
                            }
                        }
                    }
                    let q1_map = crate::srm_table::v66_q1_by_event(&metadata_window, &event_q3_hi, &q3_map)?;
                    srm_polarity_by_event = crate::srm_table::v66_polarity_by_event(&metadata_window, &q1_map, &q3_map);
                    (q1_map, q3_map, HashMap::new())
                }
                (true, ScanDataFormat::FlatV63) => {
                    // --- v63 Q1 + Q3 window + CE extraction ---
                    // Read peaks from the first scan of each event class; each peak's mz
                    // is the Q3 center for that channel.  Search the pre-data region for
                    // the Q3_center value to find Q1, Q3_width, and CE from the transition
                    // table.  Q3 windows are computed as (Q3_center - width/2, Q3_center + width/2).
                    let mut seen: HashMap<u16, bool> = HashMap::new();
                    let mut q1_map: HashMap<u16, f64> = HashMap::new();
                    let mut q3_map: HashMap<u16, Vec<(f32, f32)>> = HashMap::new();
                    let mut ce_map: HashMap<u16, f64> = HashMap::new();
                    let data = &metadata_window;
                    for entry in &scan_index {
                        let ev = entry.scan_event;
                        if seen.contains_key(&ev) {
                            continue;
                        }
                        seen.insert(ev, true);
                        let peaks = match read_flat_peaks(&mut source, data_addr, entry.offset, entry.data_size) {
                            Ok(p) if !p.is_empty() => p,
                            _ => continue,
                        };
                        // Use the first peak's mz as Q3_center anchor.
                        if let Some((q1, q3w, ce)) = search_v63_transition(data, peaks[0].mz) {
                            q1_map.insert(ev, q1);
                            ce_map.insert(ev, ce);
                            let half = (q3w / 2.0) as f32;
                            let windows: Vec<(f32, f32)> =
                                peaks.iter().map(|p| (p.mz as f32 - half, p.mz as f32 + half)).collect();
                            q3_map.insert(ev, windows);
                        }
                    }
                    (q1_map, q3_map, ce_map)
                }
                _ => (HashMap::new(), HashMap::new(), HashMap::new()),
            }
        };

        let method_srm = method_events
            && (0..scan_events.len()).any(|k| {
                scan_events.get(k).is_some_and(|e| {
                    e.preamble.scan_type() == Some(crate::ScanType::Srm)
                        && e.reactions.iter().any(|r| r.precursor_mz > 0.0)
                })
            });
        let mut reader = Self {
            header,
            seq_row,
            as_info,
            raw_file_info,
            run_header,
            scan_index,
            scan_events,
            scan_parameters_header,
            scan_param_fields: scan_parameters.positions(is_scan_param_label),
            scan_parameters,
            trailer_cut,
            error_log,
            inst_log_header,
            inst_log,
            status_log,
            schemas_addr,
            version,
            warnings,
            damaged,
            copy_end,
            num_scans,
            declared_scans,
            declared_events,
            method_events,
            method_srm,
            data_addr,
            flat_peaks,
            scan_format,
            device_family,
            instrument_model,
            inst_id_strings,
            srm_q1_by_event,
            srm_q3_windows,
            srm_ce_by_event,
            srm_polarity_by_event,
            srm_source: None,
            srm_filters: HashMap::new(),
            method_ms2_width: None,
            method_scan: None,
        };
        if declared_events == 0 && flat_peaks {
            let text = reader.instrument_method_text(&mut source);
            if reader.srm_q1_by_event.is_empty() {
                reader.method_scan = text.as_deref().and_then(crate::method_scan::MethodScan::parse);
            } else {
                reader.srm_source = text.as_deref().and_then(crate::srm_table::method_source);
            }
        }
        reader.srm_filters = srm_event_filters(
            reader.scan_format,
            &reader.srm_q1_by_event,
            &reader.srm_q3_windows,
            &reader.srm_ce_by_event,
            &reader.srm_polarity_by_event,
            reader.srm_source,
        );
        if reader.version < 66 {
            reader.method_ms2_width = reader
                .instrument_method_text(&mut source)
                .as_deref()
                .and_then(method_ms2_width);
        }
        reader.check_guessed_layout(&mut source)?;
        reader.check_event_coherence();
        if reader.flat_peaks && reader.device_family != crate::device::DeviceFamily::SingleQuad {
            let srm = reader.srm_run();
            reader.scan_events.drop_default_srm_energy(srm);
        }
        if reader.num_scans == 0 {
            // not `&mut source`: it would compile the readers of these controllers a second time
            let mut r = reader.bounded(source);
            let (traces, _) = reader.analog_traces_in(&mut r);
            if traces.is_empty() && !matches!(reader.pda_field_in(&mut r), Ok(Some(_))) {
                let file_len = r.into_inner().seek(SeekFrom::End(0)).unwrap_or(0);
                return Err(Error::NoRun {
                    reason: "no usable scan or analog channel",
                    file_len,
                });
            }
        }
        Ok(reader)
    }

    /// The status log: the per-scan records already read at `inst_log_addr`, else the ones whose schema ends there (v66).
    fn read_status_log<R: Read + Seek>(
        r: &mut BinaryReader<R>,
        run_header: &RunHeader,
        header: &GenericDataHeader,
        records: &std::sync::Arc<[GenericRecord]>,
    ) -> Result<Option<crate::status_log::StatusLog>> {
        if !records.is_empty() {
            return Ok(Some(crate::status_log::StatusLog::new(
                header.clone(),
                Vec::new(),
                std::sync::Arc::clone(records),
            )));
        }
        let (addr, next) = (run_header.inst_log_addr, run_header.error_log_addr);
        let region = next.checked_sub(addr).unwrap_or(0);
        let n = run_header.sample_info.inst_log_length;
        Ok(crate::status_log::read_before(r, addr, n, region).unwrap_or(None))
    }

    /// The structures of a file that does not open, one line each, for a person with the file at hand: the header, the addresses of the RawFileInfo, and for every
    /// run header the scan range, the counts and the stream addresses, then what `open` says. No scan is read; never fails.
    pub fn describe<R: Read + Seek>(source: R) -> String {
        use std::fmt::Write as _;
        let mut out = String::new();
        let mut r = BinaryReader::new(source);
        let len = r.length().unwrap_or(0);
        let _ = writeln!(out, "file: {len} bytes");
        let header = match FileHeader::read(&mut r) {
            Ok(h) => h,
            Err(e) => {
                let _ = writeln!(out, "FileHeader: {e}");
                return out;
            }
        };
        let v = header.version;
        if crate::robust::is_verified(header.found_version, v) {
            let _ = writeln!(out, "FileHeader: v{}", header.found_version);
        } else {
            let _ = writeln!(
                out,
                "FileHeader: v{} (not verified, read as v{v})",
                header.found_version
            );
        }
        let info = (|| -> Result<RawFileInfo> {
            SeqRow::read(&mut r, v)?;
            r.read_bytes(24)?;
            r.read_pascal_string()?;
            RawFileInfo::read(&mut r, v)
        })();
        match info {
            Err(e) => {
                let _ = writeln!(out, "SeqRow/ASInfo/RawFileInfo: {e}");
            }
            Ok(i) => {
                let p = &i.preamble;
                let _ = writeln!(
                    out,
                    "RawFileInfo: data at {}, {} controllers, run headers at {:?}",
                    p.data_addr, p.controller_count, p.run_header_addrs
                );
                for (k, &addr) in p.run_header_addrs.iter().enumerate().take(16) {
                    if addr == 0 {
                        continue;
                    }
                    let rh = r.seek_to(addr).and_then(|()| RunHeader::read(&mut r, v));
                    match rh {
                        Ok(h) => {
                            let s = &h.sample_info;
                            let _ = writeln!(
                                out,
                                "RunHeader {k} at {addr}: scans {}..{}, events {}, params {}, segments {}, index {}, data {}, inst log {} ({}), error log {} ({}), trailer {}, params at {}",
                                s.first_scan_number, s.last_scan_number, h.ntrailer, h.nparams, h.nsegs,
                                h.scan_index_addr, h.data_addr, h.inst_log_addr, s.inst_log_length,
                                h.error_log_addr, s.error_log_length, h.scan_trailer_addr, h.scan_params_addr
                            );
                        }
                        Err(e) => {
                            let _ = writeln!(out, "RunHeader {k} at {addr}: {e}");
                        }
                    }
                }
            }
        }
        let mut inner = r.into_inner();
        let _ = inner.seek(SeekFrom::Start(0));
        match Self::open(inner) {
            Ok(f) => {
                let _ = writeln!(out, "open: {} scans, {} warnings", f.num_scans, f.warnings.len());
                for w in &f.warnings {
                    let _ = writeln!(out, "  {}", w.text());
                }
            }
            Err(e) => {
                let _ = writeln!(out, "open: {e}");
            }
        }
        out
    }

    /// A reader of `source` that stops where the open found the end of the copy.
    fn bounded<R: Read + Seek>(&self, source: R) -> BinaryReader<R> {
        let mut r = BinaryReader::new(source);
        if let Some(end) = self.copy_end {
            r.stop_at(end);
        }
        r
    }

    /// Open a RAW file from a path.
    pub fn open_path(path: impl AsRef<std::path::Path>) -> Result<Self> {
        let file = std::fs::File::open(path)?;
        let reader = std::io::BufReader::new(file);
        Self::open(reader)
    }

    /// Enumerate all controllers in this RAW file.
    ///
    /// Multi-detector acquisition systems write one [`RunHeader`] per
    /// controller (MS, UV, PDA, Analog). This method parses all controller
    /// headers and returns a `Vec<ControllerInfo>` with basic metadata for
    /// each. The primary MS controller can be identified via
    /// [`ControllerInfo::is_ms_controller`].
    ///
    /// For single-controller files (the common case), this returns a
    /// one-element vec with the MS controller.
    pub fn controllers<R: Read + Seek>(&self, source: &mut R) -> Result<Vec<ControllerInfo>> {
        let mut r = self.bounded(source);
        let addrs = &self.raw_file_info.preamble.run_header_addrs;
        let mut infos = Vec::with_capacity(addrs.len());
        for (i, &addr) in addrs.iter().enumerate() {
            if addr == 0 {
                continue;
            }
            r.seek_to(addr)?;
            let rh = RunHeader::read(&mut r, self.version)?;
            let is_ms = !head::is_analog_run_header(&rh)
                && if self.version >= 64 {
                    rh.ntrailer > 0 || rh.data_addr == self.data_addr
                } else {
                    rh.nsegs > 0
                };
            let word = self.raw_file_info.preamble.devices.get(i).map_or(0, |d| d.0);
            infos.push(ControllerInfo {
                index: i,
                run_header_addr: addr,
                is_ms_controller: is_ms,
                controller_type: ControllerType::of(word, is_ms),
                first_scan: rh.sample_info.first_scan_number,
                last_scan: rh.sample_info.last_scan_number,
                start_time: rh.sample_info.start_time,
                end_time: rh.sample_info.end_time,
            });
        }
        Ok(infos)
    }

    /// The traces of the analog controllers of the file (pump pressure, ...): one value per sample as `f64`, evenly spaced from the start to
    /// the end time of the controller. The channel name, the unit and the device (driver, model, serial number) come from the InstID strings that
    /// follow the controller's RunHeader (`name`, `device`, then `"<name> <unit>"` as the ninth string); the data are the `f64` values just
    /// before the RunHeader, which is how the files read so far are laid out - a controller whose samples do not end exactly at its RunHeader is skipped.
    pub fn analog_traces<R: Read + Seek>(&self, source: &mut R) -> Result<Vec<AnalogTrace>> {
        Ok(self.analog_traces_counted(source).0)
    }

    /// [`Self::analog_traces`] one controller at a time: a controller whose run header or samples cannot be read (or whose times are not numbers) is left
    /// out with a [`Warning::Skipped`] «AnalogTrace» naming it, and the other channels are read.
    pub fn analog_traces_counted<R: Read + Seek>(&self, source: &mut R) -> (Vec<AnalogTrace>, Vec<Warning>) {
        self.analog_traces_in(&mut self.bounded(source))
    }

    fn analog_traces_in<R: Read + Seek>(&self, r: &mut BinaryReader<R>) -> (Vec<AnalogTrace>, Vec<Warning>) {
        let (mut out, mut skipped_traces) = (Vec::new(), Vec::new());
        // the first files have one controller, and a run header too short for the reader below
        if self.header.found_version == first::VERSION {
            return (out, skipped_traces);
        }
        let addrs = &self.raw_file_info.preamble.run_header_addrs;
        for (controller, &addr) in addrs.iter().enumerate() {
            if addr == 0 || self.unread_header(addr) {
                continue;
            }
            match self.many_channels(r, controller, addr) {
                Ok(v) if !v.is_empty() => {
                    out.extend(v);
                    continue;
                }
                Ok(_) => {}
                Err(e) => {
                    skipped(&mut skipped_traces, "AnalogTrace", addr, &e);
                    continue;
                }
            }
            match self.analog_trace(r, controller, addr) {
                Ok(Some(t)) => out.push(t),
                // no trace of a known layout: a detector whose index lies past the end of the file is lost, not absent
                Ok(None) => {
                    if let Err(e) = self.optical_index(r, addr) {
                        skipped(&mut skipped_traces, "AnalogTrace", addr, &e);
                    }
                }
                Err(e) => skipped(&mut skipped_traces, "AnalogTrace", addr, &e),
            }
        }
        let n = skipped_traces.len();
        for w in &mut skipped_traces {
            if let Warning::Skipped { detail, .. } = w {
                *detail = format!(
                    "{n} of {} controllers: {detail}",
                    addrs.iter().filter(|&&a| a != 0).count()
                );
            }
        }
        (out, skipped_traces)
    }

    /// The trace of the controller whose run header is at `addr`, `None` when it is not an analog trace of a known layout (the MS controller, a diode-array field: [`Self::pda_field`]).
    fn analog_trace<R: Read + Seek>(
        &self,
        r: &mut BinaryReader<R>,
        controller: usize,
        addr: u64,
    ) -> Result<Option<AnalogTrace>> {
        const MAX_SAMPLES: u64 = 20_000_000;
        r.seek_to(addr)?;
        let rh = RunHeader::read(r, self.version)?;
        let info = &rh.sample_info;
        let n = u64::from(info.last_scan_number).saturating_sub(u64::from(info.first_scan_number)) + 1;
        if self.is_ms_run(&rh) || info.last_scan_number < info.first_scan_number || n > MAX_SAMPLES {
            return Ok(None);
        }
        let at = r.position();
        // 8 bytes per sample (the value) or 16 (the value and, on Dionex UV and temperature channels, its time in minutes)
        let (n, stride, blocks) = if rh.data_addr.checked_add(8 * n) == Some(rh.own_addr) {
            (n, 8, false)
        } else if rh.data_addr.checked_add(16 * n) == Some(rh.own_addr) {
            (n, 16, false)
        } else if let Some(samples) = self.block_samples(r, &rh, n) {
            (samples, 16, true)
        } else {
            return Ok(None);
        };
        let strings = read_inst_id_strings(r, at, 9);
        // the channel label, or the title of the value axis on the pumps that leave the label empty
        let label = |i: usize| strings.get(i).map_or("", String::as_str);
        let named = label(0).trim();
        let (name, unit) = if named.is_empty() {
            pda::unnamed_detector(label(7)).ok_or(Error::UnsupportedOperation(
                "analog trace without a readable channel name",
            ))?
        } else {
            let unit = match pda::channel_unit(label(8), named) {
                "" => pda::label_unit(label(7), named),
                u => u,
            };
            (named, unit)
        };
        let (name, unit) = (name.to_string(), unit.to_string());
        r.seek_to(rh.data_addr)?;
        r.check_count(n, stride)?;
        let mut values = Vec::with_capacity(n as usize);
        let mut times = Vec::new();
        for _ in 0..n {
            values.push(r.read_f64()?);
            if stride == 16 {
                times.push(r.read_f64()?);
            }
        }
        // the second number of a 16-byte sample is not a time on every device (zero on some pumps): the index says it for all
        let time_min = if blocks {
            pda::in_time_order(&mut times, &mut values);
            times
        } else if let Some(indexed) = self.sample_times(r, &rh, n) {
            indexed
        } else if stride == 16 {
            times
        } else {
            // no readable index: evenly spaced between the times of the run header
            let step = (info.end_time - info.start_time) / n.saturating_sub(1).max(1) as f64;
            (0..n).map(|i| info.start_time + i as f64 * step).collect()
        };
        if !time_min.iter().all(|t| t.is_finite()) {
            return Err(Error::UnsupportedOperation("analog trace times that are not numbers"));
        }
        let text = |i: usize| strings.get(i).map(|t| t.trim().to_string()).unwrap_or_default();
        Ok(Some(AnalogTrace {
            controller,
            name,
            unit,
            driver: text(1),
            model: text(2),
            serial: text(3),
            time_min,
            values,
        }))
    }

    /// Look up the [`ScanIndexEntry`] for a 1-based scan number, bounds- and
    /// underflow-checked.
    ///
    /// `scan_number` is caller-provided (and, via the public API, ultimately
    /// file/user controlled) and `first_scan_number` is itself an untrusted
    /// value read from the file, so a plain `scan_number - first_scan_number`
    /// subtraction can underflow when `scan_number` is smaller - not just an
    /// "index too large" situation. Both cases are simply out of range.
    fn scan_index_entry(&self, scan_number: u32) -> Result<&ScanIndexEntry> {
        let idx = scan_number_to_index(scan_number, self.run_header.sample_info.first_scan_number)
            .ok_or(Error::AddressOutOfRange(scan_number as u64))?;
        self.scan_index
            .get(idx)
            .ok_or(Error::AddressOutOfRange(scan_number as u64))
    }

    /// Read a single scan data packet (PacketHeader format).
    pub fn read_scan<R: Read + Seek>(&self, source: &mut R, scan_number: u32) -> Result<ScanDataPacket> {
        let entry = self.scan_index_entry(scan_number)?;
        if self.scan_format == crate::scan_format::ScanDataFormat::FixedPointV50 {
            // no packet in this layout: the peaks, with a header that says so
            let peaks = self.read_scan_fixed_point(source, scan_number)?;
            return Ok(ScanDataPacket {
                header: crate::scan_data::PacketHeader {
                    windows: 1,
                    profile_size: 0,
                    peak_list_size: entry.data_size,
                    layout: 0,
                    descriptor_list_size: 0,
                    unknown_stream_size: 0,
                    triplet_stream_size: 0,
                    low_mz: entry.low_mz as f32,
                    high_mz: entry.high_mz as f32,
                },
                profile: None,
                peaks,
                charges: Vec::new(),
                flags: Vec::new(),
                resolutions: Vec::new(),
                noise_nodes: Vec::new(),
            });
        }
        // Both are untrusted u64 values read from the file (a
        // RawFileInfo address and a ScanIndexEntry offset); saturate
        // instead of panicking on overflow for a corrupt combination.
        let abs_offset = self.data_addr.saturating_add(entry.offset);
        source.seek(SeekFrom::Start(abs_offset))?;
        let mut r = BinaryReader::new(source);
        ScanDataPacket::read(&mut r)
    }

    /// The profile of a scan appended to `mz` and `int` (m/z > 0) as [`Self::read_scan`] and `Profile::to_mz_intensity_into` give it, without the chunks in
    /// between; `Ok(false)`: the packet has no profile and nothing is appended. `coefficients`: those of the scan event (empty: already m/z).
    pub fn read_profile_into<R: Read + Seek>(
        &self,
        source: &mut R,
        scan_number: u32,
        coefficients: &[f64],
        mz: &mut Vec<f64>,
        int: &mut Vec<f32>,
    ) -> Result<bool> {
        let entry = self.scan_index_entry(scan_number)?;
        if self.scan_format == crate::scan_format::ScanDataFormat::FixedPointV50 {
            if entry.packet_type != crate::scan_legacy::PROFILE {
                return Ok(false);
            }
            crate::scan_legacy::read_step_profile_into(source, self.data_addr, entry, mz, int)?;
            return Ok(true);
        }
        let abs_offset = self.data_addr.saturating_add(entry.offset);
        source.seek(SeekFrom::Start(abs_offset))?;
        let mut r = BinaryReader::new(source);
        ScanDataPacket::read_profile_into(&mut r, coefficients, mz, int)
    }

    /// Read a single scan packet's centroid peaks and FT label data
    /// (resolution / noise / baseline), skipping the profile signal for speed.
    ///
    /// Only valid for PacketHeader-format files; TSQ/SRM scans carry no FT
    /// label data.
    pub fn read_scan_labels<R: Read + Seek>(&self, source: &mut R, scan_number: u32) -> Result<ScanDataPacket> {
        use crate::scan_format::ScanDataFormat;
        if self.scan_format != ScanDataFormat::PacketHeader {
            return Err(Error::UnsupportedOperation(
                "centroid_labels / read_scan_labels requires a PacketHeader file (Orbitrap/ion-trap); TSQ/SRM files carry no FT label data",
            ));
        }
        let entry = self.scan_index_entry(scan_number)?;
        // Both are untrusted u64 values read from the file (a
        // RawFileInfo address and a ScanIndexEntry offset); saturate
        // instead of panicking on overflow for a corrupt combination.
        let abs_offset = self.data_addr.saturating_add(entry.offset);
        source.seek(SeekFrom::Start(abs_offset))?;
        let mut r = BinaryReader::new(source);
        ScanDataPacket::read_skip_profile(&mut r)
    }

    /// The peaks of a scan of the LCQ layout ([`crate::scan_legacy`]): a profile scan has none ([`Self::read_profile_into`] gives its points).
    pub fn read_scan_fixed_point<R: Read + Seek>(&self, source: &mut R, scan_number: u32) -> Result<Vec<Peak>> {
        let entry = self.scan_index_entry(scan_number)?;
        if entry.packet_type == crate::scan_legacy::PROFILE {
            return Ok(Vec::new());
        }
        crate::scan_legacy::read_fixed_point_peaks(
            source,
            self.data_addr,
            entry.offset,
            entry.data_size,
            entry.packet_type,
        )
    }

    /// Read a single scan as flat peaks (TSQ/SRM format).
    ///
    /// In this format, `entry.offset` is the cumulative end byte offset within
    /// the data stream. Peaks are (f32, f32) pairs at the end of each record.
    pub fn read_scan_flat<R: Read + Seek>(&self, source: &mut R, scan_number: u32) -> Result<Vec<Peak>> {
        let entry = self.scan_index_entry(scan_number)?;
        read_flat_peaks(source, self.data_addr, entry.offset, entry.data_size)
    }

    /// Read a single scan in v66 SRM format (TSQ Quantiva / TSQ Altis).
    ///
    /// `entry.offset` is the START byte offset within the data stream.
    /// The record is fixed-size (`entry.data_size` bytes) and contains:
    ///   n_peaks (u32), header, m/z window table, then peak triplets.
    pub fn read_scan_srm_v66<R: Read + Seek>(&self, source: &mut R, scan_number: u32) -> Result<Vec<Peak>> {
        let entry = self.scan_index_entry(scan_number)?;
        let peaks = read_scan_srm_v66(source, self.data_addr, entry.offset, entry.data_size)?;
        if !peaks.is_empty() {
            return Ok(peaks);
        }
        // A full-scan record ends in its footer, which is what the index points to.
        let footer =
            crate::scan_data::read_scan_footer_v66(source, self.data_addr, entry.offset, entry.low_mz, entry.high_mz)?;
        if !footer.is_empty() {
            return Ok(footer);
        }
        // A TSQ run written with the older layout: the index holds the end of the record, which ends in `(m/z, intensity)` pairs.
        Ok(read_flat_peaks(source, self.data_addr, entry.offset, entry.data_size).unwrap_or_default())
    }

    /// Whether the scans find their event by the index's event number in a table the open cut short: the lookup a compact table uses, unchecked here.
    pub fn events_by_class(&self) -> bool {
        let cut = self.warnings.iter().any(|w| {
            matches!(
                w,
                Warning::Skipped {
                    stage: "ScanEvents",
                    ..
                }
            )
        });
        by_class_in_cut_table(self.declared_events as usize, self.declared_scans as usize, cut)
    }

    /// The event of scan `idx`: its own entry when the file holds one event per scan, otherwise the entry of the shared event table that the scan's index row names (ion-trap runs list each distinct event once).
    pub fn scan_event(&self, idx: usize) -> Option<ScanEvent> {
        let slot = event_slot(
            self.declared_events as usize,
            self.declared_scans as usize,
            idx,
            self.scan_index.get(idx)?.scan_event,
        );
        self.scan_events.get(slot)
    }

    /// The filter of an SRM scan from its own event: `+ c NSI SRM ms2 528.296 [343.207-343.209, ...]`; `None` without a reaction and ranges.
    /// Polarity and ionization are the event's; a code the event does not give is left out, not assumed.
    fn srm_event_filter(&self, idx: usize) -> Option<String> {
        srm_filter_of_event(&self.scan_event(idx)?)
    }

    /// Read a single scan's peaks using whichever decoder matches this file's
    /// scan-data format.
    ///
    /// This is the recommended high-level entry point. It dispatches on
    /// [`Self::scan_format`] so callers do not have to know whether a file is
    /// a TSQ SRM run (flat peaks) or an Orbitrap/ion-trap acquisition
    /// (PacketHeader records).
    ///
    /// The returned `Vec<Peak>` contains centroided peaks regardless of the
    /// underlying format. For PacketHeader files that also contain a profile
    /// signal, use [`Self::read_scan`] to access both.
    pub fn read_scan_peaks<R: Read + Seek>(&self, source: &mut R, scan_number: u32) -> Result<Vec<Peak>> {
        use crate::scan_format::ScanDataFormat;
        match self.scan_format {
            ScanDataFormat::PacketHeader => {
                let pkt = self.read_scan(source, scan_number)?;
                Ok(pkt.peaks)
            }
            ScanDataFormat::FlatV63 => self.read_scan_flat(source, scan_number),
            ScanDataFormat::FlatV66 => self.read_scan_srm_v66(source, scan_number),
            ScanDataFormat::FixedPointV50 => self.read_scan_fixed_point(source, scan_number),
        }
    }

    /// Read centroided peaks only, skipping profile data.
    ///
    /// For PacketHeader files (Orbitrap / ion-trap), this skips the large
    /// profile-data section, making it 2-10× faster than
    /// [`Self::read_scan_peaks`] when only centroided m/z and intensity values
    /// are needed (e.g. mzML export, peak area queries).
    ///
    /// For TSQ/SRM files this is identical to [`Self::read_scan_peaks`].
    pub fn read_peaks_only<R: Read + Seek>(&self, source: &mut R, scan_number: u32) -> Result<Vec<Peak>> {
        use crate::scan_format::ScanDataFormat;
        match self.scan_format {
            ScanDataFormat::PacketHeader => {
                let entry = self.scan_index_entry(scan_number)?;
                // Both are untrusted u64 values read from the file (a
                // RawFileInfo address and a ScanIndexEntry offset); saturate
                // instead of panicking on overflow for a corrupt combination.
                let abs_offset = self.data_addr.saturating_add(entry.offset);
                source.seek(SeekFrom::Start(abs_offset))?;
                let mut r = BinaryReader::new(source);
                ScanDataPacket::read_peaks_only(&mut r)
            }
            ScanDataFormat::FlatV63 => self.read_scan_flat(source, scan_number),
            ScanDataFormat::FlatV66 => self.read_scan_srm_v66(source, scan_number),
            ScanDataFormat::FixedPointV50 => self.read_scan_fixed_point(source, scan_number),
        }
    }

    /// [`Self::read_peaks_only`] with the peaks appended to `mz` and `int` instead of returned as `Peak`s: the arrays of a spectrum without a `Vec<Peak>` in between.
    pub fn read_peaks_only_into<R: Read + Seek>(
        &self,
        source: &mut R,
        scan_number: u32,
        mz: &mut Vec<f64>,
        int: &mut Vec<f32>,
    ) -> Result<()> {
        use crate::scan_format::ScanDataFormat;
        if self.scan_format != ScanDataFormat::PacketHeader {
            let peaks = self.read_peaks_only(source, scan_number)?;
            crate::scan_data::make_room(mz, peaks.len());
            crate::scan_data::make_room(int, peaks.len());
            mz.extend(peaks.iter().map(|p| p.mz));
            int.extend(peaks.iter().map(|p| p.abundance));
            return Ok(());
        }
        let entry = self.scan_index_entry(scan_number)?;
        let abs_offset = self.data_addr.saturating_add(entry.offset);
        source.seek(SeekFrom::Start(abs_offset))?;
        let mut r = BinaryReader::new(source);
        ScanDataPacket::read_peaks_only_into(&mut r, mz, int)
    }

    /// Whether the record of scan `idx` (from 0) was written over with zeros: the index counts ions for it, and the 40 bytes where its packet header is are
    /// all zero. Such a header decodes as an empty scan, so a caller that got no points asks this to tell damage from a scan that holds none.
    pub fn blank_packet<R: Read + Seek>(&self, source: &mut R, idx: u32) -> bool {
        use crate::scan_format::ScanDataFormat;
        let Some(e) = self.scan_index.get(idx as usize) else {
            return false;
        };
        if self.scan_format != ScanDataFormat::PacketHeader || e.total_current <= 0.0 {
            return false;
        }
        let at = self.data_addr.saturating_add(e.offset);
        let mut head = [1u8; 40];
        source.seek(SeekFrom::Start(at)).is_ok() && source.read_exact(&mut head).is_ok() && head == [0; 40]
    }

    /// Return the scan-parameter record for a given 1-based scan number, read from `source` (the one the file was opened with).
    ///
    /// Returns `None` if the file has no scan-parameter stream, if
    /// `scan_number` is outside the valid scan range or if the record cannot be read.
    pub fn scan_parameters<R: Read + Seek>(&self, source: &mut R, scan_number: u32) -> Option<GenericRecord> {
        let first = self.run_header.sample_info.first_scan_number;
        let idx = scan_number.checked_sub(first)? as usize;
        self.scan_parameters.get(source, idx)
    }

    /// Return a typed view of the scan-parameter record for a given scan.
    ///
    /// This wraps [`Self::scan_parameters`] in a [`ScanParams`] accessor that
    /// provides named, type-safe fields and handles label-name variations
    /// across instrument families.
    pub fn scan_params<R: Read + Seek>(&self, source: &mut R, scan_number: u32) -> Option<ScanParams<'static>> {
        self.scan_parameters(source, scan_number)
            .map(|r| ScanParams(std::borrow::Cow::Owned(r)))
    }

    /// [`Self::scan_params`] with only the fields its accessors read: every accessor gives the same value, at a fraction of the cost (a trailer has a few
    /// hundred fields, `scan_metadata` reads a dozen). Not for a caller that lists the record (`extra::scan_extras_with`).
    pub fn scan_params_known<R: Read + Seek>(&self, source: &mut R, scan_number: u32) -> Option<ScanParams<'static>> {
        let first = self.run_header.sample_info.first_scan_number;
        let idx = scan_number.checked_sub(first)? as usize;
        self.scan_parameters
            .get_fields(source, idx, &self.scan_param_fields)
            .map(|r| ScanParams(std::borrow::Cow::Owned(r)))
    }

    /// Return the raw instrument-log record for a given scan number, or
    /// `None` if the scan is out of range or no instrument log was found.
    ///
    /// The instrument log contains per-scan instrument-state values:
    /// temperatures, voltages, pressures, ion counts, etc.
    pub fn inst_log_record(&self, scan_number: u32) -> Option<&GenericRecord> {
        let first = self.run_header.sample_info.first_scan_number;
        let idx = scan_number.checked_sub(first)? as usize;
        self.inst_log.get(idx)
    }

    /// Return a typed [`StatusLogEntry`] view for the given scan number.
    ///
    /// This wraps [`Self::inst_log_record`] and provides named, type-safe
    /// accessors for common instrument-status fields.
    pub fn status_log_entry(&self, scan_number: u32) -> Option<StatusLogEntry<'_>> {
        self.inst_log_record(scan_number).map(StatusLogEntry)
    }

    /// Return the canonical Thermo scan filter string for a given scan
    /// (1-based scan number), or `None` if the scan is out of range.
    ///
    /// Example output: `"FTMS + p NSI Full ms [350.0000-1500.0000]"`.
    ///
    /// See [`crate::scan_filter`] for grammar details.
    pub fn scan_filter<R: Read + Seek>(&self, source: &mut R, scan_number: u32) -> Option<String> {
        self.scan_filter_with(scan_number, self.scan_params(source, scan_number).as_ref())
    }

    /// [`Self::scan_filter`] with the trailer record of the scan already read.
    pub fn scan_filter_with(&self, scan_number: u32, params: Option<&ScanParams<'_>>) -> Option<String> {
        let first = self.run_header.sample_info.first_scan_number;
        let idx = scan_number.checked_sub(first)? as usize;
        self.scan_filter_of(idx, None, params)
    }

    /// Whether a flat-peak run measures transitions. A v66 run that names no Q1 transition (GC-MS/MS with Q1 RF only, scanning in Q3) does not, nor
    /// does an older one that says it scans: its method text holds one full scan, or its instrument is a single quadrupole. An older TSQ run without
    /// a readable transition table stays SRM.
    pub fn srm_run(&self) -> bool {
        if self.method_events {
            self.method_srm
        } else if self.version >= 66 {
            !self.srm_q1_by_event.is_empty()
        } else {
            self.method_scan.is_none() && self.device_family != crate::device::DeviceFamily::SingleQuad
        }
    }

    /// The filter of a scan without an event, from the method text ([`Self::method_scan`]).
    pub(crate) fn method_scan_filter(&self, entry: &ScanIndexEntry) -> Option<String> {
        let m = self.method_scan.as_ref()?;
        Some(if self.device_family == crate::device::DeviceFamily::SingleQuad {
            m.single_quad_filter(entry.scan_segment, entry.scan_event)
        } else {
            m.filter()
        })
    }

    /// The filter of scan `idx`, from its event when the caller already holds it (`scan_metadata_with`: one copy of the event per scan, not two).
    pub(crate) fn scan_filter_of(
        &self,
        idx: usize,
        event: Option<&crate::scan_event::ScanEvent>,
        params: Option<&ScanParams<'_>>,
    ) -> Option<String> {
        let entry = self.scan_index.get(idx)?;

        // An SRM scan's own event holds its Q1 and product ranges; the transition table found in the method is the source only for a run without events.
        if self.flat_peaks {
            let srm = self
                .srm_event_filter(idx)
                .or_else(|| self.srm_filters.get(&entry.scan_event).cloned());
            // a full scan of a triple quadrupole has an ordinary event, and the ordinary filter
            if srm.is_some() || crate::mzml::scan_level(true, self.srm_run(), event).0 {
                return srm;
            }
        }

        let owned;
        let event = match event {
            Some(e) => e,
            None => {
                owned = self.scan_event(idx)?;
                &owned
            }
        };
        // Precursor m/z and activation energy come from the per-scan params
        // table (not the event body) for v66+. Fall back silently if missing.
        let precursor = params.and_then(|p| p.monoisotopic_mz());
        // a Q Exactive trailer gives eV: the filter shows the NCE of the event, as the instrument writes it
        let energy = crate::mzml::set_energy(
            event.final_reaction().map(|r| r.energy).filter(|&e| e > 0.0),
            params.and_then(|p| p.activation_energy_with(Some(event))),
            params.is_some_and(|p| p.activation_energy_is_nce()),
            event.reactions.iter().filter(|r| r.precursor_mz > 0.0).count() >= 2,
            event.activation() == Some(crate::types::Activation::HCD),
        )
        .0;
        let supplemental = params.and_then(|p| p.supplemental_activation_energy());
        let mz_decimals = match self.run_header.filter_decimals {
            n @ 1..=8 => n as usize,
            _ => self.device_family.filter_decimals(),
        };
        // the index row of such a run ends at the last peak: the range asked for is in the event
        let mut asked = None;
        if let ([w], true) = (&event.fraction_collectors[..], self.method_events) {
            let mut e = entry.clone();
            (e.low_mz, e.high_mz) = (w.low_mz, w.high_mz);
            asked = Some(e);
        }
        Some(crate::scan_filter::build_filter_with(
            event,
            asked.as_ref().unwrap_or(entry),
            precursor,
            energy,
            supplemental,
            mz_decimals,
        ))
    }

    /// Return all scan retention times (minutes) in scan order (1-based scan numbers).
    ///
    /// This is equivalent to collecting `scan_index[i].start_time` for every scan.
    /// The returned `Vec` is indexed by `scan_number - first_scan_number`.
    pub fn retention_times(&self) -> Vec<f64> {
        self.scan_index.iter().map(|e| e.start_time).collect()
    }

    /// Return a per-scan chromatogram as `(retention_time_min, tic)` pairs.
    pub fn tic_chromatogram(&self) -> Vec<(f64, f64)> {
        self.scan_index
            .iter()
            .map(|e| (e.start_time, e.total_current))
            .collect()
    }

    /// Return a per-scan base-peak chromatogram as `(retention_time_min, bpi, base_mz)` triples.
    pub fn bpc_chromatogram(&self) -> Vec<(f64, f64, f64)> {
        self.scan_index
            .iter()
            .map(|e| (e.start_time, e.base_intensity, e.base_mz))
            .collect()
    }

    /// Return the instrument method file path or name as stored in the
    /// sequence row. This is the name of the method used during acquisition
    /// (e.g. `"Standard_HCD.meth"`), not the embedded method text.
    ///
    /// See also [`Self::instrument_method_text`] for extracting the embedded
    /// XML/text method body from the file.
    pub fn instrument_method_name(&self) -> &str {
        &self.seq_row.inst_method
    }

    /// Attempt to extract the embedded instrument method text from the RAW file.
    ///
    /// Thermo RAW files embed the acquisition method as a UTF-16LE text or
    /// XML blob in the metadata region. This method scans the bytes between
    /// the start of the file and the scan data for the longest contiguous
    /// block of valid UTF-16LE text (at least 256 characters long) and returns
    /// it as a `String`.
    ///
    /// Returns `None` if no suitable text block is found or if the method was
    /// not embedded (`method_file_present == false`).
    ///
    /// Note: This is a best-effort extraction. The result is the raw text
    /// content; callers may wish to trim or parse it further.
    pub fn instrument_method_text<R: Read + Seek>(&self, source: &mut R) -> Option<String> {
        let blocks = self.instrument_method_blocks(source);
        if blocks.is_empty() {
            None
        } else {
            Some(blocks.join("\n\n"))
        }
    }

    /// The text blocks of the embedded instrument method, one string each, in file order (the LC method script, the instrument
    /// method text, its XML); empty when the method is not embedded. `instrument_method_text` is these joined by a blank line.
    pub fn instrument_method_blocks<R: Read + Seek>(&self, source: &mut R) -> Vec<String> {
        if !self.raw_file_info.preamble.method_file_present {
            return Vec::new();
        }
        // Read metadata region: from byte 0 up to (but not including) scan data. The method texts lie
        // between 400 kB and 700 kB; capped at 4 MB to avoid reading very large files entirely.
        const MAX_WINDOW: u64 = 4 * 1024 * 1024;
        let window_len = MAX_WINDOW.min(self.data_addr) as usize;
        if window_len < 4 || source.seek(std::io::SeekFrom::Start(0)).is_err() {
            return Vec::new();
        }
        let mut buf = vec![0u8; window_len];
        if source.read_exact(&mut buf).is_err() {
            return Vec::new();
        }

        // Every UTF-16LE text block of at least 256 Latin characters, in file order, separated by a blank
        // line: the LC method (overview, gradient), the instrument method text and its XML.
        extract_utf16le_texts(&buf, 256)
    }
}

/// The UTF-16LE text blocks of `buf` of at least `min_chars` characters (Latin text: ASCII, Latin-1 and extended, general
/// punctuation), in file order. Both even and odd alignments are tried; a block found at the odd one that overlaps one of the even is
/// dropped.
fn extract_utf16le_texts(buf: &[u8], min_chars: usize) -> Vec<String> {
    let mut found: Vec<(usize, usize, String)> = Vec::new(); // start byte, end byte, text
    for alignment in 0..2usize {
        let mut run: Vec<u16> = Vec::new();
        let mut run_start = alignment;
        let mut flush = |run: &mut Vec<u16>, run_start: usize| {
            if run.len() >= min_chars {
                if let Ok(t) = String::from_utf16(run) {
                    found.push((run_start, run_start + 2 * run.len(), t));
                }
            }
            run.clear();
        };
        let mut off = alignment;
        while off + 2 <= buf.len() {
            let u = u16::from_le_bytes([buf[off], buf[off + 1]]);
            // text of a method is Latin (letters, digits, units, a few punctuation marks); any pair of bytes of a binary block
            // would pass for a CJK character
            if matches!(u, 0x0009 | 0x000A | 0x000D | 0x0020..=0x007E | 0x00A0..=0x024F | 0x2010..=0x203A) {
                if run.is_empty() {
                    run_start = off;
                }
                run.push(u);
            } else {
                flush(&mut run, run_start);
            }
            off += 2;
        }
        flush(&mut run, run_start);
    }
    found.sort_by_key(|f| f.0);
    let mut out: Vec<(usize, usize, String)> = Vec::new();
    for f in found {
        if out.last().is_some_and(|l| f.0 < l.1) {
            if out.last().is_some_and(|l| f.1 - f.0 > l.1 - l.0) {
                out.pop();
                out.push(f);
            }
        } else {
            out.push(f);
        }
    }
    out.into_iter().map(|f| f.2).collect()
}

// -- High-level typed accessor for scan parameters --

/// Typed accessor for a scan's extra parameters (`ScanParams` stream).
///
/// The underlying [`GenericRecord`] stores named fields whose labels vary
/// slightly across Thermo instrument families. This wrapper normalises the
/// most common labels so callers do not need to hard-code instrument-specific
/// strings.
///
/// # Example
/// ```no_run
/// use opentfraw::RawFileReader;
/// let raw = RawFileReader::open_path("experiment.raw").unwrap();
/// if let Some(p) = raw.scan_params(1) {
///     println!("Injection time: {:?} ms", p.ion_injection_time_ms());
///     println!("Charge state:   {:?}", p.charge_state());
/// }
/// ```
pub struct ScanParams<'a>(pub std::borrow::Cow<'a, GenericRecord>);

/// Every label the accessors of [`ScanParams`] read (a test checks the list against them), besides `SPS Mass N:`.
const SCAN_PARAM_LABELS: &[&str] = &[
    "AGC Fill:",
    "AGC Target:",
    "AGC:",
    "API Source CID Energy:",
    "Analyzer Temperature:",
    "CE:",
    "Charge State:",
    "Collision Energy (eV):",
    "Conversion Parameter A:",
    "Conversion Parameter B:",
    "Conversion Parameter C:",
    "Dynamic RT Shift (min):",
    "Elapsed Scan Time (sec):",
    "Error in isotopic envelope fit:",
    "FAIMS CV:",
    "FAIMS Voltage On:",
    "FT Resolution:",
    "HCD Energy (eV):",
    "HCD Energy V:",
    "HCD Energy eV:",
    "HCD Energy:",
    "Ion Inject Time (ms):",
    "Ion Injection Time (ms):",
    "Isolation Center M/Z:",
    "Isolation Width (M/Z):",
    "LM Correction (ppm):",
    "LM m/z-Correction (ppm):",
    "MS2 Isolation M/Z:",
    "MS2 Isolation Offset:",
    "MS2 Isolation Width (M/Z):",
    "MS2 Isolation Width:",
    "MSn Isolation Width:",
    "Master Index:",
    "Master Scan Number:",
    "Max. Ion Time (ms):",
    "Micro Scan Count:",
    "Monoisotopic M/Z:",
    "Multi Inject Info:",
    "Normalized Collision Energy:",
    "Number of LM Found:",
    "Number of Lock Masses:",
    "Orbitrap Resolution:",
    "PS Inj. Time (ms):",
    "Possible Charge States:",
    "Precursor M/Z:",
    "RawOvFtT:",
    "Reagent Ion AGC:",
    "Reagent Ion Injection Time (ms):",
    "S-Lens RF Level:",
    "SPS Masses Continued:",
    "SPS Masses:",
    "Scan Description:",
    "Source CID eV:",
    "Supplemental Activation CE:",
    "Supplemental Activation:",
    "Target M/Z:",
];

/// Whether [`ScanParams`] reads the field `label`.
fn is_scan_param_label(label: &str) -> bool {
    SCAN_PARAM_LABELS.contains(&label) || label.starts_with("SPS Mass ")
}

impl<'a> ScanParams<'a> {
    /// Return the raw `GenericRecord` for direct field access.
    #[inline]
    pub fn record(&self) -> &GenericRecord {
        &self.0
    }

    /// A view of the same record that borrows it (to hand it to a second function without copying it).
    pub fn borrowed(&self) -> ScanParams<'_> {
        ScanParams(std::borrow::Cow::Borrowed(&self.0))
    }

    /// Ion injection / fill time in milliseconds.
    ///
    /// Label varies: `"Ion Injection Time (ms):"` (Orbitrap family) vs
    /// `"Ion Inject Time (ms):"` (older LTQ variants).
    pub fn ion_injection_time_ms(&self) -> Option<f64> {
        // Try canonical label first; fall back to legacy label.
        self.0
            .get_f64("Ion Injection Time (ms):")
            .or_else(|| self.0.get_f64("Ion Inject Time (ms):"))
    }

    /// Precursor charge state (0 = unknown / MS1 scan).
    pub fn charge_state(&self) -> Option<i32> {
        self.0
            .get_i32("Charge State:")
            // Some LCQ files use UInt8 for charge state.
            .or_else(|| {
                self.0.get("Charge State:").and_then(|v| match v {
                    GenericValue::UInt8(n) => Some(*n as i32),
                    _ => None,
                })
            })
    }

    /// Monoisotopic precursor m/z (0 = not determined).
    ///
    /// Tries multiple label variants for compatibility across instrument families:
    ///
    /// - `"Monoisotopic M/Z:"` - most common (Q Exactive, Orbitrap Fusion)
    /// - `"MS2 Isolation M/Z:"` - some older LTQ firmware
    ///
    /// Returns `None` when the value is absent or zero (not determined).
    pub fn monoisotopic_mz(&self) -> Option<f64> {
        let v = self
            .0
            .get_f64("Monoisotopic M/Z:")
            .or_else(|| self.0.get_f64("MS2 Isolation M/Z:"))
            .or_else(|| self.0.get_f64("Isolation Center M/Z:"))
            .or_else(|| self.0.get_f64("Precursor M/Z:"))?;
        if v > 0.0 {
            Some(v)
        } else {
            None
        }
    }

    /// Number of micro-scans averaged into this scan.
    pub fn micro_scan_count(&self) -> Option<i32> {
        self.0.get_i32("Micro Scan Count:")
    }

    /// Scan number of the master (MS1) scan that triggered this dependent scan.
    /// Returns `None` if this is not a dependent scan.
    pub fn master_scan_number(&self) -> Option<i32> {
        self.0
            .get_i32("Master Scan Number:")
            .or_else(|| self.0.get_i32("Master Index:"))
    }

    /// Orbitrap / FT resolving power (e.g. 60000, 120000).
    pub fn ft_resolution(&self) -> Option<i32> {
        self.orbitrap_resolution()
    }

    /// Number of lock masses found / matched.
    pub fn number_of_lm_found(&self) -> Option<i32> {
        self.number_of_lock_masses()
    }

    /// Lock-mass m/z correction applied (ppm).
    pub fn lm_correction_ppm(&self) -> Option<f64> {
        self.lock_mass_correction_ppm()
    }

    /// AGC target fill value (ion count).
    pub fn agc_target(&self) -> Option<i32> {
        self.0.get_i32("AGC Target:")
    }

    /// Whether automated gain control (AGC) was active.
    pub fn agc_enabled(&self) -> Option<bool> {
        match self.0.get("AGC:")? {
            GenericValue::Bool(b) => Some(*b),
            GenericValue::String(s) => Some(s.to_ascii_lowercase().contains("on")),
            _ => None,
        }
    }

    /// Elapsed scan time in seconds (Orbitrap instruments only).
    pub fn elapsed_scan_time_s(&self) -> Option<f64> {
        self.0.get_f64("Elapsed Scan Time (sec):")
    }

    /// Maximum allowed ion injection time in milliseconds.
    pub fn max_ion_time_ms(&self) -> Option<f64> {
        self.0.get_f64("Max. Ion Time (ms):")
    }

    /// MSn isolation window width in m/z.
    ///
    /// Label varies: `"MS2 Isolation Width:"` (most common), `"MSn Isolation Width:"`,
    /// or `"Isolation Width (M/Z):"` on some firmware.
    pub fn isolation_width_mz(&self) -> Option<f64> {
        self.0
            .get_f64("MS2 Isolation Width:")
            .or_else(|| self.0.get_f64("MSn Isolation Width:"))
            .or_else(|| self.0.get_f64("Isolation Width (M/Z):"))
            .or_else(|| self.0.get_f64("MS2 Isolation Width (M/Z):"))
    }

    /// MSn isolation window target m/z (`Target M/Z`); the event's final reaction is the first source (`scan_metadata`).
    pub fn isolation_target_mz(&self) -> Option<f64> {
        self.0.get_f64("Target M/Z:")
    }

    /// Offset of the isolation window from its target (`MS2 Isolation Offset`, m/z): an offset, never a target m/z.
    pub fn isolation_offset(&self) -> Option<f64> {
        self.0.get_f64("MS2 Isolation Offset:")
    }

    /// Activation energy (eV or %) for the primary activation step.
    ///
    /// Tries several label variants present across instrument families.
    /// NCE (normalized collision energy) labels are checked first because
    /// they reflect the user-set method value and are what reference tools
    /// (ThermoRawFileParser, Proteome Discoverer) report.  eV labels are
    /// used as a fallback when no NCE label is present.
    ///
    /// Label priority:
    /// 1. `"HCD Energy:"` / `"HCD Energy V:"` / `"CE:"` - NCE string form
    /// 2. `"Normalized Collision Energy:"` - ion-trap CID NCE
    /// 3. `"HCD Energy (eV):"` - explicit eV label (Q Exactive HF-X, Exploris)
    /// 4. `"HCD Energy eV:"` - eV variant
    /// 5. `"Collision Energy (eV):"` - ITMS CID eV
    pub fn activation_energy(&self) -> Option<f64> {
        if let Some(v) = self.nce() {
            return Some(v);
        }
        if let Some(v) = self.0.get_f64("Normalized Collision Energy:").filter(|&v| v > 0.0) {
            return Some(v);
        }
        // eV labels: used when no NCE label is available.
        if let Some(v) = self.0.get_f64("HCD Energy (eV):").filter(|&v| v > 0.0) {
            return Some(v);
        }
        if let Some(v) = self.0.get_f64("HCD Energy eV:").filter(|&v| v > 0.0) {
            return Some(v);
        }
        self.0.get_f64("Collision Energy (eV):").filter(|&v| v > 0.0)
    }

    /// [`Self::activation_energy`] of a scan with this event. Of a stepped NCE the event holds the one value the instrument shows in the filter: on a
    /// Q Exactive the mean of the steps, on a Tribrid the step in the middle, so a value among the steps that is not the mean is taken.
    pub fn activation_energy_with(&self, event: Option<&ScanEvent>) -> Option<f64> {
        let mean = self.activation_energy()?;
        let steps = self.activation_energy_steps();
        // the number of an ETD or proton transfer reaction is a time
        let shown = event
            .filter(|e| !e.activation().is_some_and(|a| a.energy_is_time()))
            .and_then(|e| e.final_reaction())
            .map(|r| r.energy)
            .filter(|e| (e - mean).abs() > 0.01)
            .filter(|e| steps.iter().any(|s| s <= e) && steps.iter().any(|s| s >= e));
        Some(shown.unwrap_or(mean))
    }

    /// The NCE the method set, from the NCE labels (0 means "not set" and is skipped): the single value, or for a stepped NCE (`"20,35,60"`) the
    /// mean of its steps, which is the energy a Q Exactive writes in the scan filter. Without it a stepped scan fell to the eV label.
    fn nce(&self) -> Option<f64> {
        ["HCD Energy:", "HCD Energy V:", "CE:"]
            .iter()
            .filter_map(|label| self.0.get_string(label))
            .find_map(|s| {
                let steps: Vec<f64> = s
                    .split([',', ';', '/', ' '])
                    .filter_map(|t| t.trim().trim_end_matches('%').parse().ok())
                    .collect();
                let mean = steps.iter().sum::<f64>() / steps.len() as f64;
                (mean > 0.0).then_some(mean)
            })
    }

    /// Every step of a stepped NCE (`"20,35,60"`) in the NCE labels; empty for a single value, which `activation_energy` reads.
    pub fn activation_energy_steps(&self) -> Vec<f64> {
        for label in &["HCD Energy:", "HCD Energy V:", "CE:"] {
            let steps: Vec<f64> = self
                .0
                .get_string(label)
                .into_iter()
                .flat_map(|s| s.split([',', ';', '/', ' ']))
                .filter_map(|t| t.trim().trim_end_matches('%').parse().ok())
                .collect();
            if steps.len() > 1 {
                return steps;
            }
        }
        Vec::new()
    }

    /// Whether the value returned by [`activation_energy`] is a normalized
    /// collision energy (NCE, dimensionless %) rather than an absolute eV value.
    ///
    /// Returns `true` when `activation_energy` found a value from an NCE label
    /// (`HCD Energy:`, `HCD Energy V:`, `CE:`, or `Normalized Collision Energy:`).
    /// Returns `false` when only eV labels were present or no energy was found.
    pub fn activation_energy_is_nce(&self) -> bool {
        if self.nce().is_some() {
            return true;
        }
        self.0
            .get_f64("Normalized Collision Energy:")
            .filter(|&v| v > 0.0)
            .is_some()
    }

    /// Supplemental activation energy for EThcD scans (the HCD component).
    ///
    /// Returns `None` for non-EThcD scans.
    pub fn supplemental_activation_energy(&self) -> Option<f64> {
        if let Some(v) = self.0.get_f64("Supplemental Activation CE:") {
            return Some(v);
        }
        if let Some(s) = self.0.get_string("Supplemental Activation:") {
            return s.trim().trim_end_matches('%').parse::<f64>().ok();
        }
        None
    }

    /// All possible charge states reported by the precursor selection algorithm.
    ///
    /// Returns `None` when the instrument did not report possible charges.
    /// Some firmware stores them as a space-delimited string (e.g. `"2 3"`);
    /// others use a typed integer for the single selected charge.
    pub fn possible_charge_states(&self) -> Option<Vec<u32>> {
        // String variant: "2 3 4"
        if let Some(s) = self.0.get_string("Possible Charge States:") {
            let v: Vec<u32> = s.split_whitespace().filter_map(|t| t.parse::<u32>().ok()).collect();
            if !v.is_empty() {
                return Some(v);
            }
        }
        // Integer variant (single charge)
        if let Some(c) = self.charge_state() {
            if c > 0 {
                return Some(vec![c as u32]);
            }
        }
        None
    }

    /// FAIMS compensation voltage in V (Orbitrap Fusion/Lumos with FAIMS Pro); none when the trailer says the FAIMS voltage is off: an
    /// instrument without the device still writes a compensation voltage of 0.
    pub fn faims_cv(&self) -> Option<f64> {
        if self.faims_voltage_on() == Some(false) {
            return None;
        }
        self.0
            .get_f64("FAIMS CV:")
            .or_else(|| self.0.get_f32("FAIMS CV:").map(f64::from))
    }

    /// Whether FAIMS voltage was active for this scan.
    pub fn faims_voltage_on(&self) -> Option<bool> {
        match self.0.get("FAIMS Voltage On:")? {
            GenericValue::Bool(b) => Some(*b),
            GenericValue::String(s) => Some(s.to_ascii_lowercase().contains("on")),
            _ => None,
        }
    }

    /// S-Lens RF level (V), typically reported on Q Exactive family.
    pub fn s_lens_rf_level(&self) -> Option<f64> {
        self.0.get_f64("S-Lens RF Level:")
    }

    /// AGC fill percentage (0.0-1.0), reported on Q Exactive HF family.
    pub fn agc_fill(&self) -> Option<f64> {
        self.0.get_f64("AGC Fill:")
    }

    /// Orbitrap analyzer temperature (°C), where available.
    pub fn analyzer_temperature(&self) -> Option<f64> {
        self.0.get_f64("Analyzer Temperature:")
    }

    /// PS injection time in milliseconds (pre-scan injection for Q Exactive).
    pub fn ps_injection_time_ms(&self) -> Option<f64> {
        self.0.get_f64("PS Inj. Time (ms):")
    }

    /// Reagent ion injection time in milliseconds (ETD reagent).
    pub fn reagent_ion_injection_time_ms(&self) -> Option<f64> {
        self.0.get_f32("Reagent Ion Injection Time (ms):").map(f64::from)
    }

    /// Whether the reagent AGC was active.
    pub fn reagent_ion_agc(&self) -> Option<bool> {
        match self.0.get("Reagent Ion AGC:")? {
            GenericValue::Bool(b) => Some(*b),
            _ => None,
        }
    }

    /// Source CID energy applied in the ion source (eV).
    pub fn source_cid_energy_ev(&self) -> Option<f64> {
        self.0
            .get_f64("Source CID eV:")
            .or_else(|| self.0.get_f32("API Source CID Energy:").map(f64::from))
    }

    /// Dynamic retention time shift in minutes (Q Exactive HF-X AutoQC).
    pub fn dynamic_rt_shift_min(&self) -> Option<f64> {
        self.0.get_f64("Dynamic RT Shift (min):")
    }

    /// Lock mass correction applied (ppm) - tries several label variants.
    pub fn lock_mass_correction_ppm(&self) -> Option<f64> {
        self.0
            .get_f64("LM Correction (ppm):")
            .or_else(|| self.0.get_f64("LM m/z-Correction (ppm):"))
    }

    /// Number of lock masses found.
    pub fn number_of_lock_masses(&self) -> Option<i32> {
        self.0
            .get_i32("Number of LM Found:")
            .or_else(|| self.0.get_i32("Number of Lock Masses:"))
    }

    /// Orbitrap resolution setting (not measured, but requested).
    pub fn orbitrap_resolution(&self) -> Option<i32> {
        self.0
            .get_int("Orbitrap Resolution:")
            .or_else(|| self.0.get_int("FT Resolution:"))
    }

    /// SPS (Synchronous Precursor Selection) mass for MS3 channel N (0-based index).
    ///
    /// SPS masses are stored as `"SPS Mass 1:"`, `"SPS Mass 2:"`, ... (1-based).
    pub fn sps_mass(&self, channel: usize) -> Option<f32> {
        let label = format!("SPS Mass {}:", channel + 1);
        self.0.get_f32(&label)
    }

    /// Conversion parameter A (Orbitrap m/z conversion polynomial).
    pub fn conversion_parameter_a(&self) -> Option<f64> {
        self.0.get_f64("Conversion Parameter A:")
    }

    /// Conversion parameter B.
    pub fn conversion_parameter_b(&self) -> Option<f64> {
        self.0.get_f64("Conversion Parameter B:")
    }

    /// Conversion parameter C.
    pub fn conversion_parameter_c(&self) -> Option<f64> {
        self.0.get_f64("Conversion Parameter C:")
    }

    /// Raw over-fill time T (used for AGC computation).
    pub fn raw_ovft(&self) -> Option<f64> {
        self.0.get_f64("RawOvFtT:")
    }

    /// Error in the isotopic envelope fit (used for charge-state scoring).
    pub fn isotopic_fit_error(&self) -> Option<f64> {
        self.0.get_f64("Error in isotopic envelope fit:")
    }

    /// Scan description string (arbitrary text, set by method or real-time software).
    pub fn scan_description(&self) -> Option<&str> {
        self.0.get_string("Scan Description:")
    }

    /// Multi-inject info string (e.g. `"IT=45 "` for ion-trap fill time).
    pub fn multi_inject_info(&self) -> Option<&str> {
        self.0.get_string("Multi Inject Info:")
    }

    /// HCD energy string - raw value as stored (may be `"28.00"`, `"28%"`, or `"N/A"`).
    pub fn hcd_energy(&self) -> Option<&str> {
        self.0
            .get_string("HCD Energy:")
            .or_else(|| self.0.get_string("HCD Energy V:"))
    }
}

// -- Status log (instrument log) typed accessor --

/// Typed accessor for a per-scan instrument-status log entry.
///
/// The instrument log records instrument-state values (temperatures, voltages,
/// pressures, etc.) at the time each scan was acquired. The schema varies
/// across instrument models.
pub struct StatusLogEntry<'a>(pub &'a GenericRecord);

impl<'a> StatusLogEntry<'a> {
    /// Return the raw record for direct field access.
    #[inline]
    pub fn record(&self) -> &GenericRecord {
        &self.0
    }

    /// Ion injection time in milliseconds (present on Orbitrap family).
    pub fn ion_injection_time_ms(&self) -> Option<f64> {
        self.0
            .get_f64("Ion Injection Time (ms):")
            .or_else(|| self.0.get_f64("Ion Inject Time (ms):"))
    }

    /// Orbitrap / FT resolving power setting.
    pub fn ft_resolution(&self) -> Option<i32> {
        self.0
            .get_int("Orbitrap Resolution:")
            .or_else(|| self.0.get_int("FT Resolution:"))
    }

    /// FAIMS compensation voltage (V).
    pub fn faims_cv(&self) -> Option<f64> {
        self.0
            .get_f64("FAIMS CV:")
            .or_else(|| self.0.get_f32("FAIMS CV:").map(f64::from))
    }

    /// S-Lens RF level (V).
    pub fn s_lens_rf_level(&self) -> Option<f64> {
        self.0.get_f64("S-Lens RF Level:")
    }

    /// Orbitrap / analyzer temperature (°C).
    pub fn analyzer_temperature(&self) -> Option<f64> {
        self.0
            .get_f64("Analyzer Temperature:")
            .or_else(|| self.0.get_f32("Analyzer Temperature:").map(f64::from))
    }

    /// API (spray) source voltage (V).
    pub fn spray_voltage(&self) -> Option<f64> {
        self.0
            .get_f64("Spray Voltage (V):")
            .or_else(|| self.0.get_f64("Spray Voltage:"))
            .or_else(|| self.0.get_f32("Spray Voltage:").map(f64::from))
    }

    /// Lock mass reference correction (ppm).
    pub fn lock_mass_correction_ppm(&self) -> Option<f64> {
        self.0
            .get_f64("LM Correction (ppm):")
            .or_else(|| self.0.get_f64("LM m/z-Correction (ppm):"))
    }

    /// Capillary temperature (°C).
    pub fn capillary_temperature(&self) -> Option<f64> {
        self.0
            .get_f64("Capillary Temp (°C):")
            .or_else(|| self.0.get_f64("Capillary Temp:"))
            .or_else(|| self.0.get_f32("Capillary Temp:").map(f64::from))
    }

    /// Number of lock masses found.
    pub fn number_of_lock_masses(&self) -> Option<i32> {
        self.0
            .get_i32("Number of LM Found:")
            .or_else(|| self.0.get_i32("Number of Lock Masses:"))
    }

    /// Get any field by name (pass-through to the underlying record).
    pub fn get(&self, label: &str) -> Option<&GenericValue> {
        self.0.get(label)
    }

    /// Get a float64 field by name.
    pub fn get_f64(&self, label: &str) -> Option<f64> {
        self.0.get_f64(label)
    }

    /// Get an int32 field by name.
    pub fn get_i32(&self, label: &str) -> Option<i32> {
        self.0.get_i32(label)
    }

    /// Get a string field by name.
    pub fn get_string(&self, label: &str) -> Option<&str> {
        self.0.get_string(label)
    }
}

/// True when `num_scans` records of `record_size` bytes fit in the `tail` bytes after `scan_params_addr`.
/// `Error::Truncated` when the structure `stage` (at least `min_bytes` long) cannot start inside a file of `file_len` bytes.
fn cut_check(stage: &'static str, addr: u64, file_len: u64, min_bytes: u64, declared: u32) -> Result<()> {
    if addr.saturating_add(min_bytes) > file_len {
        return Err(Error::Truncated {
            stage,
            file_len,
            needed: addr,
            readable: 0,
            declared,
        });
    }
    Ok(())
}

/// A structure the scans do not depend on could not be read: the file opens without it and the warning says which and why.
fn skipped(warnings: &mut Vec<Warning>, stage: &'static str, offset: u64, e: &Error) {
    warnings.push(Warning::Skipped {
        stage,
        offset,
        detail: e.to_string(),
    });
}

fn trailer_records_fit(tail: u64, num_scans: u32, record_size: usize) -> bool {
    (num_scans as u64).saturating_mul(record_size as u64) <= tail
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_resolution_stored_unsigned_is_read_as_the_signed_ones_are() {
        // an LTQ Orbitrap trailer stores `FT Resolution:` as a UInt32: it is the mass resolving power of the scan
        let rec = |v| GenericRecord {
            values: vec![(std::sync::Arc::from("FT Resolution:"), v)],
            index: None,
        };
        for (value, want) in [
            (GenericValue::UInt32(60000), Some(60000)),
            (GenericValue::Int32(15000), Some(15000)),
            (GenericValue::UInt16(7500), Some(7500)),
            (GenericValue::UInt32(u32::MAX), None),
            (GenericValue::Float64(60000.0), None),
        ] {
            let r = rec(value);
            let p = ScanParams(std::borrow::Cow::Borrowed(&r));
            assert_eq!(p.orbitrap_resolution(), want);
            assert_eq!(StatusLogEntry(&r).ft_resolution(), want);
        }
    }

    #[test]
    fn the_known_labels_are_every_label_the_scan_params_read() {
        // `scan_params_known` keeps only these fields: an accessor that reads another label would see nothing there
        let src = include_str!("reader.rs");
        let start = src.find("impl<'a> ScanParams<'a> {").unwrap();
        let body = &src[start..start + src[start..].find("\n}\n").unwrap()];
        for lit in body.split('"').skip(1).step_by(2) {
            if lit.ends_with(':') && !lit.contains('{') {
                assert!(is_scan_param_label(lit), "{lit} is not in SCAN_PARAM_LABELS");
            }
        }
        assert!(is_scan_param_label("SPS Mass 7:"));
    }

    #[test]
    fn a_shared_event_table_is_read_through_the_index_rows() {
        // an ion-trap run: 99 scans, 7 distinct events
        assert_eq!(event_slot(7, 99, 40, 3), 3);
        // one event per scan: the scan's own position, whatever the row says
        assert_eq!(event_slot(99, 99, 40, 3), 40);
        // only a table cut short makes the lookup by number a guess: a whole compact table is the layout, one event per scan is each scan's own
        assert!(by_class_in_cut_table(7, 99, true));
        assert!(!by_class_in_cut_table(7, 99, false));
        assert!(!by_class_in_cut_table(99, 99, true));
    }

    #[test]
    fn truncated_one_event_per_scan_keeps_slot_idx_and_is_not_by_class() {
        // Declared 12 scans with 12 scan events (1:1 layout), even when truncated to 5 index entries:
        // using declared_scans (12) keeps 1:1 indexing (slot == idx) and rejects class-table lookup.
        assert_eq!(event_slot(12, 12, 4, 2), 4);
        assert!(!by_class_in_cut_table(12, 12, true));
        // Contrasting negative case: truncated scan_index length (5) would misclassify this as by-class (slot = 2).
        assert_eq!(event_slot(12, 5, 4, 2), 2);
        // If both index and parsed event table shorten to 4/4 (declared 6/6) with row_event = 1, keeping declared_events/declared_scans selects slot 0 instead of 1.
        assert_eq!(event_slot(6, 6, 0, 1), 0);
        assert!(!by_class_in_cut_table(6, 6, true));
        // True compact class table (3 classes across 12 declared scans): still maps by row event number.
        assert_eq!(event_slot(3, 12, 4, 1), 1);
    }
    use std::io::Cursor;

    // The trailer region of a TSQ GC file holds 4 + N bytes for N scans; the schema found
    // before it is the 300-byte tune-file one.
    #[test]
    fn trailer_records_that_do_not_fit_are_absent() {
        assert!(!trailer_records_fit(7496, 7492, 300));
        assert!(trailer_records_fit(2_082_584, 3359, 620));
        assert!(trailer_records_fit(0, 0, 300));
    }

    fn inst_id_block(model1: &str, model2: &str) -> Vec<u8> {
        let mut bytes = vec![0u8; 12];
        bytes.extend(crate::test_util::pascal_string(model1));
        bytes.extend(crate::test_util::pascal_string(model2));
        bytes.extend(crate::test_util::pascal_string("SN01234"));
        bytes
    }

    #[test]
    fn inst_id_models_prefer_second_string() {
        let mut bytes = vec![0xAAu8; 8];
        bytes.extend(inst_id_block("", "Orbitrap Exploris 120"));
        let mut r = BinaryReader::new(Cursor::new(bytes));
        let models = read_inst_id_models(&mut r, 8).unwrap();
        assert_eq!(models, ["Orbitrap Exploris 120", ""]);
    }

    #[test]
    fn inst_id_models_reject_implausible_length() {
        let mut bytes = vec![0u8; 12];
        bytes.extend_from_slice(&100_000u32.to_le_bytes());
        let mut r = BinaryReader::new(Cursor::new(bytes));
        assert!(read_inst_id_models(&mut r, 0).unwrap().is_empty());
    }

    // Regression tests for a fuzzer-found crash: with `first_scan = 0` and
    // `last_scan = u32::MAX`, the old `last_scan - first_scan + 1`
    // computation overflowed u32 and panicked under debug assertions.
    #[test]
    fn compute_num_scans_normal_range() {
        assert_eq!(compute_num_scans(1, 5), 5);
        assert_eq!(compute_num_scans(1, 1), 1);
    }

    #[test]
    fn compute_num_scans_last_before_first_is_zero() {
        assert_eq!(compute_num_scans(10, 3), 0);
    }

    #[test]
    fn compute_num_scans_saturates_instead_of_overflowing() {
        assert_eq!(compute_num_scans(0, u32::MAX), u32::MAX);
        assert_eq!(compute_num_scans(u32::MAX, u32::MAX), 1);
    }

    // Regression test for a second fuzzer-found crash: `data_addr +
    // entry.offset` (both untrusted u64 values) overflowed and panicked for
    // a crafted combination near u64::MAX.
    #[test]
    fn saturating_add_of_addr_and_offset_does_not_panic() {
        let data_addr = u64::MAX - 5;
        let offset = 100u64;
        assert_eq!(data_addr.saturating_add(offset), u64::MAX);
    }

    // Regression test for a third fuzzer-found crash: `read_scan` /
    // `read_scan_flat` / `read_scan_srm_v66` / `read_peaks_only` computed
    // `scan_number - first_scan_number` directly, which underflowed (and
    // panicked under debug assertions) whenever a requested `scan_number`
    // fell below the file's declared `first_scan_number` - reachable simply
    // by asking for an out-of-range scan on a file with a large
    // `first_scan_number`.
    #[test]
    fn scan_number_to_index_normal_case() {
        assert_eq!(scan_number_to_index(5, 1), Some(4));
        assert_eq!(scan_number_to_index(1, 1), Some(0));
    }

    #[test]
    fn scan_number_to_index_below_first_scan_is_none_not_a_panic() {
        assert_eq!(scan_number_to_index(0, 5), None);
        assert_eq!(scan_number_to_index(0, u32::MAX), None);
    }

    #[test]
    fn read_bytes_returns_requested_slice() {
        let mut r = BinaryReader::new(Cursor::new(vec![1, 2, 3, 4, 5]));
        assert_eq!(r.read_bytes(3).unwrap(), vec![1, 2, 3]);
        assert_eq!(r.read_bytes(2).unwrap(), vec![4, 5]);
    }

    #[test]
    fn read_bytes_past_end_is_eof_not_a_huge_allocation() {
        let mut r = BinaryReader::new(Cursor::new(vec![1u8, 2, 3]));
        let err = r.read_bytes(10).unwrap_err();
        assert!(matches!(err, Error::AllocationTooLarge { .. }));
    }

    #[test]
    fn read_bytes_rejects_implausible_declared_length() {
        // A corrupt/crafted file declaring an enormous length must be
        // rejected before any allocation is attempted, not after.
        let mut r = BinaryReader::new(Cursor::new(vec![0u8; 16]));
        let err = r.read_bytes(1_usize << 40).unwrap_err();
        match err {
            Error::AllocationTooLarge {
                requested, available, ..
            } => {
                assert_eq!(requested, 1u64 << 40);
                assert_eq!(available, 16);
            }
            other => panic!("expected AllocationTooLarge, got {other:?}"),
        }
    }

    #[test]
    fn check_count_allows_exact_fit() {
        let mut r = BinaryReader::new(Cursor::new(vec![0u8; 16]));
        assert!(r.check_count(2, 8).is_ok());
    }

    #[test]
    fn check_count_rejects_when_short_by_one_byte() {
        let mut r = BinaryReader::new(Cursor::new(vec![0u8; 15]));
        assert!(r.check_count(2, 8).is_err());
    }

    #[test]
    fn check_count_accounts_for_current_position() {
        let mut r = BinaryReader::new(Cursor::new(vec![0u8; 16]));
        r.skip(10).unwrap();
        // Only 6 bytes remain; asking for 1 item of 8 bytes must fail.
        assert!(r.check_count(1, 8).is_err());
        assert!(r.check_count(1, 6).is_ok());
    }

    #[test]
    fn check_count_saturates_instead_of_overflowing() {
        let mut r = BinaryReader::new(Cursor::new(vec![0u8; 4]));
        // count * min_item_bytes would overflow a u64 multiply; this must
        // not panic and must still be reported as too large.
        assert!(r.check_count(u64::MAX, u64::MAX).is_err());
    }

    #[test]
    fn length_is_cached_across_calls() {
        let mut r = BinaryReader::new(Cursor::new(vec![0u8; 100]));
        assert_eq!(r.length().unwrap(), 100);
        r.skip(50).unwrap();
        // Still reports the whole-stream length, not affected by position.
        assert_eq!(r.length().unwrap(), 100);
    }

    #[test]
    fn pascal_string_with_implausible_char_count_is_rejected_before_allocating() {
        let mut bytes = u32::MAX.to_le_bytes().to_vec(); // char_count
        bytes.extend_from_slice(&[0u8; 8]); // far short of the declared length
        let mut r = BinaryReader::new(Cursor::new(bytes));
        assert!(r.read_pascal_string().is_err());
    }

    #[test]
    fn utf16_fixed_strips_null_padding() {
        let mut bytes = Vec::new();
        for u in "hi".encode_utf16() {
            bytes.extend_from_slice(&u.to_le_bytes());
        }
        bytes.extend_from_slice(&[0, 0, 0, 0]); // null padding
        let mut r = BinaryReader::new(Cursor::new(bytes));
        assert_eq!(r.read_utf16_fixed(8).unwrap(), "hi");
    }

    #[test]
    fn a_counted_table_whose_length_divides_evenly_is_still_read_as_counted() {
        use crate::scan_event::{counted_tests::counted_event, COUNTED_BODY};
        // 7 events without reaction and 1 with one: 7 * 232 + 288 = 1912 bytes, 239 on average over 8 events
        let mut events = vec![counted_event(&[]); 7];
        events.push(counted_event(&[300.0]));
        let bytes = events.concat();
        let n = bytes.len() as u64;
        assert_eq!(n % 8, 0);
        let mut r = BinaryReader::new(Cursor::new(bytes));
        assert_eq!(v66_body_sizes(&mut r, 8, 136, n).unwrap(), [COUNTED_BODY; 3]);
        assert_eq!(r.position(), 0);
        // events that are all the same (a fixed body of 144 bytes) keep the uniform sizes
        let plain = vec![0u8; 8 * (136 + 144)];
        let n = plain.len() as u64;
        let mut r = BinaryReader::new(Cursor::new(plain));
        assert_eq!(v66_body_sizes(&mut r, 8, 136, n).unwrap(), [144; 3]);
    }

    /// TH-01: a table that is not a whole number of equal events and that neither a known layout nor the count walks to its end is refused by
    /// name, never read with an average size (the oracle is the arithmetic: 3 events of 280 bytes and 1 more byte fit no layout).
    #[test]
    fn a_table_no_layout_walks_to_its_end_is_refused() {
        let mut bytes = vec![0u8; 3 * (136 + 144) + 1];
        for e in 0..3 {
            bytes[e * 280 + 6] = 1; // MS1 preamble, so the walks read it as one
        }
        let n = bytes.len() as u64;
        let mut r = BinaryReader::new(Cursor::new(bytes));
        match v66_body_sizes(&mut r, 3, 136, n) {
            Err(Error::EventTableMisfit { events, bytes }) => assert_eq!((events, bytes), (3, n)),
            other => panic!("not refused: {other:?}"),
        }
    }

    /// A stepped NCE is the mean of its steps and stays an NCE, the eV label beside it is not taken; a single value reads as before, a zero is
    /// "not set" and the eV label is the energy.
    #[test]
    fn a_stepped_nce_is_the_mean_of_its_steps() {
        use crate::generic_data::{GenericRecord, GenericValue};
        let params = |nce: &str| {
            ScanParams(std::borrow::Cow::Owned(GenericRecord {
                values: vec![
                    ("HCD Energy:".into(), GenericValue::String(nce.into())),
                    ("HCD Energy eV:".into(), GenericValue::Float64(12.5)),
                ],
                index: None,
            }))
        };
        let read = |nce: &str| {
            let p = params(nce);
            (p.activation_energy(), p.activation_energy_is_nce())
        };
        assert_eq!(read("20.00,40.00,90.00"), (Some(50.0), true));
        assert_eq!(read("35.00"), (Some(35.0), true));
        assert_eq!(read("0"), (Some(12.5), false));
        assert_eq!(read(""), (Some(12.5), false));
        assert_eq!(
            params("20.00,40.00,90.00").activation_energy_steps(),
            [20.0, 40.0, 90.0]
        );
        // what the filter shows is in the event: the mean (Q Exactive), or the step in the middle (Tribrid)
        let with = |flags: u32, energy: f64| {
            let event = ScanEvent {
                preamble: ScanEventPreamble { bytes: vec![0; 136] },
                reactions: vec![crate::scan_event::Reaction {
                    precursor_mz: 500.0,
                    unknown_double: 1.0,
                    energy,
                    unknown_long1: flags,
                    unknown_long2: 0,
                }],
                fraction_collectors: Vec::new(),
                coefficients: Vec::new(),
                voltages: Vec::new(),
            };
            params("20.00,40.00,90.00").activation_energy_with(Some(&event))
        };
        assert_eq!(with(11, 50.0), Some(50.0));
        assert_eq!(with(11, 40.0), Some(40.0));
        assert_eq!(with(11, 0.0), Some(50.0));
        assert_eq!(with(9, 60.0), Some(50.0), "a time");
    }

    /// A v66 table of events that give their own lengths (a FAIMS voltage in each, an MS3 with two reactions) fits no fixed layout: it is read
    /// event by event, each with its level and its reactions. The same holds when the lengths happen to average a whole number, and for an
    /// event that ends with its name.
    #[test]
    fn a_table_of_events_that_give_their_own_lengths_is_read_event_by_event() {
        use crate::scan_event::{described_tests::described_event, DESCRIBED_BODY};
        let ms1 = described_event(66, 1, &[], 7, &[-45.0], "");
        let ms2 = described_event(66, 2, &[512.25], 0, &[-45.0], "");
        let ms3 = described_event(66, 3, &[512.25, 301.5], 7, &[-45.0], "");
        let named = described_event(66, 2, &[512.25], 0, &[], "target one");
        for events in [vec![&ms1, &ms2, &ms3], vec![&ms2, &ms3], vec![&named, &ms2]] {
            let n = events.len() as u64;
            let levels: Vec<(u8, usize)> = events.iter().map(|e| (e[6], e[6] as usize - 1)).collect();
            let bytes: Vec<u8> = events.into_iter().flatten().copied().collect();
            let len = bytes.len() as u64;
            let mut r = BinaryReader::new(Cursor::new(bytes));
            let sizes = v66_body_sizes(&mut r, n, 136, len).unwrap();
            assert_eq!(sizes, [DESCRIBED_BODY; 3], "{n} events in {len} bytes");
            let read: Vec<(u8, usize)> = (0..n)
                .map(|_| ScanEvent::read(&mut r, 66, sizes).unwrap())
                .map(|e| (e.preamble.bytes[6], e.reactions.len()))
                .collect();
            assert_eq!(read, levels);
            assert_eq!(r.position(), len);
        }
    }

    /// TH-02: an SRM event gives its own polarity to the filter; a polarity byte the format does not define leaves the sign out.
    #[test]
    fn an_srm_event_filter_takes_the_polarity_of_the_event() {
        use crate::scan_event::{FractionCollector, Reaction, ScanEventPreamble};
        let ev = |pol: u8| {
            let mut bytes = vec![0u8; 136];
            bytes[4] = pol;
            bytes[6] = 2;
            bytes[7] = 3; // SRM
            bytes[11] = 255; // no ionization code
            ScanEvent {
                preamble: ScanEventPreamble { bytes },
                reactions: vec![Reaction {
                    precursor_mz: 300.0,
                    unknown_double: 0.0,
                    energy: 20.0,
                    unknown_long1: 0,
                    unknown_long2: 0,
                }],
                fraction_collectors: vec![FractionCollector {
                    low_mz: 100.0,
                    high_mz: 100.5,
                }],
                coefficients: Vec::new(),
                voltages: Vec::new(),
            }
        };
        assert_eq!(
            srm_filter_of_event(&ev(0)).unwrap(),
            "- c SRM ms2 300.000 [100.000-100.500]"
        );
        assert_eq!(
            srm_filter_of_event(&ev(1)).unwrap(),
            "+ c SRM ms2 300.000 [100.000-100.500]"
        );
        assert_eq!(
            srm_filter_of_event(&ev(9)).unwrap(),
            "c SRM ms2 300.000 [100.000-100.500]"
        );
    }

    /// TH-02: the filter of a transition from the table of a run without scan events names a polarity and an ion source only when the run gives them.
    #[test]
    fn a_table_filter_names_no_polarity_it_was_not_given() {
        let q1 = HashMap::from([(0u16, 300.0)]);
        let q3 = HashMap::from([(0u16, vec![(100.0f32, 100.5f32)])]);
        let ce = HashMap::from([(0u16, 25.0)]);
        let none = HashMap::new();
        let v63 = srm_event_filters(crate::scan_format::ScanDataFormat::FlatV63, &q1, &q3, &ce, &none, None);
        assert_eq!(v63[&0], "c SRM ms2 300.000@cid25.00 [100.000-100.500]");
        let v66 = srm_event_filters(crate::scan_format::ScanDataFormat::FlatV66, &q1, &q3, &ce, &none, None);
        assert_eq!(v66[&0], "c SRM ms2 300.000 [100.000-100.500]");
        let negative = HashMap::from([(0u16, crate::Polarity::Negative)]);
        let v66 = srm_event_filters(
            crate::scan_format::ScanDataFormat::FlatV66,
            &q1,
            &q3,
            &ce,
            &negative,
            Some("ESI"),
        );
        assert_eq!(v66[&0], "- c ESI SRM ms2 300.000 [100.000-100.500]");
    }

    #[test]
    fn walk_counted_follows_events_that_grow_with_their_reactions() {
        use crate::scan_event::counted_tests::counted_event;
        let bytes = [counted_event(&[]), counted_event(&[1.0, 2.0]), counted_event(&[3.0; 7])].concat();
        let n = bytes.len() as u64;
        let mut r = BinaryReader::new(Cursor::new(bytes));
        assert_eq!(walk_counted(&mut r, 3, 136, 0, n), Some((0, 7)));
        assert!(walk_counted(&mut r, 3, 136, 0, n + 1).is_none());
        assert!(walk_counted(&mut r, 4, 136, 0, n).is_none());
    }

    #[test]
    fn windows_filetime_zero_is_zero() {
        let bytes = 0u64.to_le_bytes().to_vec();
        let mut r = BinaryReader::new(Cursor::new(bytes));
        assert_eq!(r.read_windows_filetime().unwrap(), 0.0);
    }
}

/// The body sizes of the events of a v66 table of `n` events that starts at the reader's position and spans `stream_bytes`
/// (see the layouts above). Leaves the reader where it started. A table that is not a whole number of equal events and that no known
/// layout walks to its end is `Error::EventTableMisfit`, never read with an average size.
fn v66_body_sizes<R: Read + Seek>(
    r: &mut BinaryReader<R>,
    n: u64,
    preamble_size: usize,
    stream_bytes: u64,
) -> Result<[usize; 3]> {
    let start = r.position();
    // Events of equal size may still be counted ones: a table of events that grow with their reactions can total a whole
    // multiple of its length (R135: 590 MS1 of 232 and 15930 MS2 of 288 bytes make 286 on average). They are when the walk
    // fits exactly and the counts differ or one event holds several reactions, which no uniform layout does.
    let counted_uniform = walk_counted(r, n, preamble_size, start, stream_bytes)
        .is_some_and(|(fewest, most)| most >= 2 || fewest != most);
    r.seek_to(start)?;
    let uniform = |stream_bytes: u64| {
        let body = ((stream_bytes / n) as usize).saturating_sub(preamble_size);
        [body, body, body]
    };
    if counted_uniform {
        return Ok([crate::scan_event::COUNTED_BODY; 3]);
    }
    let described = [crate::scan_event::DESCRIBED_BODY; 3];
    if stream_bytes % n == 0 {
        // equal events on average only: events that give their own lengths, of several lengths
        let varied = walk_described(r, n, start, stream_bytes) == Some(true);
        r.seek_to(start)?;
        return Ok(if varied { described } else { uniform(stream_bytes) });
    }
    let layouts: [[u64; 3]; 4] = [[232, 344, 344], [232, 344, 288], [232, 288, 288], [232, 232, 288]];
    let found = layouts.iter().find(|l| {
        let body = l.map(|x| (x as usize).saturating_sub(preamble_size));
        walk_events(r, n, preamble_size, &body, start, stream_bytes)
    });
    let counted = found.is_none() && walk_counted(r, n, preamble_size, start, stream_bytes).is_some();
    let own = found.is_none() && !counted && walk_described(r, n, start, stream_bytes).is_some();
    r.seek_to(start)?;
    match found {
        Some(l) => Ok(l.map(|x| (x as usize).saturating_sub(preamble_size))),
        None if counted => Ok([crate::scan_event::COUNTED_BODY; 3]),
        None if own => Ok(described),
        None => Err(Error::EventTableMisfit {
            events: n,
            bytes: stream_bytes,
        }),
    }
}

/// Whether `n` events of a v66 table give their own lengths (`ScanEvent::read_described`: LTQ Velos, the events of a run with FAIMS or
/// source fragmentation) and the walk ends exactly `stream_bytes` after `start`; then whether they differ in length.
fn walk_described<R: Read + Seek>(r: &mut BinaryReader<R>, n: u64, start: u64, stream_bytes: u64) -> Option<bool> {
    r.seek_to(start).ok()?;
    let (mut at, mut first, mut varied) = (start, 0, false);
    for _ in 0..n {
        let e = ScanEvent::read(r, 66, [crate::scan_event::DESCRIBED_BODY; 3]).ok()?;
        let pre = &e.preamble.bytes;
        if pre[4] > 2 || pre[6] == 0 || pre[6] > 8 || r.position() > start + stream_bytes {
            return None;
        }
        let len = r.position() - at;
        at += len;
        if first == 0 {
            first = len;
        }
        varied |= len != first;
    }
    (at == start + stream_bytes).then_some(varied)
}

/// Whether `n` events of a v66 table are counted events (body = 96 + 56 bytes per reaction, the count opening the
/// body) and the walk ends exactly `stream_bytes` after `start`; then the smallest and the largest reaction count of an event.
fn walk_counted<R: Read + Seek>(
    r: &mut BinaryReader<R>,
    n: u64,
    preamble_size: usize,
    start: u64,
    stream_bytes: u64,
) -> Option<(u32, u32)> {
    use crate::scan_event::{COUNTED_BASE, COUNTED_MAX, COUNTED_STEP};
    let mut at = start;
    let (mut fewest, mut most) = (u32::MAX, 0);
    for _ in 0..n {
        if r.seek_to(at).is_err() {
            return None;
        }
        let Ok(pre) = r.read_bytes(preamble_size) else {
            return None;
        };
        if pre.get(4).is_some_and(|&p| p > 2) || pre.get(6).is_none_or(|&p| p == 0 || p > 8) {
            return None;
        }
        let Ok(count) = r.read_u32() else {
            return None;
        };
        if count as usize > COUNTED_MAX {
            return None;
        }
        fewest = fewest.min(count);
        most = most.max(count);
        at += (preamble_size + COUNTED_BASE + COUNTED_STEP * count as usize) as u64;
    }
    (at == start + stream_bytes).then_some((fewest, most))
}

/// Walks `n` events of a v66 scan-event table with the body sizes `body` (primary, dependent, independent MS2+) and says
/// whether the walk ends exactly `stream_bytes` after `start` with every preamble looking like one.
fn walk_events<R: Read + Seek>(
    r: &mut BinaryReader<R>,
    n: u64,
    preamble_size: usize,
    body: &[usize; 3],
    start: u64,
    stream_bytes: u64,
) -> bool {
    if r.seek_to(start).is_err() {
        return false;
    }
    let mut at = start;
    for _ in 0..n {
        let Ok(pre) = r.read_bytes(preamble_size) else {
            return false;
        };
        if pre.get(4).is_some_and(|&p| p > 2) || pre.get(6).is_none_or(|&p| p == 0 || p > 8) {
            return false;
        }
        let power = pre.get(6).copied().unwrap_or(0);
        let dep = pre.get(10).copied() == Some(1);
        let b = if power <= 1 && !dep {
            body[0]
        } else if dep {
            body[1]
        } else {
            body[2]
        };
        at += (preamble_size + b) as u64;
        if r.seek_to(at).is_err() {
            return false;
        }
    }
    at == start + stream_bytes
}

/// The SRM filter of one v66 TSQ event (see `RawFileReader::srm_event_filter`).
fn srm_filter_of_event(event: &ScanEvent) -> Option<String> {
    if event.preamble.scan_type() != Some(crate::ScanType::Srm) {
        return None;
    }
    let q1 = event.reactions.first()?.precursor_mz;
    let ranges: Vec<String> = event
        .fraction_collectors
        .iter()
        .map(|f| format!("{:.3}-{:.3}", f.low_mz, f.high_mz))
        .collect();
    let mut head = String::new();
    match event.preamble.polarity() {
        Some(crate::Polarity::Positive) => head.push_str("+ "),
        Some(crate::Polarity::Negative) => head.push_str("- "),
        None => {}
    }
    head.push_str("c ");
    if let Some(i) = event.preamble.ionization() {
        head.push_str(i.as_str());
        head.push(' ');
    }
    Some(format!("{head}SRM ms2 {q1:.3} [{}]", ranges.join(", ")))
}

/// `c SRM ms2 {Q1:.3}{@cidCE} [{lo:.3}-{hi:.3}, ...]` for each event with a Q1 and Q3 windows, from the transition table of a run without scan
/// events, after the polarity and the ion source when the run gives them (`srm_polarity_by_event`, `srm_source`); v63 (TSQ Quantum/Vantage) carries the collision
/// energy after Q1, v66 (TSQ Quantiva/Altis) does not.
fn srm_event_filters(
    scan_format: crate::scan_format::ScanDataFormat,
    q1_by_event: &HashMap<u16, f64>,
    q3_windows: &HashMap<u16, Vec<(f32, f32)>>,
    ce_by_event: &HashMap<u16, f64>,
    polarity: &HashMap<u16, crate::Polarity>,
    ion_source: Option<&str>,
) -> HashMap<u16, String> {
    use crate::scan_format::ScanDataFormat;
    let v63 = scan_format == ScanDataFormat::FlatV63;
    let mut out = HashMap::with_capacity(q1_by_event.len());
    for (&event, &q1) in q1_by_event {
        let Some(windows) = q3_windows.get(&event) else {
            continue;
        };
        let ce_part = if v63 {
            ce_by_event
                .get(&event)
                .map(|&ce| format!("@cid{:.2}", ce))
                .unwrap_or_default()
        } else {
            String::new()
        };
        let mut s = String::new();
        if let Some(p) = polarity.get(&event) {
            s.push(p.symbol());
            s.push(' ');
        }
        s.push_str("c ");
        if let Some(i) = ion_source {
            s.push_str(i);
            s.push(' ');
        }
        s.push_str(&format!("SRM ms2 {q1:.3}{ce_part}"));
        if !windows.is_empty() {
            s.push_str(" [");
            for (i, (lo, hi)) in windows.iter().enumerate() {
                if i > 0 {
                    s.push_str(", ");
                }
                s.push_str(&format!("{:.3}-{:.3}", lo, hi));
            }
            s.push(']');
        }
        out.insert(event, s);
    }
    out
}

/// The width of the plain MS2 scans in an instrument method text: the first `MS2 Isolation Width:` line, or else the plain `Isolation Width:`
/// lines of the scan events (older LTQ methods write one per MS/MS event) when they all give the same positive number.
fn method_ms2_width(text: &str) -> Option<f64> {
    fn width<'a>(text: &'a str, prefix: &'a str) -> impl Iterator<Item = Option<f64>> + 'a {
        text.lines()
            .filter_map(move |l| l.trim().strip_prefix(prefix))
            .map(|v| v.trim().parse::<f64>().ok().filter(|w| w.is_finite() && *w > 0.0))
    }
    if let Some(w) = width(text, "MS2 Isolation Width:").next() {
        return w;
    }
    let mut per_event = width(text, "Isolation Width:");
    let first = per_event.next()??;
    per_event.all(|w| w == Some(first)).then_some(first)
}

#[cfg(test)]
mod method_width_tests {
    use super::method_ms2_width;

    #[test]
    fn the_ms2_line_of_the_method_gives_the_width() {
        let t = "  Scan Event 1:
       Min. Signal Required:        5000
       MS2 Isolation Width:         3.00
       MS3 Isolation Width:         2.00
";
        assert_eq!(method_ms2_width(t), Some(3.0));
        assert_eq!(method_ms2_width("MS3 Isolation Width: 2.00"), None);
        assert_eq!(method_ms2_width("MS2 Isolation Width: none"), None);
    }

    #[test]
    fn equal_per_event_lines_give_the_width_and_different_ones_give_none() {
        let same = " 3:  ITMS + p norm Dep Zoom MS\n       Isolation Width:         2.00\n 4:  ITMS Dep MS/MS\n       Isolation Width:         2.00\n";
        assert_eq!(method_ms2_width(same), Some(2.0));
        let mixed = "       Isolation Width:         2.00\n       Isolation Width:         3.00\n";
        assert_eq!(method_ms2_width(mixed), None);
        assert_eq!(
            method_ms2_width("       Isolation Width:         2.00\n       Isolation Width: none\n"),
            None
        );
        // the labelled MS2 line wins over the per-event ones
        assert_eq!(
            method_ms2_width("Isolation Width: 2.00\nMS2 Isolation Width: 3.00\n"),
            Some(3.0)
        );
    }
}
