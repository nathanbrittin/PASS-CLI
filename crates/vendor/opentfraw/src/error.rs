use thiserror::Error;

#[derive(Error, Debug)]
pub enum Error {
    #[error("I/O error: {0}")]
    Io(#[from] std::io::Error),

    #[error("invalid magic number: expected 0xa101, got 0x{0:04x}")]
    BadMagic(u16),

    #[error("invalid signature: expected \"Finnigan\", got {0:?}")]
    BadSignature(String),

    #[error("unsupported version: {0}")]
    UnsupportedVersion(u32),

    /// The file writes a format version no real file verified and the layout of `read_as` does not fit it: `check` says what failed.
    #[error(
        "format version {found} is not verified and the layout of version {read_as} does not fit the file: {check}"
    )]
    VersionGuess { found: u32, read_as: u32, check: String },

    #[error("unexpected end of file at offset {offset:#x} (needed {needed} bytes)")]
    UnexpectedEof { offset: u64, needed: usize },

    #[error("invalid UTF-16 data at offset {0:#x}")]
    InvalidUtf16(u64),

    #[error("address out of range: {0:#x}")]
    AddressOutOfRange(u64),

    #[error("invalid generic data type code: {0}")]
    InvalidTypeCode(u32),

    #[error("operation not supported for this scan-data format: {0}")]
    UnsupportedOperation(&'static str),

    /// The peak list of a scan packet holds a number of 4-byte words that its windows and peak counts do not give: a damaged packet, whose m/z would be read wrong.
    #[error("peak list of {declared} words, but {windows} windows and {peaks} peaks need {expected}")]
    PeakWordCount {
        declared: u32,
        windows: u32,
        peaks: u64,
        expected: u64,
    },

    /// A structure the file cannot do without could not be read: which one, the format version, the file size and the reason.
    #[error("{stage} (format v{version}, file of {file_len} bytes): {source}")]
    Stage {
        stage: &'static str,
        version: u32,
        file_len: u64,
        source: Box<Error>,
    },

    /// The file ends before `stage` is complete: a copy or an acquisition that stopped early, with no scan readable (`readable`, of the `declared` ones, when known).
    #[error(
        "file cut at {file_len} bytes: {stage} needs data up to byte {needed} ({readable} of {declared} scans readable)"
    )]
    Truncated {
        stage: &'static str,
        file_len: u64,
        needed: u64,
        readable: u32,
        declared: u32,
    },

    /// The file holds no finished run: no controller in the RawFileInfo, or a run header that declares no scan (an acquisition stopped before the instrument
    /// closed the file); `reason` says which, `file_len` is the file size.
    #[error("no finished run in a file of {file_len} bytes: {reason}")]
    NoRun { reason: &'static str, file_len: u64 },

    /// A v66 scan-event table that no known event layout walks to its end (`events` events in `bytes` bytes): read with any size, its
    /// events would be shifted, so it is not read.
    #[error("scan-event table of {events} events in {bytes} bytes: no known event layout ends where the table ends")]
    EventTableMisfit { events: u64, bytes: u64 },

    /// The run header names scans or streams that the rest of the file contradicts (`check` says which): its bytes were changed after the file was written.
    #[error("the run header does not fit the file: {check}")]
    RunHeaderMisfit { check: String },

    #[error(
        "refusing to allocate for {requested} bytes at offset {offset:#x}: \
         only {available} bytes remain in the input"
    )]
    AllocationTooLarge {
        offset: u64,
        requested: u64,
        available: u64,
    },
}

pub type Result<T> = std::result::Result<T, Error>;
