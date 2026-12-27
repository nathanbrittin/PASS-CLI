//! PASS: all-vs-all spectral similarity for LC-MS runs.
//!
//! No file-system or thread assumptions: the CLI and the WebAssembly build both
//! drive these functions.
//!
//! Pipeline: [`mzml::read_mzml`] -> [`preprocess::Preparer`] -> [`similarity`]
//! -> [`tile`] (scores in blocks, never requiring the full matrix) -> [`graph`],
//! [`color`], [`export`]. [`raw`] keeps the unprocessed spectra, [`features`]
//! groups the MS2 spectra by ion, [`elution`] averages them per ion and
//! [`library`] searches them in a spectral library.

pub mod color;
pub mod elution;
pub mod export;
pub mod features;
pub mod graph;
pub mod library;
pub mod mzml;
pub mod params;
pub mod preprocess;
pub mod raw;
pub mod repeats;
pub mod similarity;
pub mod spectrum;
pub mod tile;

pub use params::{LevelParams, Metric, MetricKind, NetworkParams, Params, PrecursorRemoval, Tolerance};
pub use spectrum::{RawSpectrum, SpectrumMeta, SpectrumSet};

pub const VERSION: &str = env!("CARGO_PKG_VERSION");

#[derive(Debug)]
pub enum Error {
    /// The input is not a readable mzML or library file, or uses an unsupported encoding.
    Format(String),
    InvalidParams(String),
    /// The input is too large to hold in memory.
    TooLarge(String),
    Io(std::io::Error),
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Error::Format(m) => write!(f, "invalid input file: {m}"),
            Error::InvalidParams(m) => write!(f, "invalid parameters: {m}"),
            Error::TooLarge(m) => write!(f, "not enough memory: {m}"),
            Error::Io(e) => write!(f, "I/O error: {e}"),
        }
    }
}

impl std::error::Error for Error {}

impl From<std::io::Error> for Error {
    fn from(e: std::io::Error) -> Self {
        Error::Io(e)
    }
}

pub type Result<T, E = Error> = std::result::Result<T, E>;
