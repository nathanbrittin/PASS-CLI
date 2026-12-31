#![cfg_attr(not(test), warn(clippy::unwrap_used, clippy::expect_used))]
mod error;
mod reader;
mod types;

pub(crate) mod bytes;
#[cfg(test)]
mod test_util;

pub mod audit_tag;
pub mod device;
pub mod error_log;
pub mod extra;
pub mod generic_data;
pub mod head_checksum;
pub mod header;
pub mod method_scan;
pub mod mzml;
pub mod pacchetto;
pub mod raw_file_info;
pub mod reaction;
pub mod robust;
pub mod run_header;
pub mod sample_info;
pub mod scan_data;
pub mod scan_event;
pub mod scan_filter;
pub mod scan_format;
pub mod scan_index;
pub mod scan_legacy;
pub mod seq_row;
mod srm_table;
pub mod srm_traces;
pub mod status_log;

pub use device::{DetectedInstrument, DeviceFamily};
pub use error::{Error, Result};
pub use extra::ExtraFields;
pub use mzml::{
    extract_arrays, extract_spectrum, iter_spectra, scan_level, scan_metadata, write_indexed_mzml, write_mzml,
    PrecursorInfo, ScanMetadata, SpectrumRecord,
};
pub use reaction::ReactionInfo;
pub use reader::{
    AnalogTrace, ControllerInfo, ControllerType, DeviceLog, DeviceLogs, PdaField, RawFileReader, ScanHead, ScanParams,
    StatusLogEntry,
};
pub use robust::Warning;
pub use scan_format::ScanDataFormat;
pub use srm_traces::SrmTrace;
pub use types::*;
