//! The family `aperti`: formats with a public specification that the engine does not read (docs/agenti/readers-open.md). One module per format, each with its `ENTRY`.

mod cut_end;
#[cfg(any(feature = "hdf5", feature = "aperti", feature = "tutte"))]
pub(crate) mod external;
#[cfg(any(feature = "aperti", feature = "tutte"))]
pub mod imzml;
pub mod mzdata;
mod mzdata_head;
mod mzdata_pass;
mod mzdata_scan;
pub mod mzml_enc;
pub mod mzml_gz;
#[cfg(not(target_arch = "wasm32"))]
mod mzml_gz_spill;
#[cfg(not(target_arch = "wasm32"))]
pub use mzml_gz_spill::{index_room, room};
mod mzml_extra;
#[cfg(feature = "mobility")]
mod mzml_frame;
mod mzml_header;
pub mod mzml_numpress;
mod mzml_opaque;
mod mzml_terms;
mod mzml_uv;
#[cfg(all(feature = "wrapped", not(target_arch = "wasm32")))]
pub mod mzml_wrapped;
pub mod mzml_xml;
pub mod mzxml;
mod mzxml_entry;
mod mzxml_extra;
mod mzxml_header;
mod mzxml_index;
mod mzxml_precursors;
mod mzxml_scan;
mod mzxml_window;
pub(crate) mod np_rewrite;
mod trace_id;
