//! A `.wasm` build without the feature `indice`: no index (the SHA-1 and the index text stay out of the modules that never write an indexed mzML).
//! The readers modules and the engine turn the feature on: their «Download .mzML» is the indexed file of `mzlab-cli file convert`.
use std::io::Write;

use super::{Header, MzmlWriter, Options, Result};
use crate::error::Error;

pub(super) struct Index;

impl Index {
    pub fn new() -> Self {
        Index
    }
}

impl<W: Write> MzmlWriter<W> {
    /// Not available in the browser build.
    pub fn indicizzato(_: W, _: &Header, _: Options) -> Result<Self> {
        Err(Error::new("err.route.unavailable"))
    }

    pub(super) fn put(&mut self, b: &[u8]) -> Result<()> {
        self.out.write_all(b).map_err(super::io)
    }

    pub(super) fn mark(&mut self, _: bool, _: &str) {}

    pub(super) fn close_index(&mut self) -> Result<()> {
        Ok(())
    }
}
