//! `.mzidx` builder (format: docs/agenti/mzidx.md): the peaks of an mzML or `.raw` stream or of a `Lettore`, sorted by m/z, written to any `Output`.
//! The result is byte for byte what `mzlab/reader/mzidx.py::build` writes. The scan table (JSON rows), the source and run
//! descriptions and the per-scan level, polarity, RT and TIC come from the caller (`ScanTable`): in the browser from the
//! Python reader, which has already read the headers; this crate only decodes the peaks.
//! Memory is bounded by `budget` bytes of peaks: if all of them fit they are kept from the first pass; otherwise a first pass
//! counts the peaks of every 1-unit m/z bucket and the buckets are written in rounds, each one decoding the stream again.

use std::io::{Cursor, Seek, SeekFrom, Write};

use crate::error::{Error, Result};
use crate::mzidx_spill::Spill;
use crate::mzml::Spectrum;
mod after;
mod crc;
mod first;
mod late;
mod memory;
mod num;
mod peaks;
mod sections;
mod share;
mod streamed;
pub(crate) use after::build_after;
use after::{own_table, scan_arrays};
pub(crate) use first::First;
use first::Group;
pub use late::{build_mzml_corriere, build_mzml_late};
pub(crate) use memory::in_memory;
use num::get0;
pub(crate) use num::{bucket, by_mz, Num, Peak};
use peaks::{ammette, Info, Offsets, Sec, Sect, Totals};
pub use streamed::build_mzml_streamed;

pub const BLOCK: u64 = 16384;
const ALIGN: u64 = 64;
const HEADER: usize = 64;
pub(crate) const NB: usize = 10000;
/// Bytes the build holds per scan for its membership list (`member`): the vector header and the small allocation behind it.
const MEMBER_BYTES: usize = 104;
/// Default bytes of peaks held in memory (the browser budget is 192 MB at the least).
pub const DEFAULT_BUDGET: usize = 64 << 20;

/// Where the file goes: writes at absolute offsets (gaps read as zeros). Files, `Cursor<Vec<u8>>` and the browser's callback implement it.
pub trait Output {
    fn write_at(&mut self, offset: u64, data: &[u8]) -> Result<()>;
}

fn io_error(e: std::io::Error) -> Error {
    Error::io("err.file.index", e)
}

impl<W: Write + Seek> Output for W {
    fn write_at(&mut self, offset: u64, data: &[u8]) -> Result<()> {
        self.seek(SeekFrom::Start(offset)).map_err(io_error)?;
        self.write_all(data).map_err(io_error)
    }
}

/// What the caller knows about the scans before the peaks are read.
#[derive(Debug, Clone, Default)]
pub struct ScanTable {
    pub level: Vec<u8>,
    /// +1, -1 or 0.
    pub polarity: Vec<i8>,
    pub rt: Vec<f64>,
    pub tic: Vec<f64>,
    /// The rows of `SCAN_COLUMNS` as compact JSON, written as they are.
    pub scans_json: Vec<u8>,
    /// JSON objects for `source` and `run` of the metadata, written as they are.
    pub source_json: String,
    pub run_json: String,
    /// MS1 peaks as `f32` (high-resolution file).
    pub hr1: bool,
    /// Spectra the mzML declares in `<spectrumList count>` (0 when unknown or not an mzML): more than `level.len()` means the file is truncated.
    pub declared: usize,
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct Stats {
    pub scans: usize,
    pub peaks: u64,
    pub sections: usize,
    /// Times the stream was decoded.
    pub passes: usize,
    pub bytes: u64,
    /// Spectra the file declares beyond the ones it holds (a truncated mzML; 0 when the count is not known).
    pub missing: usize,
    /// Spectra it holds that are not whole (`Losses::short`); set by the builders that ask a reader for its losses.
    pub short: usize,
    /// Spectra and chromatograms of an mzML whose own data did not decode (`Losses::damaged`): kept as rows with no points or with the finite points.
    pub damaged: usize,
    /// Chromatograms of an mzML whose own data did not decode.
    pub damaged_traces: usize,
    pub rewidth: usize, // spectra read at the width their bytes prove (`Losses::rewidth`)
}

fn reserve<T>(v: &mut Vec<T>, extra: usize) -> Result<()> {
    v.try_reserve(extra).map_err(|_| Error::memory_budget())
}

mod rounds;
pub use rounds::round_job;
mod runs;
mod start;
use start::start;
#[cfg(test)]
mod tests_start;

mod dense;
use dense::{round_cap, slice_refusal};

/// A pass over the stream: calls the function for every spectrum in file order.
pub type Pass<'a> = dyn FnMut(&mut dyn FnMut(Spectrum)) -> Result<()> + 'a;

/// Builds the index. `pass` decodes the whole stream once per call (it must start from the beginning every time).
/// `nativo`: the rows locate the scans in a vendor file set (`idxread::READER_FLAG`), otherwise in an mzML; both are version 5 (the rows have the fill-time column 23 and the end-time column 24), or 6 when a section shares its peaks (`share`).
#[allow(clippy::indexing_slicing, clippy::cast_possible_truncation)] // the indexes come from the table, checked against `n_scans`
pub fn build(
    table: &ScanTable,
    pass: &mut Pass,
    out: &mut dyn Output,
    budget: usize,
    nativo: bool,
) -> Result<Stats> {
    build_with_spill(table, pass, out, budget, nativo, None, None, None)
}

/// `build` with a scratch file (`mzidx_spill`) for the peaks that do not fit in `budget`: the stream is decoded once whatever its size. `stop` is set
/// when pass 1 fails (a refusal, a bad scan): a pass that can stop reading there (`late::Fermabile`) skips the rest. Indexes come from the table.
#[allow(clippy::indexing_slicing, clippy::cast_possible_truncation)]
#[allow(clippy::too_many_arguments)]
pub fn build_with_spill(
    table: &ScanTable,
    pass: &mut Pass,
    out: &mut dyn Output,
    budget: usize,
    nativo: bool,
    spill: Option<&mut dyn Spill>,
    late_source: Option<&mut dyn FnMut() -> Result<String>>,
    stop: Option<&std::cell::Cell<bool>>,
) -> Result<Stats> {
    let n_scans = table.level.len();
    if table.polarity.len() != n_scans || table.rt.len() != n_scans || table.tic.len() != n_scans {
        return Err(Error::new("err.file.index").with("detail", "scan table"));
    }
    // -- pass 1: count (and keep, while it fits)
    let mut before = First::new(budget, spill);
    before.guess(table.hr1);
    let mut failure: Option<Error> = None;
    {
        let mut on = |sp: Spectrum| {
            if failure.is_some() {
                return;
            }
            let seen = before.visti;
            if seen >= n_scans {
                failure =
                    Some(Error::new("err.file.index").with("detail", "more spectra than scans"));
                return;
            }
            if let Err(e) = before.add(table.level[seen], table.polarity[seen], &sp) {
                failure = Some(e);
                stop.inspect(|s| s.set(true));
            }
        };
        // a pass stopped on purpose ends with an error of its own: the failure that stopped it is the answer
        let read = pass(&mut on);
        failure.map_or(read, Err)?;
    }
    build_after(table, before, pass, out, budget, nativo, late_source, None)
}

/// Builds from an mzML read through `Read + Seek` (the file is read again from its start for every pass).
pub fn build_mzml<R: std::io::Read + Seek>(
    table: &ScanTable,
    src: R,
    out: &mut dyn Output,
    budget: usize,
) -> Result<Stats> {
    build_mzml_spill(table, src, out, budget, None)
}

/// `build_mzml` with a scratch file for the peaks that do not fit in `budget` (the mzML is then decoded once).
pub fn build_mzml_spill<R: std::io::Read + Seek>(
    table: &ScanTable,
    src: R,
    out: &mut dyn Output,
    budget: usize,
    spill: Option<&mut dyn Spill>,
) -> Result<Stats> {
    build_mzml_late(table, src, out, budget, spill, None)
}

/// The same for sample `c` of a vendor file set (vendor-file index): every pass reads the scans of `Lettore::index(c)` in order (`mzidx_lettore`).
pub fn build_reader(
    table: &ScanTable,
    l: &mut dyn crate::readers::Reader,
    c: usize,
    out: &mut dyn Output,
    budget: usize,
) -> Result<Stats> {
    let n = l.index(c)?.len();
    build(
        table,
        &mut |on| (0..n).try_for_each(|k| crate::mzidx_reader::spettro(l, c, k).map(&mut *on)),
        out,
        budget,
        true,
    )
}

/// Convenience for tests and small files: the whole index in memory.
pub fn build_mzml_to_vec(
    table: &ScanTable,
    mzml: &[u8],
    budget: usize,
) -> Result<(Vec<u8>, Stats)> {
    let mut out = Cursor::new(Vec::new());
    let st = build_mzml(table, Cursor::new(mzml), &mut out, budget)?;
    Ok((out.into_inner(), st))
}
