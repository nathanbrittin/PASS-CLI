//! WebAssembly bindings over `pass-core`, used only by `web/js/workers`.
//!
//! The core worker owns a [`Session`] (the loaded run) and one [`View`] plus
//! [`Reduced`] per analysis; [`explore`] reads the unprocessed spectra and
//! [`search`] a spectral library. Score workers are stateless: they call
//! [`score_block`], [`score_tile`] and [`search::search_block`] on packed
//! spectrum blocks.

mod explore;
mod search;

use pass_core::graph::{self, Edge, PairFilter};
use pass_core::input::{ByteSource, CachedSource, CallbackSource, Folder};
use pass_core::preprocess::{self, Dataset, LevelSummary};
use pass_core::raw::RawStore;
use pass_core::repeats;
use pass_core::similarity::{weigh, Scorer, Scratch, Weighted};
use pass_core::tile::{self, ReduceOptions};
use pass_core::{color, export, LevelParams, Metric, NetworkParams, Params, SpectrumMeta, SpectrumSet};
use std::cell::RefCell;
use std::fmt::Display;
use std::io::{self, Read, Seek, SeekFrom};
use std::rc::Rc;
use std::sync::Arc;
use wasm_bindgen::prelude::*;
use wasm_bindgen::JsCast;

#[wasm_bindgen]
extern "C" {
    /// Defined by the worker scripts. A panic aborts as an opaque trap, so this
    /// is the only way its message reaches the caller.
    #[wasm_bindgen(js_name = __passPanic)]
    fn report_panic(message: &str);
}

#[wasm_bindgen(start)]
fn start() {
    std::panic::set_hook(Box::new(|info| {
        console_error_panic_hook::hook(info);
        report_panic(info.payload_as_str().unwrap_or("unknown error"));
    }));
}

fn error(message: impl Display) -> JsError {
    JsError::new(&message.to_string())
}

fn parse_metric(name: &str) -> Result<Metric, JsError> {
    name.parse::<Metric>().map_err(error)
}

#[wasm_bindgen(js_name = defaultParams)]
pub fn default_params() -> Result<String, JsError> {
    serde_json::to_string(&Params::default()).map_err(error)
}

#[wasm_bindgen]
pub fn version() -> String {
    pass_core::VERSION.to_string()
}

#[wasm_bindgen]
pub fn colormaps() -> Vec<String> {
    color::COLORMAPS.iter().map(|name| name.to_string()).collect()
}

/// 768 bytes: 256 RGB entries.
#[wasm_bindgen]
pub fn colormap(name: &str) -> Result<Vec<u8>, JsError> {
    color::lut(name)
        .map(Vec::into_flattened)
        .ok_or_else(|| error(format!("unknown colormap '{name}'")))
}

/// Bytes per block of [`BlockReader`], and the number of blocks it keeps.
const BLOCK_BYTES: u64 = 128 << 10;
const BLOCKS: usize = 32;

/// `Read + Seek` over a JavaScript function `(offset, length)` returning that
/// part of a file as a `Uint8Array`. The last blocks used are kept, as some
/// formats go back and forth between two places of a file.
struct BlockReader {
    read_at: js_sys::Function,
    len: u64,
    position: u64,
    /// `(block number, bytes)`, most recently used last.
    blocks: Vec<(u64, Vec<u8>)>,
}

impl BlockReader {
    fn new(read_at: js_sys::Function, len: f64) -> Self {
        Self {
            read_at,
            len: len as u64,
            position: 0,
            blocks: Vec::new(),
        }
    }

    fn block(&mut self, number: u64) -> io::Result<&[u8]> {
        if let Some(at) = self.blocks.iter().rposition(|b| b.0 == number) {
            self.blocks[at..].rotate_left(1);
        } else {
            let start = number * BLOCK_BYTES;
            let length = BLOCK_BYTES.min(self.len - start);
            let bytes: js_sys::Uint8Array = self
                .read_at
                .call2(&JsValue::NULL, &(start as f64).into(), &(length as f64).into())
                .map_err(thrown)?
                .unchecked_into();
            if u64::from(bytes.length()) != length {
                return Err(io::Error::other("the file changed while it was being read"));
            }
            let mut block = if self.blocks.len() == BLOCKS {
                self.blocks.remove(0).1
            } else {
                Vec::new()
            };
            block.resize(length as usize, 0);
            bytes.copy_to(&mut block);
            self.blocks.push((number, block));
        }
        Ok(&self.blocks[self.blocks.len() - 1].1)
    }
}

impl Read for BlockReader {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if self.position >= self.len {
            return Ok(0);
        }
        let (number, within) = (self.position / BLOCK_BYTES, (self.position % BLOCK_BYTES) as usize);
        let block = &self.block(number)?[within..];
        let n = out.len().min(block.len());
        out[..n].copy_from_slice(&block[..n]);
        self.position += n as u64;
        Ok(n)
    }
}

impl Seek for BlockReader {
    fn seek(&mut self, to: SeekFrom) -> io::Result<u64> {
        let position = match to {
            SeekFrom::Start(at) => Some(at),
            SeekFrom::End(by) => self.len.checked_add_signed(by),
            SeekFrom::Current(by) => self.position.checked_add_signed(by),
        };
        self.position = position.ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "seek before the start"))?;
        Ok(self.position)
    }
}

thread_local! {
    /// The readers of the files of the folder being loaded. A [`ByteSource`]
    /// must be sendable between threads, which a JavaScript function is not,
    /// so it finds its function here instead of holding it.
    static FOLDER: RefCell<Vec<js_sys::Function>> = const { RefCell::new(Vec::new()) };
}

/// The file of `size` bytes read by `FOLDER[index]`.
fn folder_file(index: usize, path: &str, size: u64) -> Arc<dyn ByteSource> {
    let source = CallbackSource::new(path, size, move |offset, out: &mut [u8]| {
        let length = (out.len() as u64).min(size.saturating_sub(offset)) as usize;
        if length == 0 {
            return Ok(0);
        }
        let read = FOLDER.with_borrow(|readers| readers[index].clone());
        let bytes: js_sys::Uint8Array = read
            .call2(&JsValue::NULL, &(offset as f64).into(), &(length as f64).into())
            .map_err(thrown)?
            .unchecked_into();
        if bytes.length() as usize != length {
            return Err(io::Error::other("a file changed while it was being read"));
        }
        bytes.copy_to(&mut out[..length]);
        Ok(length)
    });
    Arc::new(CachedSource::with_defaults(Arc::new(source)))
}

/// What a read function threw.
fn thrown(e: JsValue) -> io::Error {
    let message = e.dyn_ref::<js_sys::Error>().map(|e| String::from(e.message()));
    io::Error::other(message.unwrap_or_else(|| "could not read the file".into()))
}

fn parse_params(json: &str) -> Result<Params, JsError> {
    serde_json::from_str(json).map_err(|e| error(format!("invalid parameters: {e}")))
}

struct Level {
    set: Rc<SpectrumSet>,
    labels: Vec<String>,
    summary: LevelSummary,
}

impl Level {
    fn new(set: SpectrumSet, summary: LevelSummary) -> Self {
        Self {
            labels: export::labels(&set),
            set: Rc::new(set),
            summary,
        }
    }

    fn column<T>(&self, field: impl Fn(&SpectrumMeta) -> T) -> Vec<T> {
        self.set.meta.iter().map(field).collect()
    }
}

/// One loaded run. `level` arguments are 1 or 2.
#[wasm_bindgen]
pub struct Session {
    params: Params,
    levels: [Level; 2],
    warnings: Vec<String>,
    /// Every spectrum of the run, unprocessed.
    raw: RawStore,
    /// Index in `raw` of each spectrum of the MS2 level.
    ms2_ids: Vec<u32>,
}

impl Session {
    fn new(params: Params, (data, raw): (Dataset, RawStore)) -> Self {
        Session {
            params,
            levels: [
                Level::new(data.ms1, data.ms1_summary),
                Level::new(data.ms2, data.ms2_summary),
            ],
            warnings: data.warnings,
            ms2_ids: raw.indices_with_peaks(2),
            raw,
        }
    }

    fn at(&self, level: u8) -> &Level {
        &self.levels[usize::from(level != 1)]
    }
}

#[wasm_bindgen]
impl Session {
    /// `read` and `blank` are functions reading a file of `read_len` and
    /// `blank_len` bytes, see [`BlockReader`].
    pub fn load(
        read: js_sys::Function,
        read_len: f64,
        blank: Option<js_sys::Function>,
        blank_len: f64,
        params_json: &str,
    ) -> Result<Session, JsError> {
        let params = parse_params(params_json)?;
        let blank = blank.map(|read| BlockReader::new(read, blank_len));
        let loaded = preprocess::load_with_raw(BlockReader::new(read, read_len), blank, &params).map_err(error)?;
        Ok(Session::new(params, loaded))
    }

    /// As `load`, for a run that is a folder named `name`. `paths[i]` is the
    /// path below it, with `/`, of a file of `sizes[i]` bytes that
    /// `readers[i]` reads.
    #[wasm_bindgen(js_name = loadFolder)]
    pub fn load_folder(
        name: String,
        paths: Vec<String>,
        sizes: Vec<f64>,
        readers: js_sys::Array,
        blank: Option<js_sys::Function>,
        blank_len: f64,
        params_json: &str,
    ) -> Result<Session, JsError> {
        let params = parse_params(params_json)?;
        let files = paths
            .into_iter()
            .zip(sizes)
            .enumerate()
            .map(|(i, (path, size))| {
                let source = folder_file(i, &path, size as u64);
                (path, source)
            })
            .collect();
        FOLDER.set(readers.iter().map(JsCast::unchecked_into).collect());
        let blank = blank.map(|read| BlockReader::new(read, blank_len));
        let loaded = preprocess::load_with_raw(Folder { name, files }, blank, &params);
        FOLDER.take();
        Ok(Session::new(params, loaded.map_err(error)?))
    }

    #[wasm_bindgen(js_name = paramsJson)]
    pub fn params_json(&self) -> Result<String, JsError> {
        serde_json::to_string_pretty(&self.params).map_err(error)
    }

    pub fn warnings(&self) -> Vec<String> {
        self.warnings.clone()
    }

    pub fn count(&self, level: u8) -> u32 {
        self.at(level).set.len() as u32
    }

    pub fn labels(&self, level: u8) -> Vec<String> {
        self.at(level).labels.clone()
    }

    /// Retention times in minutes.
    pub fn rt(&self, level: u8) -> Vec<f32> {
        self.at(level).column(|m| m.rt_s / 60.0)
    }

    #[wasm_bindgen(js_name = precursorMz)]
    pub fn precursor_mz(&self, level: u8) -> Vec<f32> {
        self.at(level).column(|m| m.precursor_mz)
    }

    pub fn charge(&self, level: u8) -> Vec<u8> {
        self.at(level).column(|m| m.charge)
    }

    pub fn tic(&self, level: u8) -> Vec<f32> {
        self.at(level).column(|m| m.tic)
    }

    pub fn bpi(&self, level: u8) -> Vec<f32> {
        self.at(level).column(|m| m.bpi)
    }

    /// 1 positive, -1 negative, 0 unknown.
    pub fn polarity(&self, level: u8) -> Vec<i8> {
        self.at(level).column(|m| m.polarity)
    }

    /// Peaks kept per spectrum.
    pub fn peaks(&self, level: u8) -> Vec<u32> {
        self.at(level).set.offsets.windows(2).map(|w| w[1] - w[0]).collect()
    }

    /// `[peaksIn, peaksKept, sparseSpectra, centroidedProfile, blankRemoved, backgroundRemoved]`
    pub fn summary(&self, level: u8) -> Vec<f64> {
        let s = &self.at(level).summary;
        vec![
            s.peaks_in as f64,
            s.peaks_kept as f64,
            f64::from(s.sparse_spectra),
            f64::from(s.centroided_profile),
            s.blank_peaks_removed as f64,
            s.background_peaks_removed as f64,
        ]
    }

    /// Canonical metric name, rejecting metrics that do not apply to `level`.
    pub fn metric(&self, level: u8, name: &str) -> Result<String, JsError> {
        let metric = parse_metric(name)?;
        if metric.modified && level == 1 {
            return Err(error("modified metrics need precursor masses and apply to MS2 only"));
        }
        Ok(metric.name().to_string())
    }

    /// The given spectra of a level in display order, for `run` or
    /// `precursor`; `spectra` is ascending. Cluster order comes from
    /// [`Condensed`].
    pub fn order(&self, level: u8, order: &str, spectra: &[u32]) -> Result<Vec<u32>, JsError> {
        let meta = &self.at(level).set.meta;
        let mut permutation = spectra.to_vec();
        if permutation.iter().any(|&i| i as usize >= meta.len()) {
            return Err(error("spectrum index out of range"));
        }
        match order {
            "run" => {}
            "precursor" => permutation.sort_by(|&a, &b| {
                let (a, b) = (&meta[a as usize], &meta[b as usize]);
                a.precursor_mz
                    .total_cmp(&b.precursor_mz)
                    .then(a.rt_s.total_cmp(&b.rt_s))
            }),
            other => {
                return Err(error(format!(
                    "unknown order '{other}'; valid: run, precursor, cluster"
                )))
            }
        }
        Ok(permutation)
    }

    /// The spectra of `permutation`, all of the level or a selection of them,
    /// reordered for display, with what is needed to score them.
    pub fn view(&self, level: u8, metric: &str, permutation: &[u32]) -> Result<View, JsError> {
        let data = self.at(level);
        let n = data.set.len();
        if permutation.len() > n || permutation.iter().any(|&i| i as usize >= n) {
            return Err(error("the display order does not match the loaded spectra"));
        }
        let identity = permutation.len() == n && permutation.iter().enumerate().all(|(i, &p)| i == p as usize);
        Ok(View {
            original: Rc::clone(&data.set),
            ordered: if identity {
                Rc::clone(&data.set)
            } else {
                Rc::new(data.set.select(permutation))
            },
            labels: permutation.iter().map(|&i| data.labels[i as usize].clone()).collect(),
            permutation: permutation.to_vec(),
            metric: parse_metric(metric)?,
            level: self.params.level(level).clone(),
            degree_min_score: self.params.network.min_score,
        })
    }

    /// Position among the MS1 and MS2 spectra of each spectrum of a level.
    pub fn acquisition(&self, level: u8) -> Vec<u32> {
        self.raw.indices_with_peaks(if level == 1 { 1 } else { 2 })
    }

    /// Highest unprocessed intensity of each spectrum of a level. Not `bpi`:
    /// what a file declares can be on another scale than its peaks.
    #[wasm_bindgen(js_name = strongestPeaks)]
    pub fn strongest_peaks(&self, level: u8) -> Vec<f32> {
        self.acquisition(level)
            .into_iter()
            .map(|i| self.raw.peaks(i as usize).1.iter().copied().fold(0.0, f32::max))
            .collect()
    }

    /// Precursor purity of each spectrum of a level, NaN when unknown (always
    /// for MS1), see [`RawStore::purity`].
    pub fn purity(&self, level: u8) -> Vec<f32> {
        if level == 1 {
            return vec![f32::NAN; self.at(1).set.len()];
        }
        self.ms2_ids
            .iter()
            .map(|&i| self.raw.purity(i as usize, self.params.ms1.tolerance))
            .collect()
    }

    /// The MS2 spectra with their repeat scans, at most `rt_window` minutes
    /// apart, grouped. Precursors are compared with the MS1 tolerance, being
    /// measured in MS1 spectra.
    pub fn repeats(&self, rt_window: f32) -> Repeats {
        let tolerance = self.params.ms1.tolerance;
        Repeats {
            repeats: repeats::merge_repeats(&self.at(2).set, self.params.level(2), tolerance, rt_window),
        }
    }
}

/// See [`repeats::Repeats`].
#[wasm_bindgen]
pub struct Repeats {
    repeats: repeats::Repeats,
}

#[wasm_bindgen]
impl Repeats {
    pub fn representatives(&self) -> Vec<u32> {
        self.repeats.representatives.clone()
    }

    pub fn offsets(&self) -> Vec<u32> {
        self.repeats.offsets.clone()
    }

    pub fn members(&self) -> Vec<u32> {
        self.repeats.members.clone()
    }
}

fn reduce_options(
    n: usize,
    overview_px: usize,
    degree_min_score: f32,
    edge_floor: f32,
    edge_top_k: u32,
    edge_min_matched: u32,
    min_matched: u32,
) -> ReduceOptions {
    ReduceOptions {
        n,
        overview_px,
        edge_floor,
        edge_top_k: edge_top_k as usize,
        edge_min_matched,
        degree_min_score,
        min_matched,
    }
}

fn network_params(min_score: f32, min_matched: u32, top_k: u32, max_component: u32) -> NetworkParams {
    NetworkParams {
        min_score,
        min_matched,
        top_k,
        max_component,
    }
}

fn matrix_format(name: &str) -> Result<export::MatrixFormat, JsError> {
    match name {
        "csv" => Ok(export::MatrixFormat::Csv),
        "tsv" => Ok(export::MatrixFormat::Tsv),
        "json" => Ok(export::MatrixFormat::Json),
        other => Err(error(format!("unknown matrix format '{other}'"))),
    }
}

fn written(write: impl FnOnce(&mut Vec<u8>) -> io::Result<()>) -> Result<Vec<u8>, JsError> {
    let mut out = Vec::new();
    write(&mut out).map_err(error)?;
    Ok(out)
}

/// One level in display order. Every index is a display position.
#[wasm_bindgen]
pub struct View {
    original: Rc<SpectrumSet>,
    ordered: Rc<SpectrumSet>,
    permutation: Vec<u32>,
    /// Display order.
    labels: Vec<String>,
    metric: Metric,
    level: LevelParams,
    degree_min_score: f32,
}

impl View {
    fn check(&self, i: u32) -> Result<usize, JsError> {
        let i = i as usize;
        if i < self.ordered.len() {
            Ok(i)
        } else {
            Err(error("spectrum index out of range"))
        }
    }
}

#[wasm_bindgen]
impl View {
    #[wasm_bindgen(js_name = levelJson)]
    pub fn level_json(&self) -> Result<String, JsError> {
        serde_json::to_string(&self.level).map_err(error)
    }

    /// Flat `[start, end, start, end, ...]`.
    pub fn blocks(&self, max_spectra: u32) -> Vec<u32> {
        tile::blocks(&self.ordered, max_spectra.max(1) as usize)
            .into_iter()
            .flat_map(|r| [r.start as u32, r.end as u32])
            .collect()
    }

    #[wasm_bindgen(js_name = blockBytes)]
    pub fn block_bytes(&self, start: u32, end: u32) -> Result<Vec<u8>, JsError> {
        let (start, end) = (start as usize, end as usize);
        if start > end || end > self.ordered.len() {
            return Err(error("spectrum block out of range"));
        }
        Ok(self.ordered.slice(start..end).to_bytes())
    }

    /// The `edge_*` arguments say which candidate network edges to retain and
    /// `min_matched` which pairs count at all, see [`ReduceOptions`]; they must
    /// match those given to [`score_block`].
    pub fn reducer(
        &self,
        overview_px: u32,
        edge_floor: f32,
        edge_top_k: u32,
        edge_min_matched: u32,
        min_matched: u32,
    ) -> Reducer {
        let n = self.ordered.len();
        let non_empty: Vec<bool> = self.ordered.offsets.windows(2).map(|w| w[1] > w[0]).collect();
        let options = reduce_options(
            n,
            overview_px as usize,
            self.degree_min_score,
            edge_floor,
            edge_top_k,
            edge_min_matched,
            min_matched,
        );
        Reducer {
            accumulator: tile::Accumulator::new(options, &non_empty),
            n,
        }
    }

    pub fn pair(&self, i: u32, j: u32) -> Result<Pair, JsError> {
        self.check(i)?;
        self.check(j)?;
        let weighted = weigh(&self.ordered.select(&[i, j]), self.metric, &self.level);
        let scorer = Scorer {
            metric: self.metric,
            tolerance: self.level.tolerance,
        };
        Ok(matched_pair(&scorer, &weighted))
    }

    pub fn label(&self, i: u32) -> Result<String, JsError> {
        Ok(self.labels[self.check(i)?].clone())
    }

    /// Retention time in minutes.
    pub fn rt(&self, i: u32) -> Result<f32, JsError> {
        Ok(self.ordered.meta[self.check(i)?].rt_s / 60.0)
    }

    #[wasm_bindgen(js_name = precursorMz)]
    pub fn precursor_mz(&self, i: u32) -> Result<f32, JsError> {
        Ok(self.ordered.meta[self.check(i)?].precursor_mz)
    }

    pub fn mz(&self, i: u32) -> Result<Vec<f32>, JsError> {
        Ok(self.ordered.peaks(self.check(i)?).0.to_vec())
    }

    pub fn intensity(&self, i: u32) -> Result<Vec<f32>, JsError> {
        Ok(self.ordered.peaks(self.check(i)?).1.to_vec())
    }

    #[wasm_bindgen(js_name = matrixBegin)]
    pub fn matrix_begin(&self, format: &str) -> Result<Vec<u8>, JsError> {
        let format = matrix_format(format)?;
        written(|out| export::matrix_begin(out, format, &self.labels))
    }

    /// `values` holds whole rows starting at `first_row`.
    #[wasm_bindgen(js_name = matrixRows)]
    pub fn matrix_rows(&self, format: &str, first_row: u32, values: &[f32]) -> Result<Vec<u8>, JsError> {
        let format = matrix_format(format)?;
        written(|out| export::matrix_rows(out, format, &self.labels, first_row as usize, values))
    }

    #[wasm_bindgen(js_name = matrixEnd)]
    pub fn matrix_end(&self, format: &str) -> Result<Vec<u8>, JsError> {
        let format = matrix_format(format)?;
        written(|out| export::matrix_end(out, format))
    }

    /// Network edges as `edges-csv` or GraphML.
    #[wasm_bindgen(js_name = edgesExport)]
    pub fn edges_export(
        &self,
        reduced: &Reduced,
        graphml: bool,
        min_score: f32,
        min_matched: u32,
        top_k: u32,
        max_component: u32,
    ) -> Result<Vec<u8>, JsError> {
        let params = network_params(min_score, min_matched, top_k, max_component);
        let mut edges = graph::network(&reduced.candidates, reduced.n, &params);
        // Back to run indices, so node labels match the other exports.
        for e in &mut edges {
            let (a, b) = (self.permutation[e.a as usize], self.permutation[e.b as usize]);
            (e.a, e.b) = (a.min(b), a.max(b));
        }
        edges.sort_unstable_by_key(|e| (e.a, e.b));
        written(|out| {
            if graphml {
                export::graphml(out, &self.original, &edges)
            } else {
                export::edges_csv(out, &self.original, &edges)
            }
        })
    }

    #[wasm_bindgen(js_name = spectraCsv)]
    pub fn spectra_csv(&self) -> Result<Vec<u8>, JsError> {
        written(|out| export::spectra_csv(out, &self.original))
    }
}

#[wasm_bindgen]
pub struct Pair {
    score: f32,
    matched: u32,
    a: Vec<u32>,
    b: Vec<u32>,
    shifted: Vec<u8>,
}

#[wasm_bindgen]
impl Pair {
    pub fn score(&self) -> f32 {
        self.score
    }

    pub fn matched(&self) -> u32 {
        self.matched
    }

    pub fn a(&self) -> Vec<u32> {
        self.a.clone()
    }

    pub fn b(&self) -> Vec<u32> {
        self.b.clone()
    }

    pub fn shifted(&self) -> Vec<u8> {
        self.shifted.clone()
    }
}

/// Score and matched peaks of spectrum 0 of `weighted` against spectrum 1.
fn matched_pair(scorer: &Scorer, weighted: &Weighted) -> Pair {
    let (score, matches) = scorer.matches(weighted, 0, weighted, 1, &mut Scratch::default());
    Pair {
        score: score.value,
        matched: score.matched,
        a: matches.iter().map(|m| m.a).collect(),
        b: matches.iter().map(|m| m.b).collect(),
        shifted: matches.iter().map(|m| u8::from(m.shifted)).collect(),
    }
}

/// Merges the [`score_block`] results of one analysis.
#[wasm_bindgen]
pub struct Reducer {
    accumulator: tile::Accumulator,
    n: usize,
}

#[wasm_bindgen]
impl Reducer {
    pub fn add(&mut self, result: &[u8]) -> Result<(), JsError> {
        let result = tile::BlockResult::from_bytes(result)
            .ok_or_else(|| error("a calculation worker returned malformed data"))?;
        self.accumulator.add(&result);
        Ok(())
    }

    pub fn finish(self) -> Reduced {
        let analysis = self.accumulator.finish();
        Reduced {
            n: self.n,
            overview: analysis.overview,
            candidates: analysis.candidates,
            degree: analysis.degree,
            histogram: analysis.histogram,
        }
    }
}

#[wasm_bindgen]
pub struct Reduced {
    n: usize,
    overview: Vec<f32>,
    candidates: Vec<Edge>,
    degree: Vec<u32>,
    histogram: Vec<u64>,
}

#[wasm_bindgen]
impl Reduced {
    /// Moves the overview out; only the UI needs it.
    #[wasm_bindgen(js_name = takeOverview)]
    pub fn take_overview(&mut self) -> Vec<f32> {
        std::mem::take(&mut self.overview)
    }

    pub fn degree(&self) -> Vec<u32> {
        self.degree.clone()
    }

    pub fn histogram(&self) -> Vec<f64> {
        self.histogram.iter().map(|&count| count as f64).collect()
    }

    pub fn network(&self, min_score: f32, min_matched: u32, top_k: u32, max_component: u32) -> Network {
        let params = network_params(min_score, min_matched, top_k, max_component);
        let edges = graph::network(&self.candidates, self.n, &params);
        Network {
            layout: graph::layout(self.n, &edges),
            edges,
        }
    }

    /// The best retained candidate pairs of `view` passing the filter, see
    /// [`graph::top_pairs`]: four words per pair, the display positions, the
    /// score bits and the matched peaks.
    #[wasm_bindgen(js_name = topPairs)]
    pub fn top_pairs(
        &self,
        view: &View,
        min_score: f32,
        min_matched: u32,
        min_rt_delta: f32,
        min_mz_delta: f32,
        limit: u32,
    ) -> Vec<u32> {
        let filter = PairFilter {
            min_score,
            min_matched,
            min_rt_delta,
            min_mz_delta,
        };
        graph::top_pairs(&self.candidates, &view.ordered.meta, &filter, limit as usize)
            .into_iter()
            .flat_map(|e| [e.a, e.b, e.score.to_bits(), u32::from(e.matched)])
            .collect()
    }
}

#[wasm_bindgen]
pub struct Network {
    layout: graph::Layout,
    edges: Vec<Edge>,
}

#[wasm_bindgen]
impl Network {
    pub fn nodes(&self) -> Vec<u32> {
        self.layout.nodes.clone()
    }

    pub fn x(&self) -> Vec<f32> {
        self.layout.x.clone()
    }

    pub fn y(&self) -> Vec<f32> {
        self.layout.y.clone()
    }

    #[wasm_bindgen(js_name = edgeA)]
    pub fn edge_a(&self) -> Vec<u32> {
        self.edges.iter().map(|e| e.a).collect()
    }

    #[wasm_bindgen(js_name = edgeB)]
    pub fn edge_b(&self) -> Vec<u32> {
        self.edges.iter().map(|e| e.b).collect()
    }

    #[wasm_bindgen(js_name = edgeScore)]
    pub fn edge_score(&self) -> Vec<f32> {
        self.edges.iter().map(|e| e.score).collect()
    }

    #[wasm_bindgen(js_name = edgeMatched)]
    pub fn edge_matched(&self) -> Vec<u16> {
        self.edges.iter().map(|e| e.matched).collect()
    }
}

/// Strict upper triangle of a level's score matrix, filled tile by tile.
#[wasm_bindgen]
pub struct Condensed {
    n: usize,
    values: Vec<f32>,
}

#[wasm_bindgen]
impl Condensed {
    #[wasm_bindgen(constructor)]
    pub fn new(n: u32) -> Result<Condensed, JsError> {
        let n = n as usize;
        if n > graph::MAX_CLUSTER_SPECTRA {
            return Err(error(format!(
                "cluster order is limited to {} spectra and this level has {n}; choose run or precursor order",
                graph::MAX_CLUSTER_SPECTRA
            )));
        }
        Ok(Condensed {
            n,
            values: vec![0.0; n * n.saturating_sub(1) / 2],
        })
    }

    /// `values` is a row-major tile `cols` wide whose top-left cell is `(row, col)`.
    pub fn add(&mut self, row: u32, col: u32, cols: u32, values: &[f32]) {
        let n = self.n;
        for (i, scores) in (row as usize..n).zip(values.chunks_exact(cols.max(1) as usize)) {
            // Offset of (i, i + 1) in the triangle.
            let start = i * (2 * n - i - 1) / 2;
            for (j, &score) in (col as usize..n).zip(scores) {
                if j > i {
                    self.values[start + j - i - 1] = score;
                }
            }
        }
    }

    /// Leaf order of the clustering.
    pub fn order(self) -> Vec<u32> {
        if self.n < 2 {
            (0..self.n as u32).collect()
        } else {
            graph::cluster_order(self.n, &self.values)
        }
    }
}

fn decode(block: &[u8], metric: Metric, level: &LevelParams) -> Result<Weighted, JsError> {
    let set = SpectrumSet::from_bytes(block).ok_or_else(|| error("a calculation worker received malformed data"))?;
    Ok(weigh(&set, metric, level))
}

fn scoring(metric: &str, level_json: &str) -> Result<(Scorer, LevelParams), JsError> {
    let metric = parse_metric(metric)?;
    let level: LevelParams = serde_json::from_str(level_json).map_err(error)?;
    Ok((
        Scorer {
            metric,
            tolerance: level.tolerance,
        },
        level,
    ))
}

/// Reduced scores of block `a` against block `b`; `b` is absent when the two
/// blocks are the same.
#[wasm_bindgen(js_name = scoreBlock)]
#[allow(clippy::too_many_arguments)]
pub fn score_block(
    a: &[u8],
    b: Option<Vec<u8>>,
    a_start: u32,
    b_start: u32,
    metric: &str,
    level_json: &str,
    n: u32,
    overview_px: u32,
    degree_min_score: f32,
    edge_floor: f32,
    edge_top_k: u32,
    edge_min_matched: u32,
    min_matched: u32,
) -> Result<Vec<u8>, JsError> {
    let (scorer, level) = scoring(metric, level_json)?;
    let a = decode(a, scorer.metric, &level)?;
    let b = b.map(|b| decode(&b, scorer.metric, &level)).transpose()?;
    let options = reduce_options(
        n as usize,
        overview_px as usize,
        degree_min_score,
        edge_floor,
        edge_top_k,
        edge_min_matched,
        min_matched,
    );
    let b = b.as_ref().unwrap_or(&a);
    Ok(tile::score_block(&scorer, &a, a_start as usize, b, b_start as usize, &options).to_bytes())
}

/// Scores one block against another as [`score_block`] does, and discards the
/// result: the caller times it to say how long a whole level will take. With
/// `top_n`, only that many peaks per spectrum.
#[wasm_bindgen(js_name = scoreSample)]
pub fn score_sample(a: &[u8], b: &[u8], metric: &str, level_json: &str, top_n: Option<u32>) -> Result<(), JsError> {
    let (scorer, level) = scoring(metric, level_json)?;
    let read = |block: &[u8]| {
        let set =
            SpectrumSet::from_bytes(block).ok_or_else(|| error("a calculation worker received malformed data"))?;
        let set = match top_n {
            Some(n) => set.strongest(n as usize),
            None => set,
        };
        Ok::<_, JsError>(weigh(&set, scorer.metric, &level))
    };
    let (a, b) = (read(a)?, read(b)?);
    let options = reduce_options(a.len() + b.len(), 0, 0.7, 0.5, 10, 6, 6);
    std::hint::black_box(tile::score_block(&scorer, &a, 0, &b, a.len(), &options));
    Ok(())
}

#[wasm_bindgen]
pub struct TileScores {
    tile: tile::Tile,
}

#[wasm_bindgen]
impl TileScores {
    #[wasm_bindgen(js_name = takeValues)]
    pub fn take_values(&mut self) -> Vec<f32> {
        std::mem::take(&mut self.tile.values)
    }

    #[wasm_bindgen(js_name = takeMatched)]
    pub fn take_matched(&mut self) -> Vec<u16> {
        std::mem::take(&mut self.tile.matched)
    }
}

/// Exact scores of every spectrum of `a` against every spectrum of `b`; `b` is
/// absent when the two blocks are the same.
#[wasm_bindgen(js_name = scoreTile)]
pub fn score_tile(a: &[u8], b: Option<Vec<u8>>, metric: &str, level_json: &str) -> Result<TileScores, JsError> {
    let (scorer, level) = scoring(metric, level_json)?;
    let a = decode(a, scorer.metric, &level)?;
    let b = b.map(|b| decode(&b, scorer.metric, &level)).transpose()?;
    Ok(TileScores {
        tile: tile::score_tile(&scorer, &a, b.as_ref().unwrap_or(&a)),
    })
}
