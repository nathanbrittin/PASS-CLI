// Public API between the UI and the WebAssembly workers. All computation happens
// off the main thread and no file content ever leaves the browser.
//
// Index convention: every row/column/node index passed to or returned by
// `tile`, `pair` and `network` is a DISPLAY position of the given Analysis.
// `analysis.permutation[display]` is the index into the LevelInfo arrays.

/**
 * @typedef {Object} Params JSON form of `pass_core::Params`
 *   (crates/pass-core/src/params.rs); field names are identical (snake_case).
 *
 * @typedef {Object} LevelInfo
 * @property {number} n
 * @property {string[]} labels            unique scan labels
 * @property {Float32Array} rt            minutes
 * @property {Float32Array} precursorMz   0 when unknown
 * @property {Uint8Array} charge          0 when unknown
 * @property {Float32Array} tic
 * @property {Float32Array} bpi
 * @property {Int8Array} polarity         1, -1, or 0 when unknown
 * @property {Uint32Array} peaks          peaks kept per spectrum
 * @property {Float32Array} strongest     highest unprocessed intensity in the spectrum itself; the
 *   `bpi` that a file declares can be on another scale
 * @property {Uint32Array} acquisition    position of each spectrum in `Scans`
 * @property {Float32Array} purity        MS2: share of the precursor in the isolation
 *   window of the preceding MS1; NaN when unknown (and always for MS1)
 * @property {{peaksIn:number, peaksKept:number, sparseSpectra:number,
 *   centroidedProfile:number, blankRemoved:number, backgroundRemoved:number}} summary
 *
 * @typedef {Object} Dataset
 * @property {string} fileName
 * @property {{1?: LevelInfo, 2?: LevelInfo}} levels  absent when the run has no such spectra
 * @property {string[]} warnings
 * @property {Run} run
 * @property {string|null} blankName      file name of the blank, if one was used
 *
 * @typedef {Object} Run                  the whole file, before preprocessing
 * @property {number} spectra             MS1 and MS2, including those without peaks
 * @property {number} ms1
 * @property {number} ms2
 * @property {number} rtMin               minutes
 * @property {number} rtMax
 * @property {number} mzMin               0 without peaks
 * @property {number} mzMax
 * @property {'positive'|'negative'|'mixed'|'unknown'} polarity
 * @property {boolean} profile            some spectrum is declared as profile data
 * @property {boolean} lowResolutionMs2   most MS2 spectra were measured by an ion trap
 * @property {string|null} instrument     model named in the file
 * @property {boolean} compressed         the file was gzip-compressed
 *
 * @typedef {Object} Analysis
 * @property {number} id
 * @property {1|2} level
 * @property {string} metric              canonical metric name
 * @property {number} n                   spectra compared (repeat groups when merged)
 * @property {'run'|'precursor'|'cluster'} order
 * @property {Uint32Array} permutation    LevelInfo index per display position
 * @property {number} size                overview side, <= n
 * @property {Float32Array} overview      size*size row-major, max-pooled, display order
 * @property {Uint32Array} degree         per display position: partners scoring >= network min_score
 * @property {Float64Array} histogram     50 equal bins over [0,1] of off-diagonal pair scores
 * @property {number} minMatched          pairs sharing fewer peaks count as 0
 * @property {Uint32Array} members        per display position: spectra it stands for
 *
 * @typedef {Object} PeakList
 * @property {string} label
 * @property {number} rt                  minutes
 * @property {number} precursorMz
 * @property {Float32Array} mz
 * @property {Float32Array} intensity
 *
 * @typedef {Object} Scans  one entry per MS1 and MS2 spectrum
 * @property {Uint8Array} level
 * @property {Float32Array} rt            minutes
 * @property {Float32Array} precursorMz   0 when unknown or MS1
 * @property {Uint8Array} charge          0 when unknown
 * @property {Int8Array} polarity         1, -1, or 0 when unknown
 * @property {Uint32Array} scan           scan number
 * @property {Float32Array} tic
 * @property {Float32Array} bpi
 * @property {Float32Array} bpmz          m/z of the base peak, 0 without peaks
 * @property {Uint32Array} peaks
 * @property {Int32Array} parent          for MS2 the preceding MS1 spectrum, else -1
 *
 * @typedef {Object} Feature              one precursor ion and its MS2 scans
 * @property {number} id
 * @property {number} precursorMz         of `bestScan`
 * @property {number} charge              0 when unknown
 * @property {-1|0|1} polarity
 * @property {number} rtApex              minutes; MS1 apex of the precursor's ion chromatogram,
 *   or the time of `bestScan` when no MS1 spectrum shows the ion
 * @property {number} apexIntensity       0 when no MS1 spectrum shows the ion
 * @property {number|null} blankIntensity apex in the same window of the blank; null without a blank
 * @property {number|null} foldChange     apex over blank, Infinity when absent from the blank
 * @property {Uint32Array} scans          positions in `Scans` of the MS2 scans, ascending
 * @property {number} bestScan            the one of highest TIC
 *
 * @typedef {Object} LibraryHit
 * @property {number} queryIndex          position in `Scans`
 * @property {number} libraryIndex
 * @property {string} name
 * @property {number} score
 * @property {number} matched             matched peaks
 * @property {number} reverseScore        score counting only the query peaks that match the library's
 * @property {number} explained           fraction of the query intensity in matched peaks
 * @property {number} precursorMz         of the query, 0 when unknown
 * @property {number} libraryPrecursorMz  0 when unknown
 * @property {string} adduct              '' when the library has none, as below
 * @property {string} formula
 * @property {string} smiles
 * @property {string} inchikey
 * @property {string} accession           identifier in the source database
 * @property {string} license
 */

/** Largest level that `order: 'cluster'` accepts. */
export const MAX_CLUSTER_SPECTRA = 4000;

/** The comparison keeps candidate pairs from this score up (`EDGE_FLOOR` in workers/core.js). */
export const KEPT_SCORE = 0.5;

/** Canonical metric names; `modified-*` are valid for level 2 only. */
export const METRICS = [
  'cosine', 'weighted-cosine', 'entropy', 'bray-curtis',
  'modified-cosine', 'modified-weighted-cosine', 'modified-entropy', 'modified-bray-curtis',
];

/**
 * URL of a module worker that runs `path`. A worker started from a blob: URL
 * inherits the page's Content Security Policy; one loaded from a file does not.
 */
function workerUrl(path) {
  const script = `import ${JSON.stringify(new URL(path, import.meta.url).href)};`;
  return URL.createObjectURL(new Blob([script], { type: 'text/javascript' }));
}

// One per script for the life of the page, so never revoked.
const CORE_URL = workerUrl('./workers/core.js');
const SCORE_URL = workerUrl('./workers/score.js');

const abortError = () => Object.assign(new Error('The operation was cancelled.'), { name: 'AbortError' });

/** `event` is a worker's error event; it has no message when the script did not load. */
const workerError = (event) =>
  new Error(
    event.message
      ? `The calculation engine stopped unexpectedly: ${event.message}`
      : 'The calculation engine could not be started. Reload the page and try again.',
  );

/** A core worker and the calls waiting on it. */
class CoreWorker {
  /** The library file this worker was last given. */
  library = null;
  #worker = new Worker(CORE_URL, { type: 'module' });
  #calls = new Map();
  #onProgress;

  constructor({ onProgress, onRecycle, onCrash }) {
    this.#onProgress = onProgress;
    this.#worker.onmessage = ({ data }) => {
      if (data.type === 'recycle') onRecycle(this);
      else this.#receive(data);
    };
    this.#worker.onerror = (event) => {
      event.preventDefault();
      onCrash(this, workerError(event));
    };
  }

  post(message, transfer = []) {
    this.#worker.postMessage(message, transfer);
  }

  call(id, method, args, write) {
    return new Promise((resolve, reject) => {
      this.#calls.set(id, { method, resolve, reject, write });
      try {
        this.post({ type: 'call', id, method, args });
      } catch (error) {
        this.#calls.delete(id);
        reject(error);
      }
    });
  }

  /** Abort the pending calls of the given methods. @returns {boolean} whether there were any */
  abort(methods) {
    let aborted = false;
    for (const [id, call] of this.#calls) {
      if (!methods.includes(call.method)) continue;
      this.#calls.delete(id);
      this.post({ type: 'abort', id });
      call.reject(abortError());
      aborted = true;
    }
    return aborted;
  }

  close(error) {
    this.#worker.terminate();
    for (const call of this.#calls.values()) call.reject(error);
    this.#calls.clear();
  }

  #receive(message) {
    const call = this.#calls.get(message.id);
    if (!call) return; // Already cancelled.
    switch (message.type) {
      case 'progress':
        this.#onProgress({ stage: message.stage, done: message.done, total: message.total });
        break;
      case 'chunk':
        this.#write(message.id, call, message.bytes);
        break;
      case 'result':
        this.#calls.delete(message.id);
        call.resolve(message.value);
        break;
      case 'error':
        this.#calls.delete(message.id);
        call.reject(Object.assign(new Error(message.message), { name: message.name }));
        break;
    }
  }

  async #write(id, call, bytes) {
    try {
      await call.write(bytes);
      if (this.#calls.has(id)) this.post({ type: 'ack', id });
    } catch (error) {
      if (!this.#calls.delete(id)) return;
      this.post({ type: 'abort', id });
      call.reject(error);
    }
  }
}

export class Engine {
  #onProgress;
  #scorerCount;
  #nextId = 1;
  #disposed = false;
  /** Answers calls that need no dataset. */
  #utility = null;
  /** Holds the loaded dataset. */
  #core = null;
  /** Is reading the next dataset. */
  #loader = null;
  /** Score workers connected to `#core`. */
  #scorers = null;
  /** The library file in use; each core reads it when first needed. */
  #library = null;

  /**
   * @param {{onProgress?: (p: {stage: 'read'|'score'|'cluster'|'export'|'search', done: number, total: number}) => void,
   *   workers?: number}} [options]  `total` is 0 when unknown.
   */
  constructor(options = {}) {
    this.#onProgress = options.onProgress ?? (() => {});
    const wanted = options.workers ?? Math.min((navigator.hardwareConcurrency || 2) - 1, 8);
    this.#scorerCount = Math.max(1, Math.floor(wanted) || 1);
  }

  /** @returns {Promise<Params>} defaults from the Rust core */
  defaultParams() {
    return this.#query('defaultParams', {});
  }

  /** @returns {Promise<string[]>} colormap names, default first */
  colormaps() {
    return this.#query('colormaps', {});
  }

  /** @returns {Promise<Uint8Array>} 768 bytes: 256 RGB entries, low to high */
  colormap(name) {
    return this.#query('colormap', { name });
  }

  /**
   * Parse and preprocess a run in any format of RUN_FILE. Replaces any loaded dataset
   * once it succeeds; a failed or cancelled load keeps the previous one.
   * Any running load, analyze, export or library operation is cancelled first.
   * Rejects with a user-readable Error message for bad files or parameters.
   * @param {File} file
   * @param {{params: Params, blank?: File}} options
   * @returns {Promise<Dataset>}
   */
  async load(file, { params, blank } = {}) {
    this.#checkAlive();
    this.cancel();
    // A fresh worker per file: WebAssembly memory never shrinks.
    const loader = this.#createCore();
    this.#loader = loader;
    let dataset;
    try {
      const args = { file, blank, paramsJson: JSON.stringify(params ?? {}) };
      dataset = await loader.call(this.#nextId++, 'load', args);
    } catch (error) {
      if (this.#loader === loader) this.#loader = null;
      loader.close(error);
      throw error;
    }
    this.#loader = null;
    this.#stopScorers();
    this.#core?.close(abortError());
    this.#core = loader;
    return { fileName: file.name, blankName: blank?.name ?? null, ...dataset };
  }

  /**
   * Score all pairs of one level. `maxSize` bounds the overview side. Pairs
   * sharing fewer than `minMatched` peaks count as 0 in the overview, histogram
   * and candidate pairs, but not in `tile`, `pair` or matrix exports.
   * `mergeRepeats` (MS2 only) compares one spectrum per group of repeat scans:
   * same polarity and charge, precursor within the MS1 tolerance, at most
   * `mergeRtWindow` minutes apart and a cosine of at least 0.9 with the group's
   * highest-TIC scan. The two most recently used analyses stay usable.
   * @param {{level: 1|2, metric: string, order?: 'run'|'precursor'|'cluster', maxSize?: number,
   *   minMatched?: number, mergeRepeats?: boolean, mergeRtWindow?: number}} request
   * @returns {Promise<Analysis>}
   */
  async analyze({ level, metric, order = 'run', maxSize, minMatched = 0, mergeRepeats = false, mergeRtWindow = 0.5 }) {
    const core = this.#requireCore();
    this.#startScorers();
    const id = this.#nextId++;
    const result = await core.call(id, 'analyze', {
      analysisId: id, level, metric, order, maxSize, minMatched, mergeRepeats, mergeRtWindow,
    });
    return { id, ...result };
  }

  /**
   * Seconds `analyze` of the same request will take: first with all peaks, then
   * with each of the `topN` strongest peaks per spectrum.
   */
  async estimate({ level, metric, order = 'run', mergeRepeats = false, mergeRtWindow = 0.5 }, topN) {
    const core = this.#requireCore();
    this.#startScorers();
    return core.call(this.#nextId++, 'estimate', { level, metric, order, mergeRepeats, mergeRtWindow, topN });
  }

  /**
   * The spectra behind one display position: its whole repeat group, or just
   * the one spectrum when repeats were not merged.
   * @param {Analysis} analysis
   * @returns {Promise<Uint32Array>} LevelInfo indices, ascending
   */
  async members(analysis, display) {
    return this.#requireCore().call(this.#nextId++, 'members', { analysisId: analysis.id, display });
  }

  /**
   * The best pairs among the candidates an analysis retains (see `network`),
   * highest score first.
   * @param {Analysis} analysis
   * @param {{minScore?: number, minMatched?: number, minRtDelta?: number, minMzDelta?: number,
   *   limit?: number}} [filter]  `minRtDelta` in minutes; `minMzDelta` above 0
   *   also drops pairs with an unknown precursor
   * @returns {Promise<{a: number, b: number, score: number, matched: number}[]>}  a/b are display positions
   */
  async topPairs(analysis, { minScore = 0, minMatched = 0, minRtDelta = 0, minMzDelta = 0, limit = 100 } = {}) {
    const filter = { minScore, minMatched, minRtDelta, minMzDelta, limit };
    return this.#requireCore().call(this.#nextId++, 'topPairs', { analysisId: analysis.id, filter });
  }

  /**
   * MS2 spectra whose unprocessed peaks contain every fragment and every
   * neutral loss (a peak at precursor m/z minus the loss), and whose precursor
   * matches `precursor` if given. m/z tolerance `max(da, mz * ppm * 1e-6)`.
   * @param {{fragments?: number[], losses?: number[], precursor?: number|null, da?: number, ppm?: number,
   *   minRelative?: number}} query  `minRelative`: smallest peak counted, as a fraction of the base peak
   * @returns {Promise<Uint32Array>} positions in `Scans`, ascending
   */
  async findSpectra({ fragments = [], losses = [], precursor = null, da = 0, ppm = 0, minRelative = 0 }) {
    const query = { fragments, losses, precursor, da, ppm, minRelative };
    return this.#requireCore().call(this.#nextId++, 'findSpectra', query);
  }

  /**
   * Exact scores for a window, row-major. `rows * cols` must be <= 4_000_000.
   * @param {Analysis} analysis
   * @param {{row: number, col: number, rows: number, cols: number}} window
   * @returns {Promise<{values: Float32Array, matched: Uint16Array}>}
   */
  async tile(analysis, { row, col, rows, cols }) {
    const core = this.#requireCore();
    this.#startScorers();
    return core.call(this.#nextId++, 'tile', { analysisId: analysis.id, row, col, rows, cols });
  }

  /**
   * @param {Analysis} analysis
   * @returns {Promise<{score: number, matched: number, a: PeakList, b: PeakList,
   *   matches: {a: number, b: number, shifted: boolean}[]}>}  match indices are into a.mz / b.mz
   */
  async pair(analysis, i, j) {
    return this.#requireCore().call(this.#nextId++, 'pair', { analysisId: analysis.id, i, j });
  }

  /**
   * Network edges under the given thresholds. An analysis retains candidate
   * edges for the loaded `params.network.min_matched`, scores down to the lower
   * of 0.5 and its `min_score`, and at least 50 neighbours per spectrum (more if
   * its `top_k` is larger). Thresholds beyond those (a different minMatched, a
   * lower minScore or a larger topK) score the level again first, reporting
   * progress with stage 'score'; `cancel()` then rejects with an 'AbortError'.
   * @param {Analysis} analysis
   * @param {{minScore: number, minMatched: number, topK: number, maxComponent: number}} thresholds
   * @returns {Promise<{nodes: Uint32Array, x: Float32Array, y: Float32Array,
   *   edges: {a: number, b: number, score: number, matched: number}[]}>}
   *   x/y are in [0,1] and parallel to `nodes`.
   */
  async network(analysis, thresholds) {
    const core = this.#requireCore();
    this.#startScorers();
    return core.call(this.#nextId++, 'network', { analysisId: analysis.id, thresholds });
  }

  /**
   * Stream a text export; `write` is awaited for backpressure. `edges-csv` and
   * `graphml` use `thresholds`, rescoring as `network` does. `params-json` is
   * the analysis record: software, version, input and blank file names, level,
   * metric, order, and the parameters with `network` replaced by `thresholds`.
   * @param {Analysis} analysis
   * @param {'matrix-csv'|'matrix-tsv'|'matrix-json'|'edges-csv'|'graphml'|'spectra-csv'|'params-json'} kind
   * @param {(chunk: Uint8Array) => Promise<void>} write
   * @param {{minScore: number, minMatched: number, topK: number, maxComponent: number}} [thresholds]
   */
  async export(analysis, kind, write, thresholds) {
    const core = this.#requireCore();
    this.#startScorers();
    await core.call(this.#nextId++, 'export', { analysisId: analysis.id, kind, thresholds }, write);
  }

  /** Approximate size of an export, for warning the user. */
  estimateExportBytes(analysis, kind) {
    const { n, degree } = analysis;
    let links = 0;
    for (const partners of degree) links += partners;
    // Mutual top-10 (the default) leaves at most 5 edges per node.
    const edges = Math.min(links / 2, n * 5);
    switch (kind) {
      case 'matrix-csv':
      case 'matrix-tsv':
        return n * n * 7 + n * 16;
      case 'matrix-json':
        return n * n * 7 + n * 14;
      case 'edges-csv':
        return 64 + edges * 45;
      case 'graphml':
        // Only linked spectra become nodes.
        return 1024 + Math.min(n, 2 * edges) * 220 + edges * 170;
      case 'spectra-csv':
        return 80 + n * 70;
      case 'params-json':
        return 1200;
      default:
        return 0;
    }
  }

  /**
   * Every MS1 and MS2 spectrum of the run, unprocessed, in acquisition order,
   * including those without peaks. Positions in these arrays are the `index`
   * of `rawSpectrum` and `xic`, and the `queryIndex` of library hits.
   * @returns {Promise<Scans>}
   */
  async scans() {
    return this.#requireCore().call(this.#nextId++, 'scans', {});
  }

  /**
   * The peaks of one spectrum as read from the file.
   * @returns {Promise<{mz: Float32Array, intensity: Float32Array, profile: boolean}>}
   */
  async rawSpectrum(index) {
    return this.#requireCore().call(this.#nextId++, 'rawSpectrum', { index });
  }

  /**
   * Extracted ion chromatogram over the MS1 spectra: intensity summed within
   * `max(da, mz * ppm * 1e-6)`, 0 where the ion is absent.
   * @param {{mz: number, da?: number, ppm?: number, polarity?: -1|0|1}} request  polarity 0 = all
   * @returns {Promise<{index: Uint32Array, rt: Float32Array, intensity: Float32Array}>}
   */
  async xic({ mz, da = 0, ppm = 0, polarity = 0 }) {
    return this.#requireCore().call(this.#nextId++, 'xic', { mz, da, ppm, polarity });
  }

  /**
   * The MS2 scans grouped by ion: same polarity and charge, precursor within
   * the MS1 tolerance, each at most `rtWindow` minutes after the one before.
   * Ordered by apex retention time, then precursor m/z.
   * @param {{rtWindow?: number}} [request]
   * @returns {Promise<{features: Feature[]}>}
   */
  async features({ rtWindow = 1 } = {}) {
    return this.#requireCore().call(this.#nextId++, 'features', { rtWindow });
  }

  /**
   * Ions compared by their averaged MS2 spectra, and when they elute. Each ion
   * is a `Feature` with the minutes `from` and `to` that it spans, and the
   * `width` in minutes for which it stays without interruption. `matches` holds
   * the pairs of ions, as places in `ions`, scoring at least 0.5 and sharing at
   * least `minMatched` peaks, best first. Reports progress with stage 'score';
   * `cancel()` rejects it with an 'AbortError'.
   * @param {{metric: string, minMatched?: number, rtWindow?: number}} request
   * @returns {Promise<{metric: string, minMatched: number, ions: (Feature & {from: number, to: number, width: number})[],
   *   matches: {a: number, b: number, score: number, matched: number}[]}>}
   */
  async elution({ metric, minMatched = 0, rtWindow = 1 }) {
    const core = this.#requireCore();
    this.#startScorers();
    return core.call(this.#nextId++, 'elution', { metric, minMatched, rtWindow });
  }

  /** The averaged spectra of two ions of the latest `elution`, as `pair` gives those of an analysis. */
  async elutionPair(i, j) {
    return this.#requireCore().call(this.#nextId++, 'elutionPair', { i, j });
  }

  /**
   * Read an .msp or .mgf library. It replaces any loaded library once it
   * succeeds, prepared with the MS2 parameters of the loaded run, and stays
   * usable after another file is loaded. Progress is reported as stage 'read'.
   * @param {File} file
   * @returns {Promise<{name: string, entries: number, skipped: number}>}
   *   `skipped` counts malformed entries.
   */
  async loadLibrary(file) {
    this.#checkAlive();
    // Without a run the file is only checked; it is read again when searched.
    const core = this.#core ?? (this.#utility ??= this.#createCore());
    let info;
    try {
      info = await core.call(this.#nextId++, 'loadLibrary', { file });
    } catch (error) {
      // The worker may hold either library now; read the current one again before use.
      core.library = null;
      throw error;
    }
    this.#library = file;
    core.library = file;
    return info;
  }

  /**
   * Search the MS2 spectra that have peaks against the library, with progress
   * stage 'search'. `cosine` and `entropy` compare entries within the precursor
   * tolerance and of compatible ion mode; `modified-*` compare all (analog
   * search).
   * @param {{metric: 'cosine'|'entropy'|'modified-cosine'|'modified-entropy', precursorDa: number,
   *   precursorPpm: number, minScore: number, minMatched: number, topK: number}} options
   * @returns {Promise<{hits: LibraryHit[], queries: number}>}  hits by query, best first;
   *   `queries` is the number of spectra searched.
   */
  async searchLibrary(options) {
    const core = this.#requireCore();
    await this.#ensureLibrary(core);
    this.#startScorers();
    return core.call(this.#nextId++, 'searchLibrary', { options });
  }

  /**
   * The peak matching behind a hit: `a` is the query, `b` the library entry.
   * @returns {ReturnType<Engine['pair']>}
   */
  async libraryMatch(queryIndex, libraryIndex, metric) {
    const core = this.#requireCore();
    await this.#ensureLibrary(core);
    return core.call(this.#nextId++, 'libraryMatch', { queryIndex, libraryIndex, metric });
  }

  /**
   * Abort the running load, analyze, network, export, library load or search;
   * its promise rejects with an error named 'AbortError'.
   * Cancelling all but a load keeps the dataset.
   */
  cancel() {
    this.#loader?.close(abortError());
    this.#loader = null;
    this.#utility?.abort(['loadLibrary']);
    const cancellable = ['analyze', 'estimate', 'elution', 'network', 'export', 'loadLibrary', 'searchLibrary'];
    if (this.#core?.abort(cancellable) && this.#scorers) {
      // Only termination stops a worker mid-computation. Replace them at once:
      // a pending tile call still needs workers.
      this.#stopScorers();
      this.#startScorers();
    }
  }

  dispose() {
    this.#disposed = true;
    this.#stopScorers();
    for (const worker of [this.#core, this.#loader, this.#utility]) worker?.close(abortError());
    this.#core = this.#loader = this.#utility = null;
  }

  #checkAlive() {
    if (this.#disposed) throw new Error('The engine has been shut down.');
  }

  /** Give `core` the library, which a core newer than `loadLibrary` has not read. */
  async #ensureLibrary(core) {
    const file = this.#library;
    if (!file) throw new Error('No spectral library is loaded.');
    if (core.library === file) return;
    await core.call(this.#nextId++, 'loadLibrary', { file });
    core.library = file;
  }

  #requireCore() {
    this.#checkAlive();
    if (!this.#core) throw new Error('No file is loaded.');
    return this.#core;
  }

  async #query(method, args) {
    this.#checkAlive();
    this.#utility ??= this.#createCore();
    return this.#utility.call(this.#nextId++, method, args);
  }

  #createCore() {
    return new CoreWorker({
      onProgress: this.#onProgress,
      // A score worker's WebAssembly instance trapped.
      onRecycle: (core) => {
        if (core !== this.#core || !this.#scorers) return;
        this.#stopScorers();
        this.#startScorers();
      },
      onCrash: (core, error) => {
        core.close(error);
        if (core === this.#utility) this.#utility = null;
        if (core === this.#loader) this.#loader = null;
        if (core === this.#core) {
          this.#core = null;
          this.#stopScorers();
        }
      },
    });
  }

  #startScorers() {
    if (this.#scorers) return;
    const core = this.#core;
    const scorers = [];
    const ports = [];
    for (let i = 0; i < this.#scorerCount; i++) {
      const worker = new Worker(SCORE_URL, { type: 'module' });
      const channel = new MessageChannel();
      worker.onerror = (event) => {
        event.preventDefault();
        if (this.#scorers !== scorers) return;
        // Fail what is waiting; the next call starts new workers.
        this.#stopScorers();
        core.post({ type: 'ports', ports: [], failure: workerError(event).message });
      };
      worker.postMessage({ port: channel.port1 }, [channel.port1]);
      scorers.push(worker);
      ports.push(channel.port2);
    }
    this.#scorers = scorers;
    core.post({ type: 'ports', ports }, ports);
  }

  #stopScorers() {
    for (const worker of this.#scorers ?? []) worker.terminate();
    this.#scorers = null;
  }
}
