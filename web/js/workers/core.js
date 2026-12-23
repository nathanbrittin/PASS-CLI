// Core worker: reads the file, holds the dataset and its analyses, and reduces
// what the score workers compute. Spoken to only by ../engine.js.

import { ready, wasm, describeError } from './wasm.js';
import { Pool } from './pool.js';

const CHUNK_BYTES = 4 << 20;
/** Analyses kept; the least recently used is dropped beyond this. The UI needs the latest and the one before. */
const MAX_ANALYSES = 2;
const MAX_TILE_CELLS = 4_000_000;
/** Spectra per block in tiles and exports. */
const TILE_BLOCK = 512;
const MATRIX_KINDS = { 'matrix-csv': 'csv', 'matrix-tsv': 'tsv', 'matrix-json': 'json' };
/**
 * Candidate network edges retained per analysis: at least those scoring this
 * much, and at least this many per spectrum. Thresholds beyond them rescore.
 */
const EDGE_FLOOR = 0.5;
const EDGE_TOP_K = 50;
/** Library hits per chunk of a CSV export. */
const EXPORT_HITS = 2000;

let session = null;
/** `params.network` of the loaded dataset. */
let networkDefaults = null;
/** `{input, blank}` file names of the loaded dataset. */
let inputNames = null;
/** The prepared spectral library, and the hits of the last search against one. */
let library = null;
let hits = null;
const analyses = new Map();
const operations = new Map();
const pool = new Pool(() => self.postMessage({ type: 'recycle' }));

const abortError = () => Object.assign(new Error('Cancelled.'), { name: 'AbortError' });

/** Jobs one operation keeps outstanding. */
const lanes = () => Math.max(16, pool.size * 2);

/** One call from the engine. */
class Operation {
  error = null;
  #waiter = null;
  #reported = 0;

  constructor(id) {
    this.id = id;
  }

  check() {
    if (this.error) throw this.error;
  }

  abort(error) {
    if (this.error) return;
    this.error = error;
    pool.drop(this);
    this.#waiter?.reject(error);
    this.#waiter = null;
  }

  progress(stage, done, total) {
    const now = performance.now();
    if (this.error || (done < total && now - this.#reported < 50)) return;
    this.#reported = now;
    self.postMessage({ type: 'progress', id: this.id, stage, done, total });
  }

  /** Send an export chunk; resolves once the main thread has written it. */
  emit(bytes) {
    this.check();
    if (!bytes.length) return Promise.resolve();
    return new Promise((resolve, reject) => {
      this.#waiter = { resolve, reject };
      self.postMessage({ type: 'chunk', id: this.id, bytes }, [bytes.buffer]);
    });
  }

  written() {
    this.#waiter?.resolve();
    this.#waiter = null;
  }
}

/** Free a wasm object. One that was in use when a trap hit cannot be freed. */
function release(object) {
  try {
    object.free();
  } catch {
    // Leaked; the error that caused this is already being reported.
  }
}

function dataset() {
  if (!session) throw new Error('No file is loaded.');
  return session;
}

function analysis(id) {
  const entry = analyses.get(id);
  if (!entry) throw new Error('This analysis is no longer available. Run it again.');
  analyses.delete(id);
  analyses.set(id, entry);
  return entry;
}

function evictAnalyses() {
  for (const [id, entry] of analyses) {
    if (analyses.size < MAX_ANALYSES) return;
    if (entry.users) continue;
    release(entry.view);
    release(entry.reduced);
    analyses.delete(id);
  }
}

// ---- Scoring -------------------------------------------------------------

/** Small enough for steady progress, large enough that transfer costs stay negligible. */
const blockSize = (n) => Math.min(512, Math.max(16, Math.ceil(n / 24)));

function blockList(view, size) {
  const bounds = view.blocks(size);
  return Array.from({ length: bounds.length / 2 }, (_, i) => [bounds[2 * i], bounds[2 * i + 1]]);
}

function blockPairs(blocks) {
  const pairs = [];
  for (let i = 0; i < blocks.length; i++) {
    for (let j = i; j < blocks.length; j++) pairs.push([blocks[i], blocks[j]]);
  }
  return pairs;
}

/** Unordered spectrum pairs, self included, that a block pair covers. */
function pairCount([a0, a1], [b0, b1]) {
  return a0 === b0 ? ((a1 - a0) * (a1 - a0 + 1)) / 2 : (a1 - a0) * (b1 - b0);
}

/** The packed blocks of a job; `b` is null when both ranges are the same. */
function packBlocks(view, [a0, a1], [b0, b1]) {
  const a = view.blockBytes(a0, a1);
  const b = a0 === b0 && a1 === b1 ? null : view.blockBytes(b0, b1);
  return { a, b, transfer: b ? [a.buffer, b.buffer] : [a.buffer] };
}

function tileJob(view, metric, level, rows, cols) {
  return () => {
    const { a, b, transfer } = packBlocks(view, rows, cols);
    return { message: { kind: 'tile', a, b, metric, level }, transfer };
  };
}

/** Copy a tile `width` cells wide into a matrix `stride` cells wide. */
function place(target, stride, row, col, source, width) {
  for (let i = 0, r = row; i < source.length; i += width, r++) {
    target.set(source.subarray(i, i + width), r * stride + col);
  }
}

/** Run jobs 0..count, `consume`-ing results in the order they finish. */
async function forEachJob(op, count, submit, consume) {
  let next = 0;
  const lane = async () => {
    while (next < count) {
      const index = next++;
      const value = await submit(index);
      op.check();
      consume(index, value);
    }
  };
  try {
    await Promise.all(Array.from({ length: Math.min(count, lanes()) }, lane));
  } catch (error) {
    op.abort(error);
    throw error;
  }
}

async function clusterOrder(op, level, metric) {
  const run = dataset();
  const n = run.count(level);
  // Rejects levels that are too large to cluster.
  const condensed = new wasm.Condensed(n);
  let view = null;
  try {
    view = run.view(level, metric, run.order(level, 'run'));
    const params = view.levelJson();
    const pairs = blockPairs(blockList(view, blockSize(n)));
    const total = (n * (n + 1)) / 2;
    let done = 0;
    await forEachJob(
      op,
      pairs.length,
      (i) => pool.run(op, tileJob(view, metric, params, ...pairs[i])),
      (i, tile) => {
        const [rows, cols] = pairs[i];
        condensed.add(rows[0], cols[0], cols[1] - cols[0], tile.values);
        done += pairCount(rows, cols);
        op.progress('cluster', done, total);
      },
    );
  } catch (error) {
    release(condensed);
    throw error;
  } finally {
    if (view) release(view);
  }
  return condensed.order();
}

/** Score every pair of `view`, retaining the candidate edges that `coverage` describes. */
async function scoreLevel(op, view, metric, n, overviewPx, { floor, topK, minMatched }) {
  const level = view.levelJson();
  const pairs = blockPairs(blockList(view, blockSize(n)));
  const degreeMinScore = networkDefaults.min_score;
  const total = (n * (n + 1)) / 2;
  let done = 0;
  const reducer = view.reducer(overviewPx, floor, topK, minMatched);
  try {
    await forEachJob(
      op,
      pairs.length,
      (i) => {
        const [rows, cols] = pairs[i];
        return pool.run(op, () => {
          const { a, b, transfer } = packBlocks(view, rows, cols);
          const message = {
            kind: 'block', a, b, aStart: rows[0], bStart: cols[0], metric, level, n, overviewPx, degreeMinScore,
            floor, topK, minMatched,
          };
          return { message, transfer };
        });
      },
      (i, result) => {
        reducer.add(result);
        done += pairCount(...pairs[i]);
        op.progress('score', done, total);
      },
    );
  } catch (error) {
    release(reducer);
    throw error;
  }
  return reducer.finish();
}

/**
 * Return `use(reduced)` for candidate edges that cover the thresholds, scoring
 * the level again if the retained ones do not.
 */
async function withCandidates(op, entry, { minScore, minMatched, topK }, use) {
  const held = entry.coverage;
  if (minScore >= held.floor && topK <= held.topK && minMatched === held.minMatched) return use(entry.reduced);

  const coverage = { floor: Math.min(held.floor, minScore), topK: Math.max(held.topK, topK), minMatched };
  entry.users++;
  try {
    // Without an overview: only the candidates are new.
    const reduced = await scoreLevel(op, entry.view, entry.metric, entry.n, 0, coverage);
    release(entry.reduced);
    Object.assign(entry, { reduced, coverage });
    return use(reduced);
  } finally {
    entry.users--;
  }
}

// ---- Export --------------------------------------------------------------

async function exportMatrix(op, { view, n, metric, level }, format) {
  const columns = blockList(view, TILE_BLOCK);
  // At least 128 rows (15 MB of scores at 30,000 spectra), so that large levels do not need a job per few rows.
  const height = Math.max(128, Math.min(256, Math.floor(262144 / n)));
  const chunks = Math.ceil(n / height);
  // Enough row chunks in flight to keep every score worker busy.
  const ahead = Math.ceil(lanes() / columns.length) + 1;
  // Column blocks are packed once; each job transfers a copy.
  const packedColumns = [];

  const computeRows = async (index) => {
    const rows = [index * height, Math.min(n, (index + 1) * height)];
    const values = new Float32Array((rows[1] - rows[0]) * n);
    let packedRows = null;
    await Promise.all(
      columns.map(async (cols, k) => {
        const tile = await pool.run(op, () => {
          const a = (packedRows ??= view.blockBytes(...rows)).slice();
          const b = (packedColumns[k] ??= view.blockBytes(...cols)).slice();
          return { message: { kind: 'tile', a, b, metric, level }, transfer: [a.buffer, b.buffer] };
        });
        place(values, n, 0, cols[0], tile.values, cols[1] - cols[0]);
      }),
    );
    return { rows, values };
  };

  await op.emit(view.matrixBegin(format));
  const pending = [];
  let next = 0;
  for (let written = 0; written < chunks; written++) {
    while (next < chunks && pending.length < ahead) {
      const chunk = computeRows(next++);
      // Awaited in order below; this only marks an early failure as handled.
      chunk.catch(() => {});
      pending.push(chunk);
    }
    const { rows, values } = await pending.shift();
    await op.emit(view.matrixRows(format, rows[0], values));
    op.progress('export', rows[1], n);
  }
  await op.emit(view.matrixEnd(format));
}

/** A count as the wasm calls accept it. */
const toCount = (value) => Math.min(Math.max(Math.round(value) || 0, 0), 0xffffffff);

/** The thresholds asked for, or else the loaded run's, as numbers the wasm calls accept. */
function completeThresholds(thresholds) {
  const { minScore, minMatched, topK, maxComponent } = thresholds ?? {
    minScore: networkDefaults.min_score,
    minMatched: networkDefaults.min_matched,
    topK: networkDefaults.top_k,
    maxComponent: networkDefaults.max_component,
  };
  return {
    minScore: Number(minScore) || 0,
    minMatched: toCount(minMatched),
    topK: toCount(topK),
    maxComponent: toCount(maxComponent),
  };
}

const thresholdArgs = ({ minScore, minMatched, topK, maxComponent }) => [minScore, minMatched, topK, maxComponent];

/** The JSON record of how the results of an analysis were obtained. */
function analysisRecord({ msLevel, metric, order }, { minScore, minMatched, topK, maxComponent }) {
  const params = JSON.parse(dataset().paramsJson());
  params.network = { min_score: minScore, min_matched: minMatched, top_k: topK, max_component: maxComponent };
  const record = { software: 'PASS', version: wasm.version(), ...inputNames, level: msLevel, metric, order, params };
  return new TextEncoder().encode(`${JSON.stringify(record, null, 2)}\n`);
}

async function textExport(op, entry, kind, thresholds) {
  switch (kind) {
    case 'edges-csv':
    case 'graphml': {
      const chosen = completeThresholds(thresholds);
      return withCandidates(op, entry, chosen, (reduced) =>
        entry.view.edgesExport(reduced, kind === 'graphml', ...thresholdArgs(chosen)),
      );
    }
    case 'spectra-csv':
      return entry.view.spectraCsv();
    case 'params-json':
      return analysisRecord(entry, completeThresholds(thresholds));
    default:
      throw new Error(`Unknown export kind '${kind}'.`);
  }
}

// ---- Methods -------------------------------------------------------------

/** Reads a Blob synchronously, a chunk per call; an empty array marks the end. */
function chunkReader(file, onBytes) {
  const reader = new FileReaderSync();
  let offset = 0;
  return () => {
    let bytes;
    try {
      bytes = new Uint8Array(reader.readAsArrayBuffer(file.slice(offset, offset + CHUNK_BYTES)));
    } catch {
      throw new Error(`could not read ${file.name}; it may have been moved or changed since it was selected`);
    }
    offset += bytes.length;
    onBytes(bytes.length);
    return bytes;
  };
}

function levelInfo(run, level, n) {
  const [peaksIn, peaksKept, sparseSpectra, centroidedProfile, blankRemoved, backgroundRemoved] = run.summary(level);
  return {
    n,
    labels: run.labels(level),
    rt: run.rt(level),
    precursorMz: run.precursorMz(level),
    charge: run.charge(level),
    polarity: run.polarity(level),
    tic: run.tic(level),
    bpi: run.bpi(level),
    peaks: run.peaks(level),
    summary: { peaksIn, peaksKept, sparseSpectra, centroidedProfile, blankRemoved, backgroundRemoved },
  };
}

// ---- Library and results -------------------------------------------------

/** A u32 the wasm calls take unchanged. */
const isIndex = (value) => Number.isInteger(value) && value >= 0 && value <= 0xffffffff;

function requireLibrary() {
  if (!library) throw new Error('No spectral library is loaded.');
  return library;
}

/** One object per hit, from the parallel columns of the wasm hits. */
function hitList(run, found) {
  const queryIndex = found.queryIndex();
  const libraryIndex = found.libraryIndex();
  const score = found.score();
  const matched = found.matched();
  const libraryPrecursorMz = found.libraryPrecursorMz();
  const names = found.names();
  const adducts = found.adducts();
  const formulas = found.formulas();
  const smiles = found.smiles();
  const inchikeys = found.inchikeys();
  const precursorMz = run.scanPrecursorMz();
  return Array.from(queryIndex, (query, k) => ({
    queryIndex: query,
    libraryIndex: libraryIndex[k],
    name: names[k],
    score: score[k],
    matched: matched[k],
    precursorMz: precursorMz[query],
    libraryPrecursorMz: libraryPrecursorMz[k],
    adduct: adducts[k],
    formula: formulas[k],
    smiles: smiles[k],
    inchikey: inchikeys[k],
  }));
}

/** The result of `pair` and `libraryMatch`; frees the wasm `result`. */
function pairValue(result, a, b) {
  const peaksA = result.a();
  const peaksB = result.b();
  const shifted = result.shifted();
  const value = {
    score: result.score(),
    matched: result.matched(),
    a,
    b,
    matches: Array.from(peaksA, (peak, k) => ({ a: peak, b: peaksB[k], shifted: shifted[k] === 1 })),
  };
  result.free();
  return value;
}

const METHODS = {
  defaultParams: () => ({ value: JSON.parse(wasm.defaultParams()) }),

  colormaps: () => ({ value: wasm.colormaps() }),

  colormap: (op, { name }) => ({ value: wasm.colormap(name) }),

  /** Called once per worker: the engine starts a fresh core for every file. */
  load(op, { file, blank, paramsJson }) {
    const total = file.size + (blank?.size ?? 0);
    let done = 0;
    const count = (bytes) => op.progress('read', (done += bytes), total);
    session = wasm.Session.load(chunkReader(file, count), blank ? chunkReader(blank, count) : undefined, paramsJson);
    networkDefaults = JSON.parse(session.paramsJson()).network;
    inputNames = { input: file.name, blank: blank?.name ?? null };

    const levels = {};
    const transfer = [];
    for (const level of [1, 2]) {
      const n = session.count(level);
      if (!n) continue;
      const info = levelInfo(session, level, n);
      levels[level] = info;
      for (const field of Object.values(info)) {
        if (ArrayBuffer.isView(field)) transfer.push(field.buffer);
      }
    }
    const run = JSON.parse(session.runJson());
    return { value: { levels, warnings: session.warnings(), run }, transfer };
  },

  async analyze(op, { analysisId, level, metric, order, maxSize }) {
    const run = dataset();
    if (level !== 1 && level !== 2) throw new Error('The MS level must be 1 or 2.');
    const n = run.count(level);
    if (!n) throw new Error(`This run has no MS${level} spectra.`);
    const name = run.metric(level, metric);
    evictAnalyses();

    const permutation = order === 'cluster' ? await clusterOrder(op, level, name) : run.order(level, order);
    const view = run.view(level, name, permutation);
    const size = Math.min(n, Math.max(1, Math.min(Math.floor(maxSize) || 2048, 4096)));
    const coverage = {
      floor: Math.min(EDGE_FLOOR, networkDefaults.min_score),
      topK: Math.max(EDGE_TOP_K, networkDefaults.top_k),
      minMatched: networkDefaults.min_matched,
    };
    let reduced;
    try {
      reduced = await scoreLevel(op, view, name, n, size, coverage);
    } catch (error) {
      release(view);
      throw error;
    }
    analyses.set(analysisId, {
      view, reduced, coverage, n, order, metric: name, msLevel: level, level: view.levelJson(), users: 0,
    });

    const overview = reduced.takeOverview();
    const degree = reduced.degree();
    const histogram = reduced.histogram();
    return {
      value: { level, metric: name, n, order, permutation, size, overview, degree, histogram },
      transfer: [permutation.buffer, overview.buffer, degree.buffer, histogram.buffer],
    };
  },

  async tile(op, { analysisId, row, col, rows, cols }) {
    const entry = analysis(analysisId);
    const { view, n, metric, level } = entry;
    const inside = (start, length) =>
      Number.isInteger(start) && Number.isInteger(length) && start >= 0 && length >= 0 && start + length <= n;
    if (!inside(row, rows) || !inside(col, cols)) throw new Error('The requested window is outside the matrix.');
    if (rows * cols > MAX_TILE_CELLS) throw new Error('The requested window is too large. Zoom in further.');

    const values = new Float32Array(rows * cols);
    const matched = new Uint16Array(rows * cols);
    const pieces = [];
    if (values.length) {
      const width = Math.min(cols, TILE_BLOCK);
      // Between 4096 and 65536 comparisons per job.
      const height = Math.max(Math.ceil(4096 / width), Math.min(Math.ceil(rows / lanes()), Math.floor(65536 / width)));
      for (let r = row; r < row + rows; r += height) {
        for (let c = col; c < col + cols; c += width) {
          pieces.push([[r, Math.min(r + height, row + rows)], [c, Math.min(c + width, col + cols)]]);
        }
      }
    }
    entry.users++;
    try {
      await forEachJob(
        op,
        pieces.length,
        (i) => pool.run(op, tileJob(view, metric, level, ...pieces[i]), true),
        (i, tile) => {
          const [[r], [c, end]] = pieces[i];
          place(values, cols, r - row, c - col, tile.values, end - c);
          place(matched, cols, r - row, c - col, tile.matched, end - c);
        },
      );
    } finally {
      entry.users--;
    }
    return { value: { values, matched }, transfer: [values.buffer, matched.buffer] };
  },

  pair(op, { analysisId, i, j }) {
    const { view, n } = analysis(analysisId);
    if (![i, j].every((k) => Number.isInteger(k) && k >= 0 && k < n)) {
      throw new Error('The requested spectrum is outside the matrix.');
    }
    const peakList = (k) => ({
      label: view.label(k),
      rt: view.rt(k),
      precursorMz: view.precursorMz(k),
      mz: view.mz(k),
      intensity: view.intensity(k),
    });
    return { value: pairValue(view.pair(i, j), peakList(i), peakList(j)) };
  },

  async network(op, { analysisId, thresholds }) {
    const chosen = completeThresholds(thresholds);
    const network = await withCandidates(op, analysis(analysisId), chosen, (reduced) =>
      reduced.network(...thresholdArgs(chosen)),
    );
    const a = network.edgeA();
    const b = network.edgeB();
    const score = network.edgeScore();
    const matched = network.edgeMatched();
    const nodes = network.nodes();
    const x = network.x();
    const y = network.y();
    network.free();
    const edges = Array.from(a, (node, k) => ({ a: node, b: b[k], score: score[k], matched: matched[k] }));
    return { value: { nodes, x, y, edges }, transfer: [nodes.buffer, x.buffer, y.buffer] };
  },

  async export(op, { analysisId, kind, thresholds }) {
    const entry = analysis(analysisId);
    entry.users++;
    try {
      if (Object.hasOwn(MATRIX_KINDS, kind)) {
        await exportMatrix(op, entry, MATRIX_KINDS[kind]);
      } else {
        await op.emit(await textExport(op, entry, kind, thresholds));
        op.progress('export', 1, 1);
      }
    } catch (error) {
      op.abort(error);
      throw error;
    } finally {
      entry.users--;
    }
    return {};
  },

  scans() {
    const run = dataset();
    const value = {
      level: run.scanLevel(),
      rt: run.scanRt(),
      precursorMz: run.scanPrecursorMz(),
      charge: run.scanCharge(),
      polarity: run.scanPolarity(),
      scan: run.scanNumber(),
      tic: run.scanTic(),
      bpi: run.scanBpi(),
      bpmz: run.scanBpmz(),
      peaks: run.scanPeaks(),
      parent: run.scanParent(),
    };
    return { value, transfer: Object.values(value).map((column) => column.buffer) };
  },

  rawSpectrum(op, { index }) {
    const run = dataset();
    if (!isIndex(index)) throw new Error('The spectrum index is not valid.');
    const value = { mz: run.rawMz(index), intensity: run.rawIntensity(index), profile: run.rawProfile(index) };
    return { value, transfer: [value.mz.buffer, value.intensity.buffer] };
  },

  xic(op, { mz, da, ppm, polarity }) {
    if (![-1, 0, 1].includes(polarity)) throw new Error('The polarity must be -1, 0 or 1.');
    const chromatogram = dataset().xic(Number(mz), Number(da), Number(ppm), polarity);
    const value = { index: chromatogram.index(), rt: chromatogram.rt(), intensity: chromatogram.intensity() };
    chromatogram.free();
    return { value, transfer: [value.index.buffer, value.rt.buffer, value.intensity.buffer] };
  },

  /** Without a dataset the library is only checked, not kept. */
  async loadLibrary(op, { file }) {
    const parser = new wasm.LibraryParser(file.name, session?.paramsJson());
    let parsed;
    let consumed = false;
    try {
      for (let offset = 0; offset < file.size; offset += CHUNK_BYTES) {
        let chunk;
        try {
          chunk = new Uint8Array(await file.slice(offset, offset + CHUNK_BYTES).arrayBuffer());
        } catch {
          throw new Error(`could not read ${file.name}; it may have been moved or changed since it was selected`);
        }
        // Reading yields to the event loop, so a cancellation has arrived by now.
        op.check();
        parser.feed(chunk);
        op.progress('read', offset + chunk.length, file.size);
      }
      // `finish` takes the parser over, even when it fails.
      consumed = true;
      parsed = parser.finish();
    } finally {
      if (!consumed) release(parser);
    }
    // A cancel sent during `finish` must still leave the previous library in place.
    await new Promise((resolve) => setTimeout(resolve));
    try {
      op.check();
    } catch (error) {
      release(parsed);
      throw error;
    }
    const value = { name: file.name, entries: parsed.entries(), skipped: parsed.skipped() };
    // Hits of the previous library no longer match its indices.
    if (library) release(library);
    if (hits) release(hits);
    library = hits = null;
    if (session) library = parsed;
    else release(parsed);
    return { value };
  },

  async searchLibrary(op, { options }) {
    const run = dataset();
    const { metric, precursorDa, precursorPpm, minScore, minMatched, topK } = options ?? {};
    const settings = {
      metric: String(metric),
      precursorDa: Number(precursorDa) || 0,
      precursorPpm: Number(precursorPpm) || 0,
      minScore: Number(minScore) || 0,
      minMatched: toCount(minMatched),
      topK: toCount(topK),
    };
    const search = new wasm.Search(
      run, requireLibrary(), settings.metric, settings.precursorDa, settings.precursorPpm,
      settings.minScore, settings.minMatched, settings.topK,
    );
    let queries;
    try {
      const level = search.levelJson();
      const pairs = Array.from({ length: search.jobs() }, (_, i) => search.pairs(i));
      // A total of 0 would read as unknown.
      const total = pairs.reduce((sum, n) => sum + n, 0) || 1;
      let done = 0;
      op.progress('search', 0, total);
      await forEachJob(
        op,
        pairs.length,
        (i) =>
          pool.run(op, () => {
            const spectra = search.queryBytes(i);
            const entries = search.libraryBytes(i);
            const message = { kind: 'search', queries: spectra, entries, level, ...settings };
            return { message, transfer: [spectra.buffer, entries.buffer] };
          }),
        (i, result) => {
          search.add(i, result);
          done += pairs[i];
          op.progress('search', done, total);
        },
      );
      op.progress('search', total, total);
      queries = search.queries();
    } catch (error) {
      release(search);
      throw error;
    }
    const found = search.finish();
    if (hits) release(hits);
    hits = found;
    return { value: { hits: hitList(run, found), queries } };
  },

  libraryMatch(op, { queryIndex, libraryIndex, metric }) {
    const run = dataset();
    const entries = requireLibrary();
    if (!isIndex(queryIndex) || !isIndex(libraryIndex)) throw new Error('The requested match is not valid.');
    const result = run.libraryMatch(entries, queryIndex, libraryIndex, String(metric));
    const a = {
      label: run.queryLabel(queryIndex),
      rt: run.queryRt(queryIndex),
      precursorMz: run.queryPrecursorMz(queryIndex),
      mz: run.queryMz(queryIndex),
      intensity: run.queryIntensity(queryIndex),
    };
    const b = {
      label: entries.name(libraryIndex),
      rt: 0,
      precursorMz: entries.precursorMz(libraryIndex),
      mz: entries.mz(libraryIndex),
      intensity: entries.intensity(libraryIndex),
    };
    return { value: pairValue(result, a, b) };
  },

  async libraryExport(op) {
    const run = dataset();
    const found = hits;
    if (!found) throw new Error('Run a library search first.');
    const total = found.count();
    let start = 0;
    do {
      // A search or library load that finished meanwhile has freed these.
      if (hits !== found) throw new Error('The search results changed. Export them again.');
      const end = Math.min(start + EXPORT_HITS, total);
      await op.emit(found.csv(run, start, end));
      op.progress('export', end, total);
      start = end;
    } while (start < total);
    return {};
  },
};

async function handle({ id, method, args }) {
  const op = new Operation(id);
  operations.set(id, op);
  try {
    await ready;
    op.check();
    const { value, transfer = [] } = await METHODS[method](op, args);
    self.postMessage({ type: 'result', id, value }, transfer);
  } catch (error) {
    const { name, message } = describeError(error);
    self.postMessage({ type: 'error', id, name, message });
  } finally {
    operations.delete(id);
  }
}

self.onmessage = ({ data }) => {
  switch (data.type) {
    case 'call':
      handle(data);
      break;
    case 'ports':
      pool.connect(data.ports, data.failure);
      break;
    case 'abort':
      operations.get(data.id)?.abort(abortError());
      break;
    case 'ack':
      operations.get(data.id)?.written();
      break;
  }
};
