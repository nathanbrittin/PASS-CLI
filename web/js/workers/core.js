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
/** Matches of the elution map kept per ion, and in all. */
const MAP_TOP_K = 500;
const MAX_MAP_PAIRS = 50_000;

let session = null;
/** `params.network` of the loaded dataset. */
let networkDefaults = null;
/** `{input, blank}` file names of the loaded dataset. */
let inputNames = null;
/** The prepared spectral library, and the hits of the last search against one. */
let library = null;
let hits = null;
/** View of the averaged spectra behind the latest elution map. */
let averaged = null;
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

async function clusterOrder(op, level, metric, spectra, minPairs) {
  const run = dataset();
  const n = spectra.length;
  // Rejects levels that are too large to cluster.
  const condensed = new wasm.Condensed(n);
  let view = null;
  try {
    view = run.view(level, metric, spectra);
    const params = view.levelJson();
    const pairs = blockPairs(blockList(view, blockSize(n)));
    const total = (n * (n + 1)) / 2;
    let done = 0;
    await forEachJob(
      op,
      pairs.length,
      (i) => pool.run(op, tileJob(view, metric, params, ...pairs[i])),
      (i, { values, matched }) => {
        const [rows, cols] = pairs[i];
        // Cluster what is shown: pairs with too few matched peaks count as 0.
        if (minPairs) {
          for (let k = 0; k < values.length; k++) {
            if (matched[k] < minPairs) values[k] = 0;
          }
        }
        condensed.add(rows[0], cols[0], cols[1] - cols[0], values);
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
  return condensed.order().map((i) => spectra[i]);
}

/** Score every pair of `view`, retaining the candidate edges that `coverage` describes. */
async function scoreLevel(op, view, metric, n, overviewPx, { floor, topK, minMatched, minPairs }) {
  const level = view.levelJson();
  const pairs = blockPairs(blockList(view, blockSize(n)));
  const degreeMinScore = networkDefaults.min_score;
  const total = (n * (n + 1)) / 2;
  let done = 0;
  const reducer = view.reducer(overviewPx, floor, topK, minMatched, minPairs);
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
            floor, topK, minMatched, minPairs,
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

  const coverage = { ...held, floor: Math.min(held.floor, minScore), topK: Math.max(held.topK, topK), minMatched };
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
function analysisRecord({ msLevel, metric, order, coverage, mergeRtWindow }, { minScore, minMatched, topK, maxComponent }) {
  const params = JSON.parse(dataset().paramsJson());
  params.network = { min_score: minScore, min_matched: minMatched, top_k: topK, max_component: maxComponent };
  const record = {
    software: 'PASS', version: wasm.version(), ...inputNames, level: msLevel, metric, order,
    min_matched: coverage.minPairs, merge_repeats: mergeRtWindow !== null, merge_rt_window: mergeRtWindow, params,
  };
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

/** Reads any part of a Blob synchronously. */
function blockReader(file, onBytes) {
  const reader = new FileReaderSync();
  return (offset, length) => {
    let bytes;
    try {
      bytes = new Uint8Array(reader.readAsArrayBuffer(file.slice(offset, offset + length)));
    } catch {
      throw new Error(`could not read ${file.name}; it may have been moved or changed since it was selected`);
    }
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
    strongest: run.strongestPeaks(level),
    acquisition: run.acquisition(level),
    purity: run.purity(level),
    summary: { peaksIn, peaksKept, sparseSpectra, centroidedProfile, blankRemoved, backgroundRemoved },
  };
}

/**
 * The spectra an analysis compares, as ascending LevelInfo indices, and, when
 * repeat scans are merged, the members of the group each stands for.
 */
function comparedSpectra(run, level, mergeRtWindow) {
  if (mergeRtWindow === null) {
    return { spectra: Uint32Array.from({ length: run.count(level) }, (_, i) => i), groups: null };
  }
  const repeats = run.repeats(mergeRtWindow);
  const spectra = repeats.representatives();
  const groups = { offsets: repeats.offsets(), members: repeats.members() };
  repeats.free();
  return { spectra, groups };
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
  const reverseScore = found.reverseScore();
  const explained = found.explained();
  const libraryPrecursorMz = found.libraryPrecursorMz();
  const names = found.names();
  const adducts = found.adducts();
  const formulas = found.formulas();
  const smiles = found.smiles();
  const inchikeys = found.inchikeys();
  const accessions = found.accessions();
  const licenses = found.licenses();
  const precursorMz = run.scanPrecursorMz();
  return Array.from(queryIndex, (query, k) => ({
    queryIndex: query,
    libraryIndex: libraryIndex[k],
    name: names[k],
    score: score[k],
    matched: matched[k],
    reverseScore: reverseScore[k],
    explained: explained[k],
    precursorMz: precursorMz[query],
    libraryPrecursorMz: libraryPrecursorMz[k],
    adduct: adducts[k],
    formula: formulas[k],
    smiles: smiles[k],
    inchikey: inchikeys[k],
    accession: accessions[k],
    license: licenses[k],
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

/** Spectrum `k` of a view, for a mirror plot. */
const peakList = (view, k) => ({
  label: view.label(k),
  rt: view.rt(k),
  precursorMz: view.precursorMz(k),
  mz: view.mz(k),
  intensity: view.intensity(k),
});

/** One object per feature, from the parallel columns of the wasm features. */
function featureList(found) {
  const charge = found.charge();
  const polarity = found.polarity();
  const rtApex = found.rtApex();
  const apexIntensity = found.apexIntensity();
  const blankIntensity = found.blankIntensity();
  const foldChange = found.foldChange();
  const offsets = found.offsets();
  const scans = found.scans();
  const bestScan = found.bestScan();
  const known = (value) => (Number.isNaN(value) ? null : value);
  return Array.from(found.precursorMz(), (mz, id) => ({
    id,
    precursorMz: mz,
    charge: charge[id],
    polarity: polarity[id],
    rtApex: rtApex[id],
    apexIntensity: apexIntensity[id],
    blankIntensity: known(blankIntensity[id]),
    foldChange: known(foldChange[id]),
    // A copy: cloning a view would copy the whole column for every feature.
    scans: scans.slice(offsets[id], offsets[id + 1]),
    bestScan: bestScan[id],
  }));
}

const METHODS = {
  defaultParams: () => ({ value: JSON.parse(wasm.defaultParams()) }),

  colormaps: () => ({ value: wasm.colormaps() }),

  colormap: (op, { name }) => ({ value: wasm.colormap(name) }),

  /** Called once per worker: the engine starts a fresh core for every file. */
  load(op, { file, blank, paramsJson }) {
    // A run is one file, or a folder of them.
    const total = file.size + (blank?.size ?? 0);
    let done = 0;
    // Some formats read parts of a file twice.
    const count = (bytes) => op.progress('read', (done = Math.min(total, done + bytes)), total);
    const rest = [blank ? blockReader(blank, count) : undefined, blank?.size ?? 0, paramsJson];
    session = file.files
      ? wasm.Session.loadFolder(
        file.name,
        file.files.map(({ path }) => path),
        Float64Array.from(file.files, (part) => part.file.size),
        file.files.map((part) => blockReader(part.file, count)),
        ...rest,
      )
      : wasm.Session.load(blockReader(file, count), file.size, ...rest);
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

  /**
   * Seconds that `analyze` will spend scoring, for all peaks and for each
   * `topN` strongest, measured on two blocks of the run.
   */
  async estimate(op, { level, metric, order, mergeRepeats, mergeRtWindow, topN }) {
    const run = dataset();
    const name = run.metric(level, metric);
    const { spectra } = comparedSpectra(run, level, mergeRepeats && level === 2 ? Number(mergeRtWindow) : null);
    const n = spectra.length;
    const view = run.view(level, name, spectra);
    try {
      const size = Math.min(blockSize(n), Math.floor(n / 2));
      const block = (at) => [at, Math.min(n, at + size)];
      const rows = block(Math.max(0, Math.floor(n / 3) - size));
      const cols = block(Math.max(rows[1], Math.floor((2 * n) / 3)));
      // Clustering scores every pair once more, to order the spectra.
      const passes = order === 'cluster' ? 2 : 1;
      // Moving blocks between workers and merging their results come on top of
      // scoring: a run of 38,000 spectra took 1.35 times the sample's figure.
      const scale = (1.35 * passes * (n * (n + 1)) / 2) / (pairCount(rows, cols) * Math.max(1, pool.size));
      const seconds = [];
      for (const top of [null, ...topN]) {
        const ms = await pool.run(op, () => {
          const { a, b, transfer } = packBlocks(view, rows, cols);
          return { message: { kind: 'sample', a, b, metric: name, level: view.levelJson(), topN: top }, transfer };
        });
        seconds.push((ms * scale) / 1000);
      }
      return { value: seconds };
    } finally {
      release(view);
    }
  },

  async analyze(op, { analysisId, level, metric, order, maxSize, minMatched, mergeRepeats, mergeRtWindow }) {
    const run = dataset();
    if (level !== 1 && level !== 2) throw new Error('The MS level must be 1 or 2.');
    if (!run.count(level)) throw new Error(`This run has no MS${level} spectra.`);
    const name = run.metric(level, metric);
    // Minutes, or null when repeat scans stay apart.
    const window = mergeRepeats && level === 2 ? Number(mergeRtWindow) : null;
    if (window !== null && !(window >= 0)) throw new Error('The retention time window of repeat scans must be at least 0.');
    evictAnalyses();

    const minPairs = toCount(minMatched);
    const { spectra, groups } = comparedSpectra(run, level, window);
    const n = spectra.length;
    const permutation =
      order === 'cluster' ? await clusterOrder(op, level, name, spectra, minPairs) : run.order(level, order, spectra);
    const view = run.view(level, name, permutation);
    const size = Math.min(n, Math.max(1, Math.min(Math.floor(maxSize) || 2048, 4096)));
    const coverage = {
      floor: Math.min(EDGE_FLOOR, networkDefaults.min_score),
      topK: Math.max(EDGE_TOP_K, networkDefaults.top_k),
      minMatched: networkDefaults.min_matched,
      minPairs,
    };
    let reduced;
    try {
      reduced = await scoreLevel(op, view, name, n, size, coverage);
    } catch (error) {
      release(view);
      throw error;
    }

    // Group sizes by display position, and which group each position shows.
    const members = new Uint32Array(n).fill(1);
    if (groups) {
      // `spectra` is ascending, so a group's number is its representative's place in it.
      const groupOf = new Map(Array.from(spectra, (spectrum, k) => [spectrum, k]));
      groups.of = permutation.map((spectrum) => groupOf.get(spectrum));
      groups.of.forEach((k, display) => {
        members[display] = groups.offsets[k + 1] - groups.offsets[k];
      });
    }
    analyses.set(analysisId, {
      view, reduced, coverage, n, order, metric: name, msLevel: level, level: view.levelJson(), users: 0,
      // A copy: the one returned is transferred away.
      permutation: permutation.slice(), groups, mergeRtWindow: window,
    });

    const overview = reduced.takeOverview();
    const degree = reduced.degree();
    const histogram = reduced.histogram();
    return {
      value: {
        level, metric: name, n, order, permutation, size, overview, degree, histogram, minMatched: minPairs, members,
      },
      transfer: [permutation.buffer, overview.buffer, degree.buffer, histogram.buffer, members.buffer],
    };
  },

  members(op, { analysisId, display }) {
    const { n, permutation, groups } = analysis(analysisId);
    if (!isIndex(display) || display >= n) throw new Error('The requested spectrum is outside the matrix.');
    let value;
    if (groups) {
      const k = groups.of[display];
      value = groups.members.slice(groups.offsets[k], groups.offsets[k + 1]);
    } else {
      value = Uint32Array.of(permutation[display]);
    }
    return { value, transfer: [value.buffer] };
  },

  topPairs(op, { analysisId, filter }) {
    const { view, reduced } = analysis(analysisId);
    const { minScore, minMatched, minRtDelta, minMzDelta, limit } = filter;
    const words = reduced.topPairs(
      view, Number(minScore) || 0, toCount(minMatched), Number(minRtDelta) || 0, Number(minMzDelta) || 0,
      toCount(limit),
    );
    const scores = new Float32Array(words.buffer, words.byteOffset, words.length);
    const value = Array.from({ length: words.length / 4 }, (_, k) => ({
      a: words[4 * k],
      b: words[4 * k + 1],
      score: scores[4 * k + 2],
      matched: words[4 * k + 3],
    }));
    return { value };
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
    return { value: pairValue(view.pair(i, j), peakList(view, i), peakList(view, j)) };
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

  features(op, { rtWindow }) {
    const found = dataset().features(Number(rtWindow));
    const features = featureList(found);
    found.free();
    return { value: { features }, transfer: features.map((feature) => feature.scans.buffer) };
  },

  async elution(op, { metric, minMatched, rtWindow }) {
    const run = dataset();
    const name = run.metric(2, metric);
    const found = run.features(Number(rtWindow));
    let ions;
    let view;
    try {
      const elution = run.elution(found, name);
      const spans = elution.spans();
      view = elution.intoView();
      ions = featureList(found).map((feature, k) => ({
        ...feature, from: spans[3 * k], to: spans[3 * k + 1], width: spans[3 * k + 2],
      }));
    } finally {
      found.free();
    }
    const minPairs = toCount(minMatched);
    const coverage = { floor: EDGE_FLOOR, topK: MAP_TOP_K, minMatched: minPairs, minPairs };
    let pairs = new Uint32Array();
    try {
      if (ions.length) {
        const reduced = await scoreLevel(op, view, name, ions.length, 0, coverage);
        pairs = reduced.topPairs(view, EDGE_FLOOR, minPairs, 0, 0, MAX_MAP_PAIRS);
        release(reduced);
      }
    } catch (error) {
      release(view);
      throw error;
    }
    if (averaged) release(averaged);
    averaged = view;
    const scores = new Float32Array(pairs.buffer, pairs.byteOffset, pairs.length);
    const matches = Array.from({ length: pairs.length / 4 }, (_, k) => ({
      a: pairs[4 * k], b: pairs[4 * k + 1], score: scores[4 * k + 2], matched: pairs[4 * k + 3],
    }));
    return {
      value: { metric: name, minMatched: minPairs, ions, matches },
      transfer: ions.map((ion) => ion.scans.buffer),
    };
  },

  elutionPair(op, { i, j }) {
    if (!averaged) throw new Error('The elution map is no longer available. Build it again.');
    return { value: pairValue(averaged.pair(i, j), peakList(averaged, i), peakList(averaged, j)) };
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

  findSpectra(op, { fragments, losses, precursor, da, ppm, minRelative }) {
    const value = dataset().findSpectra(
      Float64Array.from(fragments), Float64Array.from(losses), precursor ?? undefined, Number(da), Number(ppm),
      Number(minRelative),
    );
    return { value, transfer: [value.buffer] };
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
      smiles: entries.smiles(libraryIndex),
      formula: entries.formula(libraryIndex),
      adduct: entries.adduct(libraryIndex),
      inchikey: entries.inchikey(libraryIndex),
    };
    return { value: pairValue(result, a, b) };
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
