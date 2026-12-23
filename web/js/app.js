// Page controller: file choice, settings, loading, analysis and result views.
import { Engine, MAX_CLUSTER_SPECTRA, METRICS } from './engine.js';
import { createExample } from './demo.js';
import { usage } from './telemetry.js';
import { Explorer } from './views/explorer.js';
import { setupExports } from './views/export.js';
import { HeatmapView } from './views/heatmap.js';
import { HistogramView } from './views/histogram.js';
import { LIBRARY_FILE, LibraryPanel } from './views/library.js';
import { MirrorDialog } from './views/mirror.js';
import { NetworkView } from './views/network.js';
import { SettingsForm } from './views/settings.js';
import { $, formatCount, h, metricLabel, setupTabs } from './views/util.js';

const VERSION = '2.1.0';
/** Longest side of the pooled overview image. */
const OVERVIEW_SIDE = 2048;
const STAGES = {
  read: 'Reading file', score: 'Scoring spectrum pairs', cluster: 'Clustering', search: 'Searching library', export: 'Writing export',
};
const RUN_FILE = /\.mzml(\.gz)?$/i;
/** Formats people commonly try that msconvert turns into mzML. */
const CONVERTIBLE = /\.(mzxml|mzdata|raw|d|wiff2?|lcd|qgd|baf|tdf|yep|cdf)$/i;

const state = {
  engine: null,
  file: null,
  blank: null,
  /** The built-in example, which usage statistics never count. */
  example: null,
  /** Files whose successful load has been counted, so that re-reading one is not. */
  counted: new WeakSet(),
  /** {dataset, params, file, blank} of the last successful load. */
  loaded: null,
  analysis: null,
  lut: null,
  busy: false,
  /** A network threshold change is rescoring the level. */
  rescoring: false,
};

const elements = {
  file: $('#file'), blank: $('#blank'), blankClear: $('#blank-clear'), drop: $('#drop-zone'),
  load: $('#load'), example: $('#example'), reload: $('#reload'),
  level: $('#level'), metric: $('#metric'), order: $('#order'), run: $('#run'),
  colormap: $('#colormap'), hide: $('#hide'), hideMax: $('#hide-max'),
};

let settings;
let heatmap;
let network;
let histogram;
let mirror;
let explorer;
let library;
let selectResultTab;
let stage = '';

function showError(error) {
  console.warn(error);
  $('#error-text').textContent = error?.message || String(error);
  $('#error').hidden = false;
  $('#error').scrollIntoView({ block: 'nearest' });
}

const clearError = () => { $('#error').hidden = true; };

function onProgress({ stage: current, done, total }) {
  if (!state.busy) {
    // A network rescore is not a `runTask`: it shows the panel only once it reports progress.
    if (current !== 'score' || !network?.pending) return;
    setRescoring(true);
  }
  // Announce stage changes only; per-step updates would flood screen readers.
  if (current !== stage) {
    stage = current;
    $('#progress-label').textContent = STAGES[current] ?? current;
  }
  const bar = $('#progress-bar');
  if (total > 0) {
    bar.value = Math.min(1, done / total);
    $('#progress-percent').textContent = `${Math.floor(100 * bar.value)}%`;
  } else {
    bar.removeAttribute('value');
    $('#progress-percent').textContent = '';
  }
}

function updateControls() {
  const working = state.busy || state.rescoring;
  const ready = Boolean(state.engine) && !working;
  elements.load.disabled = !ready || !state.file;
  elements.example.disabled = !ready;
  elements.reload.disabled = !ready;
  elements.run.disabled = !ready || !state.loaded;
  elements.file.disabled = state.busy;
  elements.blank.disabled = state.busy;
  for (const button of document.querySelectorAll('[data-export], [data-figure]')) button.disabled = working;
  for (const input of document.querySelectorAll('#network-form input')) input.disabled = state.busy;
  library?.setBusy(working);
}

function setRescoring(active) {
  if (state.rescoring === active) return;
  state.rescoring = active;
  if (active) stage = '';
  $('#progress').hidden = !active;
  updateControls();
}

/** Run one cancellable engine operation. Resolves to true if it completed. */
async function runTask(label, task) {
  if (state.busy || state.rescoring) return false;
  state.busy = true;
  stage = '';
  clearError();
  updateControls();
  $('#progress-bar').removeAttribute('value');
  $('#progress-percent').textContent = '';
  $('#progress').hidden = false;
  try {
    await task();
    return true;
  } catch (error) {
    if (error.name !== 'AbortError') showError(error);
    return false;
  } finally {
    state.busy = false;
    $('#progress').hidden = true;
    updateControls();
  }
}

/** What to tell someone who offers a file that cannot be opened as a run. */
function unsupported(name) {
  const convert = `msconvert "${name}" --mzML --filter "peakPicking vendor msLevel=1-"`;
  if (LIBRARY_FILE.test(name)) {
    return `"${name}" is a spectral library. Open an mzML run first, then load the library in the Library search tab.`;
  }
  if (CONVERTIBLE.test(name)) {
    return `PASS does not read "${name}". Convert it to mzML with ProteoWizard msconvert:\n${convert}`;
  }
  if (/\.(zip|7z|rar|tar|tgz)(\.gz)?$/i.test(name)) {
    return `"${name}" is an archive. Unpack it and choose the .mzML or .mzML.gz file inside.`;
  }
  return `"${name}" is not an .mzML or .mzML.gz file. Vendor and mzXML files can be converted with ProteoWizard msconvert:\n${convert}`;
}

/** Take the first mzML file of those offered, and explain about the rest. */
function setFiles(files) {
  clearError();
  const file = files.find((candidate) => RUN_FILE.test(candidate.name)) ?? null;
  if (!file && files.length) {
    showError(new Error(files.slice(0, 3).map(({ name }) => unsupported(name)).join('\n\n')));
  }
  const note = $('#file-note');
  note.hidden = !file || files.length < 2;
  note.textContent = note.hidden
    ? ''
    : `PASS analyses one run at a time. Using "${file.name}"; other files ignored: ${formatCount(files.length - 1)}.`;
  state.file = file;
  $('#file-name').textContent = file ? file.name : '';
  updateControls();
}

function setBlank(file) {
  state.blank = file;
  elements.blankClear.hidden = !file;
  if (!file) elements.blank.value = '';
  updateStale();
}

/** Take a blank picked by the user (or restored by the browser), if it is an mzML file. */
function chooseBlank(file) {
  if (file && !RUN_FILE.test(file.name)) {
    showError(new Error(`The blank cannot be used. ${unsupported(file.name)}`));
    file = null;
  }
  setBlank(file);
}

/** Offer a reload when the settings or blank no longer match the loaded data. */
function updateStale() {
  const loaded = state.loaded;
  const params = settings?.validate();
  $('#settings-stale').hidden = !loaded
    || (loaded.blank === state.blank && (!params || JSON.stringify(params) === JSON.stringify(loaded.params)));
}

function clearResults() {
  state.analysis = null;
  heatmap.clear();
  network.clear();
  $('#results').hidden = true;
}

/** The category of a failed load for usage statistics; the message itself is never sent. */
function loadOutcome({ message }) {
  if (/truncated|closing <\/mzml>/i.test(message)) return 'truncated';
  if (/(out of|not enough) memory/i.test(message)) return 'out_of_memory';
  if (/invalid input file|damaged|not an mzml|mzxml|file is empty/i.test(message)) return 'bad_file';
  return 'other';
}

async function load(file, blank) {
  const params = settings.validate();
  if (!params) {
    showError(new Error('Some settings are invalid. Correct the highlighted fields and try again.'));
    settings.focusFirstError();
    return;
  }
  let dataset;
  const count = file !== state.example && !state.counted.has(file);
  // The previous run stays on screen, and in the engine, until this one is read.
  const done = await runTask('Reading file', async () => {
    try {
      dataset = await state.engine.load(file, blank ? { params, blank } : { params });
    } catch (error) {
      // A damaged blank is not a failure of the run that would be reported.
      if (count && error.name !== 'AbortError' && !error.message.includes('blank file')) {
        usage.load({ outcome: loadOutcome(error), sizeBytes: file.size, gzip: /\.gz$/i.test(file.name) });
      }
      throw error;
    }
  });
  if (!done) return;
  if (count) {
    state.counted.add(file);
    const { ms1, ms2, compressed, profile, polarity, instrument } = dataset.run;
    usage.load({ outcome: 'ok', sizeBytes: file.size, ms1, ms2, gzip: compressed, profile, polarity, instrument });
  }
  clearResults();
  explorer.clear();
  library.clear();
  state.loaded = { dataset, params, file, blank };
  updateStale();
  updateControls();
  showSummary();
  try {
    const scans = await explorer.setDataset(dataset);
    if (scans) library.setDataset(dataset, scans);
  } catch (error) {
    if (error.name !== 'AbortError') showError(error);
  }
}

function summaryCard(title, rows) {
  return h('div', { class: 'level-card' },
    h('h3', {}, title),
    h('dl', {}, ...rows.flatMap(([term, value]) => [h('dt', {}, term), h('dd', {}, value)])));
}

function runCard(run) {
  return summaryCard('Run', [
    ['Spectra', `${formatCount(run.spectra)} (${formatCount(run.ms1)} MS1, ${formatCount(run.ms2)} MS2)`],
    ['Retention time', `${run.rtMin.toFixed(2)}\u2013${run.rtMax.toFixed(2)} min`],
    ['m/z range', `${run.mzMin.toFixed(2)}\u2013${run.mzMax.toFixed(2)}`],
    ['Polarity', run.polarity],
    ['Data type', run.profile ? 'profile' : 'centroid or not stated'],
    ['Instrument', run.instrument ?? 'not stated'],
    ['Compression', run.compressed ? 'gzip' : 'none'],
  ]);
}

function showSummary() {
  const { dataset, blank } = state.loaded;
  $('#summary-file').textContent = blank ? `${dataset.fileName}, blank: ${blank.name}` : dataset.fileName;
  $('#profile-note').hidden = !dataset.run.profile;

  const levels = [1, 2].filter((level) => dataset.levels[level]?.n > 0);
  $('#summary-levels').replaceChildren(runCard(dataset.run), ...levels.map((level) => {
    const { n, summary } = dataset.levels[level];
    const rows = [
      ['Spectra', formatCount(n)],
      ['Peaks kept', `${formatCount(summary.peaksKept)} of ${formatCount(summary.peaksIn)}`],
      ['Sparse spectra', formatCount(summary.sparseSpectra)],
    ];
    if (summary.centroidedProfile) rows.push(['Centroided from profile', formatCount(summary.centroidedProfile)]);
    if (summary.blankRemoved) rows.push(['Blank peaks removed', formatCount(summary.blankRemoved)]);
    if (summary.backgroundRemoved) rows.push(['Background peaks removed', formatCount(summary.backgroundRemoved)]);
    return summaryCard(`MS${level}`, rows);
  }));

  const warnings = [...dataset.warnings];
  if (!levels.length) warnings.push('The file contains no MS1 or MS2 spectra with peaks, so there is nothing to compare.');
  $('#warnings').hidden = !warnings.length;
  $('#warnings').open = warnings.length <= 5;
  $('#warnings-title').textContent = warnings.length === 1 ? '1 warning' : `${formatCount(warnings.length)} warnings`;
  $('#warnings-list').replaceChildren(...warnings.map((warning) => h('li', {}, warning)));

  elements.level.replaceChildren(...levels.map((level) =>
    h('option', { value: level }, `MS${level} (${formatCount(dataset.levels[level].n)} spectra)`)));
  elements.level.value = String(levels.at(-1) ?? '');
  $('#run-form').hidden = !levels.length;
  updateRunChoices();

  $('#summary').hidden = false;
  $('#summary-title').focus({ preventScroll: true });
  $('#summary').scrollIntoView({ block: 'start' });
}

/** Disable choices that the selected level cannot use. */
function updateRunChoices() {
  const level = Number(elements.level.value);
  const n = state.loaded?.dataset.levels[level]?.n ?? 0;
  for (const option of elements.metric.options) option.disabled = level === 1 && option.value.startsWith('modified-');
  if (elements.metric.selectedOptions[0]?.disabled) elements.metric.value = elements.metric.value.slice('modified-'.length);

  const { options } = elements.order;
  const notes = [];
  for (const option of options) {
    option.disabled = (option.value === 'precursor' && level === 1) || (option.value === 'cluster' && n > MAX_CLUSTER_SPECTRA);
  }
  if (n > MAX_CLUSTER_SPECTRA) notes.push(`Clustering is available for up to ${formatCount(MAX_CLUSTER_SPECTRA)} spectra.`);
  if (level === 1) notes.push('MS1 spectra have no precursor, and modified metrics apply to MS2 only.');
  if (elements.order.selectedOptions[0]?.disabled) elements.order.value = 'run';
  $('#order-help').textContent = notes.join(' ');
}

async function run() {
  if (!state.loaded) return;
  const request = {
    level: Number(elements.level.value),
    metric: elements.metric.value,
    order: elements.order.value,
    maxSize: OVERVIEW_SIDE,
  };
  let analysis;
  const done = await runTask('Scoring spectrum pairs', async () => {
    analysis = await state.engine.analyze(request);
  });
  if (!done) return;
  usage.feature('compare');
  if (request.order === 'cluster') usage.feature('cluster-order');
  clearResults();
  showResults(analysis);
}

function showResults(analysis) {
  const { dataset, params } = state.loaded;
  const info = dataset.levels[analysis.level];
  state.analysis = analysis;

  const pairs = (analysis.n * (analysis.n - 1)) / 2;
  const mixed = dataset.run.polarity === 'mixed' ? ' Spectra of opposite polarity score 0.' : '';
  $('#results-caption').textContent = `MS${analysis.level}, ${metricLabel(analysis.metric)}: ${formatCount(analysis.n)} spectra, ${formatCount(pairs)} pairs.${mixed}`;
  $('#results').hidden = false;
  selectResultTab($('#tab-heatmap'));

  elements.hide.checked = false;
  elements.hideMax.value = String(Math.max(20, Math.ceil(analysis.n * 0.1)));
  $('#hide-info').textContent = '';
  heatmap.setAnalysis(analysis, info, state.lut);
  network.setAnalysis(analysis, info, state.lut, params.network);
  histogram.setAnalysis(analysis, params.network.min_score);

  $('#results-title').focus({ preventScroll: true });
  $('#results').scrollIntoView({ block: 'start' });
}

function applyFilter() {
  if (!state.analysis) return;
  const limit = Math.floor(Number(elements.hideMax.value));
  const valid = elements.hideMax.value.trim() !== '' && limit >= 0;
  elements.hideMax.setAttribute('aria-invalid', String(!valid));
  if (!valid) {
    $('#hide-info').textContent = 'Enter a partner limit of 0 or more.';
    return;
  }
  const { hidden, pooled } = heatmap.setFilter(elements.hide.checked ? limit : null);
  let info = '';
  if (elements.hide.checked) {
    info = `${formatCount(hidden)} of ${formatCount(state.analysis.n)} spectra hidden. A partner is a spectrum scoring at least ${state.loaded.params.network.min_score.toFixed(2)}.`;
    if (hidden && pooled) info += ' Pooled overview cells that also cover shown spectra still include hidden scores until you zoom in.';
  }
  $('#hide-info').textContent = info;
}

function setupFiles() {
  elements.file.addEventListener('change', () => setFiles([...elements.file.files]));
  elements.blank.addEventListener('change', () => chooseBlank(elements.blank.files[0] ?? null));
  elements.blankClear.addEventListener('click', () => {
    setBlank(null);
    elements.blank.focus();
  });

  // Accept a drop anywhere so that a near miss does not navigate away.
  const carriesFiles = (event) => event.dataTransfer?.types.includes('Files');
  window.addEventListener('dragover', (event) => {
    if (!carriesFiles(event)) return;
    event.preventDefault();
    elements.drop.classList.add('dragging');
  });
  window.addEventListener('dragleave', (event) => {
    if (!event.relatedTarget) elements.drop.classList.remove('dragging');
  });
  const blankField = elements.blank.closest('.field');
  window.addEventListener('drop', (event) => {
    if (!carriesFiles(event)) return;
    event.preventDefault();
    elements.drop.classList.remove('dragging');
    if (state.busy) return;
    const { files } = event.dataTransfer;
    if (!files.length) {
      showError(new Error('Nothing that can be opened was dropped. Drop an .mzML or .mzML.gz file.'));
      return;
    }
    if (blankField.contains(event.target)) {
      elements.blank.files = files;
      chooseBlank(files[0]);
      return;
    }
    const dropped = [...files];
    if (library && state.loaded && dropped.every(({ name }) => LIBRARY_FILE.test(name))) {
      clearError();
      explorer.selectTab($('#tab-library'));
      $('#explore').scrollIntoView({ block: 'start' });
      library.load(dropped[0]);
      return;
    }
    elements.file.value = '';
    setFiles(dropped);
    if (state.file) elements.load.focus();
  });

  elements.load.addEventListener('click', () => load(state.file, state.blank));
  elements.example.addEventListener('click', () => {
    elements.file.value = '';
    state.example = createExample();
    setFiles([state.example]);
    setBlank(null);
    load(state.file, null);
  });
  elements.reload.addEventListener('click', () => load(state.loaded.file, state.blank));
}

async function start() {
  $('#version').textContent = VERSION;
  $('#cite-version').textContent = VERSION;
  $('#about-open').addEventListener('click', () => $('#about-dialog').showModal());
  $('#error-close').addEventListener('click', clearError);
  usage.init($('#usage'));
  selectResultTab = setupTabs($('#result-tabs'), (tab) => {
    if (tab.id === 'tab-network' && state.analysis) {
      usage.feature('network');
      network.compute();
    } else if (tab.id === 'tab-histogram') {
      usage.feature('histogram');
    }
  });
  setupFiles();

  settings = new SettingsForm({
    form: $('#settings'),
    basic: $('#settings-basic'),
    more: $('#settings-more'),
    advanced: $('#settings-advanced'),
    onChange: updateStale,
  });
  $('#settings-reset').addEventListener('click', () => {
    if (!settings.defaults) return;
    settings.reset();
    updateStale();
  });

  try {
    state.engine = new Engine({ onProgress });
    const [defaults, names] = await Promise.all([state.engine.defaultParams(), state.engine.colormaps()]);
    settings.setDefaults(defaults);
    elements.colormap.replaceChildren(...names.map((name) => h('option', { value: name }, name)));
    state.lut = await state.engine.colormap(names[0]);
  } catch (error) {
    state.engine = null;
    showError(new Error(`PASS could not start. It needs a current browser with WebAssembly and module workers, and must be served over http or https. Details: ${error.message || error}`));
    return;
  }

  const pair = (i, j) => mirror.open(state.analysis, i, j);
  mirror = new MirrorDialog({ engine: state.engine, onError: showError });
  heatmap = new HeatmapView({
    engine: state.engine,
    figure: $('#heatmap-figure'),
    base: $('#heatmap-base'),
    overlay: $('#heatmap-overlay'),
    readout: $('#heatmap-readout'),
    live: $('#heatmap-live'),
    onPair: pair,
    onError: showError,
  });
  network = new NetworkView({
    engine: state.engine,
    onPair: pair,
    onError: showError,
    onPending: setRescoring,
    onSupersede: () => { if (state.rescoring) state.engine.cancel(); },
  });
  histogram = new HistogramView();
  explorer = new Explorer({ engine: state.engine, onError: showError });
  library = new LibraryPanel({ engine: state.engine, runTask, mirror, onError: showError });
  setupExports({
    engine: state.engine,
    current: () => state.analysis && { analysis: state.analysis, fileName: state.loaded.dataset.fileName },
    heatmap,
    network,
    runTask,
    onError: showError,
  });

  elements.metric.replaceChildren(...METRICS.map((name) => h('option', { value: name }, metricLabel(name))));
  elements.level.addEventListener('change', updateRunChoices);
  $('#run-form').addEventListener('submit', (event) => {
    event.preventDefault();
    run();
  });
  $('#cancel').addEventListener('click', () => state.engine.cancel());

  elements.colormap.addEventListener('change', async () => {
    const name = elements.colormap.value;
    try {
      const lut = await state.engine.colormap(name);
      if (elements.colormap.value !== name) return;
      state.lut = lut;
      if (state.analysis) {
        heatmap.setLut(lut);
        network.setLut(lut);
      }
    } catch (error) {
      showError(error);
    }
  });
  $('#trace').addEventListener('change', (event) => heatmap.setTrace(event.target.value));
  elements.hide.addEventListener('change', applyFilter);
  elements.hideMax.addEventListener('change', applyFilter);
  $('#zoom-in').addEventListener('click', () => heatmap.zoom(2));
  $('#zoom-out').addEventListener('click', () => heatmap.zoom(0.5));
  $('#zoom-reset').addEventListener('click', () => heatmap.analysis && heatmap.reset());

  // Files and choices made before the engine was ready, or restored by the browser.
  if (elements.file.files[0]) setFiles([...elements.file.files]);
  if (elements.blank.files[0]) chooseBlank(elements.blank.files[0]);
  heatmap.setTrace($('#trace').value);
  updateControls();
}

start();
