// Page controller: file choice, settings, loading, sessions, the workflow tabs and the views on them.
import { annotations } from './annotations.js';
import { bus } from './bus.js';
import { createExample } from './demo.js';
import { Engine } from './engine.js';
import { assigned } from './assigned.js';
import { review } from './review.js';
import { applySession, createSession, mismatches, parseSession } from './session.js';
import { usage } from './telemetry.js';
import { CompareView } from './views/compare.js';
import { Explorer } from './views/explorer.js';
import { setupExports } from './views/export.js';
import { FeaturesView } from './views/features.js';
import { LIBRARY_FILE, LibraryView } from './views/library.js';
import { MirrorDialog } from './views/mirror.js';
import { NetworkView } from './views/network.js';
import { Plot } from './views/plot.js';
import { SettingsForm } from './views/settings.js';
import { $, fileStem, formatCount, h, metricLabel, RUN_FILE, saveBlob, setupTabs } from './views/util.js';

const VERSION = '3.0.0';
const STAGES = {
  read: 'Reading file', score: 'Scoring spectrum pairs', cluster: 'Clustering', search: 'Searching library', export: 'Writing export',
};
/** Vendor formats people commonly try, which msconvert turns into mzML. */
const CONVERTIBLE = /\.(qgd|yep)$/i;
/** Files of a Bruker or Agilent run, which is the whole `.d` folder. */
const IN_D_FOLDER = /\.(d|baf|tdf|tdf_bin|tsf|tsf_bin)$/i;
/** Files of a Waters run, which is the whole `.raw` folder. */
const IN_RAW_FOLDER = /^(_func\d+\.(dat|idx|sts|cdt)|_functns\.inf|_header\.txt|_extern\.inf)$/i;
/** MS2 tolerances offered as one-click presets. */
const MS2_PRESETS = {
  high: { 'ms2.tolerance.da': 0.01, 'ms2.tolerance.ppm': 10 },
  trap: { 'ms2.tolerance.da': 0.35, 'ms2.tolerance.ppm': 0 },
};
/** MS2 tolerances from this width up are ion-trap ones; narrower ones miss most ion-trap matches. */
const ION_TRAP_MIN_DA = 0.1;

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
  /** "Open another" shows the file form again while a run stays loaded. */
  choosing: false,
  busy: false,
  /** A network threshold change is rescoring the level. */
  rescoring: false,
  /** Set while the ion-trap preset is in the form: `file` it was chosen for, null until one is read. */
  trap: null,
  /** The preset was taken back for a new file, which the overview of that file has to say. */
  toleranceReset: false,
  /** A session that was opened and waits for its run. */
  session: null,
  /** Library provenance of candidates restored from a session, while they are still shown. */
  restoredLibrary: null,
  /** The settings form as it starts, as JSON, to tell whether it has been changed. */
  defaultParams: '',
  /** Settings as they were before a session was opened, while it still waits. */
  settingsBefore: null,
};

const elements = {
  file: $('#file'), blank: $('#blank'), blankClear: $('#blank-clear'), drop: $('#drop-zone'),
  load: $('#load'), example: $('#example'), reload: $('#reload'), openAnother: $('#open-another'),
  resolutionApply: $('#resolution-apply'), sessionOpen: $('#session-open'), sessionSave: $('#session-save'),
  sessionFile: $('#session-file'),
};

let settings;
let compare;
let network;
let explorer;
let features;
let library;
/** TIC plot of the overview, and the acquisition index of each of its points. */
let preview;
let previewScans = [];
let selectTab;
let stage = '';

function showError(error) {
  console.warn(error);
  $('#error-text').textContent = error?.message || String(error);
  $('#error-partial').hidden = true;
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
  elements.resolutionApply.disabled = !ready;
  elements.sessionOpen.disabled = !ready;
  elements.sessionSave.disabled = !ready || !state.loaded;
  $('#session-apply').disabled = !ready;
  elements.openAnother.disabled = state.busy;
  elements.file.disabled = state.busy;
  $('#folder-choose').disabled = state.busy;
  elements.blank.disabled = state.busy;
  const compared = Boolean(compare?.current());
  for (const button of document.querySelectorAll('[data-export], [data-figure]')) button.disabled = working || !compared;
  $('#export-menu [data-report]').disabled = working || !state.loaded?.dataset.run.ms2;
  $('#export-note').hidden = compared;
  for (const input of document.querySelectorAll('#network-form input')) input.disabled = state.busy;
  const modified = compare?.modifiedMetric();
  for (const button of document.querySelectorAll('[data-modified]')) {
    button.hidden = !modified;
    button.disabled = working;
    if (!modified) continue;
    const label = metricLabel(modified);
    button.textContent = `Compare with ${label[0].toLowerCase()}${label.slice(1)}`;
  }
  compare?.setBusy(working);
  library?.setBusy(working);
  features?.setBusy(working);
  updateTabs();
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
  $('#progress-label').textContent = label;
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

/** Why a tab cannot be used, as `[short, long]`, or null if it can. */
function tabBlocker(name) {
  if (name === 'data') return null;
  if (!state.loaded) return ['needs a run', 'Open a run on the Data tab first.'];
  const { levels, run } = state.loaded.dataset;
  if (name === 'features' && !run.ms2) return ['no MS2', 'Features are built from MS2 spectra, and this run has none.'];
  return null;
}

function updateTabs() {
  for (const tab of $('#app-tabs').children) {
    const blocker = tabBlocker(tab.id.slice('tab-'.length));
    tab.setAttribute('aria-disabled', String(Boolean(blocker)));
    tab.title = blocker?.[1] ?? '';
    const why = tab.querySelector('.tab-why');
    if (why) why.textContent = blocker ? `(${blocker[0]})` : '';
  }
  for (const button of document.querySelectorAll('[data-goto]')) button.disabled = Boolean(tabBlocker(button.dataset.goto));
  if ($('#app-tabs [aria-selected="true"]').getAttribute('aria-disabled') === 'true') showTab('data');
}

function onTab(tab) {
  if (tab.id === 'tab-explore') {
    usage.feature('explorer');
  }
}

/** Bring a workflow tab to the front. Returns false if it cannot be used yet. */
function showTab(name) {
  const tab = $(`#tab-${name}`);
  if (tab.getAttribute('aria-disabled') === 'true') return false;
  selectTab(tab);
  onTab(tab);
  return true;
}

/** The Data tab shows the file form, or the run overview beside the comparison; the header names a loaded run. */
function layoutData() {
  const { loaded, choosing } = state;
  const shown = Boolean(loaded) && !choosing;
  $('#open-card').hidden = shown;
  $('#open-cancel').hidden = !loaded;
  $('#overview').hidden = !shown;
  // One form for both: under the file before a run is read, in the sidebar afterwards.
  $(shown ? '#settings-slot' : '#settings-home').append($('#settings-card'));
  $('#data-bench').classList.toggle('solo', !shown);
  $('#compare-view').hidden = !shown;
  $('#tic-card').hidden = !shown || !previewScans.length;
  $('#run-chip').hidden = !loaded;
  elements.openAnother.hidden = !loaded;
  if (choosing) compare?.mirror.close();
  updateStale();
}

/** What to tell someone who offers a file that cannot be opened as a run. */
function unsupported(name) {
  const convert = `msconvert "${name}" --mzML --filter "peakPicking vendor msLevel=1-"`;
  if (LIBRARY_FILE.test(name)) {
    return `"${name}" is a spectral library. Open a run first, then load the library in the Annotate tab.`;
  }
  if (IN_D_FOLDER.test(name)) {
    return `"${name}" belongs to a .d folder. Use "Choose a folder", or drop the whole folder.`;
  }
  if (IN_RAW_FOLDER.test(name)) {
    return `"${name}" belongs to a Waters .raw folder. Use "Choose a folder", or drop the whole folder.`;
  }
  if (/\.wiff2$/i.test(name)) {
    return `PASS does not read "${name}": .wiff2 files are encrypted. Choose or drop the .wiff and .wiff.scan of the run together, or convert it to mzML with ProteoWizard msconvert:\n${convert}`;
  }
  if (/\.wiff(\.scan)?$/i.test(name)) {
    const wiff = name.replace(/\.scan$/i, '');
    return `A SCIEX run is two files. Choose or drop "${wiff}" and "${wiff}.scan" together.`;
  }
  if (CONVERTIBLE.test(name)) {
    return `PASS does not read "${name}". Convert it to mzML with ProteoWizard msconvert:\n${convert}`;
  }
  if (/\.(zip|7z|rar|tar|tgz)(\.gz)?$/i.test(name)) {
    return `"${name}" is an archive. Unpack it and choose the file inside.`;
  }
  return `"${name}" is not a format PASS reads: mzML, mzXML, mzData, netCDF (.cdf), MGF, MS1 or MS2, also gzipped, Thermo .raw, Shimadzu .lcd or SCIEX .wiff with .wiff.scan. Other vendor files can be converted with ProteoWizard msconvert:\n${convert}`;
}

/**
 * A run that is a folder, in the shape the rest of the app expects of a file.
 * `files` holds `{path, file}`, with paths below the folder.
 */
function folderRun(name, files) {
  return {
    name,
    size: files.reduce((sum, { file }) => sum + file.size, 0),
    lastModified: files.reduce((latest, { file }) => Math.max(latest, file.lastModified), 0),
    files,
  };
}

function setFolder(run) {
  clearError();
  if (!run.files.length) {
    showError(new Error(`The folder "${run.name}" is empty.`));
    return;
  }
  $('#file-note').hidden = true;
  state.file = run;
  $('#file-name').textContent = run.name;
  updateControls();
}

/** The files below a dropped folder. */
async function folderEntries(directory, below = '') {
  const reader = directory.createReader();
  const found = [];
  // `readEntries` returns a part of the folder each time, and nothing at the end.
  for (;;) {
    const entries = await new Promise((resolve, reject) => reader.readEntries(resolve, reject));
    if (!entries.length) return found;
    for (const entry of entries) {
      const path = `${below}${entry.name}`;
      if (entry.isDirectory) found.push(...await folderEntries(entry, `${path}/`));
      else found.push({ path, file: await new Promise((resolve, reject) => entry.file(resolve, reject)) });
    }
  }
}

/** The first SCIEX run among `files`, as the two files of one run; `null` without a `.wiff` and its `.wiff.scan`. */
function sciexRun(files) {
  for (const wiff of files) {
    if (!/\.wiff$/i.test(wiff.name)) continue;
    const partner = `${wiff.name}.scan`.toLowerCase();
    const scan = files.find(({ name }) => name.toLowerCase() === partner);
    if (scan) return folderRun(wiff.name, [wiff, scan].map((file) => ({ path: file.name, file })));
  }
  return null;
}

/** Take the first run of the files offered, and explain about the rest. */
function setFiles(files) {
  clearError();
  const pair = sciexRun(files);
  const file = pair ?? files.find((candidate) => RUN_FILE.test(candidate.name)) ?? null;
  if (!file && files.length) {
    showError(new Error(files.slice(0, 3).map(({ name }) => unsupported(name)).join('\n\n')));
  }
  const used = pair ? 2 : 1;
  const note = $('#file-note');
  note.hidden = !file || files.length <= used;
  note.textContent = note.hidden
    ? ''
    : `PASS analyses one run at a time. Using "${file.name}"; other files ignored: ${formatCount(files.length - used)}.`;
  state.file = file;
  $('#file-name').textContent = file ? file.name : '';
  updateControls();
}

/** Whether two picks are of the same file on disk. */
const sameFile = (a, b) => a.name === b.name && a.size === b.size && a.lastModified === b.lastModified;

function setBlank(file) {
  state.blank = file;
  elements.blankClear.hidden = !file;
  if (!file) elements.blank.value = '';
  updateStale();
}

/** Take a blank picked by the user (or restored by the browser), if it can be a run. */
function chooseBlank(file) {
  if (file && !RUN_FILE.test(file.name)) {
    showError(new Error(`The blank cannot be used. ${unsupported(file.name)}`));
    file = null;
  }
  setBlank(file);
}

/** Offer a reload when the settings or blank no longer match the loaded data, and mark the preset in use. */
function updateStale() {
  const loaded = state.loaded;
  const params = settings.validate();
  const wanted = loaded && readParams(loaded.file);
  $('#settings-stale').hidden = !loaded
    || (loaded.blank === state.blank && (!wanted || JSON.stringify(wanted) === JSON.stringify(loaded.params)));
  for (const button of document.querySelectorAll('[data-preset]')) {
    button.setAttribute('aria-pressed', String(Boolean(settings.defaults) && settings.matches(MS2_PRESETS[button.dataset.preset])));
  }
  // Beside a loaded run there is no room for the advice, and the file's own warning gives it.
  const unchanged = loaded && !state.choosing ? 'defaults' : 'defaults suit high-resolution MS2; open for ion trap';
  $('#settings-state').textContent = !params ? 'needs correction'
    : JSON.stringify(params) === state.defaultParams ? unchanged : 'changed';
}

/** The settings `file` is read with, or null if one is invalid. A cut file read on request stays so. */
function readParams(file) {
  const params = settings.validate();
  if (params && state.partial === file) params.read_partial = true;
  return params;
}

/** Six significant digits hide the f32 round-off of the parameters. */
const short = (value) => String(Number(value.toPrecision(6)));

/** Warn when the MS2 tolerance does not suit the analyser the file records, in either direction. */
function updateResolutionWarning() {
  const { dataset, params } = state.loaded;
  const { run } = dataset;
  const { da, ppm } = params.ms2.tolerance;
  const trap = run.lowResolutionMs2;
  const wrong = Boolean(run.ms2) && (trap ? da < ION_TRAP_MIN_DA : da >= ION_TRAP_MIN_DA);
  $('#resolution-warning').hidden = !wrong;
  if (!wrong) return;
  const read = `read with a tolerance of ${short(da)} Da (${short(ppm)} ppm)`;
  $('#resolution-title').textContent = trap ? 'Ion-trap (low-resolution) MS2.' : 'Wide MS2 tolerance.';
  $('#resolution-text').textContent = trap
    ? `The MS2 spectra of this run were recorded in an ion trap, but were ${read}. Most true fragment matches are missed, so scores, networks and library search are unreliable.`
    : `The file does not record an ion trap for its MS2 spectra, but they were ${read}. Unrelated fragments can match by chance, so scores, networks and library search can be too high. Keep it only if you know the fragments are low resolution.`;
  elements.resolutionApply.textContent = trap
    ? 'Use ion-trap tolerance (0.35 Da) and read again'
    : 'Use high-resolution tolerance (0.01 Da) and read again';
}

/** The category of a failed load for usage statistics; the message itself is never sent. */
function loadOutcome({ message }) {
  if (/truncated|is incomplete:|is cut off|closing <\/mzml>/i.test(message)) return 'truncated';
  if (/(out of|not enough) memory/i.test(message)) return 'out_of_memory';
  if (/invalid input file|damaged|file is empty/i.test(message)) return 'bad_file';
  return 'other';
}

/** Take back an ion-trap preset chosen for another file, so that it is not applied to this one unseen. */
function resetCarriedTolerance(file) {
  const chosenFor = state.trap?.file;
  if (!chosenFor || sameFile(chosenFor, file) || !settings.matches(MS2_PRESETS.trap)) return;
  const { da, ppm } = settings.defaults.ms2.tolerance;
  settings.assign({ 'ms2.tolerance.da': Number(short(da)), 'ms2.tolerance.ppm': Number(short(ppm)) });
  state.trap = null;
  state.toleranceReset = true;
}

async function load(file, blank) {
  resetCarriedTolerance(file);
  const params = readParams(file);
  if (!params) {
    showTab('data');
    $('#settings-card').open = true;
    showError(new Error('Some settings are invalid. Correct the highlighted fields and try again.'));
    settings.focusFirstError();
    return;
  }
  let dataset;
  let failure;
  const count = file !== state.example && !state.counted.has(file);
  // The previous run stays on screen, and in the engine, until this one is read.
  const done = await runTask('Reading file', async () => {
    try {
      dataset = await state.engine.load(file, blank ? { params, blank } : { params });
    } catch (error) {
      failure = error;
      // A damaged blank is not a failure of the run that would be reported.
      if (count && error.name !== 'AbortError' && !error.message.includes('blank file')) {
        usage.load({ outcome: loadOutcome(error), sizeBytes: file.size, gzip: /\.gz$/i.test(file.name) });
      }
      throw error;
    }
  });
  if (!done) {
    // A cut file is read only when asked for; the error says how much it still holds.
    if (failure?.message.includes('can still be read')) {
      const button = $('#error-partial');
      button.hidden = false;
      button.onclick = () => {
        state.partial = file;
        load(file, blank);
      };
    }
    return;
  }
  if (count) {
    state.counted.add(file);
    const { ms1, ms2, compressed, profile, polarity, instrument } = dataset.run;
    usage.load({ outcome: 'ok', sizeBytes: file.size, ms1, ms2, gzip: compressed, profile, polarity, instrument });
  }
  compare.clear();
  network.clear();
  explorer.clear();
  library.clear();
  // Provenance restored from a session belongs to the run it was restored on.
  state.restoredLibrary = null;
  features.clear();
  preview.setData(null);
  previewScans = [];
  // Marks and chosen structures belong to one run; reading it again with other settings keeps them.
  if (state.loaded && !sameFile(state.loaded.file, file)) {
    review.clear();
    assigned.replace([]);
  }
  if (state.trap) state.trap = settings.matches(MS2_PRESETS.trap) ? { file } : null;
  if (state.toleranceReset) {
    const { da, ppm } = params.ms2.tolerance;
    dataset.warnings = [...dataset.warnings,
      `The ion-trap preset was chosen for the previous file, so the MS2 tolerance was returned to ${short(da)} Da (${short(ppm)} ppm) for this one.`];
    state.toleranceReset = false;
  }
  if (!state.session) $('#session-note').hidden = true;
  dataset.params = params;
  state.loaded = { dataset, params, file, blank };
  state.choosing = false;
  layoutData();
  showOverview();
  updateResolutionWarning();
  updateStale();
  updateControls();
  showTab('data');
  $('#tab-data').focus({ preventScroll: true });
  try {
    compare.setDataset(dataset);
    const scans = await explorer.setDataset(dataset);
    if (scans) {
      library.setDataset(dataset, scans);
      previewScans = explorer.ms1;
      preview.setData(explorer.traceData($('#tic-trace').value));
      layoutData();
      // After the library view, which drops the candidates of the previous run.
      await resumeSession();
      // Resuming a session may have read the file again, which does the rest itself.
      // The comparison is what the run is opened for, so it starts without being asked.
      if (state.loaded.dataset === dataset) await compare.run();
      if (state.loaded.dataset === dataset) await features.setDataset(dataset);
    }
  } catch (error) {
    if (error.name !== 'AbortError') showError(error);
  }
}

/** Say where an opened session stands; `apply` offers to put it on a run it was not saved for. */
function showSessionNote(message, { apply = false, done = false } = {}) {
  $('#session-text').textContent = message;
  $('#session-apply').hidden = !apply;
  $('#session-discard').textContent = state.session ? 'Discard session' : 'Dismiss';
  // Only a session that is in place, with nothing left to do, is not a warning.
  $('#session-note').classList.toggle('warn', !done);
  $('#session-note').classList.toggle('info', done);
  $('#session-note').hidden = false;
}

/**
 * Put the waiting session on the loaded run if it is the run it was saved for,
 * or if `force`. A run read with other settings is read again first.
 */
async function resumeSession(force = false) {
  const { session, loaded } = state;
  if (!session || !loaded) return;
  session.force ||= force;
  const different = mismatches(session, loaded);
  if (different.length && !session.force) {
    const { name, ms1, ms2 } = session.file;
    showSessionNote(`The opened session was saved for "${name}" (${formatCount(ms1)} MS1, ${formatCount(ms2)} MS2). `
      + `The loaded run differs in ${different.join(', ')}. Open that file to restore the session. Applied to this run, `
      + 'its candidates and review marks may land on the wrong spectra.', { apply: true });
    return;
  }
  const params = readParams(loaded.file);
  if (params && JSON.stringify(params) !== JSON.stringify(loaded.params)) {
    // `load` comes back here once the run is read with these settings.
    await load(loaded.file, state.blank);
    return;
  }
  applySession(session);
  state.restoredLibrary = session.library;
  state.session = null;
  state.settingsBefore = null;
  const blankNote = session.blank && session.blank !== loaded.blank?.name
    ? ` It was saved with the blank "${session.blank}": choose that file and read the run again for the same results.`
    : '';
  const counted = (n, what) => `${formatCount(n)} ${what}${n === 1 ? '' : 's'}`;
  const restored = [counted(session.annotations.length, 'library candidate'), counted(session.review.length, 'review mark')];
  if (session.structures.length) restored.push(counted(session.structures.length, 'possible structure'));
  showSessionNote(`Session restored: ${restored.join(', ')}. The library itself is not part of a session.${blankNote}`, { done: !blankNote });
}

async function openSession(file) {
  clearError();
  let session;
  try {
    session = parseSession(await file.text());
  } catch (error) {
    showError(error);
    return;
  }
  // Kept so that rejecting or discarding the session gives the settings back.
  state.settingsBefore ??= settings.snapshot();
  settings.fill(session.params);
  state.trap = null;
  if (!settings.validate()) {
    restoreSettings();
    updateStale();
    showError(new Error('The session holds invalid settings and was not opened.'));
    return;
  }
  state.session = session;
  updateStale();
  if (state.loaded && !mismatches(session, state.loaded).length) {
    await resumeSession();
    return;
  }
  const { name, ms1, ms2 } = session.file;
  const blankNote = session.blank ? ` and the blank "${session.blank}"` : '';
  showSessionNote(`Session opened. Now open "${name}" (${formatCount(ms1)} MS1, ${formatCount(ms2)} MS2)${blankNote} `
    + 'to restore it; its settings are already filled in.', { apply: Boolean(state.loaded) });
}

/** Provenance of the library candidates on screen, or null. */
const libraryProvenance = () => state.restoredLibrary ?? library.provenance();

async function saveSession() {
  const { loaded } = state;
  if (!loaded) return;
  const thresholds = compare.current() ? network.thresholds : null;
  try {
    const text = createSession(loaded, thresholds, libraryProvenance());
    await saveBlob(`${fileStem(loaded.dataset.fileName)}_session.json`, new Blob([text], { type: 'application/json' }));
  } catch (error) {
    if (error.name !== 'AbortError') showError(error);
  }
}

function setupSessions() {
  annotations.subscribe(() => { state.restoredLibrary = null; });
  elements.sessionOpen.addEventListener('click', () => elements.sessionFile.click());
  elements.sessionFile.addEventListener('change', () => {
    const [file] = elements.sessionFile.files;
    // Cleared so that picking the same file again opens it again.
    elements.sessionFile.value = '';
    if (file) openSession(file);
  });
  elements.sessionSave.addEventListener('click', saveSession);
  $('#session-apply').addEventListener('click', () => resumeSession(true));
  $('#session-discard').addEventListener('click', () => {
    if (state.session) {
      restoreSettings();
      updateStale();
    }
    state.session = null;
    $('#session-note').hidden = true;
  });
}

/** Undo what opening a session did to the settings form. */
function restoreSettings() {
  if (state.settingsBefore) settings.restore(state.settingsBefore);
  state.settingsBefore = null;
}

function summaryCard(title, rows) {
  return h('div', { class: 'level-card' },
    h('h3', {}, title),
    h('dl', {}, ...rows.flatMap(([term, value]) => [h('dt', {}, term), h('dd', {}, value)])));
}

function runCard(run) {
  const rows = [
    ['Spectra', `${formatCount(run.spectra)} (${formatCount(run.ms1)} MS1, ${formatCount(run.ms2)} MS2)`],
    ['Retention time', `${run.rtMin.toFixed(2)}\u2013${run.rtMax.toFixed(2)} min`],
    ['m/z range', `${run.mzMin.toFixed(2)}\u2013${run.mzMax.toFixed(2)}`],
    ['Polarity', run.polarity],
    ['Data type', run.profile ? 'profile' : 'centroid or not stated'],
    ['Instrument', run.instrument ?? 'not stated'],
  ];
  if (run.lowResolutionMs2) rows.push(['MS2 analyser', 'ion trap (low resolution)']);
  return summaryCard('Run', rows);
}

/** Median share of the isolation window that the precursor ion accounts for. */
function purityText(purity) {
  const known = purity.filter(Number.isFinite).sort();
  if (!known.length) return 'unknown';
  const median = (known[(known.length - 1) >> 1] + known[known.length >> 1]) / 2;
  return `median ${Math.round(100 * median)}% (known for ${formatCount(known.length)} of ${formatCount(purity.length)})`;
}

/** How intense the spectra are, to choose an absolute intensity limit by. */
function basePeakText(strongest) {
  const sorted = Float32Array.from(strongest).sort();
  const middle = sorted[sorted.length >> 1];
  if (middle < 100) return `median ${Number(middle.toPrecision(2))}`;
  return `median ${middle < 1e5 ? formatCount(middle) : middle.toExponential(1)}`;
}

function chargeText(charges) {
  const counts = new Map();
  for (const charge of charges) counts.set(charge, (counts.get(charge) ?? 0) + 1);
  return [...counts].sort(([a], [b]) => a - b)
    .map(([charge, n]) => `${charge || 'unknown'} (${formatCount(n)})`).join(', ');
}

function levelCard(level, info, params) {
  const { n, summary } = info;
  const { tolerance } = params[`ms${level}`];
  const rows = [
    ['Spectra', formatCount(n)],
    ['Peaks kept', `${formatCount(summary.peaksKept)} of ${formatCount(summary.peaksIn)}`],
    ['Base peak', basePeakText(info.strongest)],
  ];
  // These can never reach the minimum number of matched peaks.
  if (summary.sparseSpectra) {
    rows.push([`Under ${formatCount(params.network.min_matched)} peaks`, `${formatCount(summary.sparseSpectra)} spectra`]);
  }
  rows.push(['m/z tolerance', `${short(tolerance.da)} Da or ${short(tolerance.ppm)} ppm`]);
  if (level === 2) rows.push(['Precursor charge', chargeText(info.charge)], ['Precursor purity', purityText(info.purity)]);
  if (summary.centroidedProfile) rows.push(['Centroided from profile', formatCount(summary.centroidedProfile)]);
  if (summary.blankRemoved) rows.push(['Blank peaks removed', formatCount(summary.blankRemoved)]);
  if (summary.backgroundRemoved) rows.push(['Background peaks removed', formatCount(summary.backgroundRemoved)]);
  return summaryCard(`MS${level}`, rows);
}

/** Fill the run chip and the overview of the Data tab. */
function showOverview() {
  const { dataset, params, blank } = state.loaded;
  const { run } = dataset;
  $('#run-file').textContent = dataset.fileName;
  $('#run-file').title = dataset.fileName;
  $('#run-counts').textContent = `${run.polarity} polarity \u00b7 ${formatCount(run.ms1)} MS1 \u00b7 ${formatCount(run.ms2)} MS2`;
  $('#summary-blank').hidden = !blank;
  $('#summary-blank').textContent = blank ? `Blank: ${blank.name}` : '';

  const levels = [1, 2].filter((level) => dataset.levels[level]?.n > 0);
  $('#summary-levels').replaceChildren(
    runCard(run),
    ...levels.map((level) => levelCard(level, dataset.levels[level], params)));
  $('#example-note').hidden = state.loaded.file !== state.example;

  const warnings = [...dataset.warnings];
  // The limit is in the counts of the file, which differ widely between instruments.
  for (const level of levels) {
    const { n, peaks, strongest } = dataset.levels[level];
    const limit = params[`ms${level}`].min_intensity;
    const emptied = peaks.reduce((count, kept) => count + (kept === 0), 0);
    if (limit > 0 && emptied >= n / 2) {
      warnings.push(`The absolute minimum intensity of ${short(limit)} left no peaks in ${formatCount(emptied)} of ${formatCount(n)} MS${level} spectra `
        + `(base peak: ${basePeakText(strongest)}). Lower it in Processing settings.`);
    }
  }
  if (!levels.length) warnings.push('The file contains no MS1 or MS2 spectra with peaks, so there is nothing to compare.');
  if (run.profile) {
    warnings.push('This run contains profile data. PASS centroids it before comparing spectra, unless turned off in the advanced settings; '
      + 'Explore shows the profile as recorded. Vendor peak picking in msconvert gives better centroids.');
  }
  $('#warnings').hidden = !warnings.length;
  $('#warnings').open = false;
  $('#warnings-title').textContent = warnings.length === 1 ? '1 warning' : `${formatCount(warnings.length)} warnings`;
  $('#warnings-list').replaceChildren(...warnings.map((warning) => h('li', {}, warning)));
  // A run that is only partly there must not look like a whole one.
  const partly = dataset.warnings.filter((warning) => warning.startsWith('Only part of'));
  $('#partial-note').hidden = !partly.length;
  $('#partial-note').textContent = partly.join(' ');

  $('#settings-card').open = false;
}

/** A comparison succeeded; the network is built from it. */
function onAnalysis(analysis, levelInfo, lut, params) {
  usage.feature('compare');
  if (analysis.order === 'cluster') usage.feature('cluster-order');
  network.setAnalysis(analysis, levelInfo, lut, params);
  network.fileName = state.loaded.dataset.fileName;
  updateControls();
  if (compare.showsNetwork()) network.compute();
}

/** The user chose a faster comparison: read the run again with fewer peaks. */
function onFewerPeaks(level, topN) {
  settings.assign({ [`ms${level}.top_n`]: topN });
  load(state.loaded.file, state.blank);
}

/** The Network view of the comparison came to the front. */
function onNetwork() {
  usage.feature('network');
  network.compute();
}

function setupFiles() {
  elements.file.addEventListener('change', () => setFiles([...elements.file.files]));
  const folder = $('#folder');
  $('#folder-choose').addEventListener('click', () => folder.click());
  folder.addEventListener('change', () => {
    const files = [...folder.files];
    if (!files.length) return;
    const name = files[0].webkitRelativePath.split('/')[0];
    setFolder(folderRun(name, files.map((file) => ({ path: file.webkitRelativePath.slice(name.length + 1), file }))));
    folder.value = '';
    if (state.file) elements.load.focus();
  });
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
    // Entries must be taken now: the list is emptied when the handler returns.
    const directory = [...event.dataTransfer.items]
      .map((item) => item.webkitGetAsEntry?.())
      .find((entry) => entry?.isDirectory);
    if (directory) {
      if (blankField.contains(event.target)) {
        showError(new Error('A folder cannot be used as the blank. Choose a single file, such as an .mzML.'));
        return;
      }
      state.choosing = Boolean(state.loaded);
      layoutData();
      showTab('data');
      elements.file.value = '';
      folderEntries(directory).then((entries) => {
        setFolder(folderRun(directory.name, entries));
        if (state.file) elements.load.focus();
      }, () => showError(new Error(`The folder "${directory.name}" could not be read.`)));
      return;
    }
    if (!files.length) {
      showError(new Error('Nothing that can be opened was dropped. Drop a run, such as an .mzML file.'));
      return;
    }
    if (blankField.contains(event.target)) {
      elements.blank.files = files;
      chooseBlank(files[0]);
      return;
    }
    const dropped = [...files];
    if (state.loaded && dropped.every(({ name }) => LIBRARY_FILE.test(name))) {
      clearError();
      showTab('annotate');
      library.load(dropped[0]);
      return;
    }
    state.choosing = Boolean(state.loaded);
    layoutData();
    showTab('data');
    elements.file.value = '';
    setFiles(dropped);
    if (state.file) elements.load.focus();
  });

  elements.openAnother.addEventListener('click', () => {
    state.choosing = true;
    layoutData();
    showTab('data');
    elements.file.value = '';
    setFiles([]);
    elements.file.focus();
    elements.file.click();
  });
  $('#open-cancel').addEventListener('click', () => {
    state.choosing = false;
    elements.file.value = '';
    setFiles([]);
    layoutData();
    elements.openAnother.focus();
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

/** Popover menus (Export, and the comparison's options) close on a click elsewhere or on Escape. */
function setupMenus() {
  document.addEventListener('pointerdown', (event) => {
    for (const menu of document.querySelectorAll('details.menu[open]')) {
      if (!menu.contains(event.target)) menu.open = false;
    }
  });
  document.addEventListener('keydown', (event) => {
    const menu = event.key === 'Escape' && event.target.closest?.('details.menu[open]');
    if (!menu) return;
    // The Escape is spent here, not on whatever lies behind the menu.
    event.preventDefault();
    event.stopPropagation();
    menu.open = false;
    menu.querySelector('summary').focus();
  }, true);
}

function setupSettings() {
  settings = new SettingsForm({
    form: $('#settings'),
    basic: $('#settings-basic'),
    more: $('#settings-more'),
    advanced: $('#settings-advanced'),
    onChange: () => {
      // A tolerance edited by hand is the user's own, not the preset's.
      if (!settings.matches(MS2_PRESETS.trap)) state.trap = null;
      updateStale();
    },
  });
  const choosePreset = (name) => {
    settings.assign(MS2_PRESETS[name]);
    state.trap = name === 'trap' ? { file: state.loaded && !state.choosing ? state.loaded.file : null } : null;
    updateStale();
  };
  $('#settings-reset').addEventListener('click', () => {
    if (!settings.defaults) return;
    settings.reset();
    state.trap = null;
    updateStale();
  });
  for (const button of document.querySelectorAll('[data-preset]')) {
    button.addEventListener('click', () => choosePreset(button.dataset.preset));
  }
  elements.resolutionApply.addEventListener('click', () => {
    choosePreset(state.loaded.dataset.run.lowResolutionMs2 ? 'trap' : 'high');
    load(state.loaded.file, state.blank);
  });
}

/** Every `.sidebar-toggle` collapses its workbench's sidebar, whichever view built it. */
function setupSidebars() {
  document.addEventListener('click', (event) => {
    const button = event.target.closest('.sidebar-toggle');
    if (!button) return;
    const collapsed = button.closest('.workbench').classList.toggle('collapsed');
    button.setAttribute('aria-expanded', String(!collapsed));
    button.textContent = collapsed ? '\u203a' : '\u2039 Hide';
    button.setAttribute('aria-label', collapsed ? 'Show panel' : 'Hide panel');
  });
}

async function start() {
  $('#version').textContent = VERSION;
  $('#cite-version').textContent = VERSION;
  $('#about-open').addEventListener('click', () => $('#about-dialog').showModal());
  $('#error-close').addEventListener('click', clearError);
  usage.init($('#usage'));
  selectTab = setupTabs($('#app-tabs'), onTab);
  document.addEventListener('click', ({ target }) => {
    const button = target.closest?.('[data-goto], [data-modified]');
    if (!button) return;
    if (button.dataset.modified !== undefined) compare.compareModified();
    else if (showTab(button.dataset.goto)) $(`#tab-${button.dataset.goto}`).focus();
  });
  updateTabs();
  setupSidebars();
  setupMenus();
  setupSettings();
  setupFiles();

  try {
    state.engine = new Engine({ onProgress });
    settings.setDefaults(await state.engine.defaultParams());
    state.defaultParams = JSON.stringify(settings.validate());
  } catch (error) {
    state.engine = null;
    showError(new Error(`PASS could not start. It needs a current browser with WebAssembly and module workers, and must be served over http or https. Details: ${error.message || error}`));
    return;
  }

  const { engine } = state;
  const mirror = new MirrorDialog({ engine, onError: showError });
  compare = new CompareView({
    root: $('#compare-view'),
    controls: $('#compare-controls'),
    engine,
    runTask,
    mirror,
    onError: showError,
    onAnalysis,
    onNetwork,
    onFewerPeaks,
  });
  network = new NetworkView({
    root: compare.networkRoot,
    controls: compare.networkControls,
    tools: compare.networkTools,
    engine,
    mirror,
    onError: showError,
    onPending: setRescoring,
    onSupersede: () => { if (state.rescoring) engine.cancel(); },
  });
  explorer = new Explorer({ engine, onError: showError });
  library = new LibraryView({ root: $('#library-view'), engine, runTask, mirror, onError: showError });
  features = new FeaturesView({ root: $('#features-view'), engine, runTask, mirror, onError: showError });
  preview = new Plot({
    canvas: $('#tic-canvas'),
    readout: $('#tic-readout'),
    live: $('#tic-live'),
    describe: (i) => {
      const [{ x, y }] = preview.data.series;
      const name = $('#tic-trace').value === 'bpc' ? 'BPI' : 'TIC';
      return `${x[i].toFixed(3)} min, ${name} ${y[i].toExponential(3)}`;
    },
    onSelect: (i) => bus.emit('show-spectrum', previewScans[i]),
  });
  $('#tic-trace').addEventListener('change', (event) => preview.setData(explorer.traceData(event.target.value)));
  setupExports({
    engine,
    current: () => {
      const analysis = compare.current();
      return analysis && { analysis, fileName: state.loaded.dataset.fileName };
    },
    levelInfo: (level) => state.loaded.dataset.levels[level],
    provenance: libraryProvenance,
    printReport: () => features.printReport(libraryProvenance()),
    compare,
    network,
    runTask,
    onError: showError,
  });
  setupSessions();
  bus.on('show-spectrum', (index) => { if (showTab('explore')) explorer.open(index); });
  bus.on('show-xic', (mz) => { if (showTab('explore')) explorer.showXicOf(mz); });
  $('#cancel').addEventListener('click', () => engine.cancel());

  // Files and choices made before the engine was ready, or restored by the browser.
  updateStale();
  if (elements.file.files[0]) setFiles([...elements.file.files]);
  if (elements.blank.files[0]) chooseBlank(elements.blank.files[0]);
  updateControls();
}

start();
