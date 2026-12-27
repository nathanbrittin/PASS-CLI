// Annotate tab: MS2 spectra of the run against a spectral library, either a
// public one downloaded from this site or a file of the user's own. Hits are
// candidates ranked by spectral similarity, not identifications.
import { annotations, shortLabel } from '../annotations.js';
import { bus } from '../bus.js';
import { usage } from '../telemetry.js';
import { VirtualTable } from './table.js';
import {
  $, fileStem, formatBytes, formatCount, formatPrecursor, h, saveCsv,
} from './util.js';

export const LIBRARY_FILE = /\.(msp|mgf)$/i;

/** Written by tools/build-libraries.mjs. */
const LIBRARIES = new URL('../../libraries/', import.meta.url);
const ION_MODES = ['positive', 'negative'];
/** Candidates scoring within this of a spectrum's best are close alternatives. */
const CLOSE = 0.02;
/** A run whose precursors of known charge are at least this often 2+ or more looks like peptide data. */
const PEPTIDE_SHARE = 0.3;
/**
 * Search defaults. The precursor tolerance describes the MS1 accuracy, which the
 * MS2 analyser of a run says nothing about, so no run changes these.
 */
const DEFAULTS = { da: '0.01', ppm: '10', score: '0.7', matched: '6' };
const METRICS = [
  ['cosine', 'Cosine'], ['entropy', 'Spectral entropy'],
  ['modified-cosine', 'Modified cosine (analog search)'], ['modified-entropy', 'Modified entropy (analog search)'],
];

const field = (id, label, control) => {
  control.id = id;
  return h('div', { class: 'field' }, h('label', { for: id }, label), control);
};

const section = (title, ...children) =>
  h('details', { class: 'sidebar-section', open: true }, h('summary', {}, title), ...children);

const number = (attributes) => h('input', { type: 'number', inputmode: 'decimal', step: 'any', ...attributes });

/** Six significant digits hide the f32 round-off of the parameters. */
const short = (value) => String(Number(value.toPrecision(6)));

/** `accession`, linked to its record page for MassBank and GNPS identifiers. */
function accessionLink(accession) {
  const id = encodeURIComponent(accession);
  let href = null;
  if (accession.startsWith('MSBNK-')) href = `https://massbank.eu/MassBank/RecordDisplay?id=${id}`;
  else if (accession.startsWith('CCMSLIB')) href = `https://library.gnps2.org/gnpsspectrum?SpectrumID=${id}`;
  return href ? h('a', { href, rel: 'noopener noreferrer', target: '_blank' }, accession) : accession;
}

/**
 * A CSV field of text from a library. As in the engine's exports, a leading
 * formula sign gets a `'`, also after `;`, where some locales split cells.
 */
function csvText(value) {
  const formula = /^[=+\-@\t\r]/.test(value);
  if (!formula && !/[",;\r\n]/.test(value)) return value;
  const escaped = value.replaceAll('"', '""').replace(/;([=+\-@])/g, ";'$1");
  return `"${formula ? "'" : ''}${escaped}"`;
}

export class LibraryView {
  constructor({ root, engine, runTask, mirror, onError }) {
    this.engine = engine;
    this.runTask = runTask;
    this.mirror = mirror;
    this.onError = onError;
    /** The preloaded libraries this copy of the site holds, by choice value: {library, mode, entry}. */
    this.available = new Map();
    this.scope = '';
    /** What the engine holds: {name, entries, skipped, preloaded: choice value or null}. */
    this.library = null;
    this.dataset = null;
    this.scans = null;
    /** Share of multiply charged precursors, or 0 when the run does not look like peptide data. */
    this.peptide = 0;
    /** Settings of the search behind the current hits, or null. */
    this.searched = null;
    this.allColumns = false;
    this.busy = false;
    /** Hits of the last search, the same by query spectrum (best first), and the spectra it searched. */
    this.hits = [];
    this.groups = [];
    this.queries = undefined;
    this.metric = 'cosine';
    /** Set while this view itself writes the candidates that the others read. */
    this.publishing = false;
    /** The sidebar's search button, outside the sections so that it can stick to the bottom. */
    this.searchButton = h('button', { type: 'submit', form: 'library-search-form', class: 'primary' }, 'Search library');

    root.append(h('div', { class: 'workbench library-bench' }, this.buildSidebar(), this.buildWorkarea()));
    // Candidates from elsewhere (a restored session) replace those of a search here.
    annotations.subscribe(() => { if (!this.publishing) this.forget(); });
    this.clear();
    this.loadCatalog();
  }

  buildSidebar() {
    this.choice = h('select');
    this.caveat = h('p', { class: 'notice warn', hidden: true });
    this.facts = h('dl', { class: 'library-facts' });
    this.attribution = h('a', { target: '_blank', rel: 'noopener' }, 'Sources, authors and licences');
    this.modeNote = h('p', { class: 'notice warn', role: 'status', hidden: true });
    this.accept = h('input', { type: 'checkbox' });
    this.peptideText = h('p');
    this.peptideNote = h('div', { class: 'notice warn', role: 'status', hidden: true },
      this.peptideText,
      h('label', { class: 'check' }, this.accept, 'Use the small-molecule library anyway'));
    this.loadButton = h('button', { type: 'button' }, 'Load library');
    this.download = h('progress', { max: 1, hidden: true, 'aria-label': 'Library download' });
    this.preloaded = h('div', { class: 'library-preloaded', hidden: true },
      field('library-preloaded', 'Preloaded library', this.choice),
      this.caveat,
      this.facts,
      h('p', { class: 'help' }, this.attribution),
      this.modeNote,
      this.peptideNote,
      this.loadButton,
      this.download);
    this.unavailable = h('p', { class: 'help', hidden: true },
      'This copy of the site was built without the preloaded libraries (node tools/build-libraries.mjs adds them). '
      + 'Load a library file of your own.');
    this.input = h('input', { type: 'file', accept: '.msp,.mgf' });
    this.status = h('p', { class: 'help', role: 'status' }, 'No library loaded.');

    this.choice.addEventListener('change', () => this.describe());
    this.accept.addEventListener('change', () => this.update());
    this.loadButton.addEventListener('click', () => this.loadPreloaded());
    this.input.addEventListener('change', () => {
      const [file] = this.input.files;
      // Cleared so that picking the same file again reloads it.
      if (file) this.load(file).finally(() => { this.input.value = ''; });
    });

    this.metricSelect = h('select', {}, ...METRICS.map(([value, text]) => h('option', { value }, text)));
    this.da = number({ min: '0', value: DEFAULTS.da });
    this.ppm = number({ min: '0', value: DEFAULTS.ppm });
    this.minScore = number({ min: '0', max: '1', step: '0.05', value: DEFAULTS.score });
    this.minMatched = number({ min: '0', step: '1', value: DEFAULTS.matched });
    this.topK = number({ min: '1', max: '50', step: '1', value: '5' });
    this.toleranceNote = h('p', { class: 'help' });
    const form = h('form', { id: 'library-search-form', novalidate: true },
      field('library-metric', 'Metric', this.metricSelect),
      field('library-da', 'Precursor tolerance (Da)', this.da),
      field('library-ppm', 'Precursor tolerance (ppm)', this.ppm),
      field('library-score', 'Minimum score', this.minScore),
      field('library-matched', 'Minimum matched peaks', this.minMatched),
      field('library-topk', 'Candidates kept per spectrum', this.topK),
      this.toleranceNote);
    form.addEventListener('submit', (event) => {
      event.preventDefault();
      this.search();
    });
    form.addEventListener('input', () => this.checkStale());
    this.metricSelect.addEventListener('change', () => this.update());

    return h('aside', { class: 'sidebar', 'aria-label': 'Library and search settings' },
      h('button', { type: 'button', class: 'sidebar-toggle small' }, 'Hide panel'),
      section('Library',
        this.preloaded,
        this.unavailable,
        field('library-file', 'Your own library (.msp or .mgf)', this.input),
        h('p', { class: 'help' }, 'It is read in your browser and never uploaded.'),
        this.status),
      section('Search', form),
      h('div', { class: 'library-run' }, this.searchButton));
  }

  buildWorkarea() {
    this.filter = h('input', { type: 'search', placeholder: 'name, formula, InChIKey, accession, scan' });
    this.csv = h('button', { type: 'button' }, 'Save candidates as CSV');
    this.count = h('p', { class: 'help', 'aria-live': 'polite' });
    this.openFeatures = h('button', { type: 'button', class: 'small', 'data-goto': 'features', hidden: true }, 'Open Features');
    this.stale = h('p', { class: 'notice warn', role: 'status', hidden: true },
      'The search settings differ from the listed candidates. Search again to update them.');
    this.selection = h('section', { class: 'library-selection', 'aria-label': 'Candidates of the selected spectrum', hidden: true });
    const container = h('div');
    this.table = new VirtualTable({
      container,
      label: 'Library candidates by query spectrum',
      columns: this.columns(),
      onActivate: (i) => {
        this.select(this.groups[i]);
        this.openMatch(this.groups[i][0]);
      },
    });
    const all = h('input', { type: 'checkbox' });
    all.addEventListener('change', () => {
      this.allColumns = all.checked;
      this.table.setColumns(this.columns());
    });
    this.filter.addEventListener('input', () => this.applyFilter());
    this.csv.addEventListener('click', () => this.export());
    return h('div', { class: 'workarea library-work' },
      h('p', { class: 'help' },
        'Hits are candidates ranked by spectral similarity, not identifications. Click a row for its mirror plot.'),
      h('div', { class: 'toolbar' },
        field('library-filter', 'Filter', this.filter),
        h('label', { class: 'check' }, all, 'Show all columns'),
        this.csv),
      h('div', { class: 'library-count' }, this.count, this.openFeatures),
      this.stale,
      container,
      this.selection);
  }

  async loadCatalog() {
    try {
      const response = await fetch(new URL('catalog.json', LIBRARIES), { cache: 'no-cache' });
      if (!response.ok) throw new Error(`HTTP ${response.status}`);
      const catalog = await response.json();
      // The catalog is part of the source; the libraries exist only in a built copy.
      const listed = catalog.libraries.flatMap((library) =>
        ION_MODES.map((mode) => ({ library, mode, entry: library.modes[mode] })));
      const built = await Promise.all(listed.map(async ({ entry }) =>
        (await fetch(new URL(entry.file, LIBRARIES), { method: 'HEAD' })).ok));
      for (const [i, item] of listed.entries()) {
        if (!built[i]) continue;
        const { library, mode, entry } = item;
        const key = `${library.id}:${mode}`;
        this.available.set(key, item);
        this.choice.append(h('option', { value: key },
          `${library.name}, ${mode}: ${formatCount(entry.spectra)} spectra, ${formatBytes(entry.bytes)}`));
      }
      this.scope = catalog.scope;
      this.attribution.href = new URL(catalog.attribution, LIBRARIES).href;
    } catch (error) {
      console.warn(error);
    }
    this.preloaded.hidden = !this.available.size;
    this.unavailable.hidden = Boolean(this.available.size);
    this.choosePolarity();
    this.describe();
  }

  /** Select the chosen library's ion mode of the run's polarity. */
  choosePolarity() {
    const mode = this.dataset?.run.polarity === 'negative' ? 'negative' : 'positive';
    const id = this.available.get(this.choice.value)?.library.id;
    const keys = [...this.available.keys()];
    const key = keys.find((k) => k === `${id}:${mode}`)
      ?? keys.find((k) => k.endsWith(`:${mode}`)) ?? keys[0];
    if (key) this.choice.value = key;
  }

  /** Say what the chosen preloaded library holds. */
  describe() {
    const chosen = this.available.get(this.choice.value);
    if (chosen) {
      const { library, entry: { spectra, compounds, bytes, licences } } = chosen;
      this.caveat.hidden = !library.caveat;
      this.caveat.textContent = library.caveat ? `This library is ${library.caveat}.` : '';
      const rows = [
        ['Scope', library.scope ?? this.scope],
        ['Version', library.version],
        ['Spectra', `${formatCount(spectra)} of ${formatCount(compounds)} compounds`],
        ['Download', formatBytes(bytes)],
        ['Licences', Object.entries(licences).map(([licence, n]) => `${licence} (${formatCount(n)})`).join(', ')],
      ];
      this.facts.replaceChildren(...rows.flatMap(([term, value]) => [h('dt', {}, term), h('dd', {}, value)]));
    }
    this.update();
  }

  setDataset(dataset, scans) {
    this.dataset = dataset;
    this.scans = scans;
    const { run, params } = dataset;

    let known = 0;
    let multiple = 0;
    for (let i = 0; i < scans.level.length; i++) {
      if (scans.level[i] !== 2 || !scans.charge[i]) continue;
      known++;
      if (scans.charge[i] >= 2) multiple++;
    }
    this.peptide = known && multiple / known >= PEPTIDE_SHARE ? multiple / known : 0;
    this.accept.checked = false;

    this.choosePolarity();

    const { da, ppm } = params.ms2.tolerance;
    this.toleranceNote.textContent = `Fragments are matched with the MS2 tolerance of the Data tab, ${short(da)} Da or ${short(ppm)} ppm. `
      + 'Analog searches ignore the precursor tolerance.';

    this.clearHits();
    this.describe();
  }

  /** Forget the run and its candidates; the library itself stays loaded in the engine. */
  clear() {
    this.dataset = null;
    this.scans = null;
    this.peptide = 0;
    this.filter.value = '';
    this.toleranceNote.textContent = '';
    this.forget();
    // Also those restored from a session, which belong to that run.
    annotations.clear();
    this.update();
  }

  setBusy(busy) {
    this.busy = busy;
    this.update();
  }

  /** A small-molecule library on apparent peptide data needs the user's tick. */
  needsConsent() {
    return Boolean(this.peptide) && !this.accept.checked;
  }

  update() {
    const analog = this.metricSelect.value.startsWith('modified-');
    this.da.disabled = analog;
    this.ppm.disabled = analog;
    this.input.disabled = this.busy;

    const chosen = this.available.get(this.choice.value);
    const loaded = Boolean(chosen) && this.library?.preloaded === this.choice.value;
    this.choice.disabled = this.busy;
    this.loadButton.disabled = this.busy || loaded || this.needsConsent() || !chosen;
    this.loadButton.textContent = loaded ? 'Loaded' : 'Load library';
    // One step at a time: load, then search.
    this.loadButton.classList.toggle('primary', !this.library);

    this.peptideNote.hidden = !this.peptide;
    this.peptideText.textContent = this.peptide
      ? `This looks like peptide data: ${Math.round(100 * this.peptide)}% of the precursors with a known charge are 2+ or higher. `
        + 'The preloaded libraries hold small molecules, so their candidates for peptides would be wrong.'
      : '';

    const polarity = this.dataset?.run.polarity;
    const mode = chosen?.mode;
    const opposite = ION_MODES.includes(polarity) && Boolean(mode) && polarity !== mode;
    this.modeNote.hidden = !opposite && polarity !== 'mixed';
    this.modeNote.textContent = opposite
      ? `This run is ${polarity}; the ${mode} library would find nothing in it.`
      : 'This run has both polarities. A preloaded library covers one of them.';

    this.searchButton.disabled = this.busy || !this.library || !this.dataset?.run.ms2
      || (Boolean(this.library.preloaded) && this.needsConsent());
    this.csv.disabled = this.busy || !this.hits.length;
  }

  /** Drop the candidates of a search made here; those restored from a session stay. */
  clearHits() {
    const searchedHere = this.searched !== null;
    this.forget();
    if (searchedHere) annotations.clear();
    this.update();
  }

  /** Empty this view without touching the candidates that the other views show. */
  forget() {
    this.hits = [];
    this.groups = [];
    this.queries = undefined;
    this.searched = null;
    this.table.setRows([]);
    this.closeSelection();
    this.openFeatures.hidden = true;
    this.stale.hidden = true;
    this.csv.disabled = true;
    this.count.textContent = this.guidance();
  }

  closeSelection() {
    this.selection.hidden = true;
    this.selection.replaceChildren();
  }

  /** The next step while there is no search result to describe. */
  guidance() {
    if (!this.dataset) return '';
    if (!this.dataset.run.ms2) return 'This run has no MS2 spectra, so there is nothing to search.';
    if (annotations.size) {
      const restored = annotations.size === 1
        ? '1 candidate restored from the session is' : `${formatCount(annotations.size)} candidates restored from the session are`;
      return `${restored} shown in Features, Top pairs and Network. `
        + `${this.library ? 'Search again' : 'Load the library and search again'} to list them here.`;
    }
    return this.library
      ? 'Library loaded. Press Search library to compare it with the MS2 spectra of this run.'
      : 'No candidates yet. Load a library in the Library panel, then press Search library.';
  }

  checkStale() {
    if (!this.searched) return;
    const { options, invalid } = this.readOptions();
    this.stale.hidden = !invalid.length && JSON.stringify(options) === JSON.stringify(this.searched.search);
  }

  /**
   * The library and search settings behind the current candidates, for exports
   * and reports; null without a finished search. `version` is '' for a file of
   * the user's own.
   * @returns {{name: string, version: string, search: {metric: string, precursorDa: number,
   *   precursorPpm: number, minScore: number, minMatched: number, topK: number}}|null}
   */
  provenance() {
    if (!this.searched) return null;
    const { name, version, search } = this.searched;
    return { name, version, search: { ...search } };
  }

  /** Load a library file of the user's. */
  async load(file) {
    if (!LIBRARY_FILE.test(file.name)) {
      this.onError(new Error(`"${file.name}" is not an .msp or .mgf spectral library.`));
      return;
    }
    await this.adopt('Reading library', () => file, { name: file.name, preloaded: null });
  }

  async loadPreloaded() {
    const key = this.choice.value;
    const { library, mode, entry } = this.available.get(key);
    const controller = new AbortController();
    const cancel = () => controller.abort();
    // The application's Cancel button stops the engine, not a download.
    $('#cancel').addEventListener('click', cancel);
    try {
      await this.adopt('Downloading library', () => this.fetchLibrary(entry, `${library.id}-${mode}`, controller.signal),
        { name: `${library.name} (${library.version}), ${mode}`, version: library.version, preloaded: key });
    } finally {
      $('#cancel').removeEventListener('click', cancel);
      this.download.hidden = true;
    }
  }

  /** Download and decompress a preloaded library as a file for the engine. */
  async fetchLibrary({ file, bytes, sha256 }, name, signal) {
    this.download.removeAttribute('value');
    this.download.hidden = false;
    // The checksum in the address keeps a cached older build from being used.
    const response = await fetch(new URL(`${file}?v=${sha256.slice(0, 12)}`, LIBRARIES), { signal });
    if (!response.ok) throw new Error(`The library could not be downloaded (HTTP ${response.status}).`);
    const reader = response.body.getReader();
    const chunks = [];
    let received = 0;
    for (;;) {
      const { done, value } = await reader.read();
      if (done) break;
      chunks.push(value);
      received += value.length;
      this.download.value = Math.min(1, received / bytes);
    }
    let blob = new Blob(chunks);
    // A server may label the file `Content-Encoding: gzip`, and then the browser has decompressed it.
    const [first, second] = new Uint8Array(await blob.slice(0, 2).arrayBuffer());
    if (first === 0x1f && second === 0x8b) {
      blob = await new Response(blob.stream().pipeThrough(new DecompressionStream('gzip'))).blob();
    }
    signal.throwIfAborted();
    return new File([blob], `${name}.mgf`);
  }

  async adopt(label, file, source) {
    let info;
    const done = await this.runTask(label, async () => {
      info = await this.engine.loadLibrary(await file());
    });
    if (!done) return;
    this.library = { ...info, ...source };
    const skipped = info.skipped ? `, ${formatCount(info.skipped)} entries skipped` : '';
    this.status.textContent = `Loaded ${source.name}: ${formatCount(info.entries)} library spectra${skipped}.`;
    this.clearHits();
    usage.feature('library-load');
  }

  /** The search settings and the inputs that hold an unusable value, which are marked. */
  readOptions() {
    const invalid = [];
    const read = (input, valid) => {
      const value = input.value.trim() === '' ? NaN : Number(input.value);
      const ok = input.disabled || valid(value);
      input.setAttribute('aria-invalid', String(!ok));
      if (!ok) invalid.push(input);
      return Number.isFinite(value) ? value : 0;
    };
    const options = {
      metric: this.metricSelect.value,
      precursorDa: read(this.da, (v) => v >= 0),
      precursorPpm: read(this.ppm, (v) => v >= 0),
      minScore: read(this.minScore, (v) => v >= 0 && v <= 1),
      minMatched: read(this.minMatched, (v) => Number.isInteger(v) && v >= 0 && v <= 65535),
      topK: read(this.topK, (v) => Number.isInteger(v) && v >= 1 && v <= 50),
    };
    return { options, invalid };
  }

  /** The search settings, or null after pointing to what is wrong. */
  options() {
    const { options, invalid } = this.readOptions();
    if (!invalid.length) return options;
    invalid[0].focus();
    this.count.textContent = 'Correct the highlighted settings.';
    return null;
  }

  async search() {
    if (!this.library || !this.dataset) return;
    const options = this.options();
    if (!options) return;
    // The previous candidates stay until the new search succeeds.
    const { dataset } = this;
    let result;
    const done = await this.runTask('Searching library', async () => {
      result = await this.engine.searchLibrary(options);
    });
    if (!done || dataset !== this.dataset) return;
    this.metric = options.metric;
    const { name, version = '' } = this.library;
    this.searched = { name, version, search: options };
    this.hits = result.hits;
    this.queries = result.queries;
    this.groups = [];
    // The open list belongs to the previous search.
    this.closeSelection();
    // Hits come by query, best first.
    for (const hit of this.hits) {
      const group = this.groups.at(-1);
      if (group?.[0].queryIndex === hit.queryIndex) group.push(hit);
      else this.groups.push([hit]);
    }
    this.publishing = true;
    annotations.set(new Map(this.groups.map((group) => [group[0].queryIndex, this.annotation(group[0], group)])));
    this.publishing = false;
    this.openFeatures.hidden = !this.hits.length;
    this.applyFilter();
    this.update();
    this.checkStale();
    usage.feature('library-search');
  }

  /** `hit` of the query whose candidates are `group`, as the other views describe it. */
  annotation(hit, group) {
    const analog = this.metric.startsWith('modified-');
    const both = hit.precursorMz > 0 && hit.libraryPrecursorMz > 0;
    const delta = both ? hit.precursorMz - hit.libraryPrecursorMz : null;
    return {
      name: hit.name,
      score: hit.score,
      matched: hit.matched,
      reverseScore: hit.reverseScore,
      adduct: hit.adduct,
      ppm: both && !analog ? (delta / hit.libraryPrecursorMz) * 1e6 : null,
      analog,
      delta,
      library: this.library.name,
      alternatives: group.filter((other) => other !== hit && other.score >= group[0].score - CLOSE).length,
      inchikey: hit.inchikey,
      formula: hit.formula,
      accession: hit.accession,
      /** With `metric`, what reopens the mirror plot of this candidate. */
      libraryIndex: hit.libraryIndex,
      metric: this.metric,
    };
  }

  applyFilter() {
    const text = this.filter.value.trim().toLowerCase();
    const shown = [];
    for (const [i, group] of this.groups.entries()) {
      const scan = String(this.scans.scan[group[0].queryIndex]);
      if (!text || scan === text || group.some((hit) =>
        [hit.name, hit.formula, hit.inchikey, hit.accession, hit.adduct].some((value) => value.toLowerCase().includes(text)))) {
        shown.push(i);
      }
    }
    this.table.setRows(shown);
    if (this.queries === undefined) return;
    let message = `${formatCount(this.groups.length)} of ${formatCount(this.queries)} query spectra searched have a candidate `
      + `(${formatCount(this.hits.length)} candidates in all).`;
    if (!this.queries) message += ' Precursor-filtered metrics need query spectra with a precursor m/z.';
    else if (!this.hits.length) message += ' Try a lower minimum score or matched peaks, or an analog search.';
    else message += ' The Features tab shows them as one row per ion.';
    if (text) message += ` ${formatCount(shown.length)} shown by the filter.`;
    this.count.textContent = message;
  }

  /** The columns that tell candidates apart; the rest on request. */
  columns() {
    const column = (title, width, value) => ({ title, width, value: (i) => value(this.groups[i][0], this.groups[i]) });
    const ppm = (hit, group) => this.annotation(hit, group).ppm;
    const main = [
      column('Scan', 7, (hit) => String(this.scans.scan[hit.queryIndex])),
      column('Candidate', 30, (hit, group) => shortLabel(this.annotation(hit, group))),
      column('Score', 8, (hit) => hit.score.toFixed(3)),
      column('Matched', 9, (hit) => String(hit.matched)),
      column('ppm error', 10, (hit, group) => ppm(hit, group)?.toFixed(1) ?? ''),
      column('Adduct', 11, (hit) => hit.adduct),
      column('RT (min)', 9, (hit) => this.scans.rt[hit.queryIndex].toFixed(2)),
      column('Alternatives', 12, (hit, group) => {
        const n = this.annotation(hit, group).alternatives;
        return n ? `+${n} close` : '';
      }),
    ];
    if (!this.allColumns) return main;
    return [
      ...main,
      column('Reverse', 9, (hit) => hit.reverseScore.toFixed(3)),
      column('Explained', 11, (hit) => `${Math.round(100 * hit.explained)}%`),
      column('Formula', 14, (hit) => hit.formula),
      column('InChIKey', 30, (hit) => hit.inchikey),
      column('Accession', 28, (hit) => hit.accession),
      column('Licence', 14, (hit) => hit.license),
      column('Library', 30, () => this.library.name),
    ];
  }

  openMatch(hit) {
    this.mirror.openMatch(hit.queryIndex, hit.libraryIndex, this.metric);
  }

  /** List every candidate kept for one query spectrum. */
  select(group) {
    const { queryIndex, precursorMz } = group[0];
    const explore = h('button', { type: 'button', class: 'small' }, 'Show in Explore');
    explore.addEventListener('click', () => bus.emit('show-spectrum', queryIndex));
    const actions = [explore];
    if (precursorMz > 0) {
      const xic = h('button', { type: 'button', class: 'small' }, 'XIC of precursor');
      xic.addEventListener('click', () => bus.emit('show-xic', precursorMz));
      actions.push(xic);
    }
    const items = group.map((hit) => {
      const annotation = this.annotation(hit, group);
      const facts = [
        `score ${hit.score.toFixed(3)}`, `reverse ${hit.reverseScore.toFixed(3)}`, `${hit.matched} peaks`,
        `${Math.round(100 * hit.explained)}% explained`,
        annotation.ppm === null ? '' : `${annotation.ppm.toFixed(1)} ppm`,
        hit.adduct, hit.formula, hit.inchikey, hit.license,
        hit !== group[0] && hit.score >= group[0].score - CLOSE ? 'close to the best' : '',
      ].filter(Boolean).join(' \u00b7 ');
      const mirror = h('button', { type: 'button', class: 'small', 'aria-label': `Mirror plot of ${hit.name}` }, 'Mirror plot');
      mirror.addEventListener('click', () => this.openMatch(hit));
      return h('li', {},
        h('p', {}, h('strong', {}, shortLabel(annotation)), ' ', mirror),
        h('p', { class: 'help' }, facts, ...(hit.accession ? [' \u00b7 ', accessionLink(hit.accession)] : [])));
    });
    this.selection.replaceChildren(
      h('h3', {}, `Scan ${this.scans.scan[queryIndex]}, ${this.scans.rt[queryIndex].toFixed(2)} min, `
        + `precursor m/z ${formatPrecursor(precursorMz)}`),
      h('div', { class: 'button-group' }, ...actions),
      h('ol', {}, ...items));
    this.selection.hidden = false;
    this.selection.scrollTop = 0;
  }

  /** Every candidate of the last search, unaffected by the filter. */
  async export() {
    if (!this.hits.length) return;
    const rows = this.groups.flatMap((group) => group.map((hit, rank) => [hit, group, rank + 1]));
    const header = 'query_index,scan,rt_min,precursor_mz,rank,match_type,candidate_name,score,reverse_score,matched,'
      + 'explained_fraction,library_precursor_mz,delta_mz,ppm_error,close_alternatives,adduct,formula,smiles,inchikey,'
      + 'accession,license,library,metric';
    const { scans, metric } = this;
    try {
      await saveCsv(`${fileStem(this.dataset.fileName)}_library_candidates.csv`, header, rows.length, (i) => {
        const [hit, group, rank] = rows[i];
        const { analog, delta, ppm, alternatives, library } = this.annotation(hit, group);
        return [
          hit.queryIndex, scans.scan[hit.queryIndex], scans.rt[hit.queryIndex].toFixed(4), hit.precursorMz.toFixed(4),
          rank, analog ? 'analogue' : 'candidate', csvText(hit.name), hit.score.toFixed(4), hit.reverseScore.toFixed(4),
          hit.matched, hit.explained.toFixed(4), hit.libraryPrecursorMz.toFixed(4), delta?.toFixed(4) ?? '',
          ppm?.toFixed(2) ?? '', alternatives, csvText(hit.adduct), csvText(hit.formula), csvText(hit.smiles),
          csvText(hit.inchikey), csvText(hit.accession), csvText(hit.license), csvText(library), metric,
        ].join(',');
      });
    } catch (error) {
      if (error.name !== 'AbortError') this.onError(error);
    }
  }
}
