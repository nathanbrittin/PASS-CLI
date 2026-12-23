// Spectral library search against a local MSP or MGF file. Hits are candidates
// ranked by spectral similarity, not identifications.
import { usage } from '../telemetry.js';
import { VirtualTable } from './table.js';
import {
  $, fileStem, formatCount, formatPrecursor, openSink,
} from './util.js';

export const LIBRARY_FILE = /\.(msp|mgf)$/i;

export class LibraryPanel {
  constructor({ engine, runTask, mirror, onError }) {
    this.engine = engine;
    this.runTask = runTask;
    this.mirror = mirror;
    this.onError = onError;
    this.library = null;
    this.dataset = null;
    this.hits = [];
    this.busy = false;
    this.status = $('#library-status');
    this.input = $('#library-file');

    this.table = new VirtualTable({
      container: $('#library-hits'),
      label: 'Library candidates',
      columns: this.columns(),
      onActivate: (i) => {
        const { queryIndex, libraryIndex } = this.hits[i];
        this.mirror.openMatch(queryIndex, libraryIndex, this.metric);
      },
    });
    this.input.addEventListener('change', () => {
      const [file] = this.input.files;
      // Cleared so that picking the same file again reloads it.
      if (file) this.load(file).finally(() => { this.input.value = ''; });
    });
    $('#library-form').addEventListener('submit', (event) => {
      event.preventDefault();
      this.search();
    });
    $('#library-metric').addEventListener('change', () => this.update());
    $('#library-csv').addEventListener('click', () => this.export());
  }

  setDataset(dataset, scans) {
    this.dataset = dataset;
    this.scans = scans;
    this.clearHits(dataset.run.ms2 ? '' : 'This run has no MS2 spectra, so there is nothing to search.');
  }

  /** Forget the run; the library itself stays loaded in the engine. */
  clear() {
    this.dataset = null;
    this.scans = null;
    this.clearHits('');
  }

  setBusy(busy) {
    this.busy = busy;
    this.update();
  }

  update() {
    const analog = $('#library-metric').value.startsWith('modified-');
    $('#library-da').disabled = analog;
    $('#library-ppm').disabled = analog;
    this.input.disabled = this.busy;
    $('#library-search').disabled = this.busy || !this.library || !this.dataset?.run.ms2;
    $('#library-csv').disabled = this.busy || !this.hits.length;
  }

  clearHits(message) {
    this.hits = [];
    this.table.setRows([]);
    $('#library-count').textContent = message;
    this.update();
  }

  async load(file) {
    if (!LIBRARY_FILE.test(file.name)) {
      this.onError(new Error(`"${file.name}" is not an .msp or .mgf spectral library.`));
      return;
    }
    let library;
    const done = await this.runTask('Reading library', async () => {
      library = await this.engine.loadLibrary(file);
    });
    if (!done) return;
    this.library = library;
    const skipped = library.skipped ? `, ${formatCount(library.skipped)} entries skipped` : '';
    this.status.textContent = `${library.name}: ${formatCount(library.entries)} library spectra${skipped}.`;
    this.clearHits('');
    usage.feature('library-load');
  }

  /** The search settings, or null after marking what is wrong. */
  options() {
    const invalid = [];
    const number = (id, valid) => {
      const input = $(id);
      const value = input.value.trim() === '' ? NaN : Number(input.value);
      const ok = input.disabled || valid(value);
      input.setAttribute('aria-invalid', String(!ok));
      if (!ok) invalid.push(input);
      return Number.isFinite(value) ? value : 0;
    };
    const options = {
      metric: $('#library-metric').value,
      precursorDa: number('#library-da', (v) => v >= 0),
      precursorPpm: number('#library-ppm', (v) => v >= 0),
      minScore: number('#library-score', (v) => v >= 0 && v <= 1),
      minMatched: number('#library-matched', (v) => Number.isInteger(v) && v >= 0 && v <= 65535),
      topK: number('#library-topk', (v) => Number.isInteger(v) && v >= 1 && v <= 50),
    };
    if (!invalid.length) return options;
    invalid[0].focus();
    $('#library-count').textContent = 'Correct the highlighted settings.';
    return null;
  }

  async search() {
    if (!this.library || !this.dataset) return;
    const options = this.options();
    if (!options) return;
    this.clearHits('');
    const { dataset } = this;
    let result;
    const done = await this.runTask('Searching library', async () => {
      result = await this.engine.searchLibrary(options);
    });
    if (!done || dataset !== this.dataset) return;
    this.hits = result.hits;
    this.metric = options.metric;
    this.table.setRows(Uint32Array.from(this.hits.keys()));
    let message = `${formatCount(this.hits.length)} candidates from ${formatCount(result.queries)} query spectra searched.`;
    if (!result.queries) message += ' Precursor-filtered metrics need query spectra with a precursor m/z.';
    else if (!this.hits.length) message += ' Try a lower minimum score or matched peaks, or a modified (analog) metric.';
    $('#library-count').textContent = message;
    this.update();
    usage.feature('library-search');
  }

  columns() {
    const column = (title, width, value) => ({ title, width, value: (i) => value(this.hits[i]) });
    return [
      column('Query scan', 13, (hit) => String(this.scans.scan[hit.queryIndex])),
      column('RT (min)', 10, (hit) => this.scans.rt[hit.queryIndex].toFixed(2)),
      column('Candidate', 34, (hit) => hit.name),
      column('Score', 8, (hit) => hit.score.toFixed(3)),
      column('Matched', 10, (hit) => String(hit.matched)),
      column('Precursor m/z', 16, (hit) => formatPrecursor(hit.precursorMz)),
      column('Library m/z', 14, (hit) => formatPrecursor(hit.libraryPrecursorMz)),
      column('\u0394 m/z', 11, (hit) => (hit.precursorMz > 0 && hit.libraryPrecursorMz > 0
        ? (hit.precursorMz - hit.libraryPrecursorMz).toFixed(4) : '')),
      column('Adduct', 12, (hit) => hit.adduct ?? ''),
      column('Formula', 14, (hit) => hit.formula ?? ''),
      column('InChIKey', 30, (hit) => hit.inchikey ?? ''),
      column('SMILES', 30, (hit) => hit.smiles ?? ''),
    ];
  }

  async export() {
    if (!this.hits.length) return;
    try {
      const sink = await openSink(`${fileStem(this.dataset.fileName)}_library_candidates.csv`, 'text/csv');
      if (!sink) return;
      const done = await this.runTask('Exporting', async () => {
        await this.engine.libraryExport((chunk) => sink.write(chunk));
        await sink.close();
      });
      if (!done) await sink.abort().catch(() => {});
    } catch (error) {
      if (error.name !== 'AbortError') this.onError(error);
    }
  }
}
