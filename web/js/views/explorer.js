// Raw-data explorer: chromatogram, spectrum viewer, scan table,
// extracted-ion chromatograms and fragment search. Everything shows the peaks as
// they are in the file.
import { annotations, longLabel, shortLabel } from '../annotations.js';
import { usage } from '../telemetry.js';
import { ascending, MAX_SERIES, Plot, seriesSwatch } from './plot.js';
import { VirtualTable } from './table.js';
import {
  $, fileStem, formatCount, formatPolarity, formatPrecursor, h, saveCsv, saveSvg, setupTabs,
} from './util.js';

/** [name, m/z minus neutral monoisotopic mass, ion mode]; all singly charged. */
const ADDUCTS = [
  ['[M+H]+', 1.007276, 'positive'],
  ['[M+Na]+', 22.989218, 'positive'],
  ['[M+NH4]+', 18.033823, 'positive'],
  ['[M\u2212H]\u2212', -1.007276, 'negative'],
  ['[M+Cl]\u2212', 34.969402, 'negative'],
];
/** Rounding slack when comparing typed numbers with 32-bit values. */
const SLACK = 5e-5;

const short = (value) => String(Number(value.toPrecision(7)));
const sign = (polarity) => (polarity > 0 ? '+' : polarity < 0 ? '\u2212' : '?');

/** The positive numbers typed into a list field, or null if anything else is there. */
function numberList(text) {
  const values = text.split(/[\s,;]+/).filter(Boolean).map(Number);
  return values.every((value) => value > 0 && Number.isFinite(value)) ? values : null;
}

export class Explorer {
  constructor({ engine, onError }) {
    this.engine = engine;
    this.onError = onError;
    /** Counters that make late replies for replaced requests harmless. */
    this.sequence = 0;
    this.viewing = 0;
    this.extraction = 0;
    this.finding = 0;
    this.scans = null;

    this.selectTab = setupTabs($('#explore-tabs'), () => usage.feature('explorer'));

    this.chromatogram = this.plot('chrom', {
      describe: (i) => {
        const k = this.ms1[i];
        const { scan, rt, tic, bpi, bpmz } = this.scans;
        return `Scan ${scan[k]}, ${rt[k].toFixed(3)} min, TIC ${tic[k].toExponential(3)}, base peak m/z ${bpmz[k].toFixed(4)} at ${bpi[k].toExponential(3)}`;
      },
      onSelect: (i) => {
        usage.feature('explorer');
        this.show(this.ms1[i]);
      },
    });
    this.spectrum = this.plot('spec', {
      describe: (i) => {
        const [{ x, y }] = this.spectrum.data.series;
        return `m/z ${x[i].toFixed(4)}, intensity ${y[i].toExponential(3)}`;
      },
    });
    this.xicPlot = this.plot('xic', {
      describe: (i) => {
        const { index, series, events } = this.xic;
        const [{ x }] = series;
        const values = series.map(({ label, y }) => `${label}: ${y[i].toExponential(3)}`);
        const after = events.flat().filter((k) => this.scans.parent[k] === index[i]).map((k) => this.scans.scan[k]);
        const ms2 = after.length ? `. MS2 of the precursor: scan ${after.join(', ')}` : '';
        return `Scan ${this.scans.scan[index[i]]}, ${x[i].toFixed(3)} min. ${values.join('; ')}${ms2}`;
      },
      onSelect: (i) => this.open(this.xic.index[i]),
    });
    this.normalise = h('input', { type: 'checkbox' });
    this.normalise.addEventListener('change', () => this.plotXic(true));
    $('#xic-zoom-in').closest('.toolbar').append(
      h('label', { class: 'check' }, this.normalise, 'Normalise each trace to its maximum'));
    this.precursorXic = h('button', { type: 'button', class: 'small', hidden: true }, 'XIC of precursor');
    this.precursorXic.addEventListener('click', () =>
      this.showXicOf(this.scans.precursorMz[this.selected], this.scans.polarity[this.selected]));
    $('#spec-zoom-in').closest('.toolbar').append(this.precursorXic);

    $('#chrom-trace').addEventListener('change', () => this.updateChromatogram());
    $('#chrom-polarity').addEventListener('change', () => this.updateChromatogram());
    $('#chrom-csv').addEventListener('click', () => this.save(() => this.saveChromatogram()));
    $('#chrom-svg').addEventListener('click', () => this.saveFigure(this.chromatogram, this.traceName(), $('#chrom-trace').selectedOptions[0].textContent));
    $('#spec-csv').addEventListener('click', () => this.save(() => this.saveSpectrum()));
    $('#spec-svg').addEventListener('click', () => {
      if (this.peaks) this.saveFigure(this.spectrum, `scan${this.peaks.scan}`, $('#spectrum-title').textContent);
    });

    this.table = new VirtualTable({
      container: $('#scan-table'),
      label: 'Spectra of the run',
      columns: this.columns(),
      onActivate: (index) => this.open(index),
    });
    $('#find-form').addEventListener('submit', (event) => event.preventDefault());
    $('#find-by').addEventListener('change', () => {
      $('#find-tol').value = $('#find-by').value === 'rt' ? '0.1' : '0.01';
      this.filterScans();
    });
    for (const id of ['#find-value', '#find-tol', '#find-level']) {
      $(id).addEventListener('input', () => this.filterScans());
    }
    $('#scans-csv').addEventListener('click', () => this.save(() => this.saveScans()));

    $('#xic-form').addEventListener('submit', (event) => {
      event.preventDefault();
      this.extract();
    });
    $('#xic-csv').addEventListener('click', () => this.save(() => this.saveXic()));
    $('#xic-svg').addEventListener('click', () => this.saveFigure(this.xicPlot, 'xic', this.xicTitle()));
    this.setupAdducts();

    this.fragmentTable = new VirtualTable({
      container: $('#fragment-hits'),
      label: 'MS2 spectra containing the fragments and neutral losses',
      columns: this.fragmentColumns(),
      onActivate: (index) => this.open(index),
    });
    $('#fragment-form').addEventListener('submit', (event) => {
      event.preventDefault();
      this.findFragments();
    });
    annotations.subscribe(() => this.showCandidates());
  }

  plot(prefix, handlers) {
    const plot = new Plot({
      canvas: $(`#${prefix}-canvas`), readout: $(`#${prefix}-readout`), live: $(`#${prefix}-live`), ...handlers,
    });
    $(`#${prefix}-zoom-in`).addEventListener('click', () => plot.zoom(2));
    $(`#${prefix}-zoom-out`).addEventListener('click', () => plot.zoom(0.5));
    $(`#${prefix}-zoom-reset`).addEventListener('click', () => plot.reset());
    return plot;
  }

  clear() {
    this.sequence++;
    this.viewing++;
    this.extraction++;
    this.finding++;
    this.scans = null;
    this.ms1 = [];
    this.peaks = null;
    this.xic = null;
    this.listed = null;
    this.selected = -1;
    this.chromatogram.setData(null);
    this.spectrum.setData(null);
    this.xicPlot.setData(null);
    this.table.setRows([]);
    this.fragmentTable.setRows([]);
    $('#scan-list').replaceChildren();
    $('#spectrum-title').textContent = '';
    $('#spectrum-candidate').hidden = true;
    this.precursorXic.hidden = true;
    $('#xic-legend').replaceChildren();
    $('#xic-status').textContent = '';
    $('#fragment-status').textContent = '';
  }

  /** Show a newly loaded run. Resolves to its scan arrays, or null if superseded. */
  async setDataset(dataset) {
    this.clear();
    const sequence = this.sequence;
    const scans = await this.engine.scans();
    if (sequence !== this.sequence) return null;
    this.scans = scans;
    this.stem = fileStem(dataset.fileName);
    this.mixed = dataset.run.polarity === 'mixed';

    const { level, parent, tic } = scans;
    this.children = new Map();
    let first = 0;
    let best = -1;
    for (let i = 0; i < level.length; i++) {
      if (level[i] === 1) {
        if (best < 0 || tic[i] > tic[best]) best = i;
      } else if (parent[i] >= 0) {
        const list = this.children.get(parent[i]);
        if (list) list.push(i);
        else this.children.set(parent[i], [i]);
      }
    }
    if (best >= 0) first = best;

    // Alternating polarities make a saw-tooth trace, so a mixed run starts on one.
    for (const id of ['#chrom-polarity', '#xic-polarity']) {
      $(id).value = this.mixed ? '1' : '0';
      $(`${id}-field`).hidden = !this.mixed;
    }
    // For the MS2 markers of an ion chromatogram, whose precursors are MS1 ions.
    this.ms1Tolerance = dataset.params.ms1.tolerance;
    // Six significant digits hide the f32 round-off of the parameters.
    const { da, ppm } = dataset.params.ms2.tolerance;
    $('#fragment-da').value = String(Number(da.toPrecision(6)));
    $('#fragment-ppm').value = String(Number(ppm.toPrecision(6)));
    this.selectTab($('#tab-viewer'));
    this.updateChromatogram();
    this.filterScans();
    if (level.length) this.show(first);
    return scans;
  }

  traceName() {
    return $('#chrom-trace').value;
  }

  updateChromatogram() {
    if (!this.scans) return;
    const { level, rt, polarity } = this.scans;
    const only = this.mixed ? Number($('#chrom-polarity').value) : 0;
    const ms1 = [];
    for (let i = 0; i < level.length; i++) if (level[i] === 1 && (!only || polarity[i] === only)) ms1.push(i);
    this.ms1 = ms1.sort((a, b) => rt[a] - rt[b]);
    this.chromatogram.setData(this.traceData(this.traceName()));
    $('#chrom-empty').hidden = ms1.length > 0;
    this.markSelected();
  }

  /** Plot data of the `'tic'` or `'bpc'` trace over `this.ms1`, or null without MS1 spectra. */
  traceData(kind) {
    const { ms1 } = this;
    if (!ms1.length) return null;
    const { rt, tic, bpi } = this.scans;
    const base = kind === 'bpc';
    const source = base ? bpi : tic;
    return {
      series: [{ x: Float32Array.from(ms1, (i) => rt[i]), y: Float32Array.from(ms1, (i) => source[i]) }],
      mode: 'line',
      xTitle: 'Retention time (min)',
      yTitle: base ? 'Base peak intensity' : 'Total ion current',
      minSpan: 0.02,
    };
  }

  markSelected() {
    if (!(this.selected >= 0) || !this.scans || this.selected >= this.scans.rt.length) return;
    const parent = this.scans.parent[this.selected];
    this.chromatogram.setMarker(this.scans.rt[parent >= 0 ? parent : this.selected]);
  }

  /** Show a spectrum and bring the viewer to the front. */
  open(index) {
    if (!this.scans || !(index >= 0 && index < this.scans.level.length)) return;
    usage.feature('explorer');
    this.selectTab($('#tab-viewer'));
    this.show(index);
    $('#spec-canvas').focus({ preventScroll: true });
    $('#spectrum-title').scrollIntoView({ block: 'nearest' });
  }

  /** Extract the ion chromatogram of one m/z and bring it to the front. */
  showXicOf(mz, polarity = 0) {
    if (!this.scans) return;
    this.selectTab($('#tab-xic'));
    $('#xic-mz').value = mz.toFixed(4);
    if (this.mixed && polarity) $('#xic-polarity').value = String(polarity);
    this.extract();
  }

  async show(index) {
    const request = ++this.viewing;
    this.selected = index;
    const { level, rt, scan, precursorMz, charge, polarity, parent } = this.scans;
    this.listSpectra(level[index] === 1 ? index : parent[index], index);
    this.markSelected();
    this.precursorXic.hidden = !(level[index] === 2 && precursorMz[index] > 0);
    const precursor = level[index] === 2
      ? `, precursor m/z ${formatPrecursor(precursorMz[index])}${charge[index] ? `, charge ${charge[index]}` : ''}`
      : '';
    this.title = `MS${level[index]} scan ${scan[index]}, ${rt[index].toFixed(3)} min, ${formatPolarity(polarity[index])} polarity${precursor}`;
    this.showTitle();
    try {
      const raw = await this.engine.rawSpectrum(index);
      if (request !== this.viewing) return;
      const peaks = ascending(raw.mz, raw.intensity);
      this.peaks = { ...peaks, scan: scan[index] };
      this.title += `, ${raw.profile ? 'profile' : 'centroid or not stated'}`;
      this.showTitle();
      this.spectrum.setData({
        series: [peaks],
        mode: raw.profile ? 'line' : 'sticks',
        labels: true,
        xTitle: 'm/z',
        yTitle: 'Intensity',
        minSpan: 0.05,
      });
      if (!peaks.x.length) $('#spec-readout').textContent = 'This spectrum has no peaks.';
    } catch (error) {
      if (request === this.viewing && error.name !== 'AbortError') this.onError(error);
    }
  }

  /** Title of the spectrum on screen, naming its candidate so that saved figures do too. */
  showTitle() {
    const annotation = annotations.get(this.selected);
    $('#spectrum-title').textContent = annotation ? `${this.title} \u2014 ${shortLabel(annotation)}` : this.title;
    const line = $('#spectrum-candidate');
    line.hidden = !annotation;
    line.textContent = longLabel(annotation);
  }

  /** Redraw everything that names candidates after they change. */
  showCandidates() {
    this.table.render();
    this.fragmentTable.render();
    if (!this.scans || !(this.selected >= 0)) return;
    const { level, parent } = this.scans;
    this.listed = null;
    this.listSpectra(level[this.selected] === 1 ? this.selected : parent[this.selected], this.selected);
    this.showTitle();
  }

  /** The MS1 scan `anchor` and its MS2 spectra; an MS2 without a parent stands alone. */
  listSpectra(anchor, current) {
    const key = anchor >= 0 ? anchor : current;
    const list = $('#scan-list');
    if (this.listed !== key) {
      this.listed = key;
      const { level, scan, precursorMz, charge, polarity } = this.scans;
      const entry = (i) => {
        const text = level[i] === 1
          ? `MS1 scan ${scan[i]}`
          : `MS2 scan ${scan[i]}: m/z ${formatPrecursor(precursorMz[i])}${charge[i] ? `, z ${charge[i]}` : ''} (${sign(polarity[i])})`;
        const button = h('button', { type: 'button', class: 'small', 'data-index': i }, text);
        const annotation = annotations.get(i);
        if (annotation) {
          button.title = longLabel(annotation);
          button.append(h('span', { class: 'candidate' }, shortLabel(annotation)));
        }
        button.addEventListener('click', () => {
          usage.feature('explorer');
          this.show(i);
        });
        return h('li', {}, button);
      };
      const children = anchor >= 0 ? this.children.get(anchor) ?? [] : [];
      const items = [entry(key), ...children.map(entry)];
      if (anchor >= 0 && !children.length) items.push(h('li', { class: 'help' }, 'No MS2 spectra follow this scan.'));
      list.replaceChildren(...items);
      list.scrollTop = 0;
    }
    for (const button of list.querySelectorAll('button')) {
      button.setAttribute('aria-current', String(Number(button.dataset.index) === current));
    }
  }

  columns() {
    const column = (title, width, value) => ({ title, width, value });
    return [
      column('Scan', 10, (i) => String(this.scans.scan[i])),
      column('RT (min)', 11, (i) => this.scans.rt[i].toFixed(3)),
      column('Level', 8, (i) => `MS${this.scans.level[i]}`),
      column('Polarity', 11, (i) => formatPolarity(this.scans.polarity[i])),
      column('Precursor m/z', 16, (i) => (this.scans.level[i] === 2 ? formatPrecursor(this.scans.precursorMz[i]) : '')),
      column('Candidate', 32, (i) => shortLabel(annotations.get(i))),
      column('Charge', 9, (i) => String(this.scans.charge[i] || '')),
      column('Peaks', 10, (i) => formatCount(this.scans.peaks[i])),
      column('TIC', 12, (i) => this.scans.tic[i].toExponential(2)),
      column('Base peak m/z', 16, (i) => (this.scans.peaks[i] ? this.scans.bpmz[i].toFixed(4) : '')),
      column('Base peak int.', 16, (i) => this.scans.bpi[i].toExponential(2)),
    ];
  }

  fragmentColumns() {
    const column = (title, width, value) => ({ title, width, value });
    return [
      column('Scan', 10, (i) => String(this.scans.scan[i])),
      column('RT (min)', 11, (i) => this.scans.rt[i].toFixed(3)),
      column('Precursor m/z', 16, (i) => formatPrecursor(this.scans.precursorMz[i])),
      column('Charge', 9, (i) => String(this.scans.charge[i] || '')),
      column('Polarity', 11, (i) => formatPolarity(this.scans.polarity[i])),
      column('Base peak m/z', 16, (i) => (this.scans.peaks[i] ? this.scans.bpmz[i].toFixed(4) : '')),
      column('Candidate', 40, (i) => shortLabel(annotations.get(i))),
    ];
  }

  async findFragments() {
    if (!this.scans) return;
    const status = $('#fragment-status');
    const fragments = numberList($('#fragment-mz').value);
    const losses = numberList($('#fragment-loss').value);
    const field = $('#fragment-precursor');
    const precursor = field.value.trim() === '' ? null : Number(field.value);
    const da = Number($('#fragment-da').value);
    const ppm = Number($('#fragment-ppm').value);
    const relative = Number($('#fragment-relative').value);
    let problem = '';
    if (!fragments || !losses) problem = 'Enter positive numbers, separated by commas or spaces.';
    else if (field.validity.badInput || (precursor !== null && !(precursor > 0))) problem = 'Enter a precursor m/z above 0, or leave it empty.';
    else if (!fragments.length && !losses.length && precursor === null) problem = 'Enter a fragment m/z, a neutral loss or a precursor m/z.';
    else if (!(da >= 0 && ppm >= 0 && da + ppm > 0)) problem = 'Enter a tolerance above 0.';
    else if (!(relative >= 0 && relative <= 100)) problem = 'Enter a minimum intensity from 0 to 100 %.';
    const request = ++this.finding;
    this.fragmentTable.setRows([]);
    status.textContent = problem || 'Searching\u2026';
    if (problem) return;
    usage.feature('explorer');
    try {
      const found = await this.engine.findSpectra({ fragments, losses, precursor, da, ppm, minRelative: relative / 100 });
      if (request !== this.finding) return;
      this.fragmentTable.setRows(found);
      status.textContent = `${formatCount(found.length)} MS2 spectra match.`;
    } catch (error) {
      if (request !== this.finding) return;
      status.textContent = '';
      if (error.name !== 'AbortError') this.onError(error);
    }
  }

  filterScans() {
    if (!this.scans) return;
    const by = $('#find-by').value;
    $('#find-tol-field').hidden = by === 'scan';
    const input = $('#find-value');
    const text = input.value.trim();
    const match = /^(\d*\.?\d+)(?:\s*[-\u2013]\s*(\d*\.?\d+))?$/.exec(text);
    const tolerance = by === 'scan' ? 0 : Number($('#find-tol').value);
    const invalid = text !== '' && (!match || !(tolerance >= 0));
    input.setAttribute('aria-invalid', String(invalid));
    if (invalid) {
      $('#scan-count').textContent = 'Enter a number, or a range such as 100-200.';
      return;
    }
    let low = -Infinity;
    let high = Infinity;
    if (match) {
      const a = Number(match[1]);
      const b = match[2] === undefined ? null : Number(match[2]);
      low = (b === null ? a - tolerance : Math.min(a, b)) - SLACK;
      high = (b === null ? a + tolerance : Math.max(a, b)) + SLACK;
    }
    const wanted = Number($('#find-level').value);
    const { level, scan, rt, precursorMz } = this.scans;
    const values = { scan, rt, precursor: precursorMz }[by];
    const keys = new Uint32Array(level.length);
    let count = 0;
    for (let i = 0; i < level.length; i++) {
      if (wanted && level[i] !== wanted) continue;
      if (match && ((by === 'precursor' && level[i] !== 2) || values[i] < low || values[i] > high)) continue;
      keys[count++] = i;
    }
    this.table.setRows(keys.subarray(0, count));
    $('#scan-count').textContent = `${formatCount(count)} of ${formatCount(level.length)} spectra.`;
  }

  setupAdducts() {
    const mass = $('#adduct-mass');
    const rows = ADDUCTS.map(([name, shift, mode]) => {
      const output = h('td', {}, '\u2013');
      const add = h('button', { type: 'button', class: 'small', disabled: true, 'aria-label': `Add ${name} to the m/z list` }, 'Add');
      add.addEventListener('click', () => {
        const field = $('#xic-mz');
        const list = field.value.trim().replace(/[,;]$/, '');
        field.value = `${list}${list ? ', ' : ''}${output.textContent}`;
      });
      return { shift, output, add, row: h('tr', {}, h('th', { scope: 'row' }, name), h('td', {}, mode), output, h('td', {}, add)) };
    });
    $('#adduct-rows').replaceChildren(...rows.map((entry) => entry.row));
    mass.addEventListener('input', () => {
      const neutral = Number(mass.value);
      for (const { shift, output, add } of rows) {
        const valid = neutral > 0 && neutral + shift > 0;
        output.textContent = valid ? (neutral + shift).toFixed(5) : '\u2013';
        add.disabled = !valid;
      }
    });
  }

  async extract() {
    if (!this.scans) return;
    const status = $('#xic-status');
    const mzs = [...new Set(numberList($('#xic-mz').value))];
    const tolerance = Number($('#xic-tol').value);
    if (!mzs.length) {
      status.textContent = 'Enter one or more positive m/z values, separated by commas or spaces.';
      return;
    }
    if (mzs.length > MAX_SERIES) {
      status.textContent = `Enter at most ${MAX_SERIES} m/z values at a time.`;
      return;
    }
    if (!(tolerance > 0)) {
      status.textContent = 'Enter a tolerance above 0.';
      return;
    }
    const unit = $('#xic-unit').value;
    const polarity = this.mixed ? Number($('#xic-polarity').value) : 0;
    const request = ++this.extraction;
    status.textContent = 'Extracting\u2026';
    try {
      const results = [];
      for (const mz of mzs) {
        const result = await this.engine.xic({ mz, da: unit === 'da' ? tolerance : 0, ppm: unit === 'ppm' ? tolerance : 0, polarity });
        if (request !== this.extraction) return;
        results.push(result);
      }
      const absolute = (mz) => (unit === 'da' ? tolerance : mz * tolerance * 1e-6);
      this.showXic(mzs, results, `\u00b1${tolerance} ${unit === 'da' ? 'Da' : 'ppm'}`,
        mzs.map((mz) => this.fragmentationsOf(mz, absolute(mz), polarity)));
      usage.feature('xic');
    } catch (error) {
      if (request !== this.extraction) return;
      status.textContent = '';
      if (error.name !== 'AbortError') this.onError(error);
    }
  }

  /** MS2 scans whose precursor is `mz`, within the wider of `window` and the MS1 tolerance of the run. */
  fragmentationsOf(mz, window, polarity) {
    const { level, precursorMz } = this.scans;
    const { da, ppm } = this.ms1Tolerance;
    const reach = Math.max(window, da, mz * ppm * 1e-6);
    const found = [];
    for (let i = 0; i < level.length; i++) {
      if (level[i] === 2 && Math.abs(precursorMz[i] - mz) <= reach && (!polarity || this.scans.polarity[i] === polarity)) found.push(i);
    }
    return found;
  }

  showXic(mzs, results, window, events) {
    const [{ rt, index }] = results;
    const order = Uint32Array.from(rt.keys()).sort((a, b) => rt[a] - rt[b]);
    const x = Float32Array.from(order, (k) => rt[k]);
    const series = results.map(({ intensity }, s) => ({
      x, y: Float32Array.from(order, (k) => intensity[k]), label: `m/z ${mzs[s].toFixed(4)}`,
    }));
    const maxima = series.map(({ y }) => y.reduce((max, value) => Math.max(max, value), 0));
    this.xic = { mzs, series, maxima, events, index: Uint32Array.from(order, (k) => index[k]), window };
    this.plotXic(false);
    $('#xic-legend').replaceChildren(...series.map(({ label }, s) => {
      const facts = [maxima[s] ? `max ${maxima[s].toExponential(2)}` : 'no signal'];
      if (events[s].length) facts.push(`\u25b2 ${formatCount(events[s].length)} MS2 scans`);
      return h('span', { class: 'legend-item' }, seriesSwatch(s), `${label} (${facts.join(', ')})`);
    }));
    const empty = maxima.filter((max) => !max).length;
    const marked = events.some((scans) => scans.length) ? ' Triangles mark the MS2 scans of each precursor.' : '';
    $('#xic-status').textContent = order.length
      ? `${formatCount(mzs.length)} trace${mzs.length === 1 ? '' : 's'} over ${formatCount(order.length)} MS1 spectra, ${window}.${empty ? ` ${formatCount(empty)} without signal.` : ''}${marked}`
      : 'There are no MS1 spectra of this polarity to extract from.';
  }

  /** Draw the extracted traces, each as a share of its own maximum when normalising. */
  plotXic(keepView) {
    if (!this.xic) return;
    const { series, maxima, events } = this.xic;
    const normalise = this.normalise.checked;
    const plot = this.xicPlot;
    const view = keepView && plot.data ? [plot.x0, plot.x1] : null;
    plot.setData(series[0].x.length ? {
      series: normalise
        ? series.map(({ x, y, label }, s) => ({ x, label, y: maxima[s] ? y.map((value) => (100 * value) / maxima[s]) : y }))
        : series,
      mode: 'line',
      xTitle: 'Retention time (min)',
      yTitle: normalise ? 'Relative intensity (%)' : 'Summed intensity',
      minSpan: 0.02,
      markers: events.map((scans, s) => ({ series: s, x: Float32Array.from(scans, (k) => this.scans.rt[k]) })),
    } : null);
    if (view) plot.setView(...view);
  }

  /** Heading of the saved figure. */
  xicTitle() {
    if (!this.xic) return '';
    const parts = [`Extracted-ion chromatograms, ${this.xic.window}`];
    if (this.normalise.checked) parts.push('each trace relative to its maximum');
    if (this.xic.events.some((scans) => scans.length)) parts.push('triangles: MS2 scans of the precursor');
    return parts.join('; ');
  }

  /** Run a save action, reporting anything but a dismissed file picker. */
  async save(action) {
    try {
      await action();
    } catch (error) {
      if (error.name !== 'AbortError') this.onError(error);
    }
  }

  saveFigure(plot, suffix, title) {
    const figure = plot.toSvg(title);
    if (!figure) return;
    usage.feature('export-figure');
    this.save(() => saveSvg(`${this.stem}_${suffix}.svg`, figure));
  }

  async saveChromatogram() {
    if (!this.scans || !this.ms1.length) return;
    const { ms1 } = this;
    const { scan, rt, tic, bpi, bpmz, polarity } = this.scans;
    await saveCsv(`${this.stem}_chromatogram.csv`, 'scan,rt_min,tic,base_peak_intensity,base_peak_mz,polarity', ms1.length, (row) => {
      const i = ms1[row];
      return `${scan[i]},${rt[i].toFixed(5)},${short(tic[i])},${short(bpi[i])},${bpmz[i].toFixed(5)},${formatPolarity(polarity[i])}`;
    });
  }

  async saveSpectrum() {
    if (!this.peaks) return;
    const { x, y, scan } = this.peaks;
    await saveCsv(`${this.stem}_scan${scan}.csv`, 'mz,intensity', x.length, (i) => `${x[i].toFixed(5)},${short(y[i])}`);
  }

  async saveScans() {
    if (!this.scans) return;
    const { keys } = this.table;
    const { level, scan, rt, polarity, precursorMz, charge, peaks, tic, bpi, bpmz } = this.scans;
    const header = 'index,scan,ms_level,rt_min,polarity,precursor_mz,charge,peaks,tic,base_peak_intensity,base_peak_mz';
    await saveCsv(`${this.stem}_scans.csv`, header, keys.length, (row) => {
      const i = keys[row];
      return [
        i, scan[i], level[i], rt[i].toFixed(5), formatPolarity(polarity[i]),
        precursorMz[i] > 0 ? precursorMz[i].toFixed(5) : '', charge[i] || '', peaks[i],
        short(tic[i]), short(bpi[i]), peaks[i] ? bpmz[i].toFixed(5) : '',
      ].join(',');
    });
  }

  async saveXic() {
    if (!this.xic) return;
    const { mzs, series, index } = this.xic;
    const [{ x }] = series;
    const header = `scan,rt_min,${mzs.map((mz) => `mz_${mz.toFixed(5)}`).join(',')}`;
    await saveCsv(`${this.stem}_xic.csv`, header, x.length, (i) =>
      `${this.scans.scan[index[i]]},${x[i].toFixed(5)},${series.map(({ y }) => short(y[i])).join(',')}`);
  }
}
