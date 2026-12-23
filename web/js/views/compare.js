// Compare tab: every spectrum of one level against every other. Owns the
// comparison and display controls, the heatmap, the score histogram and the
// list of top pairs.
import { annotations } from '../annotations.js';
import { MAX_CLUSTER_SPECTRA, METRICS } from '../engine.js';
import { usage } from '../telemetry.js';
import { HeatmapView } from './heatmap.js';
import { HistogramView } from './histogram.js';
import { TopPairsView } from './toppairs.js';
import { formatCount, h, metricLabel, setupTabs } from './util.js';

/** Longest side of the pooled overview image. */
const OVERVIEW_SIDE = 2048;
/** Histogram bin that starts at a score of 0.7, of 50. */
const GOOD_BIN = 35;

const field = (id, label, control, help) => {
  control.id = id;
  const element = h('div', { class: 'field' }, h('label', { for: id }, label), control);
  if (help) element.append(h('span', { class: 'help' }, help));
  return element;
};

const check = (label, checked) => {
  const input = h('input', { type: 'checkbox', checked });
  return { input, element: h('label', { class: 'check' }, input, label) };
};

const select = (options) => h('select', {}, ...options.map(([value, text]) => h('option', { value }, text)));

const number = (attributes) => h('input', { type: 'number', inputmode: 'decimal', step: 'any', ...attributes });

const section = (title, ...children) =>
  h('details', { class: 'sidebar-section', open: true }, h('summary', {}, title), ...children);

const button = (text, label, action) => {
  const element = h('button', { type: 'button', 'aria-label': label }, text);
  element.addEventListener('click', action);
  return element;
};

export class CompareView {
  /**
   * `onAnalysis(analysis, levelInfo, lut, params)` follows every successful
   * comparison. The analysis carries its LevelInfo as `analysis.info`, which the
   * mirror plot reads.
   */
  constructor({ root, engine, runTask, mirror, onError, onAnalysis }) {
    this.engine = engine;
    this.runTask = runTask;
    this.mirror = mirror;
    this.onError = onError;
    this.onAnalysis = onAnalysis;
    this.dataset = null;
    this.analysis = null;
    /** The request that produced `analysis`. */
    this.request = null;
    this.lut = null;
    this.busy = false;

    root.append(h('div', { class: 'workbench compare-bench' }, this.buildSidebar(), this.buildWorkarea()));
    this.lutReady = this.loadColormaps();
    annotations.subscribe(() => this.pairs.annotationsChanged());
    this.clear();
  }

  buildSidebar() {
    this.level = select([]);
    this.metric = select(METRICS.map((name) => [name, metricLabel(name)]));
    this.order = select([
      ['run', 'Run order (retention time)'], ['precursor', 'Precursor m/z'], ['cluster', 'Hierarchical clustering'],
    ]);
    this.orderNote = h('p', { class: 'help' });
    this.merge = check('Merge repeat MS2 scans', true);
    this.rtWindow = number({ min: '0', step: '0.1', value: '0.5' });
    /** Filled from each run's network setting, so that Top pairs and the Network start from one value. */
    this.minMatched = number({ min: '0', step: '1', value: '6' });
    this.compareButton = h('button', { type: 'submit', class: 'primary' }, 'Compare spectra');
    this.stale = h('p', { class: 'notice warn', role: 'status', hidden: true },
      'The settings differ from the shown results. Compare again to update them.');
    const form = h('form', { novalidate: true },
      field('compare-level', 'MS level', this.level),
      field('compare-metric', 'Similarity metric', this.metric),
      field('compare-order', 'Spectrum order', this.order),
      this.orderNote,
      this.merge.element,
      field('compare-rt-window', 'Repeat retention-time window (min)', this.rtWindow,
        'Scans of one precursor within this window and cosine of at least 0.9 are shown as the one with the highest TIC.'),
      field('compare-matched', 'Minimum matched peaks', this.minMatched,
        'Pairs with fewer count as 0. Top pairs and the Network start from the same value (default: the network setting of the Data tab, 6).'),
      this.compareButton,
      this.stale);
    form.addEventListener('submit', (event) => {
      event.preventDefault();
      this.run();
    });
    form.addEventListener('input', () => {
      this.updateChoices();
      this.checkStale();
    });

    this.colormap = select([]);
    this.reverse = check('Reverse colours', false);
    this.low = number({ min: '0', max: '1', step: '0.05', value: '0' });
    this.high = number({ min: '0', max: '1', step: '0.05', value: '1' });
    this.floor = number({ min: '0', max: '1', step: '0.05', placeholder: 'off' });
    this.mask = check('Hide exact cells with too few matched peaks', true);
    this.trace = select([['tic', 'Total ion current (TIC)'], ['bpi', 'Base peak intensity (BPI)'], ['', 'Off']]);
    this.labels = select([['auto', 'Follow the order'], ['rt', 'Retention time'], ['scan', 'Scan'], ['precursor', 'Precursor m/z']]);
    this.crosshair = check('Crosshair', true);

    this.colormap.addEventListener('change', () => this.loadColormap(this.colormap.value));
    this.reverse.input.addEventListener('change', () => this.heatmap.setStyle({ reverse: this.reverse.input.checked }));
    for (const input of [this.low, this.high]) input.addEventListener('change', () => this.applyRange());
    this.floor.addEventListener('change', () => this.applyFloor());
    this.mask.input.addEventListener('change', () => this.heatmap.setStyle({ mask: this.mask.input.checked }));
    this.trace.addEventListener('change', () => this.heatmap.setStyle({ trace: this.trace.value }));
    this.labels.addEventListener('change', () => this.heatmap.setStyle({ labels: this.labels.value }));
    this.crosshair.input.addEventListener('change', () => this.heatmap.setStyle({ crosshair: this.crosshair.input.checked }));
    const resetRange = button('Reset to 0\u20131', null, () => {
      this.low.value = '0';
      this.high.value = '1';
      this.applyRange();
    });
    resetRange.className = 'small';

    this.hide = check('Hide promiscuous spectra', false);
    this.hideMax = number({ min: '0', step: '1' });
    this.hideInfo = h('p', { class: 'help', 'aria-live': 'polite' });
    this.hide.input.addEventListener('change', () => this.applyFilter());
    this.hideMax.addEventListener('change', () => this.applyFilter());

    return h('aside', { class: 'sidebar', 'aria-label': 'Comparison controls' },
      h('button', { type: 'button', class: 'sidebar-toggle small' }, 'Hide panel'),
      section('Comparison', form),
      section('Display',
        field('compare-colormap', 'Colours', this.colormap),
        this.reverse.element,
        h('div', { class: 'compare-range' },
          field('compare-low', 'Colour from', this.low),
          field('compare-high', 'to', this.high)),
        resetRange,
        field('compare-floor', 'Hide scores below', this.floor, 'Hidden cells are muted, and hatched when large; a score of 0 keeps its colour.'),
        this.mask.element,
        field('compare-trace', 'Trace', this.trace),
        field('compare-labels', 'Axis labels', this.labels),
        this.crosshair.element),
      section('Filter and zoom',
        this.hide.element,
        field('compare-hide-max', 'with more than this many similar partners', this.hideMax),
        this.hideInfo,
        h('div', { class: 'button-group', role: 'group', 'aria-label': 'Heatmap zoom' },
          button('+', 'Zoom in', () => this.heatmap.zoom(2)),
          button('\u2212', 'Zoom out', () => this.heatmap.zoom(0.5)),
          button('Fit', 'Show all spectra', () => this.heatmap.reset()))));
  }

  buildWorkarea() {
    this.placeholder = h('p', { class: 'help' });
    this.caption = h('p', { class: 'help' });
    this.preset = h('p', { class: 'notice warn', role: 'status', hidden: true });
    const tab = (key, text, selected) => h('button', {
      type: 'button', role: 'tab', id: `compare-tab-${key}`, 'aria-controls': `compare-panel-${key}`,
      'aria-selected': String(selected), tabindex: selected ? '0' : '-1',
    }, text);
    this.heatmapTab = tab('heatmap', 'Heatmap', true);
    const tabs = h('div', { class: 'tabs', role: 'tablist', 'aria-label': 'Comparison views' },
      this.heatmapTab, tab('histogram', 'Score histogram', false));

    const base = h('canvas');
    const overlay = h('canvas', {
      class: 'compare-overlay', tabindex: '0', role: 'application',
      'aria-label': 'Similarity heatmap', 'aria-describedby': 'compare-heatmap-help',
    });
    const figure = h('div', { class: 'compare-figure' }, h('div', { class: 'compare-stack' }, base, overlay));
    const readout = h('p', { class: 'readout compare-readout' }, 'Point at a cell to read the pair.');
    const live = h('p', { class: 'sr-only', 'aria-live': 'polite' });
    this.pooled = h('p', { class: 'help', hidden: true },
      'Several spectra share a cell, which shows their highest score. Zoom in for single pairs.');
    const heatmapPanel = h('div', {
      id: 'compare-panel-heatmap', class: 'compare-panel', role: 'tabpanel', 'aria-labelledby': 'compare-tab-heatmap',
    },
    figure, this.pooled, readout,
    h('p', { id: 'compare-heatmap-help', class: 'help' },
      'Wheel zooms, drag pans, Shift-drag zooms to a box, click opens the mirror plot. Keys: arrows (Shift faster), + \u2212 0, Enter.'),
    live);
    const histogramPanel = h('div', {
      id: 'compare-panel-histogram', class: 'compare-panel', role: 'tabpanel', 'aria-labelledby': 'compare-tab-histogram', hidden: true,
    });
    const pairs = h('section', { class: 'compare-pairs', 'aria-label': 'Top pairs' });

    this.results = h('div', { class: 'compare-results' },
      this.caption, this.preset, tabs,
      h('div', { class: 'compare-split' }, h('div', { class: 'compare-main' }, heatmapPanel, histogramPanel), pairs));
    const workarea = h('div', { class: 'workarea compare-work' }, this.placeholder, this.results);

    this.heatmap = new HeatmapView({
      engine: this.engine, figure, base, overlay, readout, live,
      onPick: (row, col) => this.pick(row, col),
      onWindow: () => this.pairs.windowChanged(),
      onDraw: (pooled) => { this.pooled.hidden = !pooled; },
      onError: this.onError,
    });
    this.histogram = new HistogramView({
      container: histogramPanel,
      onApply: (score) => {
        this.floor.value = score.toFixed(2);
        this.pairs.setMinScore(score);
        this.applyFloor();
      },
    });
    this.pairs = new TopPairsView({
      container: pairs,
      engine: this.engine,
      onShow: (a, b, open) => this.showPair(a, b, open),
      onZoom: (a, b) => {
        this.selectView(this.heatmapTab);
        this.heatmap.focusPair(a, b, true);
      },
      windowSpectra: () => this.heatmap.windowSpectra(),
      hidden: () => this.hiddenSpectra(),
      onError: this.onError,
    });
    this.selectView = setupTabs(tabs, (chosen) => {
      if (chosen !== this.heatmapTab) usage.feature('histogram');
    });
    pairs.addEventListener('change', () => this.markThreshold());
    return workarea;
  }

  async loadColormaps() {
    try {
      const names = await this.engine.colormaps();
      this.colormap.replaceChildren(...names.map((name) => h('option', { value: name }, name)));
      await this.loadColormap(names[0]);
    } catch (error) {
      this.onError(error);
    }
  }

  async loadColormap(name) {
    try {
      const lut = await this.engine.colormap(name);
      if (this.colormap.value !== name) return;
      this.lut = lut;
      this.heatmap.setLut(lut);
    } catch (error) {
      this.onError(error);
    }
  }

  setDataset(dataset) {
    this.clear();
    this.dataset = dataset;
    const levels = [1, 2].filter((level) => dataset.levels[level]?.n > 0);
    this.level.replaceChildren(...levels.map((level) =>
      h('option', { value: level }, `MS${level} (${formatCount(dataset.levels[level].n)} spectra)`)));
    this.level.value = String(levels.at(-1) ?? '');
    this.minMatched.value = String(dataset.params.network.min_matched);
    this.updateChoices();
    this.placeholder.textContent = levels.length
      ? 'Choose a level and a metric, then press Compare spectra.'
      : 'This run has no MS1 or MS2 spectra with peaks to compare.';
    this.setBusy(this.busy);
  }

  clear() {
    this.dataset = null;
    this.analysis = null;
    this.request = null;
    this.heatmap.clear();
    this.histogram.clear();
    this.pairs.clear();
    this.mirror.close();
    this.results.hidden = true;
    this.stale.hidden = true;
    this.placeholder.hidden = false;
    this.placeholder.textContent = 'Load a run to compare its spectra.';
    this.level.replaceChildren();
    this.setBusy(this.busy);
  }

  current() {
    return this.analysis;
  }

  setBusy(busy) {
    this.busy = busy;
    this.compareButton.disabled = busy || !this.level.value;
  }

  /** Disable choices that the selected level cannot use. */
  updateChoices() {
    const level = Number(this.level.value);
    const n = this.dataset?.levels[level]?.n ?? 0;
    for (const option of this.metric.options) option.disabled = level === 1 && option.value.startsWith('modified-');
    if (this.metric.selectedOptions[0]?.disabled) this.metric.value = this.metric.value.slice('modified-'.length);
    this.merge.input.disabled = level === 1;
    this.rtWindow.disabled = level === 1 || !this.merge.input.checked;
    // The limit applies to the compared spectra; the engine rejects a merged level that stays too large.
    const tooMany = n > MAX_CLUSTER_SPECTRA && !(level === 2 && this.merge.input.checked);
    for (const option of this.order.options) {
      option.disabled = (option.value === 'precursor' && level === 1) || (option.value === 'cluster' && tooMany);
    }
    if (this.order.selectedOptions[0]?.disabled) this.order.value = 'run';
    const notes = [];
    if (n > MAX_CLUSTER_SPECTRA) notes.push(`Clustering is available for up to ${formatCount(MAX_CLUSTER_SPECTRA)} spectra, counted after merging repeats.`);
    if (level === 1) notes.push('MS1 spectra have no precursor, and modified metrics and repeat merging apply to MS2 only.');
    this.orderNote.textContent = notes.join(' ');
  }

  /** The analysis request of the controls, or null if a value is invalid. */
  readRequest() {
    const read = (input, valid) => {
      const value = input.value.trim() === '' ? NaN : Number(input.value);
      const ok = input.disabled || valid(value);
      input.setAttribute('aria-invalid', String(!ok));
      return ok ? value : null;
    };
    const level = Number(this.level.value);
    const mergeRepeats = level === 2 && this.merge.input.checked;
    const minMatched = read(this.minMatched, (v) => Number.isInteger(v) && v >= 0);
    const mergeRtWindow = read(this.rtWindow, (v) => v >= 0 && v < Infinity);
    if (minMatched === null || (mergeRepeats && mergeRtWindow === null)) return null;
    return {
      level,
      metric: this.metric.value,
      order: this.order.value,
      maxSize: OVERVIEW_SIDE,
      minMatched,
      mergeRepeats,
      ...(mergeRepeats && { mergeRtWindow }),
    };
  }

  checkStale() {
    const request = this.analysis && this.readRequest();
    this.stale.hidden = !this.analysis
      || Boolean(request) && JSON.stringify(request) === JSON.stringify(this.request);
  }

  async run() {
    const { dataset } = this;
    if (!dataset || this.busy) return;
    const request = this.readRequest();
    if (!request) {
      [this.minMatched, this.rtWindow].find((input) => input.getAttribute('aria-invalid') === 'true')?.focus();
      return;
    }
    await this.lutReady;
    let analysis;
    const done = await this.runTask('Scoring spectrum pairs', async () => {
      analysis = await this.engine.analyze(request);
    });
    if (!done || this.dataset !== dataset) return;
    usage.feature('compare');
    if (request.order === 'cluster') usage.feature('cluster-order');
    this.showResults(analysis, request);
  }

  showResults(analysis, request) {
    const { dataset } = this;
    const info = dataset.levels[analysis.level];
    analysis.info = info;
    this.analysis = analysis;
    this.request = request;
    this.mirror.close();
    this.placeholder.hidden = true;
    this.results.hidden = false;
    this.selectView(this.heatmapTab);

    const pairs = (analysis.n * (analysis.n - 1)) / 2;
    let scans = 0;
    for (const count of analysis.members) scans += count;
    const parts = [`MS${analysis.level}, ${metricLabel(analysis.metric)}: ${formatCount(analysis.n)} spectra`];
    if (scans > analysis.n) parts[0] += ` from ${formatCount(scans)} scans (repeats merged)`;
    parts[0] += `, ${formatCount(pairs)} pairs.`;
    if (analysis.minMatched) parts.push(`Pairs with fewer than ${formatCount(analysis.minMatched)} matched peaks count as 0.`);
    if (dataset.run.polarity === 'mixed') parts.push('Spectra of opposite polarity score 0.');
    this.caption.textContent = parts.join(' ');

    this.hide.input.checked = false;
    this.hideMax.value = String(Math.max(20, Math.ceil(analysis.n * 0.1)));
    this.hideInfo.textContent = '';
    this.heatmap.setAnalysis(analysis, info);
    this.histogram.setAnalysis(analysis);
    this.pairs.setAnalysis(analysis, info);
    this.markThreshold();
    this.suggestPreset();
    this.checkStale();
    this.onAnalysis(analysis, info, this.lut, dataset.params);
  }

  /** Point to the ion-trap tolerance when low-resolution MS2 data scores almost nothing. */
  suggestPreset() {
    const { analysis, dataset } = this;
    let good = 0;
    for (let i = GOOD_BIN; i < analysis.histogram.length; i++) good += analysis.histogram[i];
    const { da } = dataset.params.ms2.tolerance;
    const suggest = analysis.level === 2 && dataset.run.lowResolutionMs2 && da < 0.1
      && good < Math.max(5, analysis.n * 0.05);
    this.preset.hidden = !suggest;
    if (suggest) {
      this.preset.textContent = `${good ? `Only ${formatCount(good)}` : 'No'} pairs reach a score of 0.7. The MS2 spectra of this run are low resolution (ion trap), for which a tolerance of ${da} Da is likely too narrow: use the ion-trap tolerance offered on the Data tab, then compare again.`;
    }
  }

  applyRange() {
    const min = Number(this.low.value);
    const max = Number(this.high.value);
    const valid = this.low.value.trim() !== '' && this.high.value.trim() !== '' && min >= 0 && max <= 1 && min < max;
    for (const input of [this.low, this.high]) input.setAttribute('aria-invalid', String(!valid));
    if (valid) this.heatmap.setStyle({ min, max });
  }

  applyFloor() {
    const floor = Number(this.floor.value);
    const valid = !this.floor.validity.badInput && floor >= 0 && floor <= 1;
    this.floor.setAttribute('aria-invalid', String(!valid));
    if (!valid) return;
    this.heatmap.setStyle({ floor });
    this.markThreshold();
  }

  /** The histogram marks the hide threshold, else the minimum of the top pairs. */
  markThreshold() {
    this.histogram.setThreshold(this.heatmap.style.floor || this.pairs.minScore);
  }

  /** Predicate for display positions hidden as promiscuous, or null. */
  hiddenSpectra() {
    if (!this.analysis || !this.hide.input.checked) return null;
    const { degree } = this.analysis;
    const limit = Math.floor(Number(this.hideMax.value));
    return limit >= 0 ? (display) => degree[display] > limit : null;
  }

  applyFilter() {
    if (!this.analysis) return;
    const limit = Math.floor(Number(this.hideMax.value));
    const valid = this.hideMax.value.trim() !== '' && limit >= 0;
    this.hideMax.setAttribute('aria-invalid', String(!valid));
    if (!valid) {
      this.hideInfo.textContent = 'Enter a partner limit of 0 or more.';
      return;
    }
    const on = this.hide.input.checked;
    const { hidden, pooled } = this.heatmap.setFilter(on ? limit : null);
    let info = '';
    if (on) {
      info = `${formatCount(hidden)} of ${formatCount(this.analysis.n)} spectra hidden. A partner is a spectrum scoring at least ${this.dataset.params.network.min_score.toFixed(2)}.`;
      if (hidden && pooled) info += ' Pooled overview cells that also cover shown spectra still include hidden scores until you zoom in.';
    }
    this.hideInfo.textContent = info;
    this.pairs.refresh();
  }

  /** A pair chosen in the list. */
  showPair(a, b, open) {
    this.heatmap.focusPair(a, b);
    if (open || this.mirror.isOpen) this.mirror.open(this.analysis, a, b, this.pairs.navigation());
  }

  /** A cell chosen in the heatmap. */
  pick(row, col) {
    this.pairs.select(row, col);
    this.heatmap.focusPair(row, col);
    this.mirror.open(this.analysis, row, col, this.pairs.navigation());
  }

  /** The shown window as a figure, or null without results. */
  exportCanvas(title, subtitle) {
    if (!this.analysis) return null;
    return this.heatmap.exportCanvas(title, subtitle ?? this.heatmap.windowDescription());
  }
}
