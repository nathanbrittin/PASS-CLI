// Comparison of every spectrum of one level against every other, the main part of
// the Data tab. Owns the comparison and display controls, the heatmap, the score
// histogram, the list of top pairs and the views they share with the network.
import { annotations } from '../annotations.js';
import { KEPT_SCORE, MAX_CLUSTER_SPECTRA, METRICS } from '../engine.js';
import { usage } from '../telemetry.js';
import { ElutionView } from './elution.js';
import { HeatmapView } from './heatmap.js';
import { HistogramView } from './histogram.js';
import { TopPairsView } from './toppairs.js';
import { check, formatCount, GESTURES, h, metricLabel, section, setupTabs } from './util.js';

/** Longest side of the pooled overview image. */
const OVERVIEW_SIDE = 2048;

/** What each metric measures, for the reader who is choosing one. */
const DEFINITIONS = {
  cosine: 'Cosine: 1 when two spectra have the same peaks in the same proportions, 0 when no peaks match.',
  'weighted-cosine': 'Weighted cosine: like cosine, but peaks at higher m/z count more.',
  entropy: 'Spectral entropy: compares each peak\u2019s share of the intensity; in spectra with few strong peaks, weak peaks count more.',
  'bray-curtis': 'Bray\u2013Curtis: the share of the intensity that matching peaks have in common.',
};

function definition(metric) {
  if (!metric.startsWith('modified-')) return DEFINITIONS[metric];
  return `${DEFINITIONS[metric.slice('modified-'.length)]} Also matches fragments shifted by the precursor m/z difference, `
    + 'so it can link compounds that differ by one modification.';
}

const field = (id, label, control, help) => {
  control.id = id;
  const element = h('div', { class: 'field' }, h('label', { for: id }, label), control);
  if (help) element.append(h('span', { class: 'help' }, help));
  return element;
};

const select = (options) => h('select', {}, ...options.map(([value, text]) => h('option', { value }, text)));

const number = (attributes) => h('input', { type: 'number', inputmode: 'decimal', step: 'any', ...attributes });

/** Runs with fewer spectra finish soon enough to start unasked. */
const ASK_FROM_SPECTRA = 6000;
const ASK_FROM_SECONDS = 60;

/** A rough time, as it is an estimate. */
const duration = (seconds) => (seconds < 90
  ? `about ${Math.max(5, Math.round(seconds / 5) * 5)} s`
  : `about ${Math.round(seconds / 60)} min`);

const button = (text, label, action) => {
  const element = h('button', { type: 'button', 'aria-label': label }, text);
  element.addEventListener('click', action);
  return element;
};

export class CompareView {
  /**
   * `onAnalysis(analysis, levelInfo, lut, params)` follows every successful
   * comparison. The analysis carries its LevelInfo as `analysis.info`, which the
   * mirror plot reads. `onNetwork()` follows the Network view coming to the front;
   * the network is to be built in `networkRoot`, `networkControls` and `networkTools`.
   * The results go into `root`, the controls into the sidebar part `controls`.
   */
  constructor({ root, controls, engine, runTask, mirror, onError, onAnalysis, onNetwork, onFewerPeaks }) {
    this.onNetwork = onNetwork;
    this.onFewerPeaks = onFewerPeaks;
    /** Long comparisons the user has already decided about, see `askIfLong`. */
    this.decided = new Set();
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

    this.buildControls(controls);
    root.append(h('div', { class: 'compare-work' }, this.stale, ...this.buildResults()));
    this.lutReady = this.loadColormaps();
    annotations.subscribe(() => this.pairs.annotationsChanged());
    this.clear();
  }

  /** Fill the sidebar of the Data tab; `controls` is the place for it. */
  buildControls(controls) {
    this.level = select([]);
    const metrics = (label, modified) => h('optgroup', { label }, ...METRICS
      .filter((name) => name.startsWith('modified-') === modified)
      .map((name) => h('option', { value: name }, metricLabel(name))));
    this.metric = h('select', {},
      metrics('Direct matches only', false), metrics('Direct and shifted matches (finds analogues)', true));
    this.order = select([
      ['run', 'Run order (retention time)'], ['precursor', 'Precursor m/z'], ['cluster', 'Hierarchical clustering'],
    ]);
    this.orderNote = h('p', { class: 'help' });
    this.merge = check('Merge repeat MS2 scans', true);
    this.rtWindow = number({ min: '0', step: '0.1', value: '0.5' });
    /** Filled from each run's network setting, so that Top pairs and the Network start from one value. */
    this.minMatched = number({ min: '0', step: '1', value: '6' });
    this.compareButton = h('button', { type: 'submit', class: 'primary' }, 'Compare spectra');
    this.definition = h('span');
    this.stale = h('p', { class: 'notice warn', role: 'status', hidden: true },
      'The settings differ from the shown results. Compare again to update them. ', this.definition);
    const form = h('form', { class: 'compare-form', novalidate: true },
      field('compare-level', 'MS level', this.level),
      field('compare-metric', 'Similarity metric', this.metric),
      field('compare-order', 'Spectrum order', this.order),
      this.merge.element,
      field('compare-rt-window', 'Repeats within (min)', this.rtWindow),
      field('compare-matched', 'Minimum matched peaks', this.minMatched),
      this.compareButton);
    this.merge.element.title = 'Scans of one precursor within the time below and with a cosine of at least 0.9 are shown as the one with the highest TIC.';
    this.minMatched.title = 'Pairs with fewer count as 0. Top pairs and the Network start from the same value.';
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

    this.zoomGroup = h('div', { class: 'button-group', role: 'group', 'aria-label': 'Heatmap zoom' },
      button('+', 'Zoom in', () => this.heatmap.zoom(2)),
      button('\u2212', 'Zoom out', () => this.heatmap.zoom(0.5)),
      button('Fit', 'Show all spectra', () => this.heatmap.reset()));
    this.caption = h('p', { class: 'help' });
    this.comparison = section('Comparison', form, this.orderNote, this.caption);
    this.pairsRoot = h('section', { class: 'compare-pairs', 'aria-label': 'Top pairs' });
    this.singleControls = h('div', { class: 'sidebar-group' },
      section('Top pairs', this.pairsRoot).element,
      section('Display',
        field('compare-colormap', 'Colours', this.colormap),
        this.reverse.element,
        h('div', { class: 'compare-range' },
          field('compare-low', 'Colour from', this.low),
          field('compare-high', 'to', this.high)),
        resetRange,
        field('compare-floor', 'Hide scores below', this.floor),
        this.mask.element,
        field('compare-trace', 'Trace', this.trace),
        field('compare-labels', 'Axis labels', this.labels),
        this.crosshair.element).element,
      section('Filter',
        this.hide.element,
        field('compare-hide-max', 'with more similar partners than', this.hideMax),
        this.hideInfo).element);
    /** The controls of the view in front, once there are results. */
    this.viewControls = h('div', { class: 'sidebar-group' }, this.singleControls);
    controls.replaceChildren(this.comparison.element, this.viewControls);
  }

  /** The placeholder shown before a comparison, and the views of its results. */
  buildResults() {
    this.placeholder = h('p', { class: 'help' });
    const tab = (key, text, selected) => h('button', {
      type: 'button', role: 'tab', id: `compare-tab-${key}`, 'aria-controls': `compare-panel-${key}`,
      'aria-selected': String(selected), tabindex: selected ? '0' : '-1',
    }, text);
    this.heatmapTab = tab('heatmap', 'Heatmap', true);
    this.elutionTab = tab('elution', 'Elution map', false);
    this.networkTab = tab('network', 'Network', false);
    const tabs = h('div', { class: 'tabs', role: 'tablist', 'aria-label': 'Comparison views' },
      this.heatmapTab, this.elutionTab, tab('histogram', 'Score histogram', false), this.networkTab);

    const base = h('canvas');
    const overlay = h('canvas', {
      class: 'compare-overlay', tabindex: '0', role: 'application',
      'aria-label': 'Similarity heatmap', 'aria-describedby': 'compare-heatmap-help',
    });
    const figure = h('div', { class: 'compare-figure' }, h('div', { class: 'compare-stack' }, base, overlay));
    const readout = h('p', { class: 'readout compare-readout' },
      `Brighter is more alike. Select a cell to compare its two spectra. ${GESTURES}`);
    const live = h('p', { class: 'sr-only', 'aria-live': 'polite' });
    this.pooled = h('p', { class: 'help', hidden: true },
      'Each point shows the best score of several pairs. Zoom in to separate them.');
    const heatmapPanel = h('div', {
      id: 'compare-panel-heatmap', class: 'compare-panel', role: 'tabpanel', 'aria-labelledby': 'compare-tab-heatmap',
    },
    figure, this.pooled, readout,
    h('p', { id: 'compare-heatmap-help', class: 'sr-only' },
      'Wheel: zoom. Drag: pan. Shift-drag: zoom to a box. Keys: arrows (Shift: faster), + \u2212, 0 for all, Enter to open.'),
    live);
    const histogramPanel = h('div', {
      id: 'compare-panel-histogram', class: 'compare-panel', role: 'tabpanel', 'aria-labelledby': 'compare-tab-histogram', hidden: true,
    });
    const pairs = this.pairsRoot;

    this.networkRoot = h('div', { id: 'network-view' });
    const networkPanel = h('div', {
      id: 'compare-panel-network', class: 'compare-network', role: 'tabpanel', 'aria-labelledby': 'compare-tab-network', hidden: true,
    }, this.networkRoot);
    const elutionPanel = h('div', {
      id: 'compare-panel-elution', class: 'compare-elution', role: 'tabpanel', 'aria-labelledby': 'compare-tab-elution', hidden: true,
    });
    /** Where NetworkView puts its controls and buttons. */
    this.networkControls = h('div', { class: 'sidebar-group' });
    this.networkTools = h('div', { class: 'compare-tools' });
    const main = h('div', { class: 'compare-main' }, heatmapPanel, histogramPanel);
    const tools = h('div', { class: 'compare-tools' }, this.zoomGroup);
    this.results = h('div', { class: 'compare-results' },
      h('div', { class: 'compare-tabrow' }, tabs, tools), main, elutionPanel, networkPanel);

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
        this.showView(this.heatmapTab);
        this.heatmap.focusPair(a, b, true);
      },
      windowSpectra: () => this.heatmap.windowSpectra(),
      hidden: () => this.hiddenSpectra(),
      onError: this.onError,
    });
    this.elution = new ElutionView({
      root: elutionPanel,
      engine: this.engine,
      runTask: this.runTask,
      mirror: this.mirror,
      lut: () => this.lut,
      onError: this.onError,
    });
    // The panel, controls and buttons of each view; the histogram shares those of the heatmap.
    const own = new Map([
      [this.elutionTab, [elutionPanel, h('div', {}, this.elution.controls), h('div', {}, this.elution.tools)]],
      [this.networkTab, [networkPanel, this.networkControls, this.networkTools]],
    ]);
    this.viewControls.append(...[...own.values()].map(([, controls]) => controls));
    tools.append(...[...own.values()].map(([, , buttons]) => buttons));
    const applyView = (chosen) => {
      this.view = chosen;
      main.hidden = own.has(chosen);
      this.singleControls.hidden = own.has(chosen);
      this.zoomGroup.hidden = chosen !== this.heatmapTab;
      for (const [tab, parts] of own) for (const part of parts) part.hidden = tab !== chosen;
    };
    const selectView = setupTabs(tabs, (chosen) => {
      // The plot in the drawer belongs to the view it was opened from.
      if (chosen === this.elutionTab || this.view === this.elutionTab) this.mirror.close();
      applyView(chosen);
      if (chosen === this.networkTab) this.onNetwork();
      else if (chosen === this.elutionTab) this.elution.show();
      else if (chosen !== this.heatmapTab) usage.feature('histogram');
    });
    this.showView = (chosen) => {
      selectView(chosen);
      applyView(chosen);
    };
    pairs.addEventListener('change', () => this.markThreshold());
    this.question = h('div', { class: 'compare-question', role: 'group', 'aria-label': 'Long comparison', hidden: true });
    return [this.placeholder, this.question, this.results];
  }

  /** Whether the Network view is the one in front. */
  showsNetwork() {
    return this.view === this.networkTab;
  }

  async loadColormaps() {
    try {
      const names = await this.engine.colormaps();
      this.colormap.replaceChildren(...names.map((name) => h('option', { value: name }, name)));
      this.elution.setColormaps(names);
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
      this.elution.redraw();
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
      ? 'Choose a level and a metric under Comparison, then press Compare spectra.'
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
    this.elution.clear();
    this.mirror.close();
    this.showView(this.heatmapTab);
    this.results.hidden = true;
    this.question.hidden = true;
    this.viewControls.hidden = true;
    this.comparison.note.textContent = '';
    this.checkStale();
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

  /** Compare again is the thing to do whenever the results are missing or differ from the controls. */
  checkStale() {
    const request = this.analysis && this.readRequest();
    this.stale.hidden = !this.analysis
      || Boolean(request) && JSON.stringify(request) === JSON.stringify(this.request);
    this.definition.textContent = this.request?.metric === this.metric.value ? '' : definition(this.metric.value);
    this.compareButton.classList.toggle('primary', !this.analysis || !this.stale.hidden);
  }

  /** The shown metric's form that also matches shifted peaks, or null if it does not apply. */
  modifiedMetric() {
    if (this.request?.level !== 2 || this.request.metric.startsWith('modified-')) return null;
    return `modified-${this.request.metric}`;
  }

  /** Repeat the shown comparison with `modifiedMetric()`, whatever else the controls say by now. */
  compareModified() {
    const metric = this.modifiedMetric();
    if (!metric || this.busy) return;
    const { level, order, minMatched, mergeRepeats, mergeRtWindow } = this.request;
    this.level.value = String(level);
    this.metric.value = metric;
    this.order.value = order;
    this.minMatched.value = String(minMatched);
    this.merge.input.checked = mergeRepeats;
    if (mergeRepeats) this.rtWindow.value = String(mergeRtWindow);
    this.updateChoices();
    this.run();
  }

  async run() {
    const { dataset } = this;
    if (!dataset || this.busy) return;
    const request = this.readRequest();
    if (!request) {
      const invalid = [this.minMatched, this.rtWindow].find((input) => input.getAttribute('aria-invalid') === 'true');
      if (invalid) invalid.closest('details').open = true;
      invalid?.focus();
      return;
    }
    await this.lutReady;
    this.question.hidden = true;
    if (await this.askIfLong(request)) return;
    if (this.dataset !== dataset) return;
    let analysis;
    const done = await this.runTask('Scoring spectrum pairs', async () => {
      analysis = await this.engine.analyze(request);
    });
    if (this.dataset !== dataset) return;
    if (!done) {
      // Without results the thing to do is in here.
      if (!this.analysis) this.comparison.element.open = true;
      return;
    }
    usage.feature('compare');
    if (request.order === 'cluster') usage.feature('cluster-order');
    this.showResults(analysis, request);
  }

  /**
   * For a comparison that would take over a minute, say how long, offer faster
   * ones and return true: the user's choice starts the work.
   */
  async askIfLong(request) {
    const { dataset } = this;
    const { n, peaks } = dataset.levels[request.level];
    const key = `${dataset.fileName}/${n}/${request.level}/${request.metric}/${request.order}`;
    if (n < ASK_FROM_SPECTRA || this.decided.has(key)) return false;
    const mean = peaks.reduce((sum, count) => sum + count, 0) / n;
    const topN = [50, 25].filter((top) => mean > 1.2 * top);
    let seconds;
    const done = await this.runTask('Estimating the time', async () => {
      seconds = await this.engine.estimate(request, topN);
    });
    // Cancelled, or no estimate: do not start what may be a long run unasked.
    if (!done) return true;
    if (this.dataset !== dataset || seconds[0] <= ASK_FROM_SECONDS) return false;

    const choose = (act) => () => {
      this.decided.add(key);
      this.question.hidden = true;
      act();
    };
    const all = button(`Compare all peaks (${duration(seconds[0])})`, null, choose(() => this.run()));
    const fewer = topN.flatMap((top, i) => (seconds[i + 1] < 0.8 * seconds[0]
      ? [button(`Keep the ${top} strongest peaks (${duration(seconds[i + 1])})`, null,
        choose(() => this.onFewerPeaks(request.level, top)))]
      : []));
    (fewer[0] ?? all).className = 'primary';
    const later = button('Not now', null, () => {
      this.question.hidden = true;
      this.placeholder.hidden = Boolean(this.analysis);
    });
    this.question.replaceChildren(
      h('h3', {}, `Comparing these ${formatCount(n)} spectra will take ${duration(seconds[0])}`),
      h('p', {}, `They have ${formatCount(Math.round(mean))} peaks on average. You can start now, or first drop the weakest peaks.`),
      h('div', { class: 'compare-choices' }, ...fewer, all, later),
      fewer.length
        ? h('p', { class: 'help' }, 'Keeping fewer peaks reads the file again and also applies to library search. '
          + 'On a test run of 38,000 spectra, 50 peaks kept 98% of the network links and 25 kept 96%; '
          + 'raising the intensity threshold instead lost more links for the same time saved.')
        : '');
    // Results already on screen stay there.
    this.placeholder.hidden = true;
    this.question.hidden = false;
    return true;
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
    this.viewControls.hidden = false;
    this.comparison.note.textContent = `MS${analysis.level} \u00b7 ${metricLabel(analysis.metric)}`;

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
    this.pairs.setAnalysis(analysis, info, Math.min(KEPT_SCORE, dataset.params.network.min_score));
    this.markThreshold();
    this.checkStale();
    this.elution.setRequest(dataset, request);
    this.onAnalysis(analysis, info, this.lut, dataset.params);
    if (this.view === this.elutionTab) this.elution.show();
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
