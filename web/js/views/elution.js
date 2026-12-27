// Elution map: every ion against every other in retention time. A match of two
// ions is one solid block, as wide and high as the ions elute, coloured by the
// score of their averaged MS2 spectra.
import { annotations, longLabel, shortLabel } from '../annotations.js';
import { bus } from '../bus.js';
import { usage } from '../telemetry.js';
import { VirtualTable } from './table.js';
import {
  canvasBlob, check, clamp, fileStem, formatCount, formatPrecursor, frame, h, lutColor, matchedPeaks, menu, metricLabel,
  niceStep, onThemeChange, pointerGestures, PRINT, saveBlob, saveCsv, sizeCanvas, theme,
} from './util.js';

/** Smallest plot side; a smaller figure scrolls instead. */
const MIN_SIDE = 240;
/** Shortest window, in minutes. */
const MIN_SPAN = 0.05;
const DEFAULTS = { score: '0.7', width: '60' };
const IDLE = 'Each block is a match of two ions. Its sides are the times over which they elute, its colour the score of their averaged MS2 spectra. Click a block to compare them.';

const field = (id, label, control) => {
  control.id = id;
  return h('div', { class: 'field inline' }, h('label', { for: id }, label), control);
};

const button = (text, action, attributes = {}) => {
  const element = h('button', { type: 'button', ...attributes }, text);
  element.addEventListener('click', action);
  return element;
};

const minutes = (value) => `${value.toFixed(2)} min`;
const signed = (value) => `${value >= 0 ? '+' : '\u2212'}${Math.abs(value).toFixed(4)}`;

export class ElutionView {
  /** `lut()` gives the colours of the comparison. */
  constructor({ root, engine, runTask, mirror, lut, onError }) {
    this.engine = engine;
    this.runTask = runTask;
    this.mirror = mirror;
    this.lut = lut;
    this.onError = onError;
    this.dataset = null;
    /** `{metric, minMatched}` to build the map with. */
    this.request = null;
    /** The engine's answer to `built`. */
    this.map = null;
    this.built = '';
    /** Matches that pass the filters, best first, and those listed: all of them, or a clicked stack. */
    this.shown = [];
    this.stack = null;
    this.selected = null;
    this.hovered = [];
    this.layout = null;
    /** Where the pointer is over the plot, or null. */
    this.pointer = null;
    /** Precursor m/z difference above which a match is outlined, or null. */
    this.marks = null;
    /** Choices of the Display menu; `smallest` is the least side of a block in CSS pixels. */
    this.style = {
      reverse: false, min: 0, max: 1, trace: 'tic', smallest: 4, edges: true, crosshair: true,
    };
    /** Colours chosen for the map alone, or null. */
    this.ownLut = null;
    /** Ion chromatograms by ion. */
    this.traces = new Map();
    this.redraw = frame(() => this.draw());
    this.redrawOverlay = frame(() => this.drawOverlay());

    this.build(root);
    annotations.subscribe(() => { if (this.map) this.table.render(); });
    onThemeChange(this.redraw);
    new ResizeObserver(this.redraw).observe(this.figure);
    this.clear();
  }

  build(root) {
    this.score = h('input', { type: 'range', min: '0.5', max: '1', step: '0.01', value: DEFAULTS.score });
    this.scoreText = h('output', { for: 'elution-score' });
    this.width = h('input', { type: 'number', min: '1', max: '600', step: '1', value: DEFAULTS.width });
    this.score.addEventListener('input', () => this.filter());
    this.width.addEventListener('change', () => this.filter());
    this.outline = h('input', {
      type: 'number', min: '0', step: 'any', inputmode: 'decimal', placeholder: 'off',
      title: 'Outline matches whose precursor m/z values differ by more than this. Empty is off.',
    });
    this.outline.addEventListener('input', () => this.filter());
    const scoreField = field('elution-score', 'Minimum score', this.score);
    scoreField.append(this.scoreText);
    this.toolbar = h('div', { class: 'toolbar elution-toolbar' },
      this.buildDisplay(),
      scoreField,
      field('elution-width', 'Hide ions longer than (s)', this.width),
      field('elution-outline', 'Outline \u0394 m/z above', this.outline),
      h('div', { class: 'button-group', role: 'group', 'aria-label': 'Map zoom' },
        button('+', () => this.zoom(2), { class: 'small', 'aria-label': 'Zoom in' }),
        button('\u2212', () => this.zoom(0.5), { class: 'small', 'aria-label': 'Zoom out' }),
        button('Fit', () => this.reset(), { class: 'small', 'aria-label': 'Show the whole run' })),
      h('div', { class: 'button-group' },
        button('PNG', () => this.exportPng(), { class: 'small', 'aria-label': 'Save the map as PNG' }),
        button('CSV', () => this.exportCsv(), { class: 'small', 'aria-label': 'Save the matches as CSV' })));
    this.status = h('p', { class: 'help', 'aria-live': 'polite' });
    this.retry = button('Build the map', () => this.show(), { class: 'primary', hidden: true });

    this.base = h('canvas');
    this.overlay = h('canvas', {
      class: 'compare-overlay', tabindex: '0', role: 'application', 'aria-label': 'Elution map',
      'aria-describedby': 'elution-help',
    });
    this.figure = h('div', { class: 'compare-figure' }, h('div', { class: 'compare-stack' }, this.base, this.overlay));
    this.readout = h('p', { class: 'readout compare-readout' }, IDLE);

    this.listTitle = h('h2');
    this.listAll = button('Show all matches', () => this.list(null), { class: 'small', hidden: true });
    this.actions = h('div', { class: 'compare-selection' });
    const container = h('div', { class: 'compare-pair-table' });
    const ion = (k) => this.map.ions[k];
    this.table = new VirtualTable({
      container,
      label: 'Matches of ions',
      columns: [
        { title: 'Score', width: 8, value: (m) => m.score.toFixed(3) },
        { title: 'Peaks', width: 8, value: (m) => String(m.matched) },
        { title: 'm/z A', width: 11, value: (m) => formatPrecursor(ion(m.a).precursorMz) },
        { title: 'm/z B', width: 11, value: (m) => formatPrecursor(ion(m.b).precursorMz) },
        { title: '\u0394 m/z', width: 11, value: (m) => signed(this.delta(m)) },
        { title: 'RT A', width: 7, value: (m) => ion(m.a).rtApex.toFixed(2) },
        { title: 'RT B', width: 7, value: (m) => ion(m.b).rtApex.toFixed(2) },
        {
          title: 'Candidates',
          width: 28,
          value: (m) => {
            const names = [m.a, m.b].map((k) => shortLabel(this.candidate(k)));
            return names.some(Boolean) ? names.map((name) => name || '\u2013').join(' | ') : '\u2013';
          },
        },
      ],
      onActivate: (match) => this.select(match),
    });

    this.split = h('div', { class: 'compare-split' },
      h('div', { class: 'compare-main' }, h('div', { class: 'compare-panel' },
        this.figure, this.readout,
        h('p', { id: 'elution-help', class: 'help' },
          'Wheel: zoom. Drag: pan. Shift-drag: zoom to a box. Keys: arrows, + \u2212, 0 for all; the list reaches every match.'))),
      h('section', { class: 'compare-pairs', 'aria-label': 'Matches' },
        h('div', { class: 'elution-list-head' }, this.listTitle, this.listAll), container, this.actions));
    root.append(this.toolbar, this.status, h('p', {}, this.retry), this.split);

    pointerGestures(this.overlay, {
      accepts: (at) => this.inPlot(at),
      canZoom: (factor) => Boolean(this.map) && (factor > 1 || this.span < this.full),
      zoom: (factor, at) => this.zoom(factor, this.toTime(at)),
      pan: (dx, dy) => this.pan((-dx * this.span) / this.layout.side, (-dy * this.span) / this.layout.side),
      box: (from, to, done) => this.boxZoom(from, to, done),
      hover: (at) => this.hover(at),
      leave: () => this.hover(null),
      click: (at) => this.pick(at),
    });
    this.overlay.addEventListener('keydown', (event) => this.key(event));
  }

  /** The controls of the Display menu; each change is drawn at once. */
  buildDisplay() {
    this.colormap = h('select', {}, h('option', { value: '' }, 'As the heatmap'));
    this.colormap.addEventListener('change', () => this.chooseColormap());
    const reverse = check('Reverse colours', false);
    this.low = h('input', { type: 'number', min: '0', max: '1', step: '0.05', value: '0' });
    this.high = h('input', { type: 'number', min: '0', max: '1', step: '0.05', value: '1' });
    for (const input of [this.low, this.high]) input.addEventListener('change', () => this.applyRange());
    const range = (text, low) => button(text, () => {
      this.low.value = low();
      this.high.value = '1';
      this.applyRange();
    }, { class: 'small' });
    const trace = h('select', {},
      h('option', { value: 'tic' }, 'Total ion current (TIC)'),
      h('option', { value: 'bpi' }, 'Base peak intensity (BPI)'),
      h('option', { value: '' }, 'Off'));
    const smallest = h('input', { type: 'range', min: '1', max: '12', step: '1', value: String(this.style.smallest) });
    const edges = check('Line between blocks', true);
    const crosshair = check('Crosshair', true);
    const style = (name, value) => {
      this.style[name] = value;
      this.redraw();
    };
    reverse.input.addEventListener('change', () => style('reverse', reverse.input.checked));
    trace.addEventListener('change', () => style('trace', trace.value));
    smallest.addEventListener('input', () => style('smallest', Number(smallest.value)));
    edges.input.addEventListener('change', () => style('edges', edges.input.checked));
    crosshair.input.addEventListener('change', () => style('crosshair', crosshair.input.checked));

    const stacked = (id, label, control) => {
      control.id = id;
      return h('div', { class: 'field' }, h('label', { for: id }, label), control);
    };
    return menu('Display',
      stacked('elution-colormap', 'Colours', this.colormap),
      reverse.element,
      h('div', { class: 'compare-range' },
        stacked('elution-low', 'Colour from', this.low), stacked('elution-high', 'to', this.high)),
      h('div', { class: 'button-group' },
        range('From the minimum score', () => String(Math.min(0.95, Number(this.score.value)))),
        range('Reset to 0\u20131', () => '0')),
      stacked('elution-trace', 'Trace (EIC when a match is selected)', trace),
      stacked('elution-smallest', 'Smallest block size', smallest),
      edges.element,
      crosshair.element);
  }

  setColormaps(names) {
    this.colormap.append(...names.map((name) => h('option', { value: name }, name)));
  }

  async chooseColormap() {
    const name = this.colormap.value;
    try {
      const lut = name ? await this.engine.colormap(name) : null;
      if (this.colormap.value !== name) return;
      this.ownLut = lut;
      this.redraw();
    } catch (error) {
      this.onError(error);
    }
  }

  applyRange() {
    const min = Number(this.low.value);
    const max = Number(this.high.value);
    const valid = this.low.value.trim() !== '' && this.high.value.trim() !== '' && min >= 0 && max <= 1 && min < max;
    for (const input of [this.low, this.high]) input.setAttribute('aria-invalid', String(!valid));
    if (!valid) return;
    Object.assign(this.style, { min, max });
    this.redraw();
  }

  // ---- Data ----------------------------------------------------------------

  clear() {
    this.dataset = null;
    this.request = null;
    this.forget();
    this.status.textContent = '';
  }

  forget() {
    this.map = null;
    this.built = '';
    this.shown = [];
    this.stack = null;
    this.selected = null;
    this.hovered = [];
    this.pointer = null;
    this.box = null;
    this.traces.clear();
    this.table.setRows([]);
    this.actions.replaceChildren();
    this.toolbar.hidden = true;
    this.split.hidden = true;
    this.retry.hidden = true;
  }

  /** The comparison to follow: the map is built from it when it is next shown. */
  setRequest(dataset, { metric, minMatched }) {
    if (this.dataset !== dataset) this.forget();
    this.dataset = dataset;
    this.request = { metric, minMatched };
  }

  /** Build the map if the comparison has changed since. */
  async show() {
    const { dataset, request } = this;
    if (!dataset) return;
    if (!dataset.levels[1]?.n || !dataset.levels[2]?.n) {
      this.status.textContent = 'The elution map needs MS1 and MS2 spectra: the MS1 spectra say when the ion behind each MS2 spectrum elutes.';
      return;
    }
    const key = JSON.stringify(request);
    if (this.built === key) {
      this.redraw();
      return;
    }
    let map;
    const done = await this.runTask('Comparing averaged spectra', async () => {
      map = await this.engine.elution(request);
    });
    if (this.dataset !== dataset || this.request !== request) return;
    if (!done) {
      // The previous map, if any, does not belong to this comparison.
      this.forget();
      this.status.textContent = 'The map has not been built.';
      this.retry.hidden = false;
      return;
    }
    this.forget();
    this.map = map;
    this.built = key;
    const { run } = dataset;
    this.first = run.rtMin;
    this.full = Math.max(MIN_SPAN, run.rtMax - run.rtMin);
    this.x0 = this.y0 = this.first;
    this.span = this.full;
    this.toolbar.hidden = false;
    this.split.hidden = false;
    this.filter();
  }

  /** Whether the ion is seen for longer than a chromatographic peak should be. */
  background({ width }) {
    return width * 60 > this.widest;
  }

  filter() {
    this.scoreText.textContent = Number(this.score.value).toFixed(2);
    const widest = Number(this.width.value);
    const valid = this.width.value.trim() !== '' && widest > 0;
    this.width.setAttribute('aria-invalid', String(!valid));
    const marks = this.outline.value.trim() === '' ? null : Number(this.outline.value);
    const marksValid = !this.outline.validity.badInput && (marks === null || marks >= 0);
    this.outline.setAttribute('aria-invalid', String(!marksValid));
    if (!this.map || !valid || !marksValid) return;
    this.widest = widest;
    this.marks = marks;
    const { ions, matches } = this.map;
    const least = Number(this.score.value);
    this.shown = matches.filter(({ a, b, score }) =>
      score >= least && !this.background(ions[a]) && !this.background(ions[b]));
    if (this.selected && !this.shown.includes(this.selected)) this.deselect();
    const hidden = ions.filter((ion) => this.background(ion)).length;
    const metric = metricLabel(this.map.metric);
    const counted = (n, word, plural = `${word}s`) => `${formatCount(n)} ${n === 1 ? word : plural}`;
    let text = `${metric}: ${counted(this.shown.length, 'match', 'matches')} of ${counted(ions.length - hidden, 'ion')}, one averaged spectrum per ion.`;
    if (hidden) text += ` ${counted(hidden, 'ion')} seen for longer than ${formatCount(widest)} s ${hidden === 1 ? 'is' : 'are'} hidden as background.`;
    if (!this.shown.length) {
      const best = matches.find(({ a, b }) => !this.background(ions[a]) && !this.background(ions[b]));
      text += best ? ` The best match scores ${best.score.toFixed(2)}: lower the minimum score to see it.`
        : ` No two of them score 0.50 or more with at least ${matchedPeaks(this.map.minMatched)}.`;
    }
    if (this.marks !== null) {
      const count = this.shown.filter((match) => this.marked(match)).length;
      text += ` Outlined: ${counted(count, 'match', 'matches')} with a precursor m/z difference above ${this.marks}.`;
    }
    this.status.textContent = text;
    this.list(null);
    this.hovered = [];
    this.redraw();
  }

  /** List a clicked stack of matches, or all of them. */
  list(stack) {
    this.stack = stack;
    this.rows = stack ?? this.shown;
    this.listTitle.textContent = stack ? `${formatCount(stack.length)} matches at this point` : 'Matches';
    this.listAll.hidden = !stack;
    this.table.setRows(this.rows);
    this.highlight();
  }

  highlight() {
    const row = this.selected ? this.rows.indexOf(this.selected) : -1;
    if (row >= 0) this.table.select(row);
  }

  /** The best library candidate of the MS2 scans of an ion. */
  candidate(k) {
    let best = null;
    for (const scan of this.map.ions[k].scans) {
      const found = annotations.get(scan);
      if (found && (!best || found.score > best.score)) best = found;
    }
    return best;
  }

  // ---- Selection -------------------------------------------------------------

  /** Mark a match, bring it into view and open its mirror plot. */
  select(match) {
    this.selected = match;
    this.highlight();
    this.showActions();
    this.reveal(match);
    this.redraw();
    this.loadTraces(match);
    const { ions, metric } = this.map;
    const at = () => this.rows.indexOf(match);
    this.mirror.openIons({
      i: match.a,
      j: match.b,
      ions: [ions[match.a], ions[match.b]],
      metric,
      candidates: () => [match.a, match.b].map((k) => this.candidate(k)),
      nav: {
        position: () => `Match ${formatCount(at() + 1)} of ${formatCount(this.rows.length)}`,
        step: (delta) => {
          const next = this.rows[at() + delta];
          if (next) this.select(next);
        },
      },
    });
  }

  deselect() {
    this.selected = null;
    this.actions.replaceChildren();
    this.redraw();
  }

  /** Centre the window on a match that it does not show. */
  reveal({ a, b }) {
    const inside = ({ rtApex }, start) => rtApex >= start && rtApex <= start + this.span;
    const { ions } = this.map;
    if (inside(ions[a], this.y0) && inside(ions[b], this.x0)) return;
    this.x0 = ions[b].rtApex - this.span / 2;
    this.y0 = ions[a].rtApex - this.span / 2;
    this.bound();
  }

  async loadTraces({ a, b }) {
    const { map } = this;
    const { da, ppm } = this.dataset.params.ms1.tolerance;
    try {
      await Promise.all([a, b].map(async (k) => {
        if (this.traces.has(k)) return;
        const { precursorMz: mz, polarity } = map.ions[k];
        const { rt, intensity } = await this.engine.xic({ mz, da, ppm, polarity });
        if (this.map === map) this.traces.set(k, { rt, intensity });
      }));
      if (this.map === map) this.redraw();
    } catch (error) {
      if (this.map === map && error.name !== 'AbortError') this.onError(error);
    }
  }

  /** The two ions of the selected match and the MS2 scans behind each. */
  showActions() {
    const info = this.dataset.levels[2];
    // The place in the level of each MS2 scan of the run, once per run.
    if (this.placesOf !== info) {
      this.placesOf = info;
      this.places = new Map(Array.from(info.acquisition, (scan, i) => [scan, i]));
    }
    const lines = [this.selected.a, this.selected.b].map((k, side) => {
      const ion = this.map.ions[k];
      const candidate = this.candidate(k);
      const scans = Array.from(ion.scans).filter((scan) => this.places.has(scan)).map((scan) => {
        const i = this.places.get(scan);
        return h('li', {}, button(`Scan ${info.labels[i]}, ${minutes(info.rt[i])}`,
          () => bus.emit('show-spectrum', scan), { class: 'small' }));
      });
      return h('div', { class: 'compare-selected' },
        h('p', {}, `Ion ${side ? 'B' : 'A'}: m/z ${formatPrecursor(ion.precursorMz)}, elutes ${ion.from.toFixed(2)}\u2013${minutes(ion.to)}`
          + `, highest at ${minutes(ion.rtApex)}`),
        candidate ? h('p', {}, longLabel(candidate)) : '',
        h('div', { class: 'button-group' },
          button('Precursor XIC', () => bus.emit('show-xic', ion.precursorMz), { class: 'small' })),
        h('details', {}, h('summary', {}, scans.length === 1 ? '1 MS2 scan' : `${formatCount(scans.length)} MS2 scans averaged`),
          h('ul', {}, ...scans)));
    });
    this.actions.replaceChildren(...lines);
  }

  // ---- Window ------------------------------------------------------------------

  bound() {
    this.x0 = clamp(this.x0, this.first, this.first + this.full - this.span);
    this.y0 = clamp(this.y0, this.first, this.first + this.full - this.span);
    this.overlay.style.touchAction = this.span < this.full ? 'none' : 'pan-y';
  }

  reset() {
    if (!this.map) return;
    this.span = this.full;
    this.bound();
    this.redraw();
  }

  zoom(factor, centre = { x: this.x0 + this.span / 2, y: this.y0 + this.span / 2 }) {
    if (!this.map) return;
    const span = clamp(this.span / factor, Math.min(MIN_SPAN, this.full), this.full);
    const ratio = span / this.span;
    this.x0 = centre.x - (centre.x - this.x0) * ratio;
    this.y0 = centre.y - (centre.y - this.y0) * ratio;
    this.span = span;
    usage.feature('heatmap-zoom');
    this.bound();
    this.redraw();
  }

  pan(dx, dy) {
    this.x0 += dx;
    this.y0 += dy;
    this.bound();
    this.redraw();
  }

  boxZoom(from, to, done) {
    this.box = done ? null : { from, to };
    if (done) {
      const a = this.toTime(from);
      const b = this.toTime(to);
      const span = clamp(Math.max(Math.abs(b.x - a.x), Math.abs(b.y - a.y)), Math.min(MIN_SPAN, this.full), this.full);
      this.x0 = (a.x + b.x - span) / 2;
      this.y0 = (a.y + b.y - span) / 2;
      this.span = span;
      this.bound();
      this.redraw();
    }
    this.redrawOverlay();
  }

  key(event) {
    if (!this.map || event.ctrlKey || event.metaKey || event.altKey) return;
    const step = this.span / 10;
    const move = { ArrowLeft: [-step, 0], ArrowRight: [step, 0], ArrowUp: [0, -step], ArrowDown: [0, step] }[event.key];
    if (move) this.pan(...move);
    else if (event.key === '+' || event.key === '=') this.zoom(2);
    else if (event.key === '-' || event.key === '_') this.zoom(0.5);
    else if (event.key === '0' || event.key === 'Home') this.reset();
    else return;
    event.preventDefault();
  }

  inPlot(at) {
    const l = this.layout;
    return Boolean(this.map && l) && at.x >= l.x && at.x < l.x + l.side && at.y >= l.y && at.y < l.y + l.side;
  }

  toTime(at) {
    const { x, y, side } = this.layout;
    return {
      x: this.x0 + (clamp(at.x - x, 0, side) / side) * this.span,
      y: this.y0 + (clamp(at.y - y, 0, side) / side) * this.span,
    };
  }

  // ---- Pointer -------------------------------------------------------------------

  /** Position and length, relative to the plot, of the side that an ion gives a block. */
  side({ from, to }, start, side) {
    const scale = side / this.span;
    const length = (to - from) * scale;
    const size = Math.max(this.style.smallest, length);
    return [(from - start) * scale - (size - length) / 2, size];
  }

  /** The two mirrored blocks of a match as [x, y, width, height] relative to the plot. */
  blocks({ a, b }, side) {
    const { ions } = this.map;
    const [ax, aw] = this.side(ions[a], this.x0, side);
    const [ay, ah] = this.side(ions[a], this.y0, side);
    const [bx, bw] = this.side(ions[b], this.x0, side);
    const [by, bh] = this.side(ions[b], this.y0, side);
    return [[bx, ay, bw, ah], [ax, by, aw, bh]];
  }

  /** The matches drawn at a point, best first. */
  at({ x, y }) {
    const px = x - this.layout.x;
    const py = y - this.layout.y;
    return this.shown.filter((match) => this.blocks(match, this.layout.side)
      .some(([left, top, width, height]) => px >= left && px < left + width && py >= top && py < top + height));
  }

  hover(at) {
    const inside = at && this.inPlot(at);
    const found = inside ? this.at(at) : [];
    this.pointer = inside ? at : null;
    this.overlay.style.cursor = found.length ? 'pointer' : 'crosshair';
    this.hovered = found;
    this.redrawOverlay();
    if (!found.length) {
      this.readout.textContent = IDLE;
      return;
    }
    const [{ a, b, score, matched }] = found;
    const name = (k) => {
      const ion = this.map.ions[k];
      const candidate = shortLabel(this.candidate(k));
      return `m/z ${formatPrecursor(ion.precursorMz)} (${minutes(ion.rtApex)})${candidate ? ` ${candidate}` : ''}`;
    };
    const more = found.length > 1 ? ` | best of ${formatCount(found.length)} matches here, click to list them` : '';
    this.readout.textContent = `Score ${score.toFixed(3)}, ${matchedPeaks(matched)} | ${name(a)} and ${name(b)} | \u0394 m/z ${signed(this.delta(found[0]))}${more}`;
  }

  pick(at) {
    const found = this.at(at);
    if (!found.length) {
      this.deselect();
      if (this.stack) this.list(null);
      return;
    }
    this.selected = null;
    this.list(found.length > 1 ? found : null);
    this.select(found[0]);
  }

  // ---- Drawing ---------------------------------------------------------------------

  /** The colours chosen here, else those of the heatmap. */
  colours() {
    return this.ownLut ?? this.lut();
  }

  color(lut, score) {
    const { min, max, reverse } = this.style;
    const t = clamp((score - min) / (max - min), 0, 1);
    return lutColor(lut, reverse ? 1 - t : t);
  }

  /** Precursor m/z of ion B minus that of ion A. */
  delta({ a, b }) {
    return this.map.ions[b].precursorMz - this.map.ions[a].precursorMz;
  }

  /** Whether the precursors of a match differ by more than the outline's limit. */
  marked(match) {
    return this.marks !== null && Math.abs(this.delta(match)) > this.marks;
  }

  computeLayout(width, height) {
    const narrow = width < 480;
    const labels = narrow ? 44 : 58;
    const trace = !this.style.trace ? 0 : narrow ? 32 : 56;
    const bar = narrow ? 0 : 60;
    const gap = trace ? 4 : 0;
    const top = trace + gap + 18;
    const bottom = 42;
    const side = Math.max(MIN_SIDE, Math.floor(Math.min(width - labels - trace - gap - bar - 10, height - top - bottom)));
    const x = labels + trace + gap;
    return { narrow, trace, gap, side, x, y: top, width: x + side + bar + 10, height: top + side + bottom };
  }

  draw() {
    const lut = this.colours();
    if (!this.map || !lut || !this.figure.clientWidth) return;
    this.layout = this.computeLayout(this.figure.clientWidth, this.figure.clientHeight);
    const { width, height } = this.layout;
    for (const canvas of [this.base, this.overlay]) {
      canvas.style.width = `${width}px`;
      canvas.style.height = `${height}px`;
    }
    this.palette = theme();
    this.drawFigure(sizeCanvas(this.base, width, height), this.layout, this.palette, lut, this.selected);
    this.drawOverlay();
  }

  /** `selected` is the match whose chromatograms are drawn, or null. */
  drawFigure(context, layout, pal, lut, selected) {
    const { x, y, side } = layout;
    context.font = '12px system-ui, sans-serif';
    context.fillStyle = pal.bg;
    context.fillRect(x, y, side, side);
    context.save();
    context.beginPath();
    context.rect(x, y, side, side);
    context.clip();
    context.strokeStyle = pal.border;
    context.lineWidth = 1;
    context.beginPath();
    context.moveTo(x, y + ((this.x0 - this.y0) / this.span) * side);
    context.lineTo(x + side, y + ((this.x0 - this.y0) / this.span) * side + side);
    context.stroke();
    // Best last, so that the best score of a stack is the one on top, and its outline too.
    const inside = ([left, top, width, height]) => left <= side && top <= side && left + width >= 0 && top + height >= 0;
    for (let k = this.shown.length - 1; k >= 0; k--) {
      const match = this.shown[k];
      const marked = this.marked(match);
      context.fillStyle = this.color(lut, match.score);
      for (const [left, top, width, height] of this.blocks(match, side).filter(inside)) {
        context.fillRect(x + left, y + top, width, height);
        if (marked) {
          // Around the block, so that a small one keeps its colour in view.
          context.strokeStyle = pal.series[3];
          context.lineWidth = 1.5;
          context.strokeRect(x + left - 0.75, y + top - 0.75, width + 1.5, height + 1.5);
        } else if (this.style.edges && Math.min(width, height) > 6) {
          context.strokeStyle = pal.bg;
          context.lineWidth = 1;
          context.strokeRect(x + left + 0.5, y + top + 0.5, width - 1, height - 1);
        }
      }
    }
    context.lineWidth = 1;
    context.restore();
    context.strokeStyle = pal.border;
    context.strokeRect(x - 0.5, y - 0.5, side + 1, side + 1);
    this.drawTraces(context, layout, pal, selected);
    this.drawAxes(context, layout, pal);
    if (!layout.narrow) this.drawColorBar(context, layout, pal, lut);
  }

  /** The chromatograms of the selected ions along the sides of their block, else the TIC. */
  drawTraces(context, layout, pal, selected) {
    const { x, y, side, trace, gap } = layout;
    if (!trace) return;
    const level = this.dataset.levels[1];
    const tic = { rt: level.rt, intensity: level[this.style.trace] };
    const column = selected && this.traces.get(selected.b);
    const row = selected && this.traces.get(selected.a);
    const draw = ({ rt, intensity }, start, limit, horizontal, color) => {
      let max = limit;
      if (!max) for (let i = 0; i < rt.length; i++) if (rt[i] >= start && rt[i] <= start + this.span) max = Math.max(max, intensity[i]);
      if (!(max > 0)) return;
      context.fillStyle = color;
      context.beginPath();
      const at = (minute, size) => {
        const along = clamp((minute - start) / this.span, 0, 1) * side;
        if (horizontal) context.lineTo(x + along, y - gap - size);
        else context.lineTo(x - gap - size, y + along);
      };
      at(start, 0);
      let last = start;
      for (let i = 0; i < rt.length; i++) {
        if (rt[i] < start || rt[i] > start + this.span) continue;
        at(rt[i], Math.min(1, intensity[i] / max) * trace);
        last = rt[i];
      }
      at(last, 0);
      context.fill();
    };
    const { ions } = this.map;
    // Scaled to the apex inside the block, so that a taller peak elsewhere does not flatten it.
    if (column) draw(column, this.x0, ions[selected.b].apexIntensity, true, pal.series[0]);
    else draw(tic, this.x0, 0, true, pal.unmatched);
    if (row) draw(row, this.y0, ions[selected.a].apexIntensity, false, pal.series[1]);
    else draw(tic, this.y0, 0, false, pal.unmatched);
    context.fillStyle = pal.muted;
    context.textAlign = 'right';
    context.textBaseline = 'top';
    context.fillText(column && row ? 'EIC' : this.style.trace.toUpperCase(), x - gap - 4, y - trace - gap);
  }

  drawAxes(context, layout, pal) {
    const { x, y, side, trace, gap } = layout;
    const step = niceStep(this.span / Math.max(3, side / 60));
    const digits = Math.max(0, Math.ceil(-Math.log10(step) - 1e-9));
    context.fillStyle = pal.fg;
    context.strokeStyle = pal.border;
    const ticks = (start, draw) => {
      for (let t = Math.ceil(start / step); t * step <= start + this.span; t++) {
        draw(((t * step - start) / this.span) * side, (t * step).toFixed(digits));
      }
    };
    context.beginPath();
    context.textAlign = 'center';
    context.textBaseline = 'top';
    ticks(this.x0, (at, label) => {
      context.moveTo(x + at, y + side);
      context.lineTo(x + at, y + side + 4);
      context.fillText(label, x + at, y + side + 7);
    });
    const left = x - gap - trace;
    context.textAlign = 'right';
    context.textBaseline = 'middle';
    ticks(this.y0, (at, label) => {
      context.moveTo(left - 4, y + at);
      context.lineTo(left, y + at);
      context.fillText(label, left - 6, y + at);
    });
    context.stroke();
    context.textAlign = 'center';
    context.textBaseline = 'alphabetic';
    context.fillText('Retention time (min)', x + side / 2, y + side + 36, side);
    context.save();
    context.translate(12, y + side / 2);
    context.rotate(-Math.PI / 2);
    context.fillText('Retention time (min)', 0, 0, side);
    context.restore();
  }

  drawColorBar(context, { x, y, side }, pal, lut) {
    const { min, max } = this.style;
    const left = x + side + 14;
    for (let i = 0; i < 256; i++) {
      context.fillStyle = this.color(lut, min + (i / 255) * (max - min));
      context.fillRect(left, y + side - ((i + 1) * side) / 256, 14, side / 256 + 0.5);
    }
    context.strokeStyle = pal.border;
    context.lineWidth = 1;
    context.strokeRect(left, y, 14, side);
    context.fillStyle = pal.fg;
    context.textAlign = 'left';
    context.textBaseline = 'middle';
    for (let i = 0; i <= 5; i++) {
      const value = min + (i / 5) * (max - min);
      let label = value.toFixed(max - min < 0.5 || !Number.isInteger(Math.round(value * 1000) / 100) ? 2 : 1);
      // The end colours also stand for every score beyond the range.
      if (i === 0 && min > 0) label = `\u2264${label}`;
      if (i === 5 && max < 1) label = `\u2265${label}`;
      context.fillText(label, left + 18, y + (1 - i / 5) * side);
    }
    context.textBaseline = 'alphabetic';
    context.fillText('Score', left, y - 9);
    if (this.marks === null) return;
    context.strokeStyle = pal.series[3];
    context.lineWidth = 2;
    context.strokeRect(left + 1, y + side + 11, 12, 10);
    context.fillStyle = pal.fg;
    context.textBaseline = 'middle';
    context.fillText('\u0394 m/z', left + 18, y + side + 16);
    context.fillText(`> ${this.marks}`, left + 18, y + side + 30);
  }

  drawOverlay() {
    if (!this.map || !this.layout) return;
    const { x, y, side, trace, gap, width, height } = this.layout;
    const context = sizeCanvas(this.overlay, width, height);
    // Drawn around the block, so that a small one keeps its colour in view.
    const outline = (match, color, line, away) => {
      for (const [left, top, w, tall] of this.blocks(match, side)) {
        context.strokeStyle = color;
        context.lineWidth = line;
        context.strokeRect(x + left - away, y + top - away, w + 2 * away, tall + 2 * away);
      }
    };
    context.save();
    context.beginPath();
    context.rect(x, y, side, side);
    context.clip();
    if (this.hovered.length) outline(this.hovered[0], this.palette.fg, 1.5, 1.5);
    if (this.selected) outline(this.selected, this.palette.accent, 2.5, 3.5);
    context.restore();
    if (this.selected) {
      // Where the block lies under the two chromatograms.
      const [[left, top, w, tall]] = this.blocks(this.selected, side);
      context.globalAlpha = 0.18;
      context.fillStyle = this.palette.accent;
      const across = [clamp(left, 0, side), clamp(left + w, 0, side)];
      const down = [clamp(top, 0, side), clamp(top + tall, 0, side)];
      context.fillRect(x + across[0], y - gap - trace, across[1] - across[0], trace);
      context.fillRect(x - gap - trace, y + down[0], trace, down[1] - down[0]);
      context.globalAlpha = 1;
    }
    if (this.pointer && this.style.crosshair) {
      const { x: px, y: py } = this.pointer;
      context.strokeStyle = this.palette.muted;
      context.lineWidth = 1;
      context.beginPath();
      context.moveTo(px, y - (trace ? gap + trace : 0));
      context.lineTo(px, y + side);
      context.moveTo(x - (trace ? gap + trace : 0), py);
      context.lineTo(x + side, py);
      context.stroke();
    }
    if (this.box) {
      const { from, to } = this.box;
      context.setLineDash([4, 3]);
      context.strokeStyle = this.palette.fg;
      context.lineWidth = 2;
      context.strokeRect(from.x, from.y, to.x - from.x, to.y - from.y);
      context.setLineDash([]);
    }
  }

  // ---- Files -------------------------------------------------------------------------

  stem() {
    return `${fileStem(this.dataset.fileName)}_elution_${this.map.metric}`;
  }

  async exportPng() {
    if (!this.map || !this.colours()) return;
    const layout = this.computeLayout(1000, 920);
    const header = 48;
    const canvas = document.createElement('canvas');
    const context = sizeCanvas(canvas, layout.width, layout.height + header, 2);
    context.fillStyle = PRINT.bg;
    context.fillRect(0, 0, layout.width, layout.height + header);
    context.fillStyle = PRINT.fg;
    context.textAlign = 'left';
    context.textBaseline = 'top';
    context.font = 'bold 15px system-ui, sans-serif';
    context.fillText(`${this.dataset.fileName}: elution map`, 12, 8, layout.width - 24);
    context.font = '12px system-ui, sans-serif';
    context.fillText(`${this.status.textContent} Score at least ${Number(this.score.value).toFixed(2)}.`, 12, 30, layout.width - 24);
    context.translate(0, header);
    // Without the selection, which a saved figure does not name.
    this.drawFigure(context, layout, PRINT, this.colours(), null);
    usage.feature('export-figure');
    try {
      await saveBlob(`${this.stem()}.png`, await canvasBlob(canvas));
    } catch (error) {
      if (error.name !== 'AbortError') this.onError(error);
    }
  }

  async exportCsv() {
    if (!this.map) return;
    const { ions } = this.map;
    const { shown } = this;
    const sides = ['a', 'b'].map((side) =>
      `mz_${side},charge_${side},rt_apex_${side},rt_from_${side},rt_to_${side},ms2_scans_${side}`);
    const columns = ({ precursorMz, charge, rtApex, from, to, scans }) =>
      [precursorMz.toFixed(5), charge || '', rtApex.toFixed(4), from.toFixed(4), to.toFixed(4), scans.length].join(',');
    try {
      await saveCsv(`${this.stem()}.csv`, `score,matched,delta_mz,${sides.join(',')}`, shown.length, (i) => {
        const { a, b, score, matched } = shown[i];
        return `${score.toFixed(4)},${matched},${this.delta(shown[i]).toFixed(5)},${columns(ions[a])},${columns(ions[b])}`;
      });
    } catch (error) {
      if (error.name !== 'AbortError') this.onError(error);
    }
  }
}
