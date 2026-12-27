// Molecular network view. Spectra are identified outwards by their DISPLAY
// position in the analysis; inside the view a node is an index into
// `result.display`, linked spectra first and those without an edge after them.
import { annotations, shortLabel } from '../annotations.js';
import { bus } from '../bus.js';
import { describeDifference, massDifference, shortDifference } from '../massdiff.js';
import { usage } from '../telemetry.js';
import {
  canvasBlob, clamp, fileStem, formatCount, formatPolarity, formatPrecursor, frame, h, lutColor, metricLabel,
  onThemeChange, pointerGestures, PRINT, saveBlob, saveCsv, saveSvg, sizeCanvas, svg, theme,
} from './util.js';
import { candidateOf, candidateText, loadRepeats } from './toppairs.js';

const COLOR_BINS = 32;
const EDGE_BINS = 5;
/** Rows of the edge list and of the cluster table. */
const LISTED = 200;
/** Search results listed as buttons. */
const FOUND = 50;
/** Above this many marks, pan and zoom move a bitmap and redraw when idle. */
const HEAVY = 8000;
/** Most labels drawn at once. */
const LABELLED = 600;
/** Longest candidate name in a node label or table cell. */
const NAME_LENGTH = 28;
const FIGURE_HEADER = 60;
const FIGURE_FOOTER = 70;
const FIGURE_MIN_WIDTH = 640;

const CONTINUOUS = {
  rt: { title: 'retention time (min)', digits: 2 },
  precursor: { title: 'precursor m/z', digits: 4 },
  degree: { title: 'degree (edges)', digits: 0 },
  purity: { title: 'precursor purity', digits: 2 },
};
const CLUSTER_COLOURS = 8;
const SIZE_NOTES = {
  tic: 'Node size: total ion current (square-root scale).',
  group: 'Node size: number of repeat scans in the node.',
  degree: 'Node size: degree.',
};

const clip = (name) => (name.length > NAME_LENGTH ? `${name.slice(0, NAME_LENGTH - 1)}\u2026` : name);
const clippedLabel = (annotation) => shortLabel({ ...annotation, name: clip(annotation.name) });
const signed = (value, digits) => `${value >= 0 ? '+' : '\u2212'}${Math.abs(value).toFixed(digits)}`;

const range = (values, digits) => {
  let low = Infinity;
  let high = -Infinity;
  for (const value of values) {
    if (value < low) low = value;
    if (value > high) high = value;
  }
  if (low > high) return 'unknown';
  return low === high ? low.toFixed(digits) : `${low.toFixed(digits)}\u2013${high.toFixed(digits)}`;
};

/** Null for a value that is unknown, which exports leave out. */
const round = (value, digits) => (Number.isFinite(value) ? Number(value.toFixed(digits)) : null);

/** Node columns of the CSV table and attributes of GraphML: name, GraphML type, value (null when unknown). */
const NODE_ATTRIBUTES = [
  ['scan', 'string', (r) => r.scan],
  ['acquisition_index', 'int', (r) => r.acquisition],
  ['rt_min', 'double', (r) => round(r.rt, 4)],
  ['precursor_mz', 'double', (r) => (r.mz > 0 ? Number(r.mz.toFixed(5)) : null)],
  ['charge', 'int', (r) => r.charge || null],
  ['polarity', 'int', (r) => r.polarity || null],
  ['peaks', 'int', (r) => r.peaks],
  ['tic', 'double', (r) => Number(r.tic.toPrecision(7))],
  ['purity', 'double', (r) => round(r.purity, 4)],
  ['repeat_scans', 'int', (r) => r.group],
  ['cluster', 'int', (r) => r.cluster],
  ['degree', 'int', (r) => r.degree],
  ['candidate', 'string', (r) => (r.candidate ? shortLabel(r.candidate) : null)],
  ['candidate_score', 'double', (r) => round(r.candidate?.score, 4)],
  ['candidate_matched', 'int', (r) => r.candidate?.matched ?? null],
  ['candidate_reverse_score', 'double', (r) => round(r.candidate?.reverseScore, 4)],
  ['candidate_ppm', 'double', (r) => round(r.candidate?.ppm, 2)],
  ['candidate_adduct', 'string', (r) => r.candidate?.adduct || null],
  ['candidate_library', 'string', (r) => r.candidate?.library ?? null],
  ['candidate_inchikey', 'string', (r) => r.candidate?.inchikey || null],
  ['candidate_formula', 'string', (r) => r.candidate?.formula || null],
  ['candidate_accession', 'string', (r) => r.candidate?.accession || null],
  ['candidate_alternatives', 'int', (r) => r.candidate?.alternatives ?? null],
  ['x', 'double', (r) => Number(r.x.toFixed(6))],
  ['y', 'double', (r) => Number(r.y.toFixed(6))],
];

const EDGE_ATTRIBUTES = [
  ['score', 'double'], ['matched', 'int'], ['delta_mz', 'double'], ['delta_rt_min', 'double'],
  ['delta_mass', 'double'], ['hypothesis', 'string'],
];

/** A CSV field; text from files and libraries must not start a spreadsheet formula. */
function csvField(value) {
  let text = String(value ?? '');
  if (typeof value === 'string' && /^[=+\-@\t\r]/.test(text)) text = `'${text}`;
  return /[",\r\n]/.test(text) ? `"${text.replaceAll('"', '""')}"` : text;
}

const XML_ESCAPES = { '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' };
const xmlText = (value) => String(value)
  .replace(/[^\t\n\r\u0020-\uD7FF\uE000-\uFFFD\u{10000}-\u{10FFFF}]/gu, '')
  .replace(/[&<>"]/g, (c) => XML_ESCAPES[c]);

const font = (size, bold) => `${bold ? 'bold ' : ''}${size}px system-ui, sans-serif`;

// The screen, the PNG and the SVG are drawn by the same code through a painter.
// `lines` takes [x1, y1, x2, y2, ...], `circles` takes [x, y, radius, ...].
function canvasPainter(context) {
  const painter = {
    rect(x, y, width, height, fill) {
      context.fillStyle = fill;
      context.fillRect(x, y, width, height);
    },
    lines(segments, color, width, alpha = 1) {
      context.globalAlpha = alpha;
      context.strokeStyle = color;
      context.lineWidth = width;
      context.beginPath();
      for (let k = 0; k < segments.length; k += 4) {
        context.moveTo(segments[k], segments[k + 1]);
        context.lineTo(segments[k + 2], segments[k + 3]);
      }
      context.stroke();
      context.globalAlpha = 1;
    },
    circles(points, fill, stroke, width = 1, alpha = 1) {
      context.globalAlpha = alpha;
      context.beginPath();
      for (let k = 0; k < points.length; k += 3) {
        context.moveTo(points[k] + points[k + 2], points[k + 1]);
        context.arc(points[k], points[k + 1], points[k + 2], 0, 2 * Math.PI);
      }
      if (fill) {
        context.fillStyle = fill;
        context.fill();
      }
      if (stroke) {
        context.strokeStyle = stroke;
        context.lineWidth = width;
        context.stroke();
      }
      context.globalAlpha = 1;
    },
    text(x, y, string, { color, size, halo, align = 'left', bold = false }) {
      context.font = font(size, bold);
      context.textAlign = align;
      context.textBaseline = 'middle';
      if (halo) {
        context.strokeStyle = halo;
        context.lineWidth = 3;
        context.lineJoin = 'round';
        context.strokeText(string, x, y);
      }
      context.fillStyle = color;
      context.fillText(string, x, y);
    },
    /** Draw in a clipped area with its own origin. */
    area(x, y, width, height, draw) {
      context.save();
      context.translate(x, y);
      context.beginPath();
      context.rect(0, 0, width, height);
      context.clip();
      draw(painter);
      context.restore();
    },
  };
  return painter;
}

function svgPainter(root) {
  const number = (value) => Math.round(value * 100) / 100;
  return {
    rect(x, y, width, height, fill) {
      root.append(svg('rect', { x: number(x), y: number(y), width: number(width), height: number(height), fill }));
    },
    lines(segments, color, width, alpha = 1) {
      let d = '';
      for (let k = 0; k < segments.length; k += 4) {
        d += `M${number(segments[k])} ${number(segments[k + 1])}L${number(segments[k + 2])} ${number(segments[k + 3])}`;
      }
      if (d) root.append(svg('path', { d, fill: 'none', stroke: color, 'stroke-width': width, 'stroke-opacity': alpha }));
    },
    circles(points, fill, stroke, width = 1, alpha = 1) {
      if (!points.length) return;
      const group = svg('g', { fill: fill ?? 'none', opacity: alpha });
      if (stroke) {
        group.setAttribute('stroke', stroke);
        group.setAttribute('stroke-width', width);
      }
      for (let k = 0; k < points.length; k += 3) {
        group.append(svg('circle', { cx: number(points[k]), cy: number(points[k + 1]), r: number(points[k + 2]) }));
      }
      root.append(group);
    },
    text(x, y, string, { color, size, halo, align = 'left', bold = false }) {
      const node = svg('text', {
        x: number(x), y: number(y), fill: color, 'font-family': 'system-ui, sans-serif', 'font-size': size,
        'dominant-baseline': 'central', 'text-anchor': align === 'center' ? 'middle' : align === 'right' ? 'end' : 'start',
      }, string);
      if (bold) node.setAttribute('font-weight', 'bold');
      if (halo) {
        node.setAttribute('stroke', halo);
        node.setAttribute('stroke-width', '3');
        node.setAttribute('stroke-linejoin', 'round');
        node.setAttribute('paint-order', 'stroke');
      }
      root.append(node);
    },
    area(x, y, width, height, draw) {
      // A nested svg element clips to its own box.
      const inner = svg('svg', { x, y, width, height });
      root.append(inner);
      draw(svgPainter(inner));
    },
  };
}

const field = (id, label, control) => h('div', { class: 'field' }, h('label', { for: id }, label), control);

const select = (id, options) => h('select', { id },
  ...options.map(([value, label]) => h('option', { value }, label)));

const check = (id, label, checked) => h('label', { class: 'check' }, h('input', { type: 'checkbox', id, checked }), label);

const slider = (id, min, max, step, value) => h('input', { type: 'range', id, min, max, step, value });

const button = (label, onClick, attributes = {}) => {
  const element = h('button', { type: 'button', class: 'small', ...attributes }, label);
  element.addEventListener('click', onClick);
  return element;
};

const section = (title, open, ...children) => h('details', { class: 'sidebar-section', open },
  h('summary', {}, title), ...children);

const table = (caption, headings, body) => h('div', { class: 'table-scroll' }, h('table', {},
  caption,
  h('thead', {}, h('tr', {}, ...headings.map((heading) => h('th', { scope: 'col' }, heading)))),
  body));

export class NetworkView {
  /**
   * `onPending(false)` reports that no computation is waited for any more;
   * `onSupersede` that the one being waited for is no longer wanted.
   */
  constructor({ root, engine, onError, onPending, onSupersede, mirror }) {
    this.engine = engine;
    this.onError = onError;
    this.onPending = onPending;
    this.onSupersede = onSupersede;
    this.mirror = mirror;
    /** Name of the loaded run, for export file names and figure titles. */
    this.fileName = '';
    this.analysis = null;
    this.result = null;
    this.pending = null;
    this.sequence = 0;
    this.selected = -1;
    this.hovered = -1;
    this.grabbed = -1;
    this.isolated = -1;
    this.matches = new Set();
    this.cache = document.createElement('canvas');
    this.ruler = document.createElement('canvas').getContext('2d');
    this.redraw = frame(() => this.draw());

    this.build(root);
    this.bindCanvas();
    this.loadColormaps();
    annotations.subscribe(() => this.refresh());
    onThemeChange(() => { if (this.result) this.restyle(); });
  }

  // ---- DOM -----------------------------------------------------------------

  build(root) {
    this.inputs = {
      minScore: h('input', { type: 'number', id: 'net-score', min: '0', max: '1', step: '0.01' }),
      minMatched: h('input', { type: 'number', id: 'net-matched', min: '0', step: '1' }),
      topK: h('input', { type: 'number', id: 'net-topk', min: '1', step: '1' }),
      maxComponent: h('input', { type: 'number', id: 'net-component', min: '0', step: '1' }),
    };
    this.matchedHelp = h('p', { class: 'help' });
    const form = h('form', { id: 'network-form', novalidate: true },
      field('net-score', 'Minimum score', this.inputs.minScore),
      field('net-matched', 'Minimum matched peaks', this.inputs.minMatched),
      field('net-topk', 'Top K neighbours', this.inputs.topK),
      field('net-component', 'Largest cluster (0 = no limit)', this.inputs.maxComponent),
      this.matchedHelp);
    form.addEventListener('submit', (event) => event.preventDefault());
    for (const input of Object.values(this.inputs)) {
      input.addEventListener('change', () => {
        if (!this.analysis) return;
        this.thresholds = this.readThresholds();
        this.writeInputs();
        this.compute();
      });
    }

    this.query = h('input', { type: 'text', id: 'net-find', autocomplete: 'off', spellcheck: 'false' });
    this.found = h('ul', { class: 'network-found' });
    this.foundStatus = h('p', { class: 'help', 'aria-live': 'polite' });
    const search = h('form', { role: 'search', novalidate: true },
      field('net-find', 'Scan, precursor m/z or candidate name', this.query),
      h('button', { type: 'submit', class: 'small' }, 'Find'));
    search.addEventListener('submit', (event) => {
      event.preventDefault();
      this.find(true);
    });
    this.query.addEventListener('input', () => { if (!this.query.value) this.find(false); });

    const controls = {
      color: select('net-color', [
        ['rt', 'Retention time'], ['precursor', 'Precursor m/z'], ['charge', 'Charge'], ['degree', 'Degree'],
        ['purity', 'Precursor purity'], ['cluster', 'Cluster'], ['candidate', 'Has library candidate'],
      ]),
      colormap: select('net-colormap', []),
      size: select('net-size', [
        ['fixed', 'Fixed'], ['tic', 'Total ion current'], ['group', 'Repeat scans'], ['degree', 'Degree'],
      ]),
      labels: select('net-labels', [
        ['none', 'None'], ['precursor', 'Precursor m/z'], ['scan', 'Scan'], ['candidate', 'Candidate'],
      ]),
      edgeLabels: select('net-edge-labels', [['none', 'None'], ['delta', '\u0394 m/z']]),
      edgeScope: select('net-edge-scope', [['selected', 'Around the selection'], ['all', 'All edges']]),
      widthByScore: check('net-width', 'Edge width shows score', true),
      opacityByScore: check('net-opacity', 'Edge opacity shows score', true),
      singletons: check('net-singletons', 'Show spectra without an edge', false),
      spread: slider('net-spread', '0.5', '3', '0.25', '1'),
      labelSize: slider('net-label-size', '8', '18', '1', '11'),
    };
    this.controls = {
      ...controls,
      widthByScore: controls.widthByScore.firstChild,
      opacityByScore: controls.opacityByScore.firstChild,
      singletons: controls.singletons.firstChild,
    };
    this.colormapField = field('net-colormap', 'Colormap', controls.colormap);
    const appearance = [
      field('net-color', 'Node colour', controls.color), this.colormapField,
      field('net-size', 'Node size', controls.size),
      field('net-labels', 'Node labels', controls.labels),
      field('net-edge-labels', 'Edge labels', controls.edgeLabels),
      field('net-edge-scope', 'Label edges', controls.edgeScope),
      field('net-label-size', 'Label size', controls.labelSize),
      controls.widthByScore, controls.opacityByScore, controls.singletons,
      field('net-spread', 'Layout spread', controls.spread),
      h('p', { class: 'help' }, 'Spread loosens each cluster; changing it discards moved nodes. Overlapping labels are left out, so zoom in to read more.'),
      h('p', { class: 'help' }, '\u0394 m/z names in brackets are hypotheses from the mass difference alone, given only for equal known charges.'),
    ];
    for (const control of [this.controls.color, this.controls.size, this.controls.labels, this.controls.edgeLabels,
      this.controls.edgeScope, this.controls.widthByScore, this.controls.opacityByScore]) {
      control.addEventListener('change', () => this.restyle());
    }
    this.controls.labelSize.addEventListener('input', () => this.invalidate());
    this.controls.colormap.addEventListener('change', () => this.chooseColormap());
    this.controls.singletons.addEventListener('change', () => this.showSubset());
    this.controls.spread.addEventListener('change', () => {
      if (!this.result) return;
      this.arrange();
      this.fit();
    });

    const exports = h('div', { class: 'network-exports' },
      button('PNG', () => this.exportImage('png')),
      button('SVG', () => this.exportImage('svg')),
      button('Node table (CSV)', () => this.exportNodes()),
      button('GraphML', () => this.exportGraphml()));

    const sidebar = h('aside', { class: 'sidebar', 'aria-label': 'Network controls' },
      h('button', { type: 'button', class: 'sidebar-toggle small' }, 'Hide panel'),
      section('Thresholds', true, form),
      section('Find spectra', true, search, this.foundStatus, this.found),
      section('Appearance', false, ...appearance),
      section('Export the shown network', false, exports));

    this.showAll = button('Show all clusters', () => this.isolate(-1));
    this.showAll.hidden = true;
    this.status = h('p', { class: 'help', 'aria-live': 'polite' });
    /** Shown with an empty network; the page controller labels the button and runs it. */
    this.remedy = h('p', { hidden: true }, h('button', { type: 'button', 'data-modified': true }));
    const toolbar = h('div', { class: 'toolbar' },
      h('div', { class: 'button-group', role: 'group', 'aria-label': 'Network zoom' },
        button('+', () => this.zoom(1.5), { 'aria-label': 'Zoom in' }),
        button('\u2212', () => this.zoom(1 / 1.5), { 'aria-label': 'Zoom out' }),
        button('Fit', () => this.fit())),
      this.showAll);

    this.canvas = h('canvas', {
      class: 'network-canvas', tabindex: '0', role: 'application', 'aria-label': 'Molecular network',
      'aria-describedby': 'network-help',
    });
    this.legend = h('div', { class: 'network-legend' });
    this.readout = h('p', { class: 'readout' });
    const help = h('details', {}, h('summary', {}, 'Mouse and keys'), h('p', { id: 'network-help', class: 'help' },
      'Scroll or pinch to zoom, drag the background to pan or a node to move it. Click a node for its details or an edge for its mirror plot. Keyboard: arrow keys pan, + and \u2212 zoom, 0 fits, Escape clears the selection; the tables below reach every cluster and comparison.'));
    this.details = h('aside', { class: 'network-details', 'aria-label': 'Selected spectrum', 'aria-live': 'polite', hidden: true });
    this.main = h('div', { class: 'network-main' },
      h('div', { class: 'network-stage' },
        this.readout, h('div', { class: 'network-canvas-box' }, this.canvas), this.legend, help),
      this.details);

    this.componentRows = h('tbody');
    this.componentCaption = h('caption', { class: 'help' });
    this.componentList = h('details', { open: true }, h('summary', {}, 'Clusters'),
      table(this.componentCaption, ['Cluster', 'Spectra', 'Precursor m/z', 'RT (min)', 'Candidates', 'View'], this.componentRows));
    this.edgeRows = h('tbody');
    this.edgeCaption = h('caption', { class: 'help' });
    this.edgeList = h('details', {}, h('summary', {}, 'Edge list'),
      table(this.edgeCaption, ['Scan A', 'Scan B', 'Score', 'Matched', '\u0394 m/z', '\u0394 RT (min)', 'Plot'], this.edgeRows));
    this.edgeList.addEventListener('toggle', () => this.listEdges());

    root.replaceChildren(h('div', { class: 'workbench' }, sidebar,
      h('div', { class: 'workarea' }, toolbar, this.status, this.remedy, this.main, this.componentList, this.edgeList)));
    this.resetReadout();
    this.showDetails();
  }

  async loadColormaps() {
    try {
      const names = await this.engine.colormaps();
      this.controls.colormap.replaceChildren(...names.map((name) => h('option', { value: name }, name)));
      await this.chooseColormap();
    } catch (error) {
      this.onError(error);
    }
  }

  async chooseColormap() {
    const name = this.controls.colormap.value;
    try {
      const lut = await this.engine.colormap(name);
      if (this.controls.colormap.value !== name) return;
      this.ownLut = lut;
      if (this.result) this.restyle();
    } catch (error) {
      this.onError(error);
    }
  }

  get lut() {
    return this.ownLut ?? this.sharedLut;
  }

  // ---- Data ------------------------------------------------------------------

  setAnalysis(analysis, info, lut, params) {
    this.clear();
    this.analysis = analysis;
    this.info = info;
    this.sharedLut = lut;
    this.tolerance = params.ms1.tolerance;
    const { min_score: minScore, top_k: topK, max_component: maxComponent } = params.network;
    // The comparison's minimum, which Top pairs uses too, so that every pair listed there can be drawn.
    this.thresholds = { minScore, minMatched: analysis.minMatched, topK, maxComponent };
    /** Thresholds of the network on screen. */
    this.shown = this.thresholds;
    this.inputs.minMatched.min = String(analysis.minMatched);
    this.matchedHelp.textContent = `Minimum matched peaks starts at the value under Scoring options (${analysis.minMatched}), which Top pairs uses too.`
      + (analysis.minMatched > 0 ? ' Raise it here to be stricter; lower it there to go below it.' : '');
    this.writeInputs();
  }

  clear() {
    this.abandon();
    this.analysis = null;
    this.result = null;
    this.transform = null;
    this.selected = -1;
    this.hovered = -1;
    this.grabbed = -1;
    this.isolated = -1;
    this.matches = new Set();
    this.showAll.hidden = true;
    this.remedy.hidden = true;
    this.query.value = '';
    for (const element of [this.status, this.foundStatus, this.found, this.legend, this.componentRows,
      this.componentCaption, this.edgeRows, this.edgeCaption]) {
      element.replaceChildren();
    }
    this.resetReadout();
    this.showDetails();
    this.redraw();
  }

  /** Stop waiting for the computation in progress, if any. */
  abandon() {
    this.sequence++;
    if (!this.pending) return;
    this.onSupersede();
    this.pending = null;
    this.onPending(false);
  }

  readThresholds() {
    const value = (input, fallback, low, high) => {
      const number = input.value.trim() === '' ? NaN : Number(input.value);
      return Number.isFinite(number) ? clamp(number, low, high) : fallback;
    };
    const current = this.thresholds;
    return {
      minScore: value(this.inputs.minScore, current.minScore, 0, 1),
      minMatched: Math.round(value(this.inputs.minMatched, current.minMatched, this.analysis.minMatched, 65535)),
      topK: Math.round(value(this.inputs.topK, current.topK, 1, 0xffffffff)),
      maxComponent: Math.round(value(this.inputs.maxComponent, current.maxComponent, 0, 0xffffffff)),
    };
  }

  writeInputs() {
    for (const [name, input] of Object.entries(this.inputs)) {
      const value = this.thresholds[name];
      input.value = String(name === 'minScore' ? Number(value.toPrecision(6)) : value);
    }
  }

  /** Show the network for the current thresholds. */
  compute() {
    if (!this.analysis) return Promise.resolve();
    const analysis = this.analysis;
    const thresholds = this.thresholds;
    const key = JSON.stringify(thresholds);
    if (this.pending?.key === key) return this.pending.promise;
    if (this.result && key === JSON.stringify(this.shown)) {
      if (this.pending) {
        this.abandon();
        this.summarise();
      }
      return Promise.resolve();
    }
    const sequence = ++this.sequence;
    if (this.pending) this.onSupersede();
    this.status.textContent = 'Building the network\u2026';
    const promise = (async () => {
      try {
        const network = await this.engine.network(analysis, thresholds);
        if (sequence !== this.sequence) return;
        this.shown = thresholds;
        this.show(network);
      } catch (error) {
        if (sequence !== this.sequence) return;
        // Show, and export, the thresholds of what is still on screen.
        this.thresholds = this.shown;
        this.writeInputs();
        if (error.name === 'AbortError') {
          if (this.result) this.summarise();
          else this.status.textContent = 'Cancelled. Reopen this tab to build the network.';
        } else {
          this.status.textContent = 'The network could not be built.';
          this.onError(error);
        }
      } finally {
        if (sequence === this.sequence) {
          this.pending = null;
          this.onPending(false);
        }
      }
    })();
    this.pending = { key, promise };
    return promise;
  }

  show({ nodes, x, y, edges: found }) {
    const previous = this.selected >= 0 ? this.result.display[this.selected] : -1;
    const { n } = this.analysis;
    const linked = nodes.length;
    const slot = new Int32Array(n).fill(-1);
    const display = new Uint32Array(n);
    nodes.forEach((position, i) => {
      display[i] = position;
      slot[position] = i;
    });
    let next = linked;
    for (let position = 0; position < n; position++) {
      if (slot[position] >= 0) continue;
      display[next] = position;
      slot[position] = next++;
    }

    const edges = found.map((edge) => ({ ...edge, ai: slot[edge.a], bi: slot[edge.b] }));
    const neighbours = Array.from({ length: n }, () => []);
    const parent = Int32Array.from({ length: linked }, (_, i) => i);
    const root = (i) => {
      while (parent[i] !== i) i = parent[i] = parent[parent[i]];
      return i;
    };
    for (const edge of edges) {
      neighbours[edge.ai].push({ node: edge.bi, edge });
      neighbours[edge.bi].push({ node: edge.ai, edge });
      parent[root(edge.ai)] = root(edge.bi);
    }
    const members = new Map();
    for (let i = 0; i < linked; i++) {
      const key = root(i);
      if (!members.has(key)) members.set(key, []);
      members.get(key).push(i);
    }
    // Clusters are numbered from the largest down.
    const components = [...members.values()].sort((a, b) => b.length - a.length || a[0] - b[0]);
    const component = new Int32Array(n).fill(-1);
    components.forEach((list, id) => { for (const i of list) component[i] = id; });

    const lengths = edges.map((edge) => Math.hypot(x[edge.ai] - x[edge.bi], y[edge.ai] - y[edge.bi]))
      .sort((a, b) => a - b);
    this.result = {
      linked, display, slot, edges, neighbours, components, component,
      baseX: x, baseY: y,
      x: new Float64Array(n),
      y: new Float64Array(n),
      /** Median edge length of the layout, the unit of its spacing. */
      spacing: lengths[lengths.length >> 1] || 1 / Math.ceil(Math.sqrt(n || 1)),
      byDegree: Array.from({ length: n }, (_, i) => i).sort((a, b) => neighbours[b].length - neighbours[a].length),
      visible: new Uint8Array(n),
      visibleEdges: edges,
    };
    this.isolated = -1;
    this.showAll.hidden = true;
    this.hovered = -1;
    this.selected = previous >= 0 ? slot[previous] : -1;
    this.arrange();
    this.showSubset();
    this.find(false);
    this.loadGroups();
  }

  /** Place the nodes: the engine's layout, loosened by the spread setting, with unlinked spectra below. */
  arrange() {
    const { x, y, baseX, baseY, linked, components, spacing, display } = this.result;
    const spread = Number(this.controls.spread.value);
    x.set(baseX);
    y.set(baseY);
    if (spread !== 1) {
      const boxes = components.map((nodes) => {
        let cx = 0;
        let cy = 0;
        for (const i of nodes) {
          cx += baseX[i] / nodes.length;
          cy += baseY[i] / nodes.length;
        }
        let radius = 0;
        for (const i of nodes) radius = Math.max(radius, Math.hypot(baseX[i] - cx, baseY[i] - cy));
        let minX = Infinity, maxX = -Infinity, minY = Infinity, maxY = -Infinity;
        for (const i of nodes) {
          const distance = Math.hypot(baseX[i] - cx, baseY[i] - cy);
          // Push the crowded centre outwards, then enlarge the cluster.
          const factor = distance > 0 ? (spread * radius * (distance / radius) ** (1 / spread)) / distance : 0;
          x[i] = (baseX[i] - cx) * factor;
          y[i] = (baseY[i] - cy) * factor;
          minX = Math.min(minX, x[i]);
          maxX = Math.max(maxX, x[i]);
          minY = Math.min(minY, y[i]);
          maxY = Math.max(maxY, y[i]);
        }
        return { nodes, minX, minY, width: maxX - minX + spacing, height: maxY - minY + spacing };
      });
      // Shelves, largest cluster first, so that enlarged clusters do not overlap.
      const area = boxes.reduce((sum, box) => sum + box.width * box.height, 0);
      const limit = boxes.reduce((most, box) => Math.max(most, box.width), Math.sqrt(area) * 1.1);
      let left = 0, top = 0, shelf = 0;
      for (const box of boxes) {
        if (left > 0 && left + box.width > limit) {
          top += shelf;
          left = 0;
          shelf = 0;
        }
        for (const i of box.nodes) {
          x[i] += left - box.minX;
          y[i] += top - box.minY;
        }
        left += box.width;
        shelf = Math.max(shelf, box.height);
      }
    }

    const unlinked = display.length - linked;
    if (!unlinked) return;
    let minX = Infinity, maxX = -Infinity, maxY = -Infinity;
    for (let i = 0; i < linked; i++) {
      minX = Math.min(minX, x[i]);
      maxX = Math.max(maxX, x[i]);
      maxY = Math.max(maxY, y[i]);
    }
    if (!linked) {
      minX = 0;
      maxX = 1;
      maxY = 0;
    }
    const columns = Math.max(Math.ceil(Math.sqrt(unlinked * 2)), Math.floor((maxX - minX) / (spacing * 0.8)));
    const step = Math.min(spacing * 0.8, Math.max(maxX - minX, 0.5) / columns);
    for (let k = 0; k < unlinked; k++) {
      x[linked + k] = minX + (k % columns) * step;
      y[linked + k] = maxY + spacing * 2 + Math.floor(k / columns) * step;
    }
  }

  /** Apply the isolation and singleton choices, and draw what is then shown from the start. */
  showSubset() {
    if (!this.result) return;
    const { visible, component, linked, edges } = this.result;
    const singletons = this.controls.singletons.checked;
    for (let i = 0; i < visible.length; i++) {
      visible[i] = this.isolated >= 0 ? Number(component[i] === this.isolated) : Number(singletons || i < linked);
    }
    this.result.visibleEdges = this.isolated >= 0 ? edges.filter((edge) => visible[edge.ai]) : edges;
    if (this.selected >= 0 && !visible[this.selected]) this.selected = -1;
    this.hovered = -1;
    this.summarise();
    this.restyle();
    this.listEdges();
    this.listComponents();
    this.showDetails();
    this.fit();
  }

  summarise() {
    const { linked, edges, components, display } = this.result;
    const { level, metric } = this.analysis;
    const modifiable = level === 2 && !metric.startsWith('modified-');
    this.remedy.hidden = Boolean(edges.length) || !modifiable;
    if (!edges.length) {
      let text = 'No pair reaches these limits. Lower the minimum score or matched peaks';
      if (modifiable) {
        const modified = metricLabel(`modified-${metric}`);
        text += `, or compare again with ${modified[0].toLowerCase()}${modified.slice(1)}, which also matches fragments shifted by the precursor m/z difference and can link related compounds`;
      }
      text += '.';
      if (level === 2) text += ' For ion-trap MS2, also check the fragment tolerance used to load the run.';
      this.status.textContent = text;
      return;
    }
    const unlinked = display.length - linked;
    let text = `${formatCount(linked)} spectra, ${formatCount(edges.length)} edges, ${formatCount(components.length)} clusters.`;
    if (unlinked) {
      text += ` ${formatCount(unlinked)} spectra have no edge and are ${this.controls.singletons.checked && this.isolated < 0 ? 'drawn below' : 'not drawn'}.`;
    }
    if (this.analysis.members.some((size) => size > 1)) text += ' A node stands for one group of repeat scans.';
    if (this.isolated >= 0) text += ` Showing cluster ${this.isolated + 1} only.`;
    this.status.textContent = text;
  }

  isolate(id) {
    if (!this.result) return;
    this.isolated = id;
    this.showAll.hidden = id < 0;
    this.showSubset();
  }

  /** Fetch the members of merged nodes, whose library candidates may sit on any of them. */
  async loadGroups() {
    const analysis = this.analysis;
    if (analysis.repeats) return;
    try {
      await loadRepeats(this.engine, analysis);
    } catch (error) {
      if (analysis === this.analysis && error.name !== 'AbortError') this.onError(error);
      return;
    }
    if (analysis === this.analysis) this.refresh();
  }

  /** Candidates or group members changed. */
  refresh() {
    if (!this.result) return;
    this.restyle();
    this.listComponents();
    this.showDetails();
    this.find(false);
  }

  level(node) {
    return this.analysis.permutation[this.result.display[node]];
  }

  scan(node) {
    return this.info.labels[this.level(node)];
  }

  /** The candidate of a node, looked up as in Top pairs and the mirror plot. */
  candidate(node) {
    return candidateOf(this.analysis, this.result.display[node]);
  }

  record(node) {
    const { info } = this;
    const i = this.level(node);
    const component = this.result.component[node];
    return {
      scan: info.labels[i],
      acquisition: info.acquisition[i],
      rt: info.rt[i],
      mz: info.precursorMz[i],
      charge: info.charge[i],
      polarity: info.polarity[i],
      peaks: info.peaks[i],
      tic: info.tic[i],
      purity: info.purity[i],
      group: this.analysis.members[this.result.display[node]],
      cluster: component < 0 ? null : component + 1,
      degree: this.result.neighbours[node].length,
      candidate: this.candidate(node)?.annotation ?? null,
      x: this.result.x[node],
      y: this.result.y[node],
    };
  }

  /** Precursor difference of node `b` from node `a`. */
  difference(a, b) {
    const { precursorMz, charge } = this.info;
    const ion = (i) => ({ mz: precursorMz[i], charge: charge[i] });
    return massDifference(ion(this.level(a)), ion(this.level(b)), this.tolerance);
  }

  // ---- Style and legend ----------------------------------------------------------

  /** Recompute node colours and sizes and the legend. */
  restyle() {
    if (!this.result) return;
    const mode = this.controls.color.value;
    const { display, neighbours, component } = this.result;
    const n = display.length;
    const keys = new Int16Array(n);
    let scale = null;
    let categories = null;
    let color;
    let title;
    if (Object.hasOwn(CONTINUOUS, mode)) {
      const value = {
        rt: (i) => this.info.rt[this.level(i)],
        precursor: (i) => this.info.precursorMz[this.level(i)] || NaN,
        degree: (i) => neighbours[i].length,
        purity: (i) => this.info.purity[this.level(i)],
      }[mode];
      const values = Float64Array.from({ length: n }, (_, i) => value(i));
      let low = Infinity;
      let high = -Infinity;
      for (const v of values) {
        if (v < low) low = v;
        if (v > high) high = v;
      }
      for (let i = 0; i < n; i++) {
        keys[i] = Number.isNaN(values[i])
          ? -1
          : Math.min(COLOR_BINS - 1, Math.floor(((values[i] - low) / (high - low || 1)) * COLOR_BINS));
      }
      const { digits } = CONTINUOUS[mode];
      title = CONTINUOUS[mode].title;
      scale = low <= high ? { low: low.toFixed(digits), high: high.toFixed(digits) } : null;
      const lut = this.lut;
      color = (key, pal) => (key < 0 ? pal.unmatched : lutColor(lut, (key + 0.5) / COLOR_BINS));
      categories = [[-1, 'unknown']];
    } else if (mode === 'charge') {
      for (let i = 0; i < n; i++) keys[i] = Math.min(4, this.info.charge[this.level(i)]) || -1;
      title = 'charge';
      color = (key, pal) => (key < 0 ? pal.unmatched : pal.series[key - 1]);
      categories = [[1, '1'], [2, '2'], [3, '3'], [4, '4 or more'], [-1, 'unknown']];
    } else if (mode === 'cluster') {
      for (let i = 0; i < n; i++) keys[i] = component[i] < 0 ? -1 : component[i] % CLUSTER_COLOURS;
      title = 'cluster (colours repeat; the table gives the numbers)';
      color = (key, pal) => (key < 0 ? pal.unmatched : pal.series[key]);
      categories = [[-1, 'no edge']];
    } else {
      for (let i = 0; i < n; i++) {
        const found = this.candidate(i);
        keys[i] = found ? Number(found.annotation.analog) : -1;
      }
      title = annotations.size ? 'library candidate' : 'library candidate (no library search results yet)';
      color = (key, pal) => (key < 0 ? pal.unmatched : pal.series[key]);
      categories = [[0, 'candidate'], [1, 'analogue candidate only'], [-1, 'no candidate']];
    }
    this.colormapField.hidden = !Object.hasOwn(CONTINUOUS, mode);

    const size = this.controls.size.value;
    const factors = new Float32Array(n).fill(1);
    if (size === 'tic' || size === 'degree') {
      const value = size === 'tic' ? (i) => this.info.tic[this.level(i)] : (i) => neighbours[i].length;
      let most = 0;
      for (let i = 0; i < n; i++) most = Math.max(most, value(i));
      for (let i = 0; i < n; i++) factors[i] = 0.6 + 1.4 * Math.sqrt(value(i) / (most || 1));
    } else if (size === 'group') {
      for (let i = 0; i < n; i++) factors[i] = Math.min(3, Math.sqrt(this.analysis.members[display[i]]));
    }
    // The legend names only the categories that are on screen.
    const { visible } = this.result;
    const present = categories?.filter(([key]) => keys.some((k, i) => k === key && visible[i]));
    this.style = { keys, color, scale, categories: present, title, factors };
    this.showLegend();
    this.invalidate();
  }

  /** What the edges and sizes mean, for the legend. */
  notes() {
    const byWidth = this.controls.widthByScore.checked;
    const byOpacity = this.controls.opacityByScore.checked;
    const notes = [];
    if (byWidth || byOpacity) {
      const look = byWidth && byOpacity ? 'Thicker, darker' : byWidth ? 'Thicker' : 'Darker';
      notes.push(`${look} edges have higher scores.`);
    }
    if (SIZE_NOTES[this.controls.size.value]) notes.push(SIZE_NOTES[this.controls.size.value]);
    if (this.controls.color.value === 'candidate' || this.controls.labels.value === 'candidate') {
      notes.push('Candidates are library matches, not identifications.');
    }
    return notes.join(' ');
  }

  showLegend() {
    const { color, scale, categories, title } = this.style;
    const pal = theme();
    const items = [h('span', {}, `Node colour: ${title}`)];
    if (scale) {
      const bar = h('canvas', { class: 'network-bar', width: '256', height: '1', 'aria-hidden': 'true' });
      const context = bar.getContext('2d');
      for (let i = 0; i < 256; i++) {
        context.fillStyle = lutColor(this.lut, i / 255);
        context.fillRect(i, 0, 1, 1);
      }
      items.push(h('span', {}, scale.low), bar, h('span', {}, scale.high));
    }
    for (const [key, label] of categories ?? []) {
      const swatch = h('span', { class: 'network-swatch', 'aria-hidden': 'true' });
      swatch.style.backgroundColor = color(key, pal);
      items.push(h('span', { class: 'legend-item' }, swatch, label));
    }
    items.push(h('span', {}, this.notes()));
    this.legend.replaceChildren(...items);
  }

  // ---- Drawing -------------------------------------------------------------------

  invalidate() {
    this.stale = true;
    this.redraw();
  }

  radius(t) {
    const count = this.isolated >= 0 ? this.result.components[this.isolated].length
      : this.controls.singletons.checked ? this.result.display.length : this.result.linked;
    // Larger where the layout leaves room, as in a network of a few spectra.
    const roomy = Math.min(7, t.k * this.result.spacing * 0.15);
    return clamp(Math.max(3.5 * Math.sqrt(t.k / t.fit), roomy), 2, 10) * (count > 5000 ? 0.6 : 1);
  }

  edgeWidth(bin) {
    return this.controls.widthByScore.checked ? 0.6 + bin * 0.55 : 1.2;
  }

  edgeAlpha(bin) {
    return this.controls.opacityByScore.checked ? 0.25 + (0.6 * bin) / (EDGE_BINS - 1) : 0.6;
  }

  edgeBin(score) {
    const floor = this.shown.minScore;
    return clamp(Math.floor(((score - floor) / (1 - floor || 1)) * EDGE_BINS), 0, EDGE_BINS - 1);
  }

  /** Draw the shown network into a `width` x `height` area. */
  paint(painter, width, height, t, pal) {
    const { x, y, visible, visibleEdges, neighbours } = this.result;
    const { keys, color, factors } = this.style;
    const X = (i) => x[i] * t.k + t.tx;
    const Y = (i) => y[i] * t.k + t.ty;
    const offscreen = (a, b) => {
      const ax = X(a), ay = Y(a), bx = X(b), by = Y(b);
      return (ax < 0 && bx < 0) || (ax > width && bx > width) || (ay < 0 && by < 0) || (ay > height && by > height);
    };
    const selected = this.selected;
    const near = selected >= 0 ? new Set([selected, ...neighbours[selected].map(({ node }) => node)]) : null;

    const bins = Array.from({ length: EDGE_BINS }, () => []);
    const around = Array.from({ length: EDGE_BINS }, () => []);
    for (const { ai, bi, score } of visibleEdges) {
      if (offscreen(ai, bi)) continue;
      const to = ai === selected || bi === selected ? around : bins;
      to[this.edgeBin(score)].push(X(ai), Y(ai), X(bi), Y(bi));
    }
    bins.forEach((segments, bin) => {
      painter.lines(segments, pal.muted, this.edgeWidth(bin), this.edgeAlpha(bin) * (near ? 0.3 : 1));
    });
    around.forEach((segments, bin) => painter.lines(segments, pal.accent, this.edgeWidth(bin) + 1.5));

    const radius = this.radius(t);
    const groups = new Map();
    const found = [];
    let drawn = 0;
    for (let i = 0; i < visible.length; i++) {
      if (!visible[i]) continue;
      const px = X(i);
      const py = Y(i);
      const r = radius * factors[i];
      if (px < -r || py < -r || px > width + r || py > height + r) continue;
      const faded = near && !near.has(i);
      const key = `${keys[i]} ${faded ? 1 : 0}`;
      if (!groups.has(key)) groups.set(key, { key: keys[i], faded, points: [] });
      groups.get(key).points.push(px, py, r);
      if (this.matches.has(i)) found.push(px, py, r + 3);
      drawn++;
    }
    const outline = drawn <= 3000 ? pal.fg : null;
    for (const group of groups.values()) {
      painter.circles(group.points, color(group.key, pal), outline, 0.5, group.faded ? 0.25 : 1);
    }
    painter.circles(found, null, pal.shifted, 2.5);
    if (selected >= 0) {
      painter.circles([X(selected), Y(selected), radius * factors[selected] + 3], null, pal.accent, 3);
    }
    this.paintLabels(painter, width, height, t, pal, radius);
  }

  /** Label the selection and its surroundings first, then the rest where there is room. */
  paintLabels(painter, width, height, t, pal, radius) {
    const nodeMode = this.controls.labels.value;
    const edgeMode = this.controls.edgeLabels.value;
    if (nodeMode === 'none' && edgeMode === 'none') return;
    const { x, y, visible, visibleEdges, neighbours, byDegree } = this.result;
    const { factors } = this.style;
    const size = Number(this.controls.labelSize.value);
    this.ruler.font = font(size);
    const taken = new Map();
    let count = 0;
    /** Reserve a box if no label overlaps it. */
    const place = (left, top, w) => {
      const cells = [];
      for (let cx = Math.floor(left / 64); cx <= Math.floor((left + w) / 64); cx++) {
        for (let cy = Math.floor(top / 32); cy <= Math.floor((top + size) / 32); cy++) cells.push(`${cx} ${cy}`);
      }
      for (const cell of cells) {
        for (const box of taken.get(cell) ?? []) {
          if (left < box.left + box.w && box.left < left + w && top < box.top + size && box.top < top + size) return false;
        }
      }
      const box = { left, top, w };
      for (const cell of cells) {
        if (!taken.has(cell)) taken.set(cell, []);
        taken.get(cell).push(box);
      }
      count++;
      return true;
    };
    const done = new Uint8Array(visible.length);
    const node = (i) => {
      if (nodeMode === 'none' || count >= LABELLED || !visible[i] || done[i]) return;
      done[i] = 1;
      const px = x[i] * t.k + t.tx;
      const py = y[i] * t.k + t.ty;
      if (px < 0 || py < 0 || px > width || py > height) return;
      let text = '';
      if (nodeMode === 'scan') text = this.scan(i);
      else if (nodeMode === 'precursor') {
        const mz = this.info.precursorMz[this.level(i)];
        if (mz > 0) text = mz.toFixed(4);
      } else {
        const found = this.candidate(i);
        if (found) text = clippedLabel(found.annotation);
      }
      if (!text) return;
      const left = px + radius * factors[i] + 2;
      if (place(left, py - size / 2, this.ruler.measureText(text).width)) {
        painter.text(left, py, text, { color: pal.fg, size, halo: pal.bg });
      }
    };
    const edge = ({ ai, bi }) => {
      if (edgeMode === 'none' || count >= LABELLED) return;
      const ax = x[ai] * t.k + t.tx, ay = y[ai] * t.k + t.ty;
      const bx = x[bi] * t.k + t.tx, by = y[bi] * t.k + t.ty;
      const mx = (ax + bx) / 2;
      const my = (ay + by) / 2;
      if (mx < 0 || my < 0 || mx > width || my > height || Math.hypot(ax - bx, ay - by) < 30) return;
      const text = shortDifference(this.difference(ai, bi));
      if (!text) return;
      const w = this.ruler.measureText(text).width;
      if (place(mx - w / 2, my - size / 2, w)) {
        painter.text(mx, my, text, { color: pal.fg, size, halo: pal.bg, align: 'center' });
      }
    };

    const selected = this.selected;
    if (selected >= 0) {
      node(selected);
      for (const link of neighbours[selected]) edge(link.edge);
      for (const link of neighbours[selected]) node(link.node);
    }
    for (const i of this.matches) node(i);
    for (const i of byDegree) node(i);
    if (this.controls.edgeScope.value === 'all') {
      for (const link of visibleEdges) if (link.ai !== selected && link.bi !== selected) edge(link);
    }
  }

  size() {
    return { width: this.canvas.clientWidth, height: this.canvas.clientHeight };
  }

  draw() {
    const { width, height } = this.size();
    if (!width || !height) return;
    const context = sizeCanvas(this.canvas, width, height);
    if (!this.result) return;
    if (!this.transform) this.transform = this.fitTransform(width, height);
    const t = this.transform;
    const dpr = window.devicePixelRatio || 1;
    const pal = theme();
    if (this.stale || !this.rendered) {
      this.paint(canvasPainter(sizeCanvas(this.cache, width, height, dpr)), width, height, t, pal);
      this.rendered = { ...t };
      this.stale = false;
    }
    const scale = t.k / this.rendered.k;
    context.drawImage(this.cache, t.tx - this.rendered.tx * scale, t.ty - this.rendered.ty * scale,
      (this.cache.width / dpr) * scale, (this.cache.height / dpr) * scale);
    if (this.hovered >= 0 && this.hovered !== this.selected) this.paintHover(canvasPainter(context), t, pal);
  }

  /** The neighbourhood under the pointer, drawn over the cached image. */
  paintHover(painter, t, pal) {
    const { x, y, neighbours } = this.result;
    const radius = this.radius(t);
    const at = (i) => [x[i] * t.k + t.tx, y[i] * t.k + t.ty];
    const segments = [];
    const rings = [...at(this.hovered), radius * this.style.factors[this.hovered] + 3];
    for (const { node } of neighbours[this.hovered]) {
      segments.push(...at(this.hovered), ...at(node));
      rings.push(...at(node), radius * this.style.factors[node] + 1);
    }
    painter.lines(segments, pal.accent, 2, 0.8);
    painter.circles(rings, null, pal.accent, 1.5);
  }

  // ---- View --------------------------------------------------------------------

  /** Transform that shows the given nodes, by default all shown ones. */
  fitTransform(width, height, nodes) {
    const { x, y, visible } = this.result;
    let minX = Infinity, maxX = -Infinity, minY = Infinity, maxY = -Infinity;
    const include = (i) => {
      minX = Math.min(minX, x[i]);
      maxX = Math.max(maxX, x[i]);
      minY = Math.min(minY, y[i]);
      maxY = Math.max(maxY, y[i]);
    };
    if (nodes) nodes.forEach(include);
    else for (let i = 0; i < visible.length; i++) if (visible[i]) include(i);
    if (minX > maxX) return { k: 1, tx: 0, ty: 0, fit: 1 };
    const smallest = this.result.spacing * 4;
    const k = Math.min((width - 60) / Math.max(maxX - minX, smallest), (height - 60) / Math.max(maxY - minY, smallest));
    return { k, tx: (width - k * (minX + maxX)) / 2, ty: (height - k * (minY + maxY)) / 2, fit: k };
  }

  fit() {
    const { width, height } = this.size();
    // A hidden canvas has no size; the fit then happens when it is shown.
    this.transform = this.result && width ? this.fitTransform(width, height) : null;
    this.invalidate();
  }

  zoom(factor, at) {
    if (!this.result || !this.transform) return;
    const { width, height } = this.size();
    const point = at ?? { x: width / 2, y: height / 2 };
    const t = this.transform;
    const k = clamp(t.k * factor, t.fit * 0.25, t.fit * 200);
    const ratio = k / t.k;
    t.k = k;
    t.tx = point.x - (point.x - t.tx) * ratio;
    t.ty = point.y - (point.y - t.ty) * ratio;
    this.moved();
  }

  moved() {
    const marks = this.result.display.length + this.result.edges.length;
    if (marks <= HEAVY) {
      this.stale = true;
    } else {
      clearTimeout(this.idle);
      this.idle = setTimeout(() => this.invalidate(), 160);
    }
    this.redraw();
  }

  /** Centre the given nodes, keeping or enlarging the current zoom for one, fitting several. */
  focusOn(nodes) {
    const { width, height } = this.size();
    if (!width || !this.transform || !nodes.length) return;
    if (nodes.length === 1) {
      const t = this.transform;
      const [i] = nodes;
      t.k = Math.max(t.k, Math.min(t.fit * 3, 60 / this.result.spacing));
      t.tx = width / 2 - this.result.x[i] * t.k;
      t.ty = height / 2 - this.result.y[i] * t.k;
    } else {
      const { fit } = this.transform;
      this.transform = { ...this.fitTransform(width, height, nodes), fit };
    }
    this.invalidate();
  }

  // ---- Pointer and keyboard ------------------------------------------------------

  bindCanvas() {
    const release = () => { this.grabbed = -1; };
    this.canvas.addEventListener('pointerdown', (event) => {
      // A second finger starts a pinch, not a node drag.
      this.grabbed = -1;
      if (event.button !== 0 || !event.isPrimary || !this.result || !this.transform) return;
      const box = this.canvas.getBoundingClientRect();
      this.grabbed = this.nodeAt({ x: event.clientX - box.left, y: event.clientY - box.top });
    });
    this.canvas.addEventListener('pointerup', release);
    this.canvas.addEventListener('pointercancel', release);
    pointerGestures(this.canvas, {
      canZoom: () => Boolean(this.result),
      zoom: (factor, at) => this.zoom(factor, at),
      pan: (dx, dy) => {
        if (!this.result || !this.transform) return;
        if (this.grabbed >= 0) {
          this.result.x[this.grabbed] += dx / this.transform.k;
          this.result.y[this.grabbed] += dy / this.transform.k;
          this.invalidate();
          return;
        }
        this.transform.tx += dx;
        this.transform.ty += dy;
        this.moved();
      },
      hover: (at) => this.hover(at),
      click: (at) => this.pick(at),
      leave: () => {
        this.hovered = -1;
        this.resetReadout();
        this.redraw();
      },
    });
    this.canvas.addEventListener('keydown', (event) => this.key(event));
    new ResizeObserver(() => this.invalidate()).observe(this.canvas);
  }

  /** Node under a point, else -1. */
  nodeAt(at) {
    const { x, y, visible } = this.result;
    const t = this.transform;
    const radius = this.radius(t);
    let best = -1;
    let distance = Infinity;
    for (let i = 0; i < visible.length; i++) {
      if (!visible[i]) continue;
      const d = Math.hypot(x[i] * t.k + t.tx - at.x, y[i] * t.k + t.ty - at.y);
      if (d <= radius * this.style.factors[i] + 3 && d < distance) {
        best = i;
        distance = d;
      }
    }
    return best;
  }

  edgeAt(at) {
    const { x, y, visibleEdges } = this.result;
    const t = this.transform;
    // Work in layout units so each edge needs no transform.
    const px = (at.x - t.tx) / t.k;
    const py = (at.y - t.ty) / t.k;
    let best = null;
    let distance = (5 / t.k) ** 2;
    for (const edge of visibleEdges) {
      const a = edge.ai;
      const b = edge.bi;
      const dx = x[b] - x[a];
      const dy = y[b] - y[a];
      const along = clamp(((px - x[a]) * dx + (py - y[a]) * dy) / (dx * dx + dy * dy || 1), 0, 1);
      const d = (x[a] + along * dx - px) ** 2 + (y[a] + along * dy - py) ** 2;
      if (d <= distance) {
        best = edge;
        distance = d;
      }
    }
    return best;
  }

  resetReadout() {
    this.readout.textContent = this.selected >= 0
      ? 'Point at a node or edge for details.'
      : 'Each dot (node) is a spectrum; a line (edge) joins two similar ones. A cluster often holds one compound or related ones, but a link alone does not prove it. Click a dot or a line for details.';
  }

  hover(at) {
    if (!this.result || !this.transform) return;
    const node = this.nodeAt(at);
    if (node !== this.hovered) {
      this.hovered = node;
      this.redraw();
    }
    if (node >= 0) {
      const r = this.record(node);
      let text = `Scan ${r.scan}: ${r.rt.toFixed(2)} min, precursor ${formatPrecursor(r.mz)}, ${r.degree} edges`;
      if (r.group > 1) text += `, ${r.group} repeat scans`;
      if (r.candidate) text += `, ${shortLabel(r.candidate)} (score ${r.candidate.score.toFixed(2)})`;
      this.readout.textContent = text;
      this.canvas.style.cursor = 'pointer';
      return;
    }
    // Scanning very many edges on every pointer move would stall the page.
    const edge = this.result.visibleEdges.length <= 20_000 ? this.edgeAt(at) : null;
    this.canvas.style.cursor = edge ? 'pointer' : 'grab';
    if (!edge) {
      this.resetReadout();
      return;
    }
    const rt = this.info.rt[this.level(edge.bi)] - this.info.rt[this.level(edge.ai)];
    this.readout.textContent = `Scan ${this.scan(edge.ai)} and scan ${this.scan(edge.bi)}: score ${edge.score.toFixed(3)}, ${edge.matched} matched peaks, \u0394RT ${signed(rt, 2)} min, ${describeDifference(this.difference(edge.ai, edge.bi))}`;
  }

  pick(at) {
    if (!this.result || !this.transform) return;
    const node = this.nodeAt(at);
    if (node >= 0) {
      this.select(node);
      return;
    }
    const edge = this.edgeAt(at);
    if (edge) this.compare(edge.a, edge.b);
    else this.select(-1);
  }

  compare(a, b) {
    this.mirror.open(this.analysis, a, b);
  }

  select(node) {
    this.selected = node;
    this.showDetails();
    if (this.hovered < 0) this.resetReadout();
    if (node >= 0) this.keepInView(node);
    this.invalidate();
  }

  /** Pan just far enough to show a node that the opening details would cut off. */
  keepInView(node) {
    const { width, height } = this.size();
    const t = this.transform;
    if (!width || !t) return;
    const x = this.result.x[node] * t.k + t.tx;
    const y = this.result.y[node] * t.k + t.ty;
    t.tx += clamp(x, 20, Math.max(20, width - 20)) - x;
    t.ty += clamp(y, 20, Math.max(20, height - 20)) - y;
  }

  key(event) {
    if (!this.result || !this.transform || event.ctrlKey || event.metaKey || event.altKey) return;
    const pans = { ArrowLeft: [40, 0], ArrowRight: [-40, 0], ArrowUp: [0, 40], ArrowDown: [0, -40] };
    if (pans[event.key]) {
      this.transform.tx += pans[event.key][0];
      this.transform.ty += pans[event.key][1];
      this.moved();
    } else if (event.key === '+' || event.key === '=') this.zoom(1.5);
    else if (event.key === '-' || event.key === '_') this.zoom(1 / 1.5);
    else if (event.key === '0') this.fit();
    else if (event.key === 'Escape') this.select(-1);
    else return;
    event.preventDefault();
  }

  // ---- Search, details and tables ------------------------------------------------

  /** Nodes matching a scan number, else a precursor m/z, or a candidate name. */
  search(query) {
    const all = Array.from(this.result.display, (_, i) => i);
    if (!/^(\d+\.?\d*|\.\d+)$/.test(query)) {
      const wanted = query.toLowerCase();
      return all.filter((i) => this.scan(i).toLowerCase().includes(wanted)
        || this.candidate(i)?.annotation.name.toLowerCase().includes(wanted));
    }
    const scans = all.filter((i) => this.scan(i) === query);
    if (scans.length) return scans;
    const mz = Number(query);
    const decimals = query.split('.')[1]?.length ?? 0;
    // At least half a unit of the last digit typed.
    const tolerance = Math.max(0.5 * 10 ** -decimals, this.tolerance.da, mz * this.tolerance.ppm * 1e-6);
    return all.filter((i) => {
      const precursor = this.info.precursorMz[this.level(i)];
      return precursor > 0 && Math.abs(precursor - mz) <= tolerance;
    });
  }

  /** Highlight what the search box names; `move` also brings it into view. */
  find(move) {
    const query = this.query.value.trim();
    const hits = query && this.result ? this.search(query) : [];
    const visible = hits.filter((i) => this.result.visible[i]);
    this.matches = new Set(visible);
    const hidden = hits.length - visible.length;
    let status = '';
    if (query && this.result) {
      status = hits.length ? `${formatCount(hits.length)} matching spectra.` : 'Nothing matches.';
      if (hidden) status += ` ${formatCount(hidden)} of them are not drawn (show spectra without an edge, or all clusters).`;
      if (visible.length > FOUND) status += ` The first ${FOUND} are listed.`;
    }
    this.foundStatus.textContent = status;
    this.found.replaceChildren(...visible.slice(0, FOUND).map((i) => {
      const found = this.candidate(i);
      const parts = [`Scan ${this.scan(i)}`, formatPrecursor(this.info.precursorMz[this.level(i)])];
      if (found) parts.push(clippedLabel(found.annotation));
      return h('li', {}, button(parts.join(' \u00b7 '), () => {
        this.select(i);
        this.focusOn([i]);
      }));
    }));
    if (move && visible.length) {
      if (visible.length === 1) this.select(visible[0]);
      this.focusOn(visible);
    }
    if (this.result) this.invalidate();
  }

  showDetails() {
    const node = this.selected;
    const shown = node >= 0 && Boolean(this.result);
    this.details.hidden = !shown;
    this.main.classList.toggle('with-details', shown);
    if (!shown) {
      this.details.replaceChildren();
      return;
    }
    const r = this.record(node);
    const facts = [
      ['Retention time', `${r.rt.toFixed(2)} min`],
      ['Precursor m/z', formatPrecursor(r.mz)],
      ['Charge', r.charge || 'unknown'],
      ['Polarity', formatPolarity(r.polarity)],
      ['Peaks', formatCount(r.peaks)],
      ['Total ion current', r.tic.toExponential(2)],
      ['Precursor purity', Number.isFinite(r.purity) ? `${(r.purity * 100).toFixed(0)}%` : 'unknown'],
      ['Cluster', r.cluster ?? 'none'],
    ];
    const candidate = candidateText(this.analysis, this.result.display[node])
      || (annotations.size ? 'No library candidate.' : 'No library search results yet.');
    const xic = button('Precursor XIC', () => bus.emit('show-xic', r.mz));
    xic.disabled = !(r.mz > 0);
    const content = [
      h('h3', {}, `Scan ${r.scan}`),
      h('dl', {}, ...facts.flatMap(([term, value]) => [h('dt', {}, term), h('dd', {}, String(value))])),
      h('p', {}, candidate),
      h('div', { class: 'button-group' }, button('Show spectrum', () => bus.emit('show-spectrum', r.acquisition)), xic),
    ];
    const group = this.analysis.repeats?.get(this.result.display[node]);
    if (group && group.length > 1) {
      content.push(
        h('h3', {}, `Repeat scans (${group.length})`),
        h('div', { class: 'network-members' }, ...Array.from(group, (i) => button(
          this.info.labels[i], () => bus.emit('show-spectrum', this.info.acquisition[i]),
          { 'aria-label': `Show spectrum of scan ${this.info.labels[i]}` },
        ))));
    }
    const links = [...this.result.neighbours[node]].sort((a, b) => b.edge.score - a.edge.score);
    content.push(
      h('h3', {}, `Neighbours (${links.length})`),
      h('ul', {}, ...links.map(({ node: other, edge }) => {
        const name = this.scan(other);
        const near = this.candidate(other);
        const lines = [
          button(`Scan ${name}`, () => {
            this.select(other);
            this.focusOn([other]);
          }),
          button('Mirror', () => this.compare(this.result.display[node], this.result.display[other]),
            { 'aria-label': `Mirror plot with scan ${name}` }),
          h('span', {}, `Score ${edge.score.toFixed(3)}, ${edge.matched} matched, \u0394RT ${signed(this.info.rt[this.level(other)] - r.rt, 2)} min`),
          h('span', {}, describeDifference(this.difference(node, other))),
        ];
        if (near) lines.push(h('span', {}, clippedLabel(near.annotation)));
        return h('li', {}, ...lines);
      })));
    this.details.replaceChildren(...content);
  }

  listComponents() {
    const { components } = this.result;
    const listed = components.slice(0, LISTED);
    // The isolated cluster stays listed so that it can be left from the table.
    if (this.isolated >= LISTED) listed.push(components[this.isolated]);
    this.componentCaption.textContent = components.length > LISTED
      ? `The ${LISTED} largest of ${formatCount(components.length)} clusters.`
      : `${formatCount(components.length)} clusters, largest first.`;
    this.componentRows.replaceChildren(...listed.map((nodes) => {
      const id = this.result.component[nodes[0]];
      const levels = nodes.map((i) => this.level(i));
      const names = new Set();
      for (const i of nodes) {
        const found = this.candidate(i);
        if (found) names.add(clippedLabel(found.annotation));
      }
      let candidates = [...names].slice(0, 3).join('; ');
      if (names.size > 3) candidates += `; +${names.size - 3} more`;
      const isolated = this.isolated === id;
      return h('tr', {},
        h('td', {}, String(id + 1)),
        h('td', {}, formatCount(nodes.length)),
        h('td', {}, range(levels.map((i) => this.info.precursorMz[i]).filter((mz) => mz > 0), 4)),
        h('td', {}, range(levels.map((i) => this.info.rt[i]), 2)),
        h('td', {}, candidates || 'none'),
        h('td', {}, button(isolated ? 'Show all' : 'Isolate', () => this.isolate(isolated ? -1 : id),
          { 'aria-label': isolated ? 'Show all clusters' : `Isolate cluster ${id + 1}` })));
    }));
  }

  listEdges() {
    this.edgeRows.replaceChildren();
    if (!this.result || !this.edgeList.open) return;
    const edges = this.result.visibleEdges;
    const top = [...edges].sort((a, b) => b.score - a.score).slice(0, LISTED);
    this.edgeCaption.textContent = edges.length > top.length
      ? `The ${formatCount(top.length)} highest of ${formatCount(edges.length)} edges. Export the network for all of them.`
      : `${formatCount(edges.length)} edges.`;
    this.edgeRows.append(...top.map((edge) => {
      const difference = this.difference(edge.ai, edge.bi);
      return h('tr', {},
        h('td', {}, this.scan(edge.ai)),
        h('td', {}, this.scan(edge.bi)),
        h('td', {}, edge.score.toFixed(3)),
        h('td', {}, String(edge.matched)),
        h('td', {}, difference ? shortDifference(difference).slice(2) : 'unknown'),
        h('td', {}, signed(this.info.rt[this.level(edge.bi)] - this.info.rt[this.level(edge.ai)], 2)),
        h('td', {}, button('Mirror', () => this.compare(edge.a, edge.b),
          { 'aria-label': `Mirror plot of scans ${this.scan(edge.ai)} and ${this.scan(edge.bi)}` })));
    }));
  }

  // ---- Export ----------------------------------------------------------------

  thresholdText() {
    const t = this.shown;
    return `Score at least ${Number(t.minScore.toPrecision(6))}, at least ${t.minMatched} matched peaks, top ${t.topK}, largest cluster ${t.maxComponent || 'unlimited'}`;
  }

  stem() {
    const run = this.fileName ? `${fileStem(this.fileName)}_` : '';
    return `${run}ms${this.analysis.level}_${this.analysis.metric}_network`;
  }

  /** Size of an exported figure and the transform showing what is on screen in it. */
  figureView() {
    const size = this.size();
    const width = Math.max(size.width || 900, FIGURE_MIN_WIDTH);
    const height = size.height || 650;
    let transform = this.fitTransform(width, height);
    if (size.width && this.transform) {
      transform = { ...this.transform, tx: this.transform.tx + (width - size.width) / 2 };
    }
    return { width, height, transform };
  }

  figure(painter, { width, height, transform }, title, subtitle) {
    painter.rect(0, 0, width, FIGURE_HEADER + height + FIGURE_FOOTER, PRINT.bg);
    const fg = PRINT.fg;
    painter.text(12, 14, title, { color: fg, size: 15, bold: true });
    if (subtitle) painter.text(12, 32, subtitle, { color: fg, size: 12 });
    painter.text(12, 48, this.thresholdText(), { color: PRINT.muted, size: 11 });
    painter.area(0, FIGURE_HEADER, width, height, (inner) => this.paint(inner, width, height, transform, PRINT));

    const { color, scale, categories, title: legend } = this.style;
    const top = FIGURE_HEADER + height + 14;
    painter.text(12, top, `Node colour: ${legend}`, { color: fg, size: 12 });
    let left = 12;
    this.ruler.font = font(12);
    if (scale) {
      painter.text(left, top + 22, scale.low, { color: fg, size: 12 });
      left += this.ruler.measureText(scale.low).width + 8;
      for (let i = 0; i < COLOR_BINS; i++) {
        painter.rect(left + i * 5, top + 16, 5.5, 12, lutColor(this.lut, (i + 0.5) / COLOR_BINS));
      }
      left += COLOR_BINS * 5 + 8;
      painter.text(left, top + 22, scale.high, { color: fg, size: 12 });
      left += this.ruler.measureText(scale.high).width + 20;
    }
    for (const [key, label] of categories ?? []) {
      painter.circles([left + 6, top + 22, 5], color(key, PRINT), null);
      painter.text(left + 16, top + 22, label, { color: fg, size: 12 });
      left += this.ruler.measureText(label).width + 36;
    }
    painter.text(12, top + 44, this.notes(), { color: PRINT.muted, size: 11 });
  }

  /** The shown network as a canvas with title and legend; null before there is a network. */
  exportCanvas(title, subtitle) {
    if (!this.result) return null;
    const view = this.figureView();
    const canvas = document.createElement('canvas');
    const context = sizeCanvas(canvas, view.width, FIGURE_HEADER + view.height + FIGURE_FOOTER, 2);
    this.figure(canvasPainter(context), view, title, subtitle);
    return canvas;
  }

  async exportImage(format) {
    if (!this.result) return;
    const title = `${this.fileName ? `${this.fileName}: ` : ''}MS${this.analysis.level} ${metricLabel(this.analysis.metric)} network`;
    const subtitle = this.status.textContent;
    try {
      usage.feature('export-figure');
      if (format === 'png') {
        await saveBlob(`${this.stem()}.png`, await canvasBlob(this.exportCanvas(title, subtitle)));
        return;
      }
      const view = this.figureView();
      const total = FIGURE_HEADER + view.height + FIGURE_FOOTER;
      const root = svg('svg', { width: view.width, height: total, viewBox: `0 0 ${view.width} ${total}` });
      this.figure(svgPainter(root), view, title, subtitle);
      await saveSvg(`${this.stem()}.svg`, root);
    } catch (error) {
      if (error.name !== 'AbortError') this.onError(error);
    }
  }

  shownNodes() {
    return Array.from(this.result.display, (_, i) => i).filter((i) => this.result.visible[i]);
  }

  async exportNodes() {
    if (!this.result) return;
    const nodes = this.shownNodes();
    try {
      usage.feature('export-network');
      await saveCsv(`${this.stem()}_nodes.csv`, NODE_ATTRIBUTES.map(([name]) => name).join(','), nodes.length, (k) => {
        const record = this.record(nodes[k]);
        return NODE_ATTRIBUTES.map(([, , value]) => csvField(value(record))).join(',');
      });
    } catch (error) {
      if (error.name !== 'AbortError') this.onError(error);
    }
  }

  graphml() {
    const data = (prefix, name, value) => (value === null || value === undefined
      ? '' : `<data key="${prefix}_${name}">${xmlText(value)}</data>`);
    const key = (prefix, target, name, type) => `  <key id="${prefix}_${name}" for="${target}" attr.name="${name}" attr.type="${type}"/>\n`;
    const parts = [
      '<?xml version="1.0" encoding="UTF-8"?>\n<graphml xmlns="http://graphml.graphdrawing.org/xmlns">\n',
      ...NODE_ATTRIBUTES.map(([name, type]) => key('n', 'node', name, type)),
      ...EDGE_ATTRIBUTES.map(([name, type]) => key('e', 'edge', name, type)),
      '  <graph edgedefault="undirected">\n',
    ];
    for (const i of this.shownNodes()) {
      const record = this.record(i);
      const values = NODE_ATTRIBUTES.map(([name, , value]) => data('n', name, value(record))).join('');
      parts.push(`    <node id="n${this.result.display[i]}">${values}</node>\n`);
    }
    for (const edge of this.result.visibleEdges) {
      const difference = this.difference(edge.ai, edge.bi);
      const attributes = {
        score: Number(edge.score.toFixed(4)),
        matched: edge.matched,
        delta_mz: round(difference?.mz, 5),
        delta_rt_min: round(this.info.rt[this.level(edge.bi)] - this.info.rt[this.level(edge.ai)], 4),
        delta_mass: round(difference?.neutral, 5),
        hypothesis: difference?.matches.map((match) => match.text).join(' | ') || null,
      };
      const values = EDGE_ATTRIBUTES.map(([name]) => data('e', name, attributes[name])).join('');
      parts.push(`    <edge source="n${edge.a}" target="n${edge.b}">${values}</edge>\n`);
    }
    parts.push('  </graph>\n</graphml>\n');
    return new Blob(parts, { type: 'application/xml' });
  }

  async exportGraphml() {
    if (!this.result) return;
    try {
      usage.feature('export-network');
      await saveBlob(`${this.stem()}.graphml`, this.graphml());
    } catch (error) {
      if (error.name !== 'AbortError') this.onError(error);
    }
  }
}
