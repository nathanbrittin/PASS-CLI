// Molecular network view. Node and edge indices are display positions.
import {
  $, canvasBlob, clamp, formatCount, formatPrecursor, frame, h, lutColor, onThemeChange,
  pointerGestures, PRINT, saveBlob, sizeCanvas, theme,
} from './util.js';

const COLOR_BINS = 32;
const EDGE_BINS = 5;
const LISTED_EDGES = 500;
/** Above this many marks, pan and zoom move a bitmap and redraw when idle. */
const HEAVY = 8000;

export class NetworkView {
  /**
   * `onPending(false)` reports that no computation is waited for any more;
   * `onSupersede` that the one being waited for is no longer wanted.
   */
  constructor({ engine, onPair, onError, onPending, onSupersede }) {
    this.engine = engine;
    this.onPair = onPair;
    this.onError = onError;
    this.onPending = onPending;
    this.onSupersede = onSupersede;
    this.canvas = $('#network-canvas');
    this.status = $('#network-status');
    this.readout = $('#network-readout');
    this.pane = $('#network-details');
    this.inputs = {
      minScore: $('#net-score'), minMatched: $('#net-matched'), topK: $('#net-topk'), maxComponent: $('#net-component'),
    };
    this.cache = document.createElement('canvas');
    this.analysis = null;
    this.sequence = 0;
    this.redraw = frame(() => this.draw());

    $('#network-form').addEventListener('submit', (event) => event.preventDefault());
    for (const input of Object.values(this.inputs)) {
      input.addEventListener('change', () => {
        this.thresholds = this.readThresholds();
        this.writeInputs();
        this.compute();
      });
    }
    $('#net-zoom-in').addEventListener('click', () => this.zoom(1.5));
    $('#net-zoom-out').addEventListener('click', () => this.zoom(1 / 1.5));
    $('#net-fit').addEventListener('click', () => this.fit());
    $('#edge-list').addEventListener('toggle', () => this.listEdges());

    pointerGestures(this.canvas, {
      canZoom: () => Boolean(this.result),
      zoom: (factor, at) => this.zoom(factor, at),
      pan: (dx, dy) => {
        if (!this.result || !this.transform) return;
        this.transform.tx += dx;
        this.transform.ty += dy;
        this.moved();
      },
      hover: (at) => this.hover(at),
      click: (at) => this.pick(at),
    });
    this.canvas.addEventListener('keydown', (event) => this.key(event));
    new ResizeObserver(() => { this.stale = true; this.redraw(); }).observe(this.canvas);
    onThemeChange(() => { this.stale = true; this.redraw(); });
  }

  setAnalysis(analysis, info, lut, params) {
    this.analysis = analysis;
    this.info = info;
    this.lut = lut;
    this.thresholds = {
      minScore: params.min_score,
      minMatched: params.min_matched,
      topK: params.top_k,
      maxComponent: params.max_component,
    };
    /** Thresholds of the network on screen. */
    this.shown = this.thresholds;
    this.writeInputs();
    this.result = null;
    this.selected = -1;
    this.abandon();
    this.status.textContent = '';
    this.pane.replaceChildren();
    $('#edge-rows').replaceChildren();
    $('#edge-caption').textContent = '';

    let low = Infinity;
    let high = -Infinity;
    for (const rt of info.rt) {
      if (rt < low) low = rt;
      if (rt > high) high = rt;
    }
    this.rtRange = [low, high];
    $('#legend-low').textContent = `${low.toFixed(2)} min`;
    $('#legend-high').textContent = `${high.toFixed(2)} min`;
    this.setLut(lut);
  }

  clear() {
    this.analysis = null;
    this.result = null;
    this.abandon();
  }

  /** Stop waiting for the computation in progress, if any. */
  abandon() {
    this.sequence++;
    if (!this.pending) return;
    this.onSupersede();
    this.pending = null;
    this.onPending(false);
  }

  setLut(lut) {
    this.lut = lut;
    const bar = $('#legend-bar').getContext('2d');
    for (let i = 0; i < 256; i++) {
      bar.fillStyle = lutColor(lut, i / 255);
      bar.fillRect(i, 0, 1, 1);
    }
    this.stale = true;
    this.redraw();
  }

  readThresholds() {
    const value = (input, fallback, low, high) => {
      const number = input.value.trim() === '' ? NaN : Number(input.value);
      return Number.isFinite(number) ? clamp(number, low, high) : fallback;
    };
    const current = this.thresholds;
    return {
      minScore: value(this.inputs.minScore, current.minScore, 0, 1),
      minMatched: Math.round(value(this.inputs.minMatched, current.minMatched, 0, 65535)),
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
        this.status.textContent = this.summaryText;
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
          this.status.textContent = `Cancelled. ${this.result ? this.summaryText : 'Reopen this tab to build the network.'}`;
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

  show({ nodes, x, y, edges }) {
    const slot = new Int32Array(this.analysis.n).fill(-1);
    nodes.forEach((display, i) => { slot[display] = i; });
    const neighbours = Array.from({ length: nodes.length }, () => []);
    const parent = Int32Array.from(nodes, (_, i) => i);
    const find = (i) => {
      while (parent[i] !== i) i = parent[i] = parent[parent[i]];
      return i;
    };
    for (const edge of edges) {
      neighbours[slot[edge.a]].push({ node: slot[edge.b], edge });
      neighbours[slot[edge.b]].push({ node: slot[edge.a], edge });
      parent[find(slot[edge.a])] = find(slot[edge.b]);
    }
    let clusters = 0;
    for (let i = 0; i < nodes.length; i++) if (find(i) === i) clusters++;

    const [low, high] = this.rtRange;
    const bins = Array.from({ length: COLOR_BINS }, () => []);
    for (let i = 0; i < nodes.length; i++) {
      const rt = this.info.rt[this.analysis.permutation[nodes[i]]];
      bins[Math.min(COLOR_BINS - 1, Math.floor(((rt - low) / (high - low || 1)) * COLOR_BINS))].push(i);
    }
    const edgeBins = Array.from({ length: EDGE_BINS }, () => []);
    const floor = this.thresholds.minScore;
    for (const edge of edges) {
      const t = (edge.score - floor) / (1 - floor || 1);
      edgeBins[clamp(Math.floor(t * EDGE_BINS), 0, EDGE_BINS - 1)].push(edge);
    }

    this.result = { nodes, x, y, edges, slot, neighbours, bins, edgeBins };
    this.selected = -1;
    this.pane.replaceChildren();
    this.summaryText = nodes.length
      ? `${formatCount(nodes.length)} spectra, ${formatCount(edges.length)} edges, ${formatCount(clusters)} clusters. ${formatCount(this.analysis.n - nodes.length)} spectra without an edge are not drawn.`
      : 'No pairs pass these thresholds. Lower the minimum score or matched peaks.';
    this.status.textContent = this.summaryText;
    this.listEdges();
    this.fit();
  }

  size() {
    return { width: this.canvas.clientWidth, height: this.canvas.clientHeight };
  }

  fitTransform(width, height) {
    const { x, y } = this.result;
    let minX = 1, maxX = 0, minY = 1, maxY = 0;
    for (let i = 0; i < x.length; i++) {
      minX = Math.min(minX, x[i]);
      maxX = Math.max(maxX, x[i]);
      minY = Math.min(minY, y[i]);
      maxY = Math.max(maxY, y[i]);
    }
    if (!x.length) return { k: 1, tx: 0, ty: 0, fit: 1 };
    const k = Math.min((width - 40) / Math.max(maxX - minX, 0.02), (height - 40) / Math.max(maxY - minY, 0.02));
    return { k, tx: (width - k * (minX + maxX)) / 2, ty: (height - k * (minY + maxY)) / 2, fit: k };
  }

  fit() {
    const { width, height } = this.size();
    // A hidden canvas has no size; the fit then happens when it is shown.
    this.transform = this.result && width ? this.fitTransform(width, height) : null;
    this.stale = true;
    this.redraw();
  }

  zoom(factor, at) {
    if (!this.result || !this.transform) return;
    const { width, height } = this.size();
    const point = at ?? { x: width / 2, y: height / 2 };
    const t = this.transform;
    const k = clamp(t.k * factor, t.fit * 0.5, t.fit * 200);
    const ratio = k / t.k;
    t.k = k;
    t.tx = point.x - (point.x - t.tx) * ratio;
    t.ty = point.y - (point.y - t.ty) * ratio;
    this.moved();
  }

  moved() {
    const marks = this.result.nodes.length + this.result.edges.length;
    if (marks <= HEAVY) {
      this.stale = true;
    } else {
      clearTimeout(this.idle);
      this.idle = setTimeout(() => { this.stale = true; this.redraw(); }, 160);
    }
    this.redraw();
  }

  radius(t) {
    return clamp(3.5 * Math.sqrt(t.k / t.fit), 2, 10) * (this.result.nodes.length > 5000 ? 0.6 : 1);
  }

  /** Draw edges and nodes into a `width` x `height` area. */
  paint(context, width, height, t, pal) {
    const { nodes, x, y, slot, bins, edgeBins, neighbours } = this.result;
    const X = (i) => x[i] * t.k + t.tx;
    const Y = (i) => y[i] * t.k + t.ty;
    const offscreen = (a, b) => {
      const ax = X(a), ay = Y(a), bx = X(b), by = Y(b);
      return (ax < 0 && bx < 0) || (ax > width && bx > width) || (ay < 0 && by < 0) || (ay > height && by > height);
    };
    const line = (a, b) => {
      context.moveTo(X(a), Y(a));
      context.lineTo(X(b), Y(b));
    };
    context.strokeStyle = pal.muted;
    edgeBins.forEach((edges, bin) => {
      context.globalAlpha = 0.25 + (0.6 * bin) / (EDGE_BINS - 1);
      context.lineWidth = 0.6 + bin * 0.45;
      context.beginPath();
      for (const edge of edges) {
        const a = slot[edge.a];
        const b = slot[edge.b];
        if (!offscreen(a, b)) line(a, b);
      }
      context.stroke();
    });
    context.globalAlpha = 1;
    if (this.selected >= 0) {
      context.strokeStyle = pal.accent;
      context.lineWidth = 3;
      context.beginPath();
      for (const { node } of neighbours[this.selected]) line(this.selected, node);
      context.stroke();
    }

    const radius = this.radius(t);
    const circle = (i, r) => {
      context.moveTo(X(i) + r, Y(i));
      context.arc(X(i), Y(i), r, 0, 2 * Math.PI);
    };
    context.strokeStyle = pal.fg;
    context.lineWidth = 0.5;
    bins.forEach((members, bin) => {
      if (!members.length) return;
      context.fillStyle = lutColor(this.lut, (bin + 0.5) / COLOR_BINS);
      context.beginPath();
      for (const i of members) {
        const px = X(i);
        const py = Y(i);
        if (px >= -radius && py >= -radius && px <= width + radius && py <= height + radius) circle(i, radius);
      }
      context.fill();
      if (nodes.length <= 3000) context.stroke();
    });
    if (this.selected >= 0) {
      context.lineWidth = 3;
      context.strokeStyle = pal.accent;
      context.beginPath();
      circle(this.selected, radius + 3);
      context.stroke();
    }
    if (radius >= 7) {
      context.fillStyle = pal.fg;
      context.font = '11px system-ui, sans-serif';
      context.textAlign = 'left';
      context.textBaseline = 'middle';
      let labelled = 0;
      for (let i = 0; i < nodes.length && labelled < 400; i++) {
        const px = X(i);
        const py = Y(i);
        if (px < 0 || py < 0 || px > width || py > height) continue;
        context.fillText(this.info.labels[this.analysis.permutation[nodes[i]]], px + radius + 2, py);
        labelled++;
      }
    }
  }

  draw() {
    const { width, height } = this.size();
    if (!width || !this.analysis) return;
    const context = sizeCanvas(this.canvas, width, height);
    if (!this.result) return;
    if (!this.transform) this.transform = this.fitTransform(width, height);
    const t = this.transform;
    const dpr = window.devicePixelRatio || 1;
    if (this.stale || !this.rendered) {
      this.paint(sizeCanvas(this.cache, width, height, dpr), width, height, t, theme());
      this.rendered = { ...t };
      this.stale = false;
    }
    const scale = t.k / this.rendered.k;
    context.drawImage(this.cache, t.tx - this.rendered.tx * scale, t.ty - this.rendered.ty * scale,
      (this.cache.width / dpr) * scale, (this.cache.height / dpr) * scale);
  }

  /** Node slot under a point, else -1. */
  nodeAt(at) {
    const { x, y } = this.result;
    const t = this.transform;
    let best = -1;
    let distance = (this.radius(t) + 3) ** 2;
    for (let i = 0; i < x.length; i++) {
      const d = (x[i] * t.k + t.tx - at.x) ** 2 + (y[i] * t.k + t.ty - at.y) ** 2;
      if (d <= distance) {
        best = i;
        distance = d;
      }
    }
    return best;
  }

  edgeAt(at) {
    const { x, y, slot, edges } = this.result;
    const t = this.transform;
    // Work in layout units so each edge needs no transform.
    const px = (at.x - t.tx) / t.k;
    const py = (at.y - t.ty) / t.k;
    let best = null;
    let distance = (5 / t.k) ** 2;
    for (const edge of edges) {
      const a = slot[edge.a];
      const b = slot[edge.b];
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

  label(display) {
    return this.info.labels[this.analysis.permutation[display]];
  }

  hover(at) {
    if (!this.result || !this.transform) return;
    const node = this.nodeAt(at);
    if (node >= 0) {
      const display = this.result.nodes[node];
      const i = this.analysis.permutation[display];
      this.readout.textContent = `Scan ${this.label(display)}: ${this.info.rt[i].toFixed(2)} min, precursor ${formatPrecursor(this.info.precursorMz[i])}, ${this.result.neighbours[node].length} edges`;
      this.canvas.style.cursor = 'pointer';
      return;
    }
    // Scanning very many edges on every pointer move would stall the page.
    const edge = this.result.edges.length <= 20_000 ? this.edgeAt(at) : null;
    this.canvas.style.cursor = edge ? 'pointer' : 'grab';
    this.readout.textContent = edge
      ? `Scan ${this.label(edge.a)} and scan ${this.label(edge.b)}: score ${edge.score.toFixed(3)}, ${edge.matched} matched peaks`
      : 'Point at a node or edge for details.';
  }

  pick(at) {
    if (!this.result || !this.transform) return;
    const node = this.nodeAt(at);
    if (node >= 0) {
      this.select(node);
      return;
    }
    const edge = this.edgeAt(at);
    if (edge) this.onPair(edge.a, edge.b);
    else this.select(-1);
  }

  select(node) {
    this.selected = node;
    this.stale = true;
    this.redraw();
    if (node < 0) {
      this.pane.replaceChildren();
      return;
    }
    const display = this.result.nodes[node];
    const i = this.analysis.permutation[display];
    const rows = [
      ['Retention time', `${this.info.rt[i].toFixed(2)} min`],
      ['Precursor m/z', formatPrecursor(this.info.precursorMz[i])],
      ['Charge', this.info.charge[i] || 'unknown'],
      ['Peaks', formatCount(this.info.peaks[i])],
    ];
    const list = h('ul');
    const sorted = [...this.result.neighbours[node]].sort((a, b) => b.edge.score - a.edge.score);
    for (const { node: other, edge } of sorted) {
      const otherDisplay = this.result.nodes[other];
      const button = h('button', { type: 'button', class: 'small', 'aria-label': `Compare with scan ${this.label(otherDisplay)}` }, 'Compare');
      button.addEventListener('click', () => this.onPair(display, otherDisplay));
      list.append(h('li', {}, h('span', {}, `Scan ${this.label(otherDisplay)}: ${edge.score.toFixed(3)} (${edge.matched})`), button));
    }
    this.pane.replaceChildren(
      h('h3', {}, `Scan ${this.label(display)}`),
      h('dl', {}, ...rows.flatMap(([term, value]) => [h('dt', {}, term), h('dd', {}, String(value))])),
      h('h3', {}, 'Neighbours: score (matched peaks)'),
      list);
  }

  listEdges() {
    const body = $('#edge-rows');
    body.replaceChildren();
    if (!this.result || !$('#edge-list').open) return;
    const { edges } = this.result;
    const top = [...edges].sort((a, b) => b.score - a.score).slice(0, LISTED_EDGES);
    $('#edge-caption').textContent = edges.length > top.length
      ? `The ${formatCount(top.length)} highest of ${formatCount(edges.length)} edges. Export the network for all of them.`
      : `${formatCount(edges.length)} edges.`;
    for (const edge of top) {
      const button = h('button', { type: 'button', class: 'small', 'aria-label': `Compare scans ${this.label(edge.a)} and ${this.label(edge.b)}` }, 'Compare');
      button.addEventListener('click', () => this.onPair(edge.a, edge.b));
      body.append(h('tr', {},
        h('td', {}, this.label(edge.a)), h('td', {}, this.label(edge.b)),
        h('td', {}, edge.score.toFixed(3)), h('td', {}, String(edge.matched)), h('td', {}, button)));
    }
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

  /** Save the shown part of the network as a PNG with title and legend. */
  async savePng(name, title) {
    await this.compute();
    if (!this.result) return;
    const size = this.size();
    const width = size.width || 900;
    const height = size.height || 650;
    const transform = size.width && this.transform ? this.transform : this.fitTransform(width, height);
    const header = 48;
    const footer = 56;
    const scale = 2;
    const canvas = document.createElement('canvas');
    const context = sizeCanvas(canvas, width, height + header + footer, scale);
    context.fillStyle = PRINT.bg;
    context.fillRect(0, 0, width, height + header + footer);
    context.save();
    context.translate(0, header);
    context.beginPath();
    context.rect(0, 0, width, height);
    context.clip();
    this.paint(context, width, height, transform, PRINT);
    context.restore();

    const t = this.thresholds;
    context.fillStyle = PRINT.fg;
    context.textAlign = 'left';
    context.textBaseline = 'top';
    context.font = 'bold 15px system-ui, sans-serif';
    context.fillText(title, 12, 8, width - 24);
    context.font = '12px system-ui, sans-serif';
    context.fillText(`Score at least ${t.minScore}, at least ${t.minMatched} matched peaks, top ${t.topK}, largest cluster ${t.maxComponent || 'unlimited'}`, 12, 30, width - 24);
    const top = height + header + 8;
    context.fillText('Node colour: retention time (min)', 12, top);
    for (let i = 0; i < 256; i++) {
      context.fillStyle = lutColor(this.lut, i / 255);
      context.fillRect(12 + i * 0.8, top + 16, 1.3, 10);
    }
    context.fillStyle = PRINT.fg;
    context.fillText(this.rtRange[0].toFixed(2), 12, top + 30);
    context.textAlign = 'right';
    context.fillText(this.rtRange[1].toFixed(2), 217, top + 30);
    context.textAlign = 'left';
    context.fillText('Edge width: score', 260, top);
    context.strokeStyle = PRINT.muted;
    for (const [bin, score] of [[0, t.minScore], [EDGE_BINS - 1, 1]]) {
      const y = top + 20 + (bin ? 14 : 0);
      context.lineWidth = 0.6 + bin * 0.45;
      context.beginPath();
      context.moveTo(260, y);
      context.lineTo(300, y);
      context.stroke();
      context.textBaseline = 'middle';
      context.fillText(score.toFixed(2), 308, y);
    }
    await saveBlob(name, await canvasBlob(canvas));
  }
}
