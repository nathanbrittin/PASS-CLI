// Similarity heatmap with TIC/BPI traces, axes and colour bar.
//
// Coordinates: the "view" index space lists the spectra currently shown, in
// display order (`visible[view] = display`). The window {x0, y0, span} selects a
// square part of it. Pixels come from the max-pooled overview until an exact
// tile covers the window.
//
// Cell states: a score of 0 has the colour of 0; a score between 0 and the hide
// threshold, or (in exact tiles) with too few matched peaks, is left transparent
// over a muted ground (hatched when cells are large) so that it cannot be read
// as zero and does not stand out over real scores.
import { usage } from '../telemetry.js';
import { pairText } from './toppairs.js';
import {
  clamp, formatCount, frame, lutColor, niceStep, onThemeChange, packLut, pointerGestures, PRINT,
  sizeCanvas, theme,
} from './util.js';

const TILE_SPAN = 1000;
const TILE_CELLS = 4_000_000;
const MIN_SPAN = 4;
/** Smallest plot side; a smaller figure scrolls instead. */
const MIN_SIDE = 240;
/** Span shown by "zoom to pair". */
const PAIR_SPAN = 32;
/** Most pairs scored to find the best one under a clicked point. */
const PICK_CELLS = 250_000;
/** Cells at least this wide, in CSS pixels, are large enough for hatching. */
const HATCH_CELL = 8;
/** Cell value of a pair masked for too few matched peaks. */
const MASKED = -1;

/**
 * Start of pixel `i` in source cells when `span` cells from `start` are pooled
 * into `size` pixels. The pixels partition the cells, so that none is skipped.
 */
const pixelEdge = (start, span, size, limit, i) =>
  Math.min(limit, i === size ? Math.ceil(start + span) : Math.floor(start + (i * span) / size));

/**
 * Colour a window of a square-celled matrix into `canvas`; max-pools when cells
 * outnumber pixels. `word(score)` is the pixel of a cell.
 */
function renderWindow(canvas, source, sx, sy, span, size, word) {
  const { values, width, height } = source;
  const pooled = span > size;
  const x0 = Math.max(0, Math.floor(sx));
  const y0 = Math.max(0, Math.floor(sy));
  const columns = Math.min(width, Math.ceil(sx + span)) - x0;
  const rows = Math.min(height, Math.ceil(sy + span)) - y0;
  canvas.width = pooled ? size : columns;
  canvas.height = pooled ? size : rows;
  const context = canvas.getContext('2d');
  const image = context.createImageData(canvas.width, canvas.height);
  const pixels = new Uint32Array(image.data.buffer);

  if (!pooled) {
    for (let r = 0, p = 0; r < rows; r++) {
      const base = (y0 + r) * width + x0;
      for (let c = 0; c < columns; c++, p++) pixels[p] = word(values[base + c]);
    }
    context.putImageData(image, 0, 0);
    return { dx: sx - x0, dy: sy - y0, extent: span };
  }

  const bounds = (start, limit) =>
    Int32Array.from({ length: size + 1 }, (_, i) => pixelEdge(start, span, size, limit, i));
  const xs = bounds(sx, width);
  const ys = bounds(sy, height);
  const line = new Float32Array(size);
  for (let r = 0, p = 0; r < size; r++) {
    // Below MASKED, so that a pixel of only masked cells stays masked.
    line.fill(-Infinity);
    const rowEnd = Math.max(ys[r + 1], ys[r] + 1);
    for (let y = ys[r]; y < rowEnd; y++) {
      const base = y * width;
      for (let c = 0; c < size; c++) {
        let best = line[c];
        const end = Math.max(xs[c + 1], xs[c] + 1);
        for (let x = xs[c]; x < end; x++) if (values[base + x] > best) best = values[base + x];
        line[c] = best;
      }
    }
    for (let c = 0; c < size; c++, p++) pixels[p] = word(line[c]);
  }
  context.putImageData(image, 0, 0);
  return { dx: 0, dy: 0, extent: size };
}

/** Diagonal hatching over `ground`. */
function hatch(context, ground, stroke) {
  const tile = document.createElement('canvas');
  tile.width = tile.height = 6;
  const g = tile.getContext('2d');
  g.fillStyle = ground;
  g.fillRect(0, 0, 6, 6);
  g.strokeStyle = stroke;
  g.lineWidth = 1;
  g.beginPath();
  g.moveTo(-1, 7);
  g.lineTo(7, -1);
  g.stroke();
  return context.createPattern(tile, 'repeat');
}

const scoreLabel = (value) => (Number.isInteger(value * 10) ? value.toFixed(1) : value.toFixed(2));

export class HeatmapView {
  /**
   * `onPick(row, col)` receives display positions of a clicked cell; `onWindow()`
   * follows a change of the shown window; `onDraw(pooled)` reports whether cells
   * stand for several pairs.
   */
  constructor({ engine, figure, base, overlay, readout, live, onPick, onWindow, onDraw, onError }) {
    this.engine = engine;
    this.figure = figure;
    this.base = base;
    this.overlay = overlay;
    this.readout = readout;
    this.live = live;
    this.onPick = onPick;
    this.onWindow = onWindow;
    this.onDraw = onDraw;
    this.onError = onError;
    this.idle = readout.textContent;
    this.analysis = null;
    this.lut = null;
    this.words = null;
    /** Counts clicks on pooled points, so that only the latest one is answered. */
    this.picks = 0;
    this.style = {
      reverse: false, min: 0, max: 1, floor: 0, mask: true, trace: 'tic', labels: 'auto', crosshair: true,
    };
    this.selected = null;
    this.scratch = document.createElement('canvas');
    this.redraw = frame(() => this.draw());
    this.redrawOverlay = frame(() => this.drawOverlay());

    pointerGestures(overlay, {
      accepts: (at) => this.inPlot(at),
      canZoom: (factor) => Boolean(this.analysis) && (factor > 1 || this.span < this.count),
      zoom: (factor, at) => this.zoomAt(factor, this.toView(at)),
      pan: (dx, dy) => this.panBy((-dx * this.span) / this.layout.side, (-dy * this.span) / this.layout.side),
      box: (from, to, done) => this.boxZoom(from, to, done),
      hover: (at) => this.hover(this.inPlot(at) ? this.toView(at) : null),
      leave: () => this.hover(null),
      click: (at) => this.pick(this.toView(at)),
    });
    overlay.addEventListener('keydown', (event) => this.key(event));
    overlay.addEventListener('blur', () => { this.keyboard = false; this.redrawOverlay(); });
    new ResizeObserver(this.redraw).observe(figure);
    onThemeChange(this.redraw);
  }

  setAnalysis(analysis, info) {
    this.analysis = analysis;
    this.info = info;
    this.selected = null;
    this.setFilter(null);
  }

  clear() {
    this.analysis = null;
    this.tile = null;
    this.visible = null;
    this.image = null;
    this.layout = null;
    this.selected = null;
    clearTimeout(this.tileTimer);
    clearTimeout(this.hoverTimer);
    this.readout.textContent = this.idle;
  }

  setLut(lut) {
    this.lut = lut;
    this.pack();
  }

  /**
   * Display choices: `reverse`, colour range `min`..`max`, hide threshold
   * `floor` (0 = off), `mask`, `trace` ('', 'tic', 'bpi'), axis `labels`
   * ('auto', 'rt', 'scan', 'precursor') and `crosshair`.
   */
  setStyle(changes) {
    Object.assign(this.style, changes);
    this.pack();
    if (!this.analysis) return;
    if ('trace' in changes) this.updateSeries();
    if ('mask' in changes && this.tile) this.applyMask(this.tile);
    if ('mask' in changes) this.fetchTile();
    this.redraw();
  }

  pack() {
    if (!this.lut) return;
    const words = packLut(this.lut);
    if (this.style.reverse) words.reverse();
    this.words = words;
    this.redraw();
  }

  /** Cell value to pixel under the current colour range and hide threshold. */
  painter() {
    const { min, max, floor } = this.style;
    const { words } = this;
    const scale = 255 / (max - min);
    return (v) => {
      if (v < 0 || (v > 0 && v < floor)) return 0;
      return words[v >= max ? 255 : v > min ? ((v - min) * scale + 0.5) | 0 : 0];
    };
  }

  /** Whether some cells can be left hidden. */
  hides() {
    return this.style.floor > 0 || (this.style.mask && this.analysis.minMatched > 0);
  }

  /**
   * The ground that shows through hidden cells: the colour of a score of 0 pulled
   * towards grey, so that it never outshines a real score, hatched only when
   * cells are large enough to carry the lines without turning into speckle.
   */
  hiddenFill(context, { side }) {
    const zero = this.style.reverse ? 255 * 3 : 0;
    const towardsGrey = (share) => `rgb(${[0, 1, 2]
      .map((channel) => Math.round(this.lut[zero + channel] * (1 - share) + 128 * share)).join(' ')})`;
    const ground = towardsGrey(0.4);
    return side / this.span >= HATCH_CELL ? hatch(context, ground, towardsGrey(0.75)) : ground;
  }

  /** Hide spectra with more than `maxDegree` similar partners; null shows all. */
  setFilter(maxDegree) {
    if (!this.analysis) return { hidden: 0, pooled: false };
    const { n, size, degree } = this.analysis;
    const visible = new Int32Array(n);
    let shown = 0;
    for (let d = 0; d < n; d++) if (maxDegree === null || degree[d] <= maxDegree) visible[shown++] = d;
    this.visible = visible.subarray(0, shown);
    this.count = shown;
    this.tile = null;
    this.image = this.overviewImage();
    this.updateSeries();
    this.cursor = { x: 0, y: 0 };
    this.pointer = null;
    this.reset();
    return { hidden: n - shown, pooled: size < n };
  }

  /** The overview restricted to shown spectra. */
  overviewImage() {
    const { n, size, overview } = this.analysis;
    if (this.count === n) return { values: overview, width: size, height: size };
    const side = Math.min(size, this.count);
    // Overview pixels holding a shown spectrum, grouped by output cell.
    const groups = Array.from({ length: side }, () => []);
    for (let v = 0; v < this.count; v++) {
      const group = groups[Math.floor((v * side) / this.count)];
      const pixel = Math.floor((this.visible[v] * size) / n);
      if (group[group.length - 1] !== pixel) group.push(pixel);
    }
    const rows = new Float32Array(side * size);
    for (let k = 0; k < side; k++) {
      const out = rows.subarray(k * size, (k + 1) * size);
      for (const r of groups[k]) {
        for (let c = 0; c < size; c++) if (overview[r * size + c] > out[c]) out[c] = overview[r * size + c];
      }
    }
    const values = new Float32Array(side * side);
    for (let k = 0; k < side; k++) {
      for (let l = 0; l < side; l++) {
        let best = 0;
        for (const c of groups[l]) if (rows[k * size + c] > best) best = rows[k * size + c];
        values[k * side + l] = best;
      }
    }
    return { values, width: side, height: side };
  }

  updateSeries() {
    this.series = null;
    if (!this.analysis || !this.style.trace) return;
    const source = this.info[this.style.trace];
    const { permutation } = this.analysis;
    this.series = new Float32Array(this.count);
    for (let v = 0; v < this.count; v++) this.series[v] = source[permutation[this.visible[v]]];
  }

  reset() {
    if (!this.analysis) return;
    this.x0 = 0;
    this.y0 = 0;
    this.span = this.count;
    this.changed();
  }

  zoom(factor) {
    if (this.analysis && this.count) this.zoomAt(factor, { x: this.x0 + this.span / 2, y: this.y0 + this.span / 2 });
  }

  zoomAt(factor, center) {
    const span = clamp(this.span / factor, Math.min(MIN_SPAN, this.count), this.count);
    const ratio = span / this.span;
    this.x0 = center.x - (center.x - this.x0) * ratio;
    this.y0 = center.y - (center.y - this.y0) * ratio;
    this.span = span;
    usage.feature('heatmap-zoom');
    this.changed();
  }

  panBy(dx, dy) {
    this.x0 += dx;
    this.y0 += dy;
    this.changed();
  }

  boxZoom(from, to, done) {
    if (!done) {
      this.selection = { from, to };
      this.redrawOverlay();
      return;
    }
    this.selection = null;
    const a = this.toView(from);
    const b = this.toView(to);
    const span = clamp(Math.max(Math.abs(b.x - a.x), Math.abs(b.y - a.y)), Math.min(MIN_SPAN, this.count), this.count);
    this.x0 = (a.x + b.x - span) / 2;
    this.y0 = (a.y + b.y - span) / 2;
    this.span = span;
    usage.feature('heatmap-zoom');
    this.changed();
  }

  changed() {
    this.x0 = clamp(this.x0, 0, this.count - this.span);
    this.y0 = clamp(this.y0, 0, this.count - this.span);
    // While zoomed, a one-finger drag pans the plot instead of the page.
    this.overlay.style.touchAction = this.span < this.count ? 'none' : 'pan-y';
    this.redraw();
    clearTimeout(this.tileTimer);
    this.tileTimer = setTimeout(() => {
      this.fetchTile();
      this.onWindow();
    }, 150);
  }

  /** Position of a display index among the shown spectra, or -1. */
  viewOf(display) {
    let low = 0;
    let high = this.count - 1;
    while (low <= high) {
      const middle = (low + high) >> 1;
      if (this.visible[middle] === display) return middle;
      if (this.visible[middle] < display) low = middle + 1;
      else high = middle - 1;
    }
    return -1;
  }

  /**
   * Mark the pair (display positions), centring the window on it if it is out
   * of view, or zooming in on it if `zoom`. False when the filter hides one of
   * the two.
   */
  focusPair(a, b, zoom = false) {
    if (!this.analysis) return false;
    this.selected = { a, b };
    const row = this.viewOf(a);
    const col = this.viewOf(b);
    if (row < 0 || col < 0) {
      this.redrawOverlay();
      return false;
    }
    this.cursor = { x: col, y: row };
    const inside = (view, start) => view >= start && view + 1 <= start + this.span;
    if (!zoom && inside(col, this.x0) && inside(row, this.y0)) {
      this.redrawOverlay();
      return true;
    }
    if (zoom) {
      this.span = Math.min(this.count, PAIR_SPAN);
      usage.feature('heatmap-zoom');
    }
    this.x0 = col + 0.5 - this.span / 2;
    this.y0 = row + 0.5 - this.span / 2;
    this.changed();
    return true;
  }

  /** Display positions of the rows and columns of the window, ascending. */
  windowSpectra() {
    if (!this.analysis) return null;
    const range = (start) => this.visible.subarray(Math.floor(start), Math.min(this.count, Math.ceil(start + this.span)));
    return { rows: range(this.y0), cols: range(this.x0), whole: this.span >= this.count };
  }

  /** True when the tile already holds every cell of the window. */
  tileCovers() {
    const t = this.tile;
    return Boolean(t) && t.col <= this.x0 && t.row <= this.y0
      && t.col + t.width >= this.x0 + this.span - 1e-6 && t.row + t.height >= this.y0 + this.span - 1e-6;
  }

  /** `tile.values` as drawn: pairs with too few matched peaks marked when masking. */
  applyMask(tile) {
    const { minMatched } = this.analysis;
    if (!this.style.mask || !minMatched) {
      tile.values = tile.raw;
      return;
    }
    const values = tile.raw.slice();
    for (let i = 0; i < values.length; i++) if (values[i] > 0 && tile.matched[i] < minMatched) values[i] = MASKED;
    tile.values = values;
  }

  async fetchTile() {
    const analysis = this.analysis;
    // An overview with one cell per spectrum is already exact, except that it
    // cannot tell masked pairs from zero.
    if (!analysis || !this.count || this.fetching || this.span > TILE_SPAN || this.tileCovers()
      || (analysis.size >= analysis.n && !(this.style.mask && analysis.minMatched > 0))) return;
    const visible = this.visible;
    const range = (start, pad) => {
      const from = Math.max(0, Math.floor(start - pad));
      const to = Math.min(this.count, Math.ceil(start + this.span + pad));
      return { from, length: to - from, display: visible[from], displayLength: visible[to - 1] - visible[from] + 1 };
    };
    let cols;
    let rows;
    for (const pad of [this.span * 0.2, 0]) {
      cols = range(this.x0, pad);
      rows = range(this.y0, pad);
      if (cols.displayLength * rows.displayLength <= TILE_CELLS) break;
    }
    // Hidden spectra can spread a small window over too many exact pairs.
    if (cols.displayLength * rows.displayLength > TILE_CELLS) return;

    this.fetching = true;
    const current = () => this.analysis === analysis && this.visible === visible;
    try {
      const exact = await this.engine.tile(analysis, {
        row: rows.display, col: cols.display, rows: rows.displayLength, cols: cols.displayLength,
      });
      if (current()) {
        let { values, matched } = exact;
        if (cols.displayLength !== cols.length || rows.displayLength !== rows.length) {
          values = new Float32Array(rows.length * cols.length);
          matched = new Uint16Array(rows.length * cols.length);
          for (let r = 0; r < rows.length; r++) {
            const base = (visible[rows.from + r] - rows.display) * cols.displayLength - cols.display;
            for (let c = 0; c < cols.length; c++) {
              values[r * cols.length + c] = exact.values[base + visible[cols.from + c]];
              matched[r * cols.length + c] = exact.matched[base + visible[cols.from + c]];
            }
          }
        }
        this.tile = { row: rows.from, col: cols.from, width: cols.length, height: rows.length, raw: values, matched };
        this.applyMask(this.tile);
        this.redraw();
      }
    } catch (error) {
      // Retrying a failing window would loop; a superseded request is ignored.
      if (current()) {
        if (error.name !== 'AbortError') this.onError(error);
        return;
      }
    } finally {
      this.fetching = false;
    }
    // The window may have moved while the tile was being scored.
    if (!this.tileCovers()) this.fetchTile();
  }

  computeLayout(width, height) {
    const narrow = width < 480;
    const labels = narrow ? 54 : 70;
    const trace = !this.style.trace ? 0 : narrow ? 32 : 56;
    const bar = narrow ? 0 : 72;
    const gap = trace ? 4 : 0;
    const top = trace + gap + 18;
    const bottom = 42 + (narrow ? 44 : 0);
    const side = Math.max(MIN_SIDE, Math.floor(Math.min(width - labels - trace - gap - bar - 10, height - top - bottom)));
    const x = labels + trace + gap;
    return { narrow, trace, gap, side, x, y: top, width: x + side + bar + 10, height: top + side + bottom };
  }

  draw() {
    if (!this.analysis || !this.words || !this.figure.clientWidth) return;
    this.layout = this.computeLayout(this.figure.clientWidth, this.figure.clientHeight);
    const { width, height } = this.layout;
    for (const canvas of [this.base, this.overlay]) {
      canvas.style.width = `${width}px`;
      canvas.style.height = `${height}px`;
    }
    this.pal = theme();
    const dpr = window.devicePixelRatio || 1;
    this.drawFigure(sizeCanvas(this.base, width, height, dpr), this.layout, this.pal, dpr);
    this.drawOverlay();
    this.onDraw(Boolean(this.count) && (this.crowded() || (this.analysis.size < this.analysis.n && !this.tileCovers())));
  }

  /** What the plot is drawn from, the exact tile or the overview, and the window in its cells. */
  drawn() {
    if (this.tileCovers()) {
      return { source: this.tile, sx: this.x0 - this.tile.col, sy: this.y0 - this.tile.row, span: this.span };
    }
    const scale = this.image.width / this.count;
    return { source: this.image, sx: this.x0 * scale, sy: this.y0 * scale, span: this.span * scale };
  }

  drawFigure(context, layout, pal, dpr) {
    const { x, y, side } = layout;
    context.font = '12px system-ui, sans-serif';
    if (!this.count) {
      context.fillStyle = pal.fg;
      context.textAlign = 'center';
      context.textBaseline = 'middle';
      context.fillText('Every spectrum is hidden. Raise the partner limit.', x + side / 2, y + side / 2, side);
      return;
    }
    const { source, sx, sy, span } = this.drawn();
    const part = renderWindow(this.scratch, source, sx, sy, span, Math.round(side * dpr), this.painter());
    if (this.hides()) {
      context.fillStyle = this.hiddenFill(context, layout);
      context.fillRect(x, y, side, side);
    }
    context.imageSmoothingEnabled = false;
    context.drawImage(this.scratch, part.dx, part.dy, part.extent, part.extent, x, y, side, side);
    context.imageSmoothingEnabled = true;
    context.strokeStyle = pal.border;
    context.lineWidth = 1;
    context.strokeRect(x - 0.5, y - 0.5, side + 1, side + 1);

    if (this.series) this.drawTraces(context, layout, pal, dpr);
    this.drawAxes(context, layout, pal);
    this.drawColorBar(context, layout, pal);
  }

  /** TIC/BPI above (x) and left (y) of the plot, on the same index mapping as the cells. */
  drawTraces(context, layout, pal, dpr) {
    const { x, y, side, trace, gap } = layout;
    const draw = (start, horizontal) => {
      let max = 0;
      const from = Math.floor(start);
      const to = Math.min(this.count, Math.ceil(start + this.span));
      for (let v = from; v < to; v++) if (this.series[v] > max) max = this.series[v];
      if (!(max > 0)) return 0;
      const bar = (offset, length, value) => {
        const size = (value / max) * trace;
        if (horizontal) context.fillRect(x + offset, y - gap - size, length, size);
        else context.fillRect(x - gap - size, y + offset, size, length);
      };
      const perCell = side / this.span;
      if (perCell * dpr >= 1) {
        for (let v = from; v < to; v++) {
          const low = Math.max(0, (v - start) * perCell);
          const high = Math.min(side, (v + 1 - start) * perCell);
          if (high > low) bar(low, high - low, this.series[v]);
        }
      } else {
        // One bar per device pixel, holding the maximum so no scan disappears.
        const pixels = Math.round(side * dpr);
        for (let p = 0; p < pixels; p++) {
          const low = Math.floor(start + (p * this.span) / pixels);
          const high = Math.max(low + 1, Math.floor(start + ((p + 1) * this.span) / pixels));
          let value = 0;
          for (let v = low; v < Math.min(high, to); v++) if (this.series[v] > value) value = this.series[v];
          bar(p / dpr, 1 / dpr, value);
        }
      }
      return max;
    };
    context.fillStyle = pal.accent;
    const max = draw(this.x0, true);
    draw(this.y0, false);
    context.fillStyle = pal.muted;
    context.textAlign = 'right';
    context.textBaseline = 'top';
    context.fillText(this.style.trace.toUpperCase(), x - gap - 4, y - trace - gap);
    if (max && !layout.narrow) context.fillText(`max ${max.toExponential(1)}`, x - gap - 4, y - trace - gap + 14);
  }

  /** The axis content in effect: 'auto' follows the order. */
  axisKind() {
    const { labels } = this.style;
    const { order, level } = this.analysis;
    if (labels !== 'auto' && !(labels === 'precursor' && level === 1)) return labels;
    return { run: 'rt', precursor: 'precursor', cluster: 'number' }[order];
  }

  tickLabel(view) {
    const display = this.visible[view];
    const index = this.analysis.permutation[display];
    switch (this.axisKind()) {
      case 'rt': return this.info.rt[index].toFixed(2);
      case 'scan': return this.info.labels[index];
      case 'precursor': {
        const mz = this.info.precursorMz[index];
        return mz > 0 ? mz.toFixed(this.span < 50 ? 3 : 1) : '?';
      }
      default: return String(display + 1);
    }
  }

  axisTitle() {
    const content = {
      rt: 'Retention time (min)', scan: 'Scan', precursor: 'Precursor m/z', number: 'Spectrum number',
    }[this.axisKind()];
    const order = { run: 'run order', precursor: 'sorted by precursor m/z', cluster: 'cluster order' }[this.analysis.order];
    return `${content}, ${order}`;
  }

  drawAxes(context, layout, pal) {
    const { x, y, side, trace, gap } = layout;
    context.fillStyle = pal.fg;
    context.strokeStyle = pal.border;
    const ticks = (start, spacing, draw) => {
      const step = Math.max(1, niceStep(this.span / Math.max(1, Math.floor(side / spacing))));
      for (let v = Math.ceil(start / step) * step; v < Math.min(this.count, start + this.span); v += step) {
        const at = ((v + 0.5 - start) / this.span) * side;
        if (at >= 0 && at <= side) draw(at, this.tickLabel(v));
      }
    };
    context.beginPath();
    context.textAlign = 'center';
    context.textBaseline = 'top';
    ticks(this.x0, 64, (at, label) => {
      context.moveTo(x + at, y + side);
      context.lineTo(x + at, y + side + 4);
      context.fillText(label, x + at, y + side + 7);
    });
    const left = x - gap - trace;
    context.textAlign = 'right';
    context.textBaseline = 'middle';
    ticks(this.y0, 32, (at, label) => {
      context.moveTo(left - 4, y + at);
      context.lineTo(left, y + at);
      context.fillText(label, left - 6, y + at);
    });
    context.stroke();

    const title = layout.narrow ? this.axisTitle().split(',')[0] : this.axisTitle();
    context.textAlign = 'center';
    context.textBaseline = 'alphabetic';
    context.fillText(title, x + side / 2, y + side + 36, side);
    context.save();
    context.translate(12, y + side / 2);
    context.rotate(-Math.PI / 2);
    context.fillText(title, 0, 0, side);
    context.restore();
  }

  drawColorBar(context, layout, pal) {
    const { x, y, side, narrow } = layout;
    const { min, max, reverse } = this.style;
    const left = narrow ? x : x + side + 14;
    const top = narrow ? y + side + 48 : y;
    for (let i = 0; i < 256; i++) {
      context.fillStyle = lutColor(this.lut, (reverse ? 255 - i : i) / 255);
      if (narrow) context.fillRect(left + (i * side) / 256, top, side / 256 + 0.5, 12);
      else context.fillRect(left, top + side - ((i + 1) * side) / 256, 14, side / 256 + 0.5);
    }
    context.strokeStyle = pal.border;
    context.strokeRect(left, top, narrow ? side : 14, narrow ? 12 : side);
    context.fillStyle = pal.fg;
    context.textAlign = narrow ? 'center' : 'left';
    context.textBaseline = narrow ? 'top' : 'middle';
    for (let i = 0; i <= 5; i++) {
      const t = i / 5;
      let label = scoreLabel(min + t * (max - min));
      // The end colours also stand for every score beyond the range.
      if (i === 0 && min > 0) label = `\u2264 ${label}`;
      if (i === 5 && max < 1) label = `\u2265 ${label}`;
      if (narrow) context.fillText(label, left + t * side, top + 15);
      else context.fillText(label, left + 18, top + (1 - t) * side);
    }
    context.textBaseline = 'alphabetic';
    context.textAlign = narrow ? 'right' : 'left';
    if (narrow) context.fillText('Score', left - 6, top + 10);
    else context.fillText('Score', left, top - 9);
    // The overview draws pairs with too few matched peaks as 0, so only an exact tile has them hidden.
    const { floor, mask } = this.style;
    const { minMatched } = this.analysis;
    if (!narrow && (floor > 0 || (mask && minMatched > 0 && this.tileCovers()))) {
      context.fillStyle = this.hiddenFill(context, layout);
      context.fillRect(left, top + side + 10, 14, 12);
      context.strokeRect(left, top + side + 10, 14, 12);
      context.fillStyle = pal.fg;
      context.textBaseline = 'middle';
      const lines = floor > 0 ? ['hidden'] : [`< ${formatCount(minMatched)}`, 'matched'];
      lines.forEach((line, i) => context.fillText(line, left + 18, top + side + 16 + i * 14));
    }
  }

  inPlot(at) {
    const l = this.layout;
    return Boolean(this.analysis && this.count && l) && at.x >= l.x && at.x < l.x + l.side && at.y >= l.y && at.y < l.y + l.side;
  }

  toView(at) {
    const { x, y, side } = this.layout;
    return {
      x: clamp(this.x0 + ((at.x - x) / side) * this.span, 0, this.count - 1e-6),
      y: clamp(this.y0 + ((at.y - y) / side) * this.span, 0, this.count - 1e-6),
    };
  }

  /** More than one spectrum per pixel: a point no longer names one pair. */
  crowded() {
    return this.span > this.layout.side;
  }

  hover(at) {
    if (!this.analysis || (this.pointer === null && at === null)) return;
    this.pointer = at && { x: Math.floor(at.x), y: Math.floor(at.y) };
    this.keyboard = false;
    this.redrawOverlay();
    if (this.pointer) this.report(this.pointer, [this.readout], at);
  }

  /**
   * The pairs behind the point at a view position when several share it: ranges
   * of cells of the drawn `source`, and of the shown spectra they stand for.
   */
  cellsAt({ x, y }) {
    const { source, sx, sy, span } = this.drawn();
    const { side } = this.layout;
    // Drawn in device pixels, pointed at in CSS pixels.
    const size = Math.round(side * (window.devicePixelRatio || 1));
    const range = (at, from, start, limit) => {
      const pixel = clamp(Math.floor(((at - from) / this.span) * side + 1e-6), 0, side - 1);
      if (span <= size) {
        const low = clamp(Math.floor(start + (pixel * span) / side), 0, limit - 1);
        return [low, clamp(Math.ceil(start + ((pixel + 1) * span) / side), low + 1, limit)];
      }
      const first = Math.floor((pixel * size) / side);
      const last = Math.min(size, Math.ceil(((pixel + 1) * size) / side)) - 1;
      const edge = (i) => pixelEdge(start, span, size, limit, i);
      return [edge(first), Math.max(edge(last + 1), edge(last) + 1)];
    };
    const cols = range(x, this.x0, sx, source.width);
    const rows = range(y, this.y0, sy, source.height);
    const spectra = (cells, offset) => (source === this.tile
      ? cells.map((cell) => cell + offset)
      : cells.map((cell) => Math.min(this.count, Math.ceil((cell * this.count) / source.width))));
    return { source, cols, rows, viewCols: spectra(cols, source.col), viewRows: spectra(rows, source.row) };
  }

  /** What a point that several pairs share shows, and what a click on it does. */
  describePoint(at) {
    const { source, cols, rows, viewCols, viewRows } = this.cellsAt(at);
    if (viewRows[0] < viewCols[1] && viewCols[0] < viewRows[1]) {
      return 'On the diagonal: spectra compared with themselves. Click to open the best other pair here.';
    }
    let best = 0;
    for (let r = rows[0]; r < rows[1]; r++) {
      for (let c = cols[0]; c < cols[1]; c++) best = Math.max(best, source.values[r * source.width + c]);
    }
    if (best > 0) return `Highest score here: ${best.toFixed(3)} (several pairs share this point). Click to open that pair.`;
    const { minMatched } = this.analysis;
    return `No pair here has ${minMatched > 1 ? `${formatCount(minMatched)} matched peaks` : 'matching peaks'}. Click to zoom in.`;
  }

  /** The best pair, in display positions, of two different spectra behind a shared point; null without one. */
  async bestPairAt(at) {
    const { analysis, visible } = this;
    const { source, viewCols, viewRows } = this.cellsAt(at);
    // Without the mask, the exact tile also shows pairs below the minimum.
    const minMatched = source === this.tile && !this.style.mask ? 0 : analysis.minMatched;
    const row = visible[viewRows[0]];
    const col = visible[viewCols[0]];
    const height = visible[viewRows[1] - 1] - row + 1;
    const width = visible[viewCols[1] - 1] - col + 1;
    // Hidden spectra can spread a point over too many exact pairs.
    if (height * width > PICK_CELLS) return null;
    const { values, matched } = await this.engine.tile(analysis, { row, col, rows: height, cols: width });
    let best = null;
    let score = 0;
    for (let r = viewRows[0]; r < viewRows[1]; r++) {
      for (let c = viewCols[0]; c < viewCols[1]; c++) {
        const k = (visible[r] - row) * width + (visible[c] - col);
        if (r === c || values[k] <= score || matched[k] < minMatched) continue;
        score = values[k];
        best = { row: visible[r], col: visible[c] };
      }
    }
    return best;
  }

  /**
   * Write the score at a view cell into `targets`, fetching the exact value if
   * necessary. `at` is the exact position within the cell, by default its middle.
   */
  report({ x, y }, targets, at = { x: x + 0.5, y: y + 0.5 }) {
    clearTimeout(this.hoverTimer);
    const analysis = this.analysis;
    const write = (message) => { for (const target of targets) target.textContent = message; };
    if (this.crowded()) {
      write(this.describePoint(at));
      return;
    }
    const row = this.visible[y];
    const col = this.visible[x];
    const show = (score, matched) => write(pairText(analysis, this.info, row, col, { score, matched }));
    const t = this.tile;
    if (t && x >= t.col && x < t.col + t.width && y >= t.row && y < t.row + t.height) {
      const k = (y - t.row) * t.width + (x - t.col);
      show(t.raw[k], t.matched[k]);
      return;
    }
    write(pairText(analysis, this.info, row, col));
    this.hoverTimer = setTimeout(async () => {
      try {
        const exact = await this.engine.tile(analysis, { row, col, rows: 1, cols: 1 });
        const current = this.keyboard ? this.cursor : this.pointer;
        if (this.analysis === analysis && current && current.x === x && current.y === y) show(exact.values[0], exact.matched[0]);
      } catch (error) {
        if (this.analysis === analysis && error.name !== 'AbortError') this.onError(error);
      }
    }, 80);
  }

  /** Open the pair at a view position; of several sharing the point, the best one, or zoom in if there is none. */
  async pick(at) {
    const pick = ++this.picks;
    if (!this.crowded()) {
      this.onPick(this.visible[Math.floor(at.y)], this.visible[Math.floor(at.x)]);
      return;
    }
    const { analysis, visible, x0, y0, span } = this;
    const current = () => pick === this.picks && this.analysis === analysis && this.visible === visible
      && this.x0 === x0 && this.y0 === y0 && this.span === span;
    try {
      const best = await this.bestPairAt(at);
      if (!current()) return;
      if (best) this.onPick(best.row, best.col);
      else this.zoomAt(8, at);
    } catch (error) {
      if (current() && error.name !== 'AbortError') this.onError(error);
    }
  }

  key(event) {
    if (!this.analysis || !this.count || !this.layout || event.ctrlKey || event.metaKey || event.altKey) return;
    // Rounded down, so that no point is stepped over.
    const step = event.shiftKey ? Math.max(2, Math.round(this.span / 10)) : Math.max(1, Math.floor(this.span / this.layout.side));
    const moves = { ArrowLeft: [-step, 0], ArrowRight: [step, 0], ArrowUp: [0, -step], ArrowDown: [0, step] };
    const move = moves[event.key];
    const action = {
      '+': 'in', '=': 'in', '-': 'out', _: 'out', 0: 'reset', Home: 'reset', Enter: 'open', ' ': 'open',
    }[event.key];
    if (!move && !action) return;
    event.preventDefault();

    const c = this.cursor;
    // Bring the cursor into the window first if a mouse pan or zoom left it behind.
    c.x = clamp(c.x, Math.floor(this.x0), Math.ceil(this.x0 + this.span) - 1);
    c.y = clamp(c.y, Math.floor(this.y0), Math.ceil(this.y0 + this.span) - 1);
    if (action === 'open') {
      this.pick({ x: c.x + 0.5, y: c.y + 0.5 });
      return;
    }
    if (move) {
      c.x = clamp(c.x + move[0], 0, this.count - 1);
      c.y = clamp(c.y + move[1], 0, this.count - 1);
      this.x0 = clamp(this.x0, c.x + 1 - this.span, c.x);
      this.y0 = clamp(this.y0, c.y + 1 - this.span, c.y);
      this.changed();
    } else if (action === 'reset') {
      this.reset();
    } else {
      this.zoomAt(action === 'in' ? 2 : 0.5, { x: c.x + 0.5, y: c.y + 0.5 });
    }
    this.keyboard = true;
    this.redrawOverlay();
    this.report(c, [this.readout, this.live]);
  }

  drawOverlay() {
    if (!this.analysis || !this.layout) return;
    const { x, y, side, trace, gap, width, height } = this.layout;
    const context = sizeCanvas(this.overlay, width, height);
    const size = side / this.span;
    /** Centre of a view cell, or null outside the window. */
    const centre = (cx, cy) => {
      const midX = x + (cx + 0.5 - this.x0) * size;
      const midY = y + (cy + 0.5 - this.y0) * size;
      return midX >= x && midX <= x + side && midY >= y && midY <= y + side ? { midX, midY } : null;
    };
    const box = ({ midX, midY }, outer, inner) => {
      const edge = Math.max(size, 6);
      context.strokeStyle = outer;
      context.lineWidth = 3;
      context.strokeRect(midX - edge / 2, midY - edge / 2, edge, edge);
      context.strokeStyle = inner;
      context.lineWidth = 1;
      context.strokeRect(midX - edge / 2, midY - edge / 2, edge, edge);
    };
    const lines = ({ midX, midY }, color) => {
      context.strokeStyle = color;
      context.lineWidth = 1;
      context.beginPath();
      // With the crosshair off, the guides stop at the plot.
      context.moveTo(midX, y - gap - trace);
      context.lineTo(midX, this.style.crosshair ? y + side : y);
      context.moveTo(x - gap - trace, midY);
      context.lineTo(this.style.crosshair ? x + side : x, midY);
      context.stroke();
    };

    if (this.selected && this.count) {
      const row = this.viewOf(this.selected.a);
      const col = this.viewOf(this.selected.b);
      if (row >= 0 && col >= 0) {
        const main = centre(col, row);
        if (main) {
          lines(main, this.pal.accent);
          box(main, this.pal.accent, '#fff');
        }
        const mirrored = row !== col && centre(row, col);
        if (mirrored) box(mirrored, this.pal.accent, '#fff');
      }
    }
    const cell = this.keyboard ? this.cursor : this.pointer;
    if (cell && this.count) {
      const at = centre(cell.x, cell.y);
      if (at) {
        lines(at, this.pal.fg);
        box(at, '#000', '#fff');
      }
    }
    if (this.selection) {
      const { from, to } = this.selection;
      context.setLineDash([4, 3]);
      context.strokeStyle = this.pal.fg;
      context.lineWidth = 2;
      context.strokeRect(from.x, from.y, to.x - from.x, to.y - from.y);
      context.setLineDash([]);
    }
  }

  /** The current window as a standalone figure with title, axes and colour bar. */
  exportCanvas(title, subtitle) {
    const layout = this.computeLayout(1000, 920);
    const header = 48;
    const scale = 2;
    const canvas = document.createElement('canvas');
    const context = sizeCanvas(canvas, layout.width, layout.height + header, scale);
    context.fillStyle = PRINT.bg;
    context.fillRect(0, 0, layout.width, layout.height + header);
    context.fillStyle = PRINT.fg;
    context.textAlign = 'left';
    context.textBaseline = 'top';
    context.font = 'bold 15px system-ui, sans-serif';
    context.fillText(title, 12, 8, layout.width - 24);
    context.font = '12px system-ui, sans-serif';
    context.fillText(subtitle, 12, 30, layout.width - 24);
    context.translate(0, header);
    this.drawFigure(context, layout, PRINT, scale);
    return canvas;
  }

  /** Plain description of the shown part and filters, for figure captions. */
  windowDescription() {
    const { n, size, minMatched } = this.analysis;
    const hidden = n - this.count;
    const extent = (start) => `${formatCount(Math.floor(start) + 1)}\u2013${formatCount(Math.ceil(start + this.span))}`;
    const parts = [this.span < this.count
      ? `columns ${extent(this.x0)}, rows ${extent(this.y0)} of ${formatCount(this.count)} spectra`
      : `${formatCount(this.count)} spectra`];
    if (hidden) parts.push(`${formatCount(hidden)} promiscuous spectra hidden`);
    if (minMatched) parts.push(`pairs with fewer than ${formatCount(minMatched)} matched peaks ${this.style.mask ? 'hidden or ' : ''}count as 0`);
    if (this.style.floor > 0) parts.push(`scores above 0 and below ${this.style.floor.toFixed(2)} hidden`);
    if (!this.tileCovers() && size < n) parts.push('cells show the highest pooled score');
    return parts.join('; ');
  }
}
