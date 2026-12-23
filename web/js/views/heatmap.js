// Similarity heatmap with TIC/BPI traces, axes and colour bar.
//
// Coordinates: the "view" index space lists the spectra currently shown, in
// display order (`visible[view] = display`). The window {x0, y0, span} selects a
// square part of it. Pixels come from the max-pooled overview until an exact
// tile covers the window.
import { usage } from '../telemetry.js';
import {
  clamp, formatCount, formatPrecursor, frame, lutColor, niceStep, onThemeChange,
  packLut, pointerGestures, PRINT, sizeCanvas, theme,
} from './util.js';

const TILE_SPAN = 1000;
const TILE_CELLS = 4_000_000;
const MIN_SPAN = 4;

/** Colour a window of a square-celled matrix into `canvas`; max-pools when cells outnumber pixels. */
function renderWindow(canvas, source, sx, sy, span, size, words) {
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
  const color = (v) => words[v >= 1 ? 255 : v > 0 ? (v * 255 + 0.5) | 0 : 0];

  if (!pooled) {
    for (let r = 0, p = 0; r < rows; r++) {
      const base = (y0 + r) * width + x0;
      for (let c = 0; c < columns; c++, p++) pixels[p] = color(values[base + c]);
    }
    context.putImageData(image, 0, 0);
    return { dx: sx - x0, dy: sy - y0, extent: span };
  }

  // Boundaries partition the source cells, so no cell is skipped.
  const bounds = (start, limit) => {
    const edges = new Int32Array(size + 1);
    for (let i = 0; i <= size; i++) edges[i] = Math.min(limit, Math.floor(start + (i * span) / size));
    edges[size] = Math.min(limit, Math.ceil(start + span));
    return edges;
  };
  const xs = bounds(sx, width);
  const ys = bounds(sy, height);
  const line = new Float32Array(size);
  for (let r = 0, p = 0; r < size; r++) {
    line.fill(0);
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
    for (let c = 0; c < size; c++, p++) pixels[p] = color(line[c]);
  }
  context.putImageData(image, 0, 0);
  return { dx: 0, dy: 0, extent: size };
}

export class HeatmapView {
  constructor({ engine, figure, base, overlay, readout, live, onPair, onError }) {
    this.engine = engine;
    this.figure = figure;
    this.base = base;
    this.overlay = overlay;
    this.readout = readout;
    this.live = live;
    this.onPair = onPair;
    this.onError = onError;
    this.analysis = null;
    this.lut = null;
    this.trace = 'tic';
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
    window.addEventListener('resize', this.redraw);
    onThemeChange(this.redraw);
  }

  setAnalysis(analysis, info, lut) {
    this.analysis = analysis;
    this.info = info;
    this.setLut(lut);
    this.setFilter(null);
  }

  clear() {
    this.analysis = null;
    this.tile = null;
    this.visible = null;
    this.image = null;
    this.layout = null;
    clearTimeout(this.tileTimer);
    clearTimeout(this.hoverTimer);
    this.readout.textContent = 'Point at a cell to read its score.';
  }

  setLut(lut) {
    this.lut = lut;
    this.words = packLut(lut);
    this.redraw();
  }

  setTrace(trace) {
    this.trace = trace;
    this.updateSeries();
    this.redraw();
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
    if (!this.analysis) return;
    const source = this.info[this.trace];
    const { permutation } = this.analysis;
    this.series = new Float32Array(this.count);
    for (let v = 0; v < this.count; v++) this.series[v] = source[permutation[this.visible[v]]];
  }

  reset() {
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
    this.tileTimer = setTimeout(() => this.fetchTile(), 150);
  }

  /** True when the tile already holds every cell of the window. */
  tileCovers() {
    const t = this.tile;
    return Boolean(t) && t.col <= this.x0 && t.row <= this.y0
      && t.col + t.width >= this.x0 + this.span - 1e-6 && t.row + t.height >= this.y0 + this.span - 1e-6;
  }

  async fetchTile() {
    const analysis = this.analysis;
    // An overview with one cell per spectrum is already exact.
    if (!analysis || !this.count || this.fetching || this.span > TILE_SPAN || analysis.size >= analysis.n || this.tileCovers()) return;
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
        this.tile = { row: rows.from, col: cols.from, width: cols.length, height: rows.length, values, matched };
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

  computeLayout(width, maxSide) {
    const narrow = width < 560;
    const labels = narrow ? 54 : 70;
    const trace = narrow ? 32 : 56;
    const bar = narrow ? 0 : 72;
    const gap = 4;
    const side = Math.max(120, Math.floor(Math.min(width - labels - trace - gap - bar - 10, maxSide)));
    const x = labels + trace + gap;
    const y = trace + gap + 6;
    return {
      narrow, trace, gap, side, x, y,
      width: x + side + bar + 10,
      height: y + side + 42 + (narrow ? 44 : 0),
    };
  }

  draw() {
    if (!this.analysis || !this.figure.clientWidth) return;
    this.layout = this.computeLayout(this.figure.clientWidth, Math.max(280, window.innerHeight - 220));
    const { width, height } = this.layout;
    for (const canvas of [this.base, this.overlay]) {
      canvas.style.width = `${width}px`;
      canvas.style.height = `${height}px`;
    }
    this.pal = theme();
    const dpr = window.devicePixelRatio || 1;
    this.drawFigure(sizeCanvas(this.base, width, height, dpr), this.layout, this.pal, dpr);
    this.drawOverlay();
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
    let source;
    let sx;
    let sy;
    let span;
    if (this.tileCovers()) {
      source = this.tile;
      sx = this.x0 - this.tile.col;
      sy = this.y0 - this.tile.row;
      span = this.span;
    } else {
      source = this.image;
      const scale = this.image.width / this.count;
      sx = this.x0 * scale;
      sy = this.y0 * scale;
      span = this.span * scale;
    }
    const part = renderWindow(this.scratch, source, sx, sy, span, Math.round(side * dpr), this.words);
    context.imageSmoothingEnabled = false;
    context.drawImage(this.scratch, part.dx, part.dy, part.extent, part.extent, x, y, side, side);
    context.imageSmoothingEnabled = true;
    context.strokeStyle = pal.border;
    context.lineWidth = 1;
    context.strokeRect(x - 0.5, y - 0.5, side + 1, side + 1);

    this.drawTraces(context, layout, pal, dpr);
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
    context.fillText(this.trace.toUpperCase(), x - gap - 4, 4);
    if (max && !layout.narrow) context.fillText(`max ${max.toExponential(1)}`, x - gap - 4, 18);
  }

  tickLabel(view) {
    const display = this.visible[view];
    const index = this.analysis.permutation[display];
    if (this.analysis.order === 'run') return this.info.rt[index].toFixed(2);
    if (this.analysis.order === 'precursor') {
      const mz = this.info.precursorMz[index];
      return mz > 0 ? mz.toFixed(this.span < 50 ? 3 : 1) : '?';
    }
    return String(display + 1);
  }

  axisTitle() {
    return {
      run: 'Retention time (min), run order',
      precursor: 'Precursor m/z, sorted by precursor',
      cluster: 'Spectrum number, cluster order',
    }[this.analysis.order];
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
    const left = narrow ? x : x + side + 14;
    const top = narrow ? y + side + 48 : y;
    for (let i = 0; i < 256; i++) {
      context.fillStyle = lutColor(this.lut, i / 255);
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
      if (narrow) context.fillText(t.toFixed(1), left + t * side, top + 15);
      else context.fillText(t.toFixed(1), left + 18, top + (1 - t) * side);
    }
    context.textBaseline = 'alphabetic';
    context.textAlign = narrow ? 'right' : 'left';
    if (narrow) context.fillText('Score', left - 6, top + 10);
    else context.fillText('Score', left, top - 10);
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

  describe(display) {
    const i = this.analysis.permutation[display];
    const precursor = this.analysis.level === 2 ? `, precursor ${formatPrecursor(this.info.precursorMz[i])}` : '';
    return `scan ${this.info.labels[i]} (${this.info.rt[i].toFixed(2)} min${precursor})`;
  }

  hover(at) {
    if (!this.analysis || (this.pointer === null && at === null)) return;
    this.pointer = at && { x: Math.floor(at.x), y: Math.floor(at.y) };
    this.keyboard = false;
    this.redrawOverlay();
    if (this.pointer) this.report(this.pointer, [this.readout]);
  }

  /** Write the score at a view cell into `targets`, fetching the exact value if necessary. */
  report({ x, y }, targets) {
    clearTimeout(this.hoverTimer);
    const analysis = this.analysis;
    const write = (message) => { for (const target of targets) target.textContent = message; };
    if (this.crowded()) {
      const scale = this.image.width / this.count;
      const value = this.image.values[Math.floor(y * scale) * this.image.width + Math.floor(x * scale)];
      write(`Around spectra ${formatCount(y + 1)} and ${formatCount(x + 1)}: highest score near ${value.toFixed(3)}. Zoom in to read single pairs.`);
      return;
    }
    const row = this.visible[y];
    const col = this.visible[x];
    const names = `${this.describe(row)} vs ${this.describe(col)}`;
    const show = (score, matched) => write(`${names}: score ${score.toFixed(3)}, ${matched} matched peaks`);
    const t = this.tile;
    if (t && x >= t.col && x < t.col + t.width && y >= t.row && y < t.row + t.height) {
      const k = (y - t.row) * t.width + (x - t.col);
      show(t.values[k], t.matched[k]);
      return;
    }
    write(names);
    this.hoverTimer = setTimeout(async () => {
      try {
        const exact = await this.engine.tile(analysis, { row, col, rows: 1, cols: 1 });
        const at = this.keyboard ? this.cursor : this.pointer;
        if (this.analysis === analysis && at && at.x === x && at.y === y) show(exact.values[0], exact.matched[0]);
      } catch (error) {
        if (this.analysis === analysis && error.name !== 'AbortError') this.onError(error);
      }
    }, 80);
  }

  pick(at) {
    if (this.crowded()) this.zoomAt(8, at);
    else this.onPair(this.visible[Math.floor(at.y)], this.visible[Math.floor(at.x)]);
  }

  key(event) {
    if (!this.analysis || !this.count || !this.layout || event.ctrlKey || event.metaKey || event.altKey) return;
    const step = event.shiftKey ? Math.max(2, Math.round(this.span / 10)) : Math.max(1, Math.round(this.span / this.layout.side));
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
    context.strokeStyle = this.pal.fg;
    context.lineWidth = 1;
    const cell = this.keyboard ? this.cursor : this.pointer;
    if (cell && this.count) {
      const size = side / this.span;
      const midX = x + (cell.x + 0.5 - this.x0) * size;
      const midY = y + (cell.y + 0.5 - this.y0) * size;
      if (midX >= x && midX <= x + side && midY >= y && midY <= y + side) {
        // Guides stop at the plot so the cell under the pointer stays readable.
        context.beginPath();
        context.moveTo(midX, y - gap - trace);
        context.lineTo(midX, y);
        context.moveTo(x - gap - trace, midY);
        context.lineTo(x, midY);
        context.stroke();
        const box = Math.max(size, 6);
        context.strokeStyle = '#000';
        context.lineWidth = 3;
        context.strokeRect(midX - box / 2, midY - box / 2, box, box);
        context.strokeStyle = '#fff';
        context.lineWidth = 1;
        context.strokeRect(midX - box / 2, midY - box / 2, box, box);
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
    const layout = this.computeLayout(1000, 800);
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

  /** Plain description of the shown part, for figure captions. */
  windowDescription() {
    const hidden = this.analysis.n - this.count;
    const extent = (start) => `${formatCount(Math.floor(start) + 1)}\u2013${formatCount(Math.ceil(start + this.span))}`;
    const part = this.span < this.count
      ? `columns ${extent(this.x0)}, rows ${extent(this.y0)} of ${formatCount(this.count)} spectra`
      : `${formatCount(this.count)} spectra`;
    const pooled = !this.tileCovers() && this.analysis.size < this.analysis.n ? '; cells show the highest pooled score' : '';
    return `${part}${hidden ? `; ${formatCount(hidden)} promiscuous spectra hidden` : ''}${pooled}`;
  }
}
