// Zoomable x-y plot for chromatograms and spectra, drawn to a canvas on screen
// and to SVG for export by the same layout code.
import {
  clamp, frame, niceStep, onThemeChange, pointerGestures, PRINT, sizeCanvas, svg, theme,
} from './util.js';

const DASHES = [[], [7, 3], [2, 2], [9, 3, 2, 3], [14, 4], [4, 4], [1, 3], [9, 3, 2, 3, 2, 3]];
/** Series beyond this would repeat a colour and dash pattern. */
export const MAX_SERIES = DASHES.length;

const MARGIN = { left: 62, right: 12, top: 18, bottom: 40 };
const LABEL_GAP = 58;
const MAX_LABELS = 12;
/** Pointer distance, in pixels, within which the tallest stick is picked. */
const SNAP = 6;

/** First index with `x[i] >= value`; `x` ascending. */
function lowerBound(x, value) {
  let low = 0;
  let high = x.length;
  while (low < high) {
    const middle = (low + high) >> 1;
    if (x[middle] < value) low = middle + 1;
    else high = middle;
  }
  return low;
}

/** `{x, y}` with x ascending; the arrays are copied only if x is not already. */
export function ascending(x, y) {
  for (let i = 1; i < x.length; i++) {
    if (x[i] < x[i - 1]) {
      const order = Uint32Array.from(x.keys()).sort((a, b) => x[a] - x[b]);
      return { x: Float32Array.from(order, (k) => x[k]), y: Float32Array.from(order, (k) => y[k]) };
    }
  }
  return { x, y };
}

/** A line sample showing the colour and dash pattern of series `i`. */
export function seriesSwatch(i) {
  return svg('svg', { width: 28, height: 8, viewBox: '0 0 28 8', 'aria-hidden': 'true', class: `series-${i + 1}` },
    svg('line', {
      x1: 0, y1: 4, x2: 28, y2: 4, stroke: 'currentColor', 'stroke-width': 2,
      'stroke-dasharray': DASHES[i].join(' ') || 'none',
    }));
}

const formatY = (value) => (value >= 1e4 ? value.toExponential(1) : String(Number(value.toPrecision(3))));
const ALIGN = { start: 'left', middle: 'center', end: 'right' };

// Both painters take segments as [x1, y1, x2, y2, ...] and lines as [x, y, ...].
function canvasPainter(context) {
  const stroke = (color, width, dash) => {
    context.strokeStyle = color;
    context.lineWidth = width;
    context.setLineDash(dash);
    context.stroke();
    context.setLineDash([]);
  };
  return {
    segments(points, color, width = 1, dash = []) {
      context.beginPath();
      for (let i = 0; i < points.length; i += 4) {
        context.moveTo(points[i], points[i + 1]);
        context.lineTo(points[i + 2], points[i + 3]);
      }
      stroke(color, width, dash);
    },
    polyline(points, color, width = 1, dash = []) {
      context.beginPath();
      for (let i = 0; i < points.length; i += 2) context.lineTo(points[i], points[i + 1]);
      stroke(color, width, dash);
    },
    text(x, y, content, { color, align = 'start', size = 12, rotate = false }) {
      context.fillStyle = color;
      context.textAlign = ALIGN[align];
      context.textBaseline = 'alphabetic';
      context.font = `${size}px system-ui, sans-serif`;
      context.save();
      context.translate(x, y);
      if (rotate) context.rotate(-Math.PI / 2);
      context.fillText(content, 0, 0);
      context.restore();
    },
  };
}

function svgPainter(root) {
  const path = (d, color, width, dash) => {
    if (d) {
      root.append(svg('path', {
        d, fill: 'none', stroke: color, 'stroke-width': width, 'stroke-dasharray': dash.join(' ') || 'none',
      }));
    }
  };
  const n = (value) => value.toFixed(2);
  return {
    segments(points, color, width = 1, dash = []) {
      let d = '';
      for (let i = 0; i < points.length; i += 4) {
        d += `M${n(points[i])} ${n(points[i + 1])}L${n(points[i + 2])} ${n(points[i + 3])}`;
      }
      path(d, color, width, dash);
    },
    polyline(points, color, width = 1, dash = []) {
      let d = '';
      for (let i = 0; i < points.length; i += 2) d += `${i ? 'L' : 'M'}${n(points[i])} ${n(points[i + 1])}`;
      path(d, color, width, dash);
    },
    text(x, y, content, { color, align = 'start', size = 12, rotate = false }) {
      root.append(svg('text', {
        x, y, fill: color, 'font-size': size, 'text-anchor': align,
        ...(rotate ? { transform: `rotate(-90 ${x} ${y})` } : {}),
      }, content));
    },
  };
}

/**
 * `data` is `{series: [{x, y, label}], mode: 'line'|'sticks', xTitle, yTitle,
 * minSpan, labels, markers}`; every x is ascending, and hover, keyboard and click
 * report point indices of the first series. `markers` is `[{series, x}]`, events
 * marked on the baseline in the colour of their series.
 */
export class Plot {
  constructor({ canvas, readout, live, describe, onSelect }) {
    this.canvas = canvas;
    this.readout = readout;
    this.live = live;
    this.describe = describe;
    this.onSelect = onSelect;
    this.data = null;
    this.marker = null;
    this.idle = readout.textContent;
    this.redraw = frame(() => this.draw());

    pointerGestures(canvas, {
      accepts: (at) => this.inPlot(at),
      canZoom: (factor) => Boolean(this.data) && (factor > 1 || this.x1 - this.x0 < this.full1 - this.full0),
      zoom: (factor, at) => this.data && this.zoomAt(factor, this.toValue(at.x)),
      pan: (dx) => {
        if (!this.data) return;
        const shift = (-dx * (this.x1 - this.x0)) / this.plotWidth();
        this.setView(this.x0 + shift, this.x1 + shift);
      },
      box: (from, to, done) => this.boxZoom(from, to, done),
      hover: (at) => this.hover(this.inPlot(at) ? at : null),
      leave: () => this.hover(null),
      click: (at) => this.pick(at),
    });
    canvas.addEventListener('keydown', (event) => this.key(event));
    canvas.addEventListener('blur', () => { this.cursor = null; this.redraw(); });
    new ResizeObserver(this.redraw).observe(canvas);
    onThemeChange(this.redraw);
  }

  setData(data) {
    this.data = data?.series.some((s) => s.x.length) ? data : null;
    this.cursor = null;
    this.selection = null;
    this.marker = null;
    this.readout.textContent = this.idle;
    if (!this.data) {
      this.redraw();
      return;
    }
    let low = Infinity;
    let high = -Infinity;
    for (const { x } of this.data.series) {
      if (!x.length) continue;
      low = Math.min(low, x[0]);
      high = Math.max(high, x[x.length - 1]);
    }
    const pad = (high - low) * 0.02 || 0.5;
    this.full0 = Math.max(0, low - pad);
    this.full1 = high + pad;
    this.reset();
  }

  setMarker(x) {
    this.marker = x;
    this.redraw();
  }

  reset() {
    if (this.data) this.setView(this.full0, this.full1);
  }

  zoom(factor) {
    if (this.data) this.zoomAt(factor, (this.x0 + this.x1) / 2);
  }

  zoomAt(factor, center) {
    const span = (this.x1 - this.x0) / factor;
    const ratio = clamp(span, Math.min(this.data.minSpan, this.full1 - this.full0), this.full1 - this.full0) / (this.x1 - this.x0);
    this.setView(center - (center - this.x0) * ratio, center + (this.x1 - center) * ratio);
  }

  setView(x0, x1) {
    const span = Math.min(x1 - x0, this.full1 - this.full0);
    this.x0 = clamp(x0, this.full0, this.full1 - span);
    this.x1 = this.x0 + span;
    // While zoomed, a one-finger drag pans the plot instead of the page.
    this.canvas.style.touchAction = span < this.full1 - this.full0 ? 'none' : 'pan-y';
    this.redraw();
  }

  boxZoom(from, to, done) {
    if (!this.data) return;
    if (!done) {
      this.selection = [from.x, to.x];
      this.redraw();
      return;
    }
    this.selection = null;
    const a = this.toValue(Math.min(from.x, to.x));
    const b = this.toValue(Math.max(from.x, to.x));
    const span = Math.max(b - a, this.data.minSpan);
    this.setView((a + b - span) / 2, (a + b + span) / 2);
  }

  plotWidth(width = this.canvas.clientWidth) {
    return Math.max(1, width - MARGIN.left - MARGIN.right);
  }

  inPlot(at) {
    return at.x >= MARGIN.left && at.x <= this.canvas.clientWidth - MARGIN.right
      && at.y >= 0 && at.y <= this.canvas.clientHeight - MARGIN.bottom;
  }

  toValue(px) {
    return this.x0 + ((px - MARGIN.left) / this.plotWidth()) * (this.x1 - this.x0);
  }

  /** Index in the first series of the point a pointer at `px` means. */
  indexAt(px) {
    const { x, y } = this.data.series[0];
    if (!x.length) return -1;
    const value = this.toValue(px);
    if (this.data.mode === 'sticks') {
      const reach = (SNAP * (this.x1 - this.x0)) / this.plotWidth();
      let best = -1;
      for (let i = lowerBound(x, value - reach); i < x.length && x[i] <= value + reach; i++) {
        if (best < 0 || y[i] > y[best]) best = i;
      }
      if (best >= 0) return best;
    }
    const i = lowerBound(x, value);
    if (i === x.length) return i - 1;
    return i > 0 && value - x[i - 1] < x[i] - value ? i - 1 : i;
  }

  hover(at) {
    if (!this.data) return;
    const index = at ? this.indexAt(at.x) : -1;
    this.cursor = index < 0 ? null : index;
    if (index >= 0) this.readout.textContent = this.describe(index);
    this.redraw();
  }

  pick(at) {
    if (!this.data || !this.onSelect) {
      this.hover(at);
      return;
    }
    const index = this.indexAt(at.x);
    if (index >= 0) this.onSelect(index);
  }

  key(event) {
    if (!this.data || event.ctrlKey || event.metaKey || event.altKey) return;
    const { x } = this.data.series[0];
    const move = { ArrowLeft: -1, ArrowRight: 1 }[event.key];
    const action = { '+': 'in', '=': 'in', '-': 'out', _: 'out', 0: 'reset', Home: 'reset', Enter: 'open', ' ': 'open' }[event.key];
    if ((!move && !action) || !x.length) return;
    event.preventDefault();
    if (action === 'reset') {
      this.reset();
      return;
    }
    // Start from the middle of the window, or bring a cursor left behind back into it.
    let index = this.cursor;
    if (index === null || x[index] < this.x0 || x[index] > this.x1) {
      index = Math.min(x.length - 1, lowerBound(x, move > 0 ? this.x0 : (this.x0 + this.x1) / 2));
    } else if (move) {
      index = clamp(index + move * (event.shiftKey ? 10 : 1), 0, x.length - 1);
    }
    this.cursor = index;
    if (action === 'in' || action === 'out') this.zoomAt(action === 'in' ? 2 : 0.5, x[index]);
    else if (action === 'open') this.onSelect?.(index);
    const span = this.x1 - this.x0;
    if (x[index] < this.x0) this.setView(x[index], x[index] + span);
    else if (x[index] > this.x1) this.setView(x[index] - span, x[index]);
    this.readout.textContent = this.describe(index);
    this.live.textContent = this.readout.textContent;
    this.redraw();
  }

  draw() {
    const width = this.canvas.clientWidth;
    const height = this.canvas.clientHeight;
    if (!width) return;
    const context = sizeCanvas(this.canvas, width, height);
    if (!this.data) return;
    const pal = theme();
    const painter = canvasPainter(context);
    const { X, base } = this.render(painter, width, height, pal);
    if (this.cursor !== null) {
      const at = X(this.data.series[0].x[this.cursor]);
      if (at >= MARGIN.left && at <= width - MARGIN.right) painter.segments([at, MARGIN.top, at, base], pal.muted);
    }
    if (this.selection) {
      const [a, b] = this.selection;
      painter.polyline([a, MARGIN.top, b, MARGIN.top, b, base, a, base, a, MARGIN.top], pal.fg, 2, [4, 3]);
    }
  }

  /** Axes, series, peak labels and marker. */
  render(painter, width, height, pal) {
    const { series, mode, xTitle, yTitle, labels } = this.data;
    const { x0, x1 } = this;
    const plotWidth = this.plotWidth(width);
    const plotHeight = height - MARGIN.top - MARGIN.bottom;
    const base = MARGIN.top + plotHeight;
    const right = MARGIN.left + plotWidth;
    const X = (value) => MARGIN.left + ((value - x0) / (x1 - x0)) * plotWidth;

    const ranges = series.map(({ x }) => {
      let to = lowerBound(x, x1);
      while (to < x.length && x[to] <= x1) to++;
      return [lowerBound(x, x0), to];
    });
    let max = 0;
    series.forEach(({ y }, s) => {
      for (let i = ranges[s][0]; i < ranges[s][1]; i++) if (y[i] > max) max = y[i];
    });
    const top = max > 0 ? max * 1.15 : 1;
    const Y = (value) => base - (Math.max(0, value) / top) * plotHeight;

    painter.segments([MARGIN.left, MARGIN.top, MARGIN.left, base, MARGIN.left, base, right, base], pal.border);
    const ticks = [];
    const yStep = niceStep(top / Math.max(2, plotHeight / 50));
    for (let k = 0; k * yStep <= top; k++) {
      const y = Y(k * yStep);
      ticks.push(MARGIN.left - 4, y, MARGIN.left, y);
      painter.text(MARGIN.left - 7, y + 4, formatY(k * yStep), { color: pal.muted, align: 'end', size: 11 });
    }
    const xStep = niceStep((x1 - x0) / Math.max(2, plotWidth / 80));
    for (let k = Math.ceil(x0 / xStep); k * xStep <= x1; k++) {
      const x = X(k * xStep);
      ticks.push(x, base, x, base + 4);
      painter.text(x, base + 17, String(Number((k * xStep).toPrecision(10))), { color: pal.muted, align: 'middle', size: 11 });
    }
    painter.segments(ticks, pal.border);
    painter.text(MARGIN.left + plotWidth / 2, height - 6, xTitle, { color: pal.fg, align: 'middle' });
    painter.text(12, MARGIN.top + plotHeight / 2, yTitle, { color: pal.fg, align: 'middle', rotate: true });

    // Points sharing a pixel column are reduced, so no maximum is lost.
    const peaks = [];
    series.forEach(({ x, y }, s) => {
      const [from, to] = ranges[s];
      const color = series.length > 1 ? pal.series[s] : pal.accent;
      const points = [];
      for (let i = from; i < to;) {
        const column = Math.floor(X(x[i]));
        const first = i;
        let low = i;
        let high = i;
        for (; i < to && Math.floor(X(x[i])) === column; i++) {
          if (y[i] < y[low]) low = i;
          if (y[i] > y[high]) high = i;
        }
        if (labels && s === 0 && y[high] > 0) peaks.push(high);
        if (mode === 'sticks') {
          points.push(X(x[high]), base, X(x[high]), Y(y[high]));
          continue;
        }
        let previous = -1;
        for (const k of [first, Math.min(low, high), Math.max(low, high), i - 1]) {
          if (k !== previous) points.push(X(x[k]), Y(y[k]));
          previous = k;
        }
      }
      if (mode === 'sticks') {
        painter.segments(points, color, 1.2);
        return;
      }
      // A line leaving the window continues to its neighbour, clipped at the edge.
      const edge = (inside, outside, at) => {
        const t = (at - x[outside]) / (x[inside] - x[outside] || 1);
        return [X(at), Y(y[outside] + t * (y[inside] - y[outside]))];
      };
      if (from > 0 && from < x.length) points.unshift(...edge(from, from - 1, x0));
      if (to > 0 && to < x.length) points.push(...edge(to - 1, to, x1));
      painter.polyline(points, color, 1.3, series.length > 1 ? DASHES[s] : []);
    });

    // Events such as MS2 scans: triangles on the baseline, in rows by series.
    for (const { x: events, series: s } of this.data.markers ?? []) {
      const color = series.length > 1 ? pal.series[s] : pal.shifted;
      const y = base - s * 7;
      for (const value of events) {
        if (value < x0 || value > x1) continue;
        const at = X(value);
        painter.polyline([at - 4, y, at, y - 7, at + 4, y, at - 4, y], color, 1.5);
      }
    }

    if (peaks.length) {
      const { x, y } = series[0];
      const placed = [];
      for (const i of peaks.sort((a, b) => y[b] - y[a])) {
        if (placed.length === MAX_LABELS) break;
        const at = X(x[i]);
        if (placed.some((other) => Math.abs(other - at) < LABEL_GAP)) continue;
        placed.push(at);
        painter.text(clamp(at, MARGIN.left + 24, right - 24), Y(y[i]) - 4, x[i].toFixed(4), { color: pal.fg, align: 'middle', size: 10 });
      }
    }
    if (this.marker !== null && this.marker >= x0 && this.marker <= x1) {
      painter.segments([X(this.marker), MARGIN.top, X(this.marker), base], pal.shifted, 1.5, [5, 3]);
    }
    return { X, base };
  }

  /** The current window as a standalone SVG element, or null without data. */
  toSvg(title) {
    if (!this.data) return null;
    const width = 960;
    const plotHeight = 360;
    const legend = this.data.series.length > 1 ? 18 * Math.ceil(this.data.series.length / 4) : 0;
    const header = 28 + legend;
    const root = svg('svg', {
      viewBox: `0 0 ${width} ${header + plotHeight}`,
      width, height: header + plotHeight, 'font-family': 'system-ui, sans-serif',
    });
    root.append(svg('rect', { width, height: header + plotHeight, fill: PRINT.bg }));
    const painter = svgPainter(root);
    painter.text(12, 18, title, { color: PRINT.fg, size: 14 });
    if (legend) {
      this.data.series.forEach(({ label }, s) => {
        const x = MARGIN.left + (s % 4) * 220;
        const y = 36 + 18 * Math.floor(s / 4);
        painter.segments([x, y - 4, x + 28, y - 4], PRINT.series[s], 2, DASHES[s]);
        painter.text(x + 34, y, label, { color: PRINT.fg });
      });
    }
    const group = svg('g', { transform: `translate(0 ${header})` });
    root.append(group);
    this.render(svgPainter(group), width, plotHeight, PRINT);
    return root;
  }
}
