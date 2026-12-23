// Distribution of off-diagonal pair scores.
import { $, formatCount, frame, h, niceStep, onThemeChange, sizeCanvas, theme } from './util.js';

const MARGIN = { left: 70, right: 16, top: 12, bottom: 44 };

export class HistogramView {
  constructor() {
    this.canvas = $('#histogram-canvas');
    this.readout = $('#histogram-readout');
    this.log = $('#hist-log');
    this.counts = null;
    this.redraw = frame(() => this.draw());
    this.log.addEventListener('change', this.redraw);
    this.canvas.addEventListener('pointermove', (event) => this.hover(event));
    new ResizeObserver(this.redraw).observe(this.canvas);
    onThemeChange(this.redraw);
  }

  setAnalysis(analysis, minScore) {
    this.counts = analysis.histogram;
    this.minScore = minScore;
    const bins = this.counts.length;
    $('#histogram-rows').replaceChildren(...Array.from(this.counts, (count, i) =>
      h('tr', {}, h('td', {}, this.range(i, bins)), h('td', {}, formatCount(count)))));
    this.readout.textContent = `Scores of all ${formatCount(this.counts.reduce((a, b) => a + b, 0))} distinct spectrum pairs, in ${bins} equal bins.`;
    this.redraw();
  }

  range(i, bins) {
    return `${(i / bins).toFixed(2)}\u2013${((i + 1) / bins).toFixed(2)}`;
  }

  hover(event) {
    if (!this.counts) return;
    const box = this.canvas.getBoundingClientRect();
    const t = (event.clientX - box.left - MARGIN.left) / (box.width - MARGIN.left - MARGIN.right);
    if (t < 0 || t >= 1) return;
    const i = Math.floor(t * this.counts.length);
    this.readout.textContent = `Score ${this.range(i, this.counts.length)}: ${formatCount(this.counts[i])} pairs`;
  }

  draw() {
    const width = this.canvas.clientWidth;
    const height = this.canvas.clientHeight;
    if (!this.counts || !width) return;
    const context = sizeCanvas(this.canvas, width, height);
    const pal = theme();
    const plotWidth = width - MARGIN.left - MARGIN.right;
    const plotHeight = height - MARGIN.top - MARGIN.bottom;
    const base = MARGIN.top + plotHeight;
    const log = this.log.checked;
    const max = Math.max(1, ...this.counts);
    const top = log ? 10 ** Math.ceil(Math.log10(max + 1)) : niceStep(max / 5) * 5;
    // log10(count + 1) keeps empty bins at zero and single pairs visible.
    const scale = (value) => (log ? Math.log10(value + 1) / Math.log10(top + 1) : value / top) * plotHeight;

    context.font = '12px system-ui, sans-serif';
    context.fillStyle = pal.accent;
    const bar = plotWidth / this.counts.length;
    this.counts.forEach((count, i) => {
      const size = scale(count);
      context.fillRect(MARGIN.left + i * bar + 0.5, base - size, Math.max(1, bar - 1), size);
    });

    context.strokeStyle = pal.border;
    context.fillStyle = pal.fg;
    context.textAlign = 'right';
    context.textBaseline = 'middle';
    context.beginPath();
    context.moveTo(MARGIN.left, MARGIN.top);
    context.lineTo(MARGIN.left, base);
    context.lineTo(width - MARGIN.right, base);
    const ticks = [];
    if (log) for (let v = 1; v <= top; v *= 10) ticks.push(v);
    else for (let v = 0; v <= top; v += Math.max(1, niceStep(max / 5))) ticks.push(v);
    for (const value of ticks) {
      const y = base - scale(value);
      context.moveTo(MARGIN.left - 4, y);
      context.lineTo(MARGIN.left, y);
      context.fillText(value >= 1e6 ? value.toExponential(0) : formatCount(value), MARGIN.left - 7, y);
    }
    context.textAlign = 'center';
    context.textBaseline = 'top';
    for (let i = 0; i <= 10; i += 2) {
      const x = MARGIN.left + (i / 10) * plotWidth;
      context.moveTo(x, base);
      context.lineTo(x, base + 4);
      context.fillText((i / 10).toFixed(1), x, base + 7);
    }
    context.stroke();
    context.fillText('Similarity score', MARGIN.left + plotWidth / 2, base + 26);
    context.save();
    context.translate(12, MARGIN.top + plotHeight / 2);
    context.rotate(-Math.PI / 2);
    context.textBaseline = 'middle';
    context.fillText(log ? 'Pairs (log scale)' : 'Pairs', 0, 0);
    context.restore();

    const x = MARGIN.left + this.minScore * plotWidth;
    context.strokeStyle = pal.fg;
    context.setLineDash([5, 4]);
    context.beginPath();
    context.moveTo(x, MARGIN.top);
    context.lineTo(x, base);
    context.stroke();
    context.setLineDash([]);
    context.textAlign = 'right';
    context.textBaseline = 'top';
    context.fillText(`network minimum ${this.minScore.toFixed(2)}`, x - 4, MARGIN.top);
  }
}
