// Distribution of off-diagonal pair scores. Choosing a bin offers its lower edge
// as a threshold; nothing changes until that is applied.
import { formatCount, frame, h, niceStep, onThemeChange, sizeCanvas, theme } from './util.js';

const MARGIN = { left: 70, right: 16, top: 12, bottom: 44 };

export class HistogramView {
  /** `onApply(score)` uses the chosen bin edge as the threshold. */
  constructor({ container, onApply }) {
    this.log = h('input', { type: 'checkbox', checked: true });
    this.canvas = h('canvas', {
      class: 'compare-histogram', tabindex: '0', role: 'application',
      'aria-label': 'Histogram of pair scores. Left and right arrows choose a bin.',
    });
    this.readout = h('p', { class: 'readout', 'aria-live': 'polite' });
    this.apply = h('button', { type: 'button', hidden: true });
    this.rows = h('tbody');
    container.append(
      h('div', { class: 'toolbar' }, h('label', { class: 'check' }, this.log, 'Logarithmic counts'), this.apply),
      h('div', { class: 'compare-histogram-figure' }, this.canvas),
      this.readout,
      h('details', {},
        h('summary', {}, 'Table of bins'),
        h('div', { class: 'table-scroll' },
          h('table', {},
            h('thead', {}, h('tr', {}, h('th', { scope: 'col' }, 'Score range'), h('th', { scope: 'col' }, 'Pairs'))),
            this.rows))));

    this.counts = null;
    this.chosen = null;
    this.threshold = 0;
    this.redraw = frame(() => this.draw());
    this.log.addEventListener('change', this.redraw);
    this.canvas.addEventListener('pointermove', (event) => {
      const i = this.binAt(event);
      if (i !== null) this.describe(i);
    });
    this.canvas.addEventListener('click', (event) => {
      const i = this.binAt(event);
      if (i !== null) this.choose(i);
    });
    this.canvas.addEventListener('keydown', (event) => {
      const move = { ArrowLeft: -1, ArrowRight: 1 }[event.key];
      if (!move || !this.counts) return;
      event.preventDefault();
      const last = this.counts.length - 1;
      this.choose(this.chosen === null ? Math.round(0.7 * last) : Math.min(last, Math.max(0, this.chosen + move)));
    });
    this.apply.addEventListener('click', () => onApply(this.chosen / this.counts.length));
    new ResizeObserver(this.redraw).observe(this.canvas);
    onThemeChange(this.redraw);
  }

  setAnalysis(analysis) {
    this.counts = analysis.histogram;
    this.chosen = null;
    this.apply.hidden = true;
    const bins = this.counts.length;
    this.rows.replaceChildren(...Array.from(this.counts, (count, i) =>
      h('tr', {}, h('td', {}, this.range(i, bins)), h('td', {}, formatCount(count)))));
    const masked = analysis.minMatched
      ? ` Pairs with fewer than ${formatCount(analysis.minMatched)} matched peaks count as 0.` : '';
    this.summary = `Scores of all ${formatCount(this.counts.reduce((a, b) => a + b, 0))} distinct spectrum pairs, in ${bins} equal bins.${masked}`;
    this.readout.textContent = this.summary;
    this.redraw();
  }

  clear() {
    this.counts = null;
  }

  /** The score marked on the plot; 0 marks none. */
  setThreshold(score) {
    this.threshold = score;
    this.redraw();
  }

  range(i, bins) {
    return `${(i / bins).toFixed(2)}\u2013${((i + 1) / bins).toFixed(2)}`;
  }

  binAt(event) {
    if (!this.counts) return null;
    const box = this.canvas.getBoundingClientRect();
    const t = (event.clientX - box.left - MARGIN.left) / (box.width - MARGIN.left - MARGIN.right);
    return t >= 0 && t < 1 ? Math.floor(t * this.counts.length) : null;
  }

  describe(i) {
    this.readout.textContent = `Score ${this.range(i, this.counts.length)}: ${formatCount(this.counts[i])} pairs`;
  }

  choose(i) {
    this.chosen = i;
    let above = 0;
    for (let k = i; k < this.counts.length; k++) above += this.counts[k];
    const edge = (i / this.counts.length).toFixed(2);
    this.apply.textContent = `Apply ${edge} as threshold`;
    this.apply.hidden = false;
    this.readout.textContent = `Score ${this.range(i, this.counts.length)}: ${formatCount(this.counts[i])} pairs; ${formatCount(above)} score at least ${edge}.`;
    this.redraw();
  }

  draw() {
    const width = this.canvas.clientWidth;
    const height = this.canvas.clientHeight;
    if (!this.counts || !width || !height) return;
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
    const bar = plotWidth / this.counts.length;
    this.counts.forEach((count, i) => {
      const size = scale(count);
      context.fillStyle = i === this.chosen ? pal.shifted : pal.accent;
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

    if (!(this.threshold > 0)) return;
    const x = MARGIN.left + this.threshold * plotWidth;
    context.strokeStyle = pal.fg;
    context.setLineDash([5, 4]);
    context.beginPath();
    context.moveTo(x, MARGIN.top);
    context.lineTo(x, base);
    context.stroke();
    context.setLineDash([]);
    context.textAlign = 'right';
    context.textBaseline = 'top';
    context.fillText(`threshold ${this.threshold.toFixed(2)}`, x - 4, MARGIN.top);
  }
}
