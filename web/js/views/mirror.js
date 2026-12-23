// Mirror plot of two spectra with their matched peaks.
import { usage } from '../telemetry.js';
import {
  $, formatCount, formatPrecursor, h, metricLabel, niceStep, PRINT, saveBlob, svg, theme,
} from './util.js';

const WIDTH = 960;
const HEIGHT = 540;
const LEFT = 58;
const RIGHT = 18;
const TOP = 58;
const BOTTOM = 62;

/**
 * Self-contained SVG: presentation attributes only, so it renders anywhere.
 * `titles` names the top and bottom spectrum. `drawCaption` is off on screen,
 * where the dialog shows the caption as text.
 */
function mirrorSvg(pair, level, titles, caption, pal, drawCaption = true) {
  const { a, b, matches } = pair;
  let low = Infinity;
  let high = -Infinity;
  for (const spectrum of [a, b]) {
    for (const mz of spectrum.mz) {
      if (mz < low) low = mz;
      if (mz > high) high = mz;
    }
    if (level === 2 && spectrum.precursorMz > 0) high = Math.max(high, spectrum.precursorMz);
  }
  if (!(high >= low)) {
    low = 0;
    high = 100;
  }
  const pad = Math.max((high - low) * 0.04, 1);
  low = Math.max(0, low - pad);
  high += pad;
  const middle = TOP + (HEIGHT - TOP - BOTTOM) / 2;
  const reach = (HEIGHT - TOP - BOTTOM) / 2 - 16;
  const X = (mz) => LEFT + ((mz - low) / (high - low)) * (WIDTH - LEFT - RIGHT);

  const text = (x, y, content, extra = {}) =>
    svg('text', { x, y, fill: pal.fg, 'font-size': 12, ...extra }, content);
  const line = (x1, y1, x2, y2, stroke, extra = {}) =>
    svg('line', { x1, y1, x2, y2, stroke, ...extra });

  const root = svg('svg', {
    viewBox: `0 0 ${WIDTH} ${HEIGHT}`, width: WIDTH, height: HEIGHT,
    'font-family': 'system-ui, sans-serif', role: 'img',
    'aria-label': `Mirror plot. ${titles[0]} above; ${titles[1]} below. ${caption}`,
  });
  root.append(svg('rect', { width: WIDTH, height: HEIGHT, fill: pal.bg }));

  root.append(
    text(LEFT, 20, titles[0], { 'font-weight': 'bold' }),
    text(LEFT, HEIGHT - 10, titles[1], { 'font-weight': 'bold' }),
    text(LEFT, 40, drawCaption ? caption : '', { fill: pal.muted }));
  // Legend: colour and marker shape both identify the match type.
  const marker = (x, y, kind) => (kind === 'shifted'
    ? svg('path', { d: `M${x} ${y - 4}l4 4l-4 4l-4-4z`, fill: pal.shifted })
    : svg('circle', { cx: x, cy: y, r: 3, fill: pal.direct }));
  const legend = WIDTH - RIGHT - 300;
  root.append(
    marker(legend, 16, 'direct'), text(legend + 8, 20, 'direct match'),
    marker(legend + 105, 16, 'shifted'), text(legend + 113, 20, 'shifted match'),
    line(legend + 220, 16, legend + 232, 16, pal.unmatched, { 'stroke-width': 2 }),
    text(legend + 236, 20, 'unmatched'));

  for (const percent of [-100, -50, 0, 50, 100]) {
    const y = middle - (percent / 100) * reach;
    root.append(line(LEFT - 4, y, LEFT, y, pal.border), text(LEFT - 8, y + 4, String(Math.abs(percent)), { 'text-anchor': 'end' }));
  }
  root.append(
    line(LEFT, middle - reach, LEFT, middle + reach, pal.border),
    line(LEFT, middle + reach + 18, WIDTH - RIGHT, middle + reach + 18, pal.border),
    line(LEFT, middle, WIDTH - RIGHT, middle, pal.border),
    text(14, middle, 'Relative intensity (%)', { 'text-anchor': 'middle', transform: `rotate(-90 14 ${middle})` }),
    text((LEFT + WIDTH - RIGHT) / 2, HEIGHT - 28, 'm/z', { 'text-anchor': 'middle', 'font-style': 'italic' }));
  const step = niceStep((high - low) / 10);
  for (let mz = Math.ceil(low / step) * step; mz <= high; mz += step) {
    root.append(
      line(X(mz), middle + reach + 18, X(mz), middle + reach + 22, pal.border),
      text(X(mz), middle + reach + 34, String(Number(mz.toPrecision(10))), { 'text-anchor': 'middle', fill: pal.muted }));
  }

  const draw = (spectrum, side, direction) => {
    const kinds = new Map(matches.map((m) => [m[side], m.shifted ? 'shifted' : 'direct']));
    let base = 0;
    for (const value of spectrum.intensity) if (value > base) base = value;
    const height = (i) => (spectrum.intensity[i] / base) * reach;
    // Matched peaks are drawn last so they are not covered.
    const order = Array.from(spectrum.mz.keys()).sort((i, j) => kinds.has(i) - kinds.has(j));
    for (const i of order) {
      const x = X(spectrum.mz[i]);
      const tip = middle - direction * height(i);
      const kind = kinds.get(i);
      const stroke = kind ? pal[kind] : pal.unmatched;
      const peak = line(x, middle, x, tip, stroke, { 'stroke-width': kind ? 2 : 1.2 });
      peak.append(svg('title', {}, `m/z ${spectrum.mz[i].toFixed(4)}, ${((100 * spectrum.intensity[i]) / base).toFixed(1)}%${kind ? `, ${kind} match` : ''}`));
      root.append(peak);
      if (kind) root.append(marker(x, tip, kind));
    }
    const labelled = [];
    const strongest = Array.from(spectrum.mz.keys()).sort((i, j) => spectrum.intensity[j] - spectrum.intensity[i]);
    for (const i of strongest) {
      if (labelled.length === 10) break;
      const x = X(spectrum.mz[i]);
      if (labelled.some((other) => Math.abs(other - x) < 52)) continue;
      labelled.push(x);
      root.append(text(x, middle - direction * (height(i) + 7) + (direction < 0 ? 7 : 0), spectrum.mz[i].toFixed(3), { 'text-anchor': 'middle', 'font-size': 10 }));
    }
    if (level === 2 && spectrum.precursorMz > 0) {
      const x = X(spectrum.precursorMz);
      const mark = svg('path', { d: `M${x} ${middle}l-5 ${-direction * 9}h10z`, fill: 'none', stroke: pal.fg });
      mark.append(svg('title', {}, `Precursor m/z ${spectrum.precursorMz.toFixed(4)}`));
      root.append(mark);
    }
  };
  draw(a, 'a', 1);
  draw(b, 'b', -1);
  return root;
}

const precursorText = (spectrum) => `precursor m/z ${formatPrecursor(spectrum.precursorMz)}`;
/** Compound names can be far wider than the figure. */
const shorten = (name) => (name.length > 70 ? `${name.slice(0, 69)}\u2026` : name);

export class MirrorDialog {
  constructor({ engine, onError }) {
    this.engine = engine;
    this.onError = onError;
    this.dialog = $('#pair-dialog');
    this.plot = $('#pair-plot');
    this.summary = $('#pair-summary');
    this.save = $('#pair-svg');
    this.sequence = 0;
    this.save.addEventListener('click', () => this.saveSvg());
    this.dialog.addEventListener('close', () => { this.sequence++; });
  }

  /** Two spectra of an analysis; `i` and `j` are display positions. */
  open(analysis, i, j) {
    const { level, metric } = analysis;
    const title = (side, spectrum) => `${side}: Scan ${spectrum.label}, ${spectrum.rt.toFixed(2)} min`
      + (level === 2 ? `, ${precursorText(spectrum)}` : '');
    return this.request('Mirror plot', () => this.engine.pair(analysis, i, j), {
      level,
      metric,
      titles: ({ a, b }) => [title('Top', a), title('Bottom', b)],
      name: ({ a, b }) => `mirror_${a.label}_${b.label}`,
    });
  }

  /** A query spectrum of the run against a library candidate. */
  openMatch(queryIndex, libraryIndex, metric) {
    return this.request('Mirror plot: library candidate', () => this.engine.libraryMatch(queryIndex, libraryIndex, metric), {
      level: 2,
      metric,
      titles: ({ a, b }) => [
        `Query: scan ${a.label}, ${a.rt.toFixed(2)} min, ${precursorText(a)}`,
        `Library candidate: ${shorten(b.label)}, ${precursorText(b)}`,
      ],
      name: ({ a, b }) => `match_${a.label}_${shorten(b.label)}`,
    });
  }

  async request(heading, fetch, view) {
    const sequence = ++this.sequence;
    this.current = null;
    this.save.disabled = true;
    this.plot.replaceChildren();
    $('#pair-rows').replaceChildren();
    $('#pair-title').textContent = heading;
    this.summary.textContent = 'Comparing spectra\u2026';
    if (!this.dialog.open) this.dialog.showModal();
    try {
      const pair = await fetch();
      if (sequence !== this.sequence) return;
      this.show(pair, view);
    } catch (error) {
      if (sequence !== this.sequence) return;
      this.dialog.close();
      if (error.name !== 'AbortError') this.onError(error);
    }
  }

  show(pair, { level, metric, titles, name }) {
    const shifted = pair.matches.filter((m) => m.shifted).length;
    const caption = `${metricLabel(metric)} ${pair.score.toFixed(4)}, ${formatCount(pair.matched)} matched peaks (${formatCount(pair.matches.length - shifted)} direct, ${formatCount(shifted)} shifted)`;
    this.current = { pair, level, titles: titles(pair), name: name(pair), caption };
    this.save.disabled = false;
    this.summary.textContent = caption;
    this.plot.replaceChildren(mirrorSvg(pair, level, this.current.titles, caption, theme(), false));
    const { a, b } = pair;
    const rows = [...pair.matches].sort((m, n) => a.mz[m.a] - a.mz[n.a]).map((m) =>
      h('tr', {},
        h('td', {}, a.mz[m.a].toFixed(4)),
        h('td', {}, b.mz[m.b].toFixed(4)),
        h('td', {}, (a.mz[m.a] - b.mz[m.b]).toFixed(4)),
        h('td', {}, m.shifted ? 'shifted' : 'direct')));
    $('#pair-rows').replaceChildren(...rows);
    usage.feature('mirror');
  }

  async saveSvg() {
    if (!this.current) return;
    const { pair, level, titles, name, caption } = this.current;
    const markup = new XMLSerializer().serializeToString(mirrorSvg(pair, level, titles, caption, PRINT));
    usage.feature('export-figure');
    // Labels come from the files; keep the name to safe characters.
    try {
      await saveBlob(`${name.replace(/[^\w.-]+/g, '_')}.svg`, new Blob([markup], { type: 'image/svg+xml' }));
    } catch (error) {
      this.onError(error);
    }
  }
}
