// Best-scoring pairs of an analysis, filtered and linked to the heatmap and the
// mirror plot, with actions for the selected pair. Also the wording of a pair
// that the heatmap readout shares.
import { annotations, longLabel, shortLabel } from '../annotations.js';
import { bus } from '../bus.js';
import { VirtualTable } from './table.js';
import { formatCount, formatPrecursor, h, matchedPeaks } from './util.js';

/** Most pairs listed. */
const LIMIT = 500;
/** Largest exact window that can be scanned for its pairs. */
const WINDOW_CELLS = 4_000_000;
const STEP_KEYS = new Set(['ArrowUp', 'ArrowDown', 'PageUp', 'PageDown', 'Home', 'End']);

const signed = (value, digits) => `${value >= 0 ? '+' : '\u2212'}${Math.abs(value).toFixed(digits)}`;

/** Precursor m/z of `b` minus that of `a`, or null when either is unknown. */
function mzDelta(info, a, b) {
  return info.precursorMz[a] > 0 && info.precursorMz[b] > 0 ? info.precursorMz[b] - info.precursorMz[a] : null;
}

/**
 * Fetch, once per analysis, the repeat scans behind its merged display
 * positions, so that `candidateOf` also finds the candidates sitting on them.
 */
export function loadRepeats(engine, analysis) {
  analysis.repeatsLoaded ??= (async () => {
    const merged = [];
    for (let display = 0; display < analysis.n; display++) if (analysis.members[display] > 1) merged.push(display);
    const found = await Promise.all(merged.map((display) => engine.members(analysis, display)));
    analysis.repeats = new Map(merged.map((display, k) => [display, found[k]]));
  })().catch((error) => {
    analysis.repeatsLoaded = null;
    throw error;
  });
  return analysis.repeatsLoaded;
}

/**
 * The candidate of a display position, the same for every view: its own
 * spectrum's, else the best among its repeat scans (see `loadRepeats`).
 * `from` is the level index of the spectrum that carries it.
 * @returns {{annotation: import('../annotations.js').Annotation, from: number}|null}
 */
export function candidateOf(analysis, display) {
  const { acquisition } = analysis.info;
  const own = analysis.permutation[display];
  const annotation = annotations.get(acquisition[own]);
  if (annotation) return { annotation, from: own };
  let best = null;
  for (const i of analysis.repeats?.get(display) ?? []) {
    const other = annotations.get(acquisition[i]);
    if (other && (!best || other.score > best.annotation.score)) best = { annotation: other, from: i };
  }
  return best;
}

/** The full label of a display position's candidate, naming the repeat scan it is from; '' without one. */
export function candidateText(analysis, display) {
  const found = candidateOf(analysis, display);
  if (!found) return '';
  const repeat = found.from === analysis.permutation[display]
    ? '' : ` \u2014 from repeat scan ${analysis.info.labels[found.from]}`;
  return `${longLabel(found.annotation)}${repeat}`;
}

function spectrumText(analysis, info, display) {
  const i = analysis.permutation[display];
  const repeats = analysis.members[display];
  const details = [`${info.rt[i].toFixed(2)} min`];
  if (analysis.level === 2) details.push(`precursor ${formatPrecursor(info.precursorMz[i])}`);
  const candidate = candidateText(analysis, display);
  return `scan ${info.labels[i]}${repeats > 1 ? ` \u00d7${repeats}` : ''} (${details.join(', ')})${candidate ? ` ${candidate}` : ''}`;
}

/**
 * One line about the pair of display positions, its score first; `result` is
 * {score, matched} when known.
 */
export function pairText(analysis, info, row, col, result) {
  const parts = [];
  if (!result) {
    parts.push('Score \u2026');
  } else if (row !== col && result.score > 0 && result.matched < analysis.minMatched) {
    parts.push(`Score ${result.score.toFixed(3)}, but only ${matchedPeaks(result.matched)} (minimum ${formatCount(analysis.minMatched)}): counted as 0`);
  } else {
    parts.push(`Score ${result.score.toFixed(3)}, ${matchedPeaks(result.matched)}`);
  }
  if (row === col) {
    parts.push(`${spectrumText(analysis, info, row)} with itself`);
    return parts.join(' | ');
  }
  parts.push(`row ${spectrumText(analysis, info, row)}`, `column ${spectrumText(analysis, info, col)}`);
  const a = analysis.permutation[row];
  const b = analysis.permutation[col];
  let delta = `\u0394RT ${signed(info.rt[b] - info.rt[a], 2)} min`;
  const mz = analysis.level === 2 ? mzDelta(info, a, b) : null;
  if (mz !== null) delta += `, \u0394 precursor m/z ${signed(mz, 4)}`;
  parts.push(delta);
  return parts.join(' | ');
}

/** A labelled number input that is 0 or more. */
function numberField(label, attributes) {
  const input = h('input', { type: 'number', min: '0', step: 'any', inputmode: 'decimal', ...attributes });
  return { input, field: h('label', { class: 'field' }, h('span', {}, label), input) };
}

export class TopPairsView {
  /**
   * `onShow(a, b, open)` asks to show a pair of display positions, opening the
   * mirror plot if `open`; `onZoom(a, b)` to enlarge it in the heatmap.
   * `windowSpectra()` names the rows and columns of the heatmap window;
   * `hidden()` is a predicate for filtered-out display positions, or null.
   */
  constructor({ container, engine, onShow, onZoom, windowSpectra, hidden, onError }) {
    this.engine = engine;
    this.onShow = onShow;
    this.onZoom = onZoom;
    this.windowSpectra = windowSpectra;
    this.hidden = hidden;
    this.onError = onError;
    this.analysis = null;
    this.pairs = [];
    this.selection = null;
    this.sequence = 0;

    this.score = numberField('Min score', { max: '1', step: '0.01', value: '0.7' });
    this.rt = numberField('Min \u0394RT (min)', { value: '0' });
    this.mz = numberField('Min |\u0394 precursor m/z|', { value: '0' });
    this.windowOnly = h('input', { type: 'checkbox' });
    for (const input of [this.score.input, this.rt.input, this.mz.input, this.windowOnly]) {
      input.addEventListener('change', () => this.refresh());
    }
    this.status = h('p', { class: 'help', 'aria-live': 'polite' });
    this.list = h('div', { class: 'compare-pair-table' });
    this.actions = h('div', { class: 'compare-selection' });
    container.append(
      h('h2', {}, 'Top pairs'),
      h('div', { class: 'compare-filters' }, this.score.field, this.rt.field, this.mz.field),
      h('label', { class: 'check' }, this.windowOnly, 'Only pairs in the heatmap window'),
      this.status, this.list, this.actions,
      h('p', { class: 'help' }, 'Click a pair for its mirror plot; arrow keys step through the list.'));

    const pair = (key) => this.pairs[key];
    const index = (display) => this.analysis.permutation[display];
    const scan = (display) => {
      const repeats = this.analysis.members[display];
      return `${this.info.labels[index(display)]}${repeats > 1 ? ` \u00d7${repeats}` : ''}`;
    };
    this.table = new VirtualTable({
      container: this.list,
      label: 'Top pairs',
      columns: [
        { title: 'Score', width: 9, value: (k) => pair(k).score.toFixed(3) },
        { title: 'Peaks', width: 9, value: (k) => String(pair(k).matched) },
        { title: 'Scans', width: 20, value: (k) => `${scan(pair(k).a)} \u00b7 ${scan(pair(k).b)}` },
        { title: '\u0394RT', width: 8, value: (k) => signed(this.info.rt[index(pair(k).b)] - this.info.rt[index(pair(k).a)], 2) },
        {
          title: '\u0394 m/z',
          width: 13,
          value: (k) => {
            const delta = this.analysis.level === 2 ? mzDelta(this.info, index(pair(k).a), index(pair(k).b)) : null;
            return delta === null ? '\u2013' : signed(delta, 4);
          },
        },
        {
          title: 'Candidates',
          width: 28,
          value: (k) => {
            const names = [pair(k).a, pair(k).b].map((d) => shortLabel(candidateOf(this.analysis, d)?.annotation));
            return names.some(Boolean) ? names.map((name) => name || '\u2013').join(' | ') : '\u2013';
          },
        },
      ],
      onActivate: (key) => this.show(key, true),
    });
    // Runs after the table has moved its selection.
    this.list.addEventListener('keydown', (event) => {
      if (STEP_KEYS.has(event.key) && !event.ctrlKey && !event.metaKey && !event.altKey && this.table.active >= 0) {
        this.show(this.table.active, false);
      }
    });
  }

  /** `kept` is the score from which the comparison kept candidate pairs for the list. */
  setAnalysis(analysis, info, kept) {
    this.analysis = analysis;
    this.info = info;
    this.kept = kept;
    this.selection = null;
    this.pairs = [];
    this.table.setRows([]);
    this.actions.replaceChildren();
    this.mz.input.disabled = analysis.level === 1;
    loadRepeats(this.engine, analysis).then(() => {
      if (this.analysis === analysis) this.annotationsChanged();
    }, (error) => {
      if (this.analysis === analysis && error.name !== 'AbortError') this.onError(error);
    });
    return this.refresh();
  }

  clear() {
    this.sequence++;
    this.analysis = null;
    this.pairs = [];
    this.selection = null;
    this.table.setRows([]);
    this.actions.replaceChildren();
    this.status.textContent = '';
  }

  setMinScore(value) {
    this.score.input.value = String(Number(value.toFixed(2)));
    this.refresh();
  }

  get minScore() {
    return Number(this.score.input.value);
  }

  /** The heatmap window moved. */
  windowChanged() {
    if (this.windowOnly.checked) this.refresh();
  }

  async refresh() {
    const analysis = this.analysis;
    if (!analysis) return;
    const sequence = ++this.sequence;
    let valid = true;
    const read = (input, high) => {
      const value = Number(input.value);
      const ok = input.value.trim() !== '' && value >= 0 && value <= high;
      input.setAttribute('aria-invalid', String(!ok));
      valid &&= ok;
      return value;
    };
    const filters = {
      minScore: read(this.score.input, 1),
      minRtDelta: read(this.rt.input, Infinity),
      minMzDelta: analysis.level === 2 ? read(this.mz.input, Infinity) : 0,
      minMatched: analysis.minMatched,
    };
    if (!valid) {
      this.status.textContent = 'The minimum score must be between 0 and 1; the differences 0 or more.';
      return;
    }
    const hidden = this.hidden();
    const view = this.windowOnly.checked ? this.windowSpectra() : null;
    let found;
    try {
      if (view && !view.whole) found = await this.pairsInWindow(analysis, view, filters);
      else found = await this.engine.topPairs(analysis, { ...filters, limit: hidden ? LIMIT * 20 : LIMIT });
    } catch (error) {
      if (sequence === this.sequence && error.name !== 'AbortError') this.onError(error);
      return;
    }
    if (sequence !== this.sequence) return;
    if (found === null) {
      this.showPairs([]);
      this.status.textContent = 'This window is too large to list its pairs. Zoom in further.';
      return;
    }
    if (hidden) found = found.filter(({ a, b }) => !hidden(a) && !hidden(b)).slice(0, LIMIT);
    this.showPairs(found);
    const inWindow = Boolean(view) && !view.whole;
    const where = inWindow ? ' in the heatmap window' : '';
    let status;
    if (!found.length) {
      const narrowed = inWindow || hidden || filters.minRtDelta > 0 || filters.minMzDelta > 0;
      status = narrowed ? `No pairs${where} pass these filters.` : this.nothingFound(filters.minScore);
    } else if (found.length === LIMIT) status = `The best ${formatCount(LIMIT)} pairs${where}.`;
    else status = `Pairs${where}: ${formatCount(found.length)}.`;
    if (!inWindow && filters.minScore < this.kept) {
      status += ` Pairs below ${this.kept.toFixed(2)} are listed only for a zoomed heatmap window (tick the box above).`;
    }
    this.status.textContent = status;
  }

  /** Why no pair reaches `minScore`, and how high the scores do go. */
  nothingFound(minScore) {
    const { histogram, minMatched } = this.analysis;
    let text = `No pair scores ${minScore.toFixed(2)} or more`;
    if (minMatched > 0) text += ` with at least ${matchedPeaks(minMatched)}`;
    let top = histogram.length - 1;
    while (top > 0 && !histogram[top]) top--;
    const [low, high] = [top / histogram.length, (top + 1) / histogram.length];
    return top > 0 && low < minScore
      ? `${text}. The highest score is in the range ${low.toFixed(2)}\u2013${high.toFixed(2)}.`
      : `${text}.`;
  }

  /** Exact pairs of the window, best first; null when the window is too large. */
  async pairsInWindow(analysis, { rows, cols }, { minScore, minRtDelta, minMzDelta, minMatched }) {
    if (!rows.length || !cols.length) return [];
    const row = rows[0];
    const col = cols[0];
    const height = rows[rows.length - 1] - row + 1;
    const width = cols[cols.length - 1] - col + 1;
    if (height * width > WINDOW_CELLS) return null;
    const { values, matched } = await this.engine.tile(analysis, { row, col, rows: height, cols: width });
    if (this.analysis !== analysis) return [];
    const { permutation, level } = analysis;
    const info = this.info;
    const rowSet = new Set(rows);
    const colSet = new Set(cols);
    let found = [];
    // Once LIMIT pairs are known, only better ones are collected.
    let floor = minScore;
    const best = () => found.sort((m, n) => n.score - m.score).slice(0, LIMIT);
    for (const a of rows) {
      for (const b of cols) {
        // A pair with both orientations in the window is taken once.
        if (a === b || (a > b && rowSet.has(b) && colSet.has(a))) continue;
        const k = (a - row) * width + (b - col);
        const score = values[k];
        if (score < floor || matched[k] < minMatched) continue;
        const i = permutation[a];
        const j = permutation[b];
        if (Math.abs(info.rt[i] - info.rt[j]) < minRtDelta) continue;
        if (level === 2 && minMzDelta > 0) {
          const delta = mzDelta(info, i, j);
          if (delta === null || Math.abs(delta) < minMzDelta) continue;
        }
        found.push({ a: Math.min(a, b), b: Math.max(a, b), score, matched: matched[k] });
        if (found.length >= LIMIT * 4) {
          found = best();
          floor = found[found.length - 1].score;
        }
      }
    }
    return best();
  }

  showPairs(pairs) {
    this.pairs = pairs;
    this.table.setRows(Array.from(pairs.keys()));
    if (this.selection) this.highlight();
  }

  /** Row of the selected pair in the list, or -1. */
  selectedRow() {
    if (!this.selection) return -1;
    const { a, b } = this.selection;
    return this.pairs.findIndex((p) => (p.a === a && p.b === b) || (p.a === b && p.b === a));
  }

  highlight() {
    const row = this.selectedRow();
    if (row >= 0) this.table.select(row);
    else if (this.table.active >= 0) {
      this.table.active = -1;
      this.table.table.removeAttribute('aria-activedescendant');
      this.table.render();
    }
  }

  show(row, open) {
    const { a, b } = this.pairs[row];
    this.selection = { a, b };
    this.showActions();
    this.onShow(a, b, open);
  }

  /** Select a pair chosen elsewhere. */
  select(a, b) {
    this.selection = { a, b };
    this.highlight();
    this.showActions();
  }

  /** Previous and next through the list, for the mirror plot; null off the list. */
  navigation() {
    if (this.selectedRow() < 0) return null;
    return {
      position: () => {
        const row = this.selectedRow();
        return row < 0 ? '' : `Pair ${formatCount(row + 1)} of ${formatCount(this.pairs.length)}`;
      },
      step: (delta) => {
        const row = this.selectedRow() + delta;
        if (row < 0 || row >= this.pairs.length) return;
        this.table.select(row);
        this.show(row, true);
      },
    };
  }

  annotationsChanged() {
    if (!this.analysis) return;
    this.table.render();
    if (this.selection) this.showActions();
  }

  showActions() {
    const { analysis, info } = this;
    const { a, b } = this.selection;
    const spectra = a === b ? [a] : [a, b];
    const button = (text, action) => {
      const element = h('button', { type: 'button', class: 'small' }, text);
      element.addEventListener('click', action);
      return element;
    };
    const buttons = [
      button('Mirror plot', () => this.onShow(a, b, true)),
      button('Zoom heatmap to pair', () => this.onZoom(a, b)),
    ];
    const lines = spectra.map((display) => {
      const i = analysis.permutation[display];
      const mz = info.precursorMz[i];
      const actions = [button('Show in Explore', () => bus.emit('show-spectrum', info.acquisition[i]))];
      if (analysis.level === 2 && mz > 0) actions.push(button('Precursor XIC', () => bus.emit('show-xic', mz)));
      const line = h('div', { class: 'compare-selected' },
        h('p', {}, spectrumText(analysis, info, display)),
        h('div', { class: 'button-group' }, ...actions));
      if (analysis.members[display] > 1) line.append(this.repeats(display));
      return line;
    });
    this.actions.replaceChildren(h('div', { class: 'button-group' }, ...buttons), ...lines);
  }

  /** The repeat scans merged into a display position, listed when opened. */
  repeats(display) {
    const { analysis, info } = this;
    const list = h('ul');
    const details = h('details', {}, h('summary', {}, `${formatCount(analysis.members[display])} repeat scans merged`), list);
    details.addEventListener('toggle', async () => {
      if (!details.open || list.childElementCount) return;
      try {
        const members = await this.engine.members(analysis, display);
        list.replaceChildren(...Array.from(members, (i) => {
          const show = h('button', { type: 'button', class: 'small' }, `Scan ${info.labels[i]}, ${info.rt[i].toFixed(2)} min`);
          show.addEventListener('click', () => bus.emit('show-spectrum', info.acquisition[i]));
          return h('li', {}, show);
        }));
      } catch (error) {
        if (this.analysis === analysis && error.name !== 'AbortError') this.onError(error);
      }
    });
    return details;
  }
}
