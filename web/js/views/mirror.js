// Mirror plot of two spectra with their matched peaks, in a drawer docked beside
// the views so that the heatmap, network and lists stay usable.
import { ADDUCTS, findAdduct } from '../adducts.js';
import { annotations, longLabel, shortLabel } from '../annotations.js';
import { bus } from '../bus.js';
import { usage } from '../telemetry.js';
import { AnaloguePanel } from './analogues.js';
import { drawStructure, loadStructures, siteOn } from './structure.js';
import { candidateOf, candidateText, loadRepeats } from './toppairs.js';
import {
  clamp, formatCount, formatPrecursor, h, matchedPeaks, metricLabel, niceStep, onThemeChange, PRINT, saveBlob, svg, theme,
} from './util.js';

/** Size of the saved figure; on screen the plot is laid out at its own pixel size. */
const WIDTH = 960;
const HEIGHT = 540;
/** Narrowest layout; a narrower drawer scales the plot down. */
const MIN_WIDTH = 320;
const LEFT = 52;
const RIGHT = 14;
const BOTTOM = 62;
const LEGEND = 300;
/** Height of a structure under the plot. */
const BELOW = 190;
const FONT = 'system-ui, sans-serif';
/** Ions whose fragments modsite.js can explain, with their polarity. */
const SITE_IONS = new Map([['[M+H]+', 1], ['[M\u2212H]\u2212', -1]]);
/** What a singly charged isotope peak is heavier by: 13C, 81Br, 37Cl, 13C2. */
const ISOTOPES = [1.00335, 1.99795, 1.99705, 2.00671];
const isIsotope = (delta) => ISOTOPES.some((shift) => Math.abs(delta - shift) < 0.005);

let ruler = null;

/** `content`, cut with an ellipsis to fit `width` pixels in bold 12 px. */
function fit(content, width) {
  ruler ??= document.createElement('canvas').getContext('2d');
  ruler.font = `bold 12px ${FONT}`;
  if (ruler.measureText(content).width <= width) return content;
  let end = content.length - 1;
  while (end > 1 && ruler.measureText(`${content.slice(0, end)}\u2026`).width > width) end--;
  return `${content.slice(0, end)}\u2026`;
}

/**
 * Self-contained SVG: presentation attributes only, so it renders anywhere. One
 * unit is one pixel at `width` x `height`, so text keeps its size at any width.
 * `titles` names the top and bottom spectrum. `shifts` tells whether the metric
 * can match shifted peaks. `drawCaption` is off on screen, where the drawer
 * shows the caption as text; `note` is a line under it. `structure` is the
 * `{smiles, formula, site}` of the bottom spectrum's compound, or nothing.
 */
function mirrorSvg(pair, level, titles, caption, pal, {
  shifts, structure, dark = false, width = WIDTH, height = HEIGHT, drawCaption = true, note = '',
}) {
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

  const text = (x, y, content, extra = {}) =>
    svg('text', { x, y, fill: pal.fg, 'font-size': 12, ...extra }, content);
  const line = (x1, y1, x2, y2, stroke, extra = {}) =>
    svg('line', { x1, y1, x2, y2, stroke, ...extra });
  const title = (y, content, room) => {
    const element = text(LEFT, y, fit(content, room), { 'font-weight': 'bold' });
    if (element.textContent !== content) element.append(svg('title', {}, content));
    return element;
  };

  const total = height + (structure?.smiles && width < 460 ? BELOW : 0);
  const root = svg('svg', {
    viewBox: `0 0 ${width} ${total}`, width, height: total,
    'font-family': FONT, role: 'img',
    'aria-label': `Mirror plot. ${titles[0]} above; ${titles[1]} below. ${caption}`,
  });
  root.append(svg('rect', { width, height: total, fill: pal.bg }));

  // The legend sits beside the top title, or on its own line where it would not fit.
  const beside = width >= 760;
  const room = width - LEFT - RIGHT;
  // The structure stands beside the library spectrum, or under the plot where there is no room.
  const side = structure?.smiles && width >= 460 ? Math.round(clamp(width * 0.34, 165, 260)) : 0;
  const full = room - side;
  root.append(
    title(16, titles[0], beside ? room - LEGEND - 8 : room),
    title(height - 10, titles[1], room));
  let row = 16;
  if (drawCaption) root.append(text(LEFT, row += 18, caption, { fill: pal.muted }));
  if (note) root.append(text(LEFT, row += 16, note, { fill: pal.muted, 'font-size': 11 }));
  // Legend: colour and marker shape both identify the match type.
  const marker = (x, y, kind) => (kind === 'shifted'
    ? svg('path', { d: `M${x} ${y - 4}l4 4l-4 4l-4-4z`, fill: pal.shifted })
    : svg('circle', { cx: x, cy: y, r: 3, fill: pal.direct }));
  const legend = beside ? width - RIGHT - LEGEND : LEFT + 4;
  const key = beside ? 16 : (row += 18);
  root.append(marker(legend, key - 4, 'direct'), text(legend + 8, key, shifts ? 'direct match' : 'match'));
  let next = legend + (shifts ? 105 : 65);
  if (shifts) {
    root.append(marker(next, key - 4, 'shifted'), text(next + 8, key, 'shifted match'));
    next += 105;
  }
  root.append(
    line(next, key - 4, next + 12, key - 4, pal.unmatched, { 'stroke-width': 2 }),
    text(next + 16, key, 'unmatched'));

  const top = row + 12;
  const middle = top + (height - top - BOTTOM) / 2;
  const reach = (height - top - BOTTOM) / 2 - 16;
  const X = (mz) => LEFT + ((mz - low) / (high - low)) * full;
  const axis = height - BOTTOM + 2;

  for (const percent of [-100, -50, 0, 50, 100]) {
    const y = middle - (percent / 100) * reach;
    root.append(line(LEFT - 4, y, LEFT, y, pal.border), text(LEFT - 8, y + 4, String(Math.abs(percent)), { 'text-anchor': 'end' }));
  }
  root.append(
    line(LEFT, middle - reach, LEFT, middle + reach, pal.border),
    line(LEFT, axis, LEFT + full, axis, pal.border),
    line(LEFT, middle, LEFT + full, middle, pal.border),
    text(12, middle, 'Relative intensity (%)', { 'text-anchor': 'middle', transform: `rotate(-90 12 ${middle})` }),
    text(LEFT + full / 2, height - 28, 'm/z', { 'text-anchor': 'middle', 'font-style': 'italic' }));
  const step = niceStep((high - low) / Math.max(2, full / 80));
  for (let mz = Math.ceil(low / step) * step; mz <= high; mz += step) {
    root.append(
      line(X(mz), axis, X(mz), axis + 4, pal.border),
      text(X(mz), axis + 16, String(Number(mz.toPrecision(10))), { 'text-anchor': 'middle', fill: pal.muted }));
  }

  const draw = (spectrum, side, direction) => {
    const kinds = new Map(matches.map((m) => [m[side], m.shifted ? 'shifted' : 'direct']));
    let base = 0;
    for (const value of spectrum.intensity) if (value > base) base = value;
    const length = (i) => (spectrum.intensity[i] / base) * reach;
    // Matched peaks are drawn last so they are not covered.
    const order = Array.from(spectrum.mz.keys()).sort((i, j) => kinds.has(i) - kinds.has(j));
    for (const i of order) {
      const x = X(spectrum.mz[i]);
      const tip = middle - direction * length(i);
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
      root.append(text(x, middle - direction * (length(i) + 7) + (direction < 0 ? 7 : 0), spectrum.mz[i].toFixed(3), { 'text-anchor': 'middle', 'font-size': 11 }));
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
  if (structure?.smiles) {
    const { site, formula } = structure;
    const place = side
      ? { x: LEFT + full + 12, y: middle + 4, width: side - 12, height: axis - middle - 24 }
      : { x: LEFT, y: height + 4, width: width - LEFT - RIGHT, height: BELOW - (site ? 37 : 24) };
    const drawing = drawStructure(structure.smiles, {
      ...place, color: pal.fg, dark, label: `Structure of the library compound ${formula}`, shade: site, shadeColor: pal.shifted,
    });
    if (drawing) root.append(drawing);
    const lines = drawing ? [formula, ...(site ? ['shaded: probable place of the difference'] : [])] : ['The structure cannot be drawn.'];
    lines.forEach((line, k) => root.append(text(place.x + place.width / 2, place.y + place.height + 14 + 13 * k, line, {
      'text-anchor': 'middle', fill: pal.muted, 'font-size': 11,
    })));
  }
  return root;
}

const precursorText = (spectrum) => `precursor m/z ${formatPrecursor(spectrum.precursorMz)}`;
/** Compound names can be far wider than the figure. */
const shorten = (name) => (name.length > 70 ? `${name.slice(0, 69)}\u2026` : name);
const signed = (value, digits) => `${value >= 0 ? '+' : '\u2212'}${Math.abs(value).toFixed(digits)}`;

/** A candidate for figure text: the name may be cut, the wording and mass difference not. */
const figureCandidate = (annotation) => shortLabel({ ...annotation, name: shorten(annotation.name) });

const chargeText = (charge, polarity) => (charge ? `${charge}${polarity < 0 ? '\u2212' : '+'}` : '?');

export class MirrorDialog {
  constructor({ engine, onError }) {
    this.engine = engine;
    this.onError = onError;
    this.sequence = 0;
    this.current = null;
    /** The run's scans, kept for the charge of library queries. */
    this.scans = null;
    /** Width of the plot's box when it was last drawn. */
    this.drawnWidth = 0;
    // The plot belongs to the tab it was opened from.
    this.tabWatch = new MutationObserver(([{ target }]) => {
      if (target.hidden) this.close();
    });

    const button = (text, label, action) => {
      const element = h('button', { type: 'button', class: 'small', 'aria-label': label }, text);
      element.addEventListener('click', action);
      return element;
    };
    this.title = h('h2', {}, 'Mirror plot');
    this.position = h('span', { class: 'help' });
    this.steps = h('div', { class: 'button-group', role: 'group', 'aria-label': 'Step through pairs', hidden: true },
      button('\u25c0 Previous', 'Previous pair', () => this.nav?.step(-1)),
      button('Next \u25b6', 'Next pair', () => this.nav?.step(1)));
    this.summary = h('p', { 'aria-live': 'polite' });
    this.facts = h('dl', { class: 'mirror-facts' });
    this.candidates = h('div', { class: 'mirror-candidates' });
    this.caveat = h('p', { class: 'help' });
    this.plot = h('div', { class: 'pair-plot' });
    this.save = button('Save as SVG', 'Save the mirror plot as SVG', () => this.saveSvg());
    this.explore = h('div', { class: 'button-group' });
    this.rows = h('tbody');
    this.analogues = new AnaloguePanel();
    const headings = ['m/z (top)', 'm/z (bottom)', 'Difference (Da)', 'Match type'];
    this.drawer = h('aside', { id: 'mirror-drawer', class: 'mirror-drawer', 'aria-label': 'Mirror plot', hidden: true },
      h('div', { class: 'mirror-bar' },
        h('div', { class: 'mirror-head' }, this.title, button('Close', 'Close the mirror plot', () => this.close())),
        h('div', { class: 'mirror-steps' }, this.steps, this.position)),
      this.summary, this.candidates, this.caveat, this.plot, this.facts,
      h('div', { class: 'toolbar' }, this.save, this.explore),
      this.analogues.element,
      h('details', {},
        h('summary', {}, 'Matched peaks'),
        h('div', { class: 'table-scroll' },
          h('table', {},
            h('thead', {}, h('tr', {}, ...headings.map((title) => h('th', { scope: 'col' }, title)))),
            this.rows))));
    document.body.append(this.drawer);
    new ResizeObserver(() => {
      if (this.current && this.plot.clientWidth !== this.drawnWidth) this.draw();
    }).observe(this.plot);
    onThemeChange(() => this.draw());

    document.addEventListener('keydown', (event) => {
      if (event.key === 'Escape' && this.isOpen && !event.defaultPrevented && !document.querySelector('dialog[open]')) this.close();
    });
    annotations.subscribe(() => {
      if (this.current) this.showCandidates();
    });
  }

  get isOpen() {
    return !this.drawer.hidden;
  }

  close() {
    this.sequence++;
    this.current = null;
    this.scans = null;
    this.tabWatch.disconnect();
    this.analogues.show(null);
    if (!this.isOpen) return;
    const focused = this.drawer.contains(document.activeElement);
    this.drawer.hidden = true;
    document.body.classList.remove('mirror-open', 'mirror-structure');
    if (focused && this.opener?.isConnected) this.opener.focus();
  }

  /**
   * Two spectra of an analysis; `i` and `j` are display positions. `nav`
   * ({position(), step(delta)}) steps through the list the pair came from.
   */
  open(analysis, i, j, nav = null) {
    const { level, metric, info, permutation } = analysis;
    const spectra = [i, j].map((display) => {
      const index = permutation[display];
      return { display, acquisition: info.acquisition[index], charge: info.charge[index], polarity: info.polarity[index] };
    });
    const title = (side, spectrum) => `${side}: Scan ${spectrum.label}, ${spectrum.rt.toFixed(2)} min`
      + (level === 2 ? `, ${precursorText(spectrum)}` : '');
    const fetch = async () => (await Promise.all([this.engine.pair(analysis, i, j), loadRepeats(this.engine, analysis)]))[0];
    return this.request('Mirror plot', nav, fetch, ({ a, b }) => {
      const facts = [['\u0394RT (bottom \u2212 top)', `${signed(b.rt - a.rt, 2)} min`]];
      if (level === 2) {
        const known = a.precursorMz > 0 && b.precursorMz > 0;
        const delta = b.precursorMz - a.precursorMz;
        facts.push(['\u0394 precursor m/z', known ? signed(delta, 4) : 'unknown']);
        const [first, second] = spectra;
        facts.push(['Charge (top, bottom)', `${chargeText(first.charge, first.polarity)}, ${chargeText(second.charge, second.polarity)}`]);
        if (known && first.charge > 1 && first.charge === second.charge) {
          facts.push(['\u0394 neutral mass', `${signed(delta * first.charge, 4)} Da`]);
        }
      }
      return {
        level,
        metric,
        facts,
        analysis,
        spectra,
        charged: spectra.some((s) => s.charge > 1),
        titles: [title('Top', a), title('Bottom', b)],
        name: `mirror_${a.label}_${b.label}`,
      };
    });
  }

  /**
   * The averaged spectra of two ions of the elution map, `i` and `j` in the
   * engine's list. `candidates()` gives the best library candidate of each, or null.
   */
  openIons({ i, j, ions, metric, candidates, nav }) {
    const title = (side, ion) => `${side}: m/z ${formatPrecursor(ion.precursorMz)}, ${ion.rtApex.toFixed(2)} min, `
      + (ion.scans.length === 1 ? '1 MS2 scan' : `average of ${formatCount(ion.scans.length)} MS2 scans`);
    return this.request('Mirror plot of two ions', nav, () => this.engine.elutionPair(i, j), () => {
      const [first, second] = ions;
      const delta = second.precursorMz - first.precursorMz;
      return {
        level: 2,
        metric,
        facts: [
          ['\u0394RT (bottom \u2212 top)', `${signed(second.rtApex - first.rtApex, 2)} min`],
          ['\u0394 precursor m/z', signed(delta, 4)],
          ['Charge (top, bottom)', `${chargeText(first.charge, first.polarity)}, ${chargeText(second.charge, second.polarity)}`],
          ...(first.charge > 1 && first.charge === second.charge
            ? [['\u0394 neutral mass', `${signed(delta * first.charge, 4)} Da`]] : []),
        ],
        spectra: [],
        candidates,
        explore: ions.map(({ bestScan }) => ({ acquisition: bestScan })),
        charged: ions.some(({ charge }) => charge > 1),
        titles: [title('Top', first), title('Bottom', second)],
        name: `mirror_mz${first.precursorMz.toFixed(4)}_mz${second.precursorMz.toFixed(4)}`,
      };
    });
  }

  /**
   * A query spectrum of the run against a library candidate, an annotation with
   * `libraryIndex` and `metric`, with its structure; `nav` as in `open`, through
   * the other candidates.
   */
  openMatch(queryIndex, annotation, nav = null) {
    const { libraryIndex, metric } = annotation;
    const fetch = async () => {
      const scans = (this.scans ??= this.engine.scans());
      const [pair, all] = await Promise.all([
        this.engine.libraryMatch(queryIndex, libraryIndex, metric), scans, loadStructures(),
      ]);
      return { ...pair, charge: all.charge[queryIndex], polarity: all.polarity[queryIndex] };
    };
    return this.request('Mirror plot: library candidate', nav, fetch, ({ a, b, matches, charge, polarity }) => {
      const facts = [['Query charge', chargeText(charge, polarity)]];
      if (a.precursorMz > 0 && b.precursorMz > 0) {
        const delta = a.precursorMz - b.precursorMz;
        facts.push(['\u0394 precursor m/z (query \u2212 library)', `${signed(delta, 4)} (${signed((delta / b.precursorMz) * 1e6, 1)} ppm)`]);
      } else {
        facts.push(['\u0394 precursor m/z', 'unknown']);
      }
      const analogue = annotation.analog && annotation.delta !== null;
      const ion = SITE_IONS.get(findAdduct(ADDUCTS, b.adduct)?.[0]);
      const isotope = analogue && charge < 2 && isIsotope(annotation.delta);
      // The place of the difference can be asked for a singly charged analogue of a protonated or deprotonated compound.
      const sited = Boolean(analogue && !isotope && b.smiles && ion && charge < 2);
      return {
        level: 2,
        metric,
        facts,
        spectra: [],
        candidate: `Candidate from the library, not an identification: ${b.label}`,
        structure: {
          smiles: b.smiles,
          formula: b.formula,
          analogue,
          isotope,
          sited,
          site: sited ? siteOn(b.smiles, matches.map((m) => ({ mz: b.mz[m.b], shifted: m.shifted })), ion, annotation.delta > 0) : null,
        },
        analogueQuery: b.smiles && a.precursorMz > 0 ? {
          scan: queryIndex, label: a.label, mz: a.precursorMz, charge, polarity,
          smiles: b.smiles, adduct: b.adduct, inchikey: b.inchikey, name: b.label,
        } : null,
        charged: charge > 1,
        titles: [
          `Query: scan ${a.label}, ${a.rt.toFixed(2)} min, ${precursorText(a)}`,
          `Library candidate: ${shorten(b.label)}, ${precursorText(b)}`,
        ],
        name: `match_${a.label}_${shorten(b.label)}`,
      };
    }, true);
  }

  async request(heading, nav, fetch, describe, wide = false) {
    const sequence = ++this.sequence;
    this.current = null;
    this.nav = nav;
    this.save.disabled = true;
    this.title.textContent = heading;
    this.steps.hidden = !nav;
    this.position.textContent = nav?.position() ?? '';
    // The plot shares its width with the structure.
    document.body.classList.toggle('mirror-structure', wide);
    if (!this.isOpen) {
      this.opener = document.activeElement;
      this.clearContent();
      this.drawer.hidden = false;
      document.body.classList.add('mirror-open');
    }
    this.tabWatch.disconnect();
    const panel = document.querySelector('.tab-panel:not([hidden])');
    if (panel) this.tabWatch.observe(panel, { attributes: true, attributeFilter: ['hidden'] });
    this.summary.textContent = 'Comparing spectra\u2026';
    try {
      const pair = await fetch();
      if (sequence !== this.sequence) return;
      this.show(pair, describe(pair));
    } catch (error) {
      if (sequence !== this.sequence) return;
      this.close();
      if (error.name !== 'AbortError') this.onError(error);
    }
  }

  clearContent() {
    this.facts.replaceChildren();
    this.candidates.replaceChildren();
    this.caveat.textContent = '';
    this.plot.replaceChildren();
    this.explore.replaceChildren();
    this.rows.replaceChildren();
  }

  show(pair, view) {
    const shifted = pair.matches.filter((m) => m.shifted).length;
    const shifts = view.metric.startsWith('modified-');
    let caption = `${metricLabel(view.metric)} ${pair.score.toFixed(4)}, ${matchedPeaks(pair.matched)}`;
    if (shifts) caption += ` (${formatCount(pair.matches.length - shifted)} direct, ${formatCount(shifted)} shifted)`;
    this.current = { pair, ...view, shifts, caption };
    this.save.disabled = false;
    this.summary.textContent = caption;
    this.facts.replaceChildren(...view.facts.flatMap(([term, value]) => [h('dt', {}, term), h('dd', {}, value)]));
    this.showCandidates();
    this.caveat.textContent = this.remarks(pair, view, shifted).join(' ');
    this.draw();
    this.analogues.show(view.analogueQuery ?? null);
    this.explore.replaceChildren(...(view.explore ?? view.spectra).map(({ acquisition }, k) => {
      const show = h('button', { type: 'button', class: 'small' }, `${k ? 'Bottom' : 'Top'} scan in Explore`);
      show.addEventListener('click', () => bus.emit('show-spectrum', acquisition));
      return show;
    }));
    const { a, b } = pair;
    this.rows.replaceChildren(...[...pair.matches].sort((m, n) => a.mz[m.a] - a.mz[n.a]).map((m) =>
      h('tr', {},
        h('td', {}, a.mz[m.a].toFixed(4)),
        h('td', {}, b.mz[m.b].toFixed(4)),
        h('td', {}, (a.mz[m.a] - b.mz[m.b]).toFixed(4)),
        h('td', {}, m.shifted ? 'shifted' : 'direct'))));
    usage.feature('mirror');
  }

  /** What the reader has to know to read this match. */
  remarks({ a, b, matched }, { analysis, spectra, metric, charged, structure }, shifted) {
    const remarks = [];
    const { minMatched } = analysis ?? {};
    if (matched < minMatched && spectra[0].display !== spectra[1].display) {
      remarks.push(`This pair has ${matchedPeaks(matched)}, below the minimum of ${formatCount(minMatched)}, so it counts as 0 in the comparison.`);
    }
    if (shifted) {
      remarks.push(`Diamonds mark peaks matched after a shift by the precursor m/z difference (${Math.abs(b.precursorMz - a.precursorMz).toFixed(4)}). `
        + 'Such fragments may contain the part in which the two ions differ.');
    }
    if (metric.startsWith('modified-') && charged) {
      remarks.push('Modified matching shifts fragments by the precursor m/z difference and ignores charge, so singly charged modified fragments of multiply charged precursors can be missed.');
    }
    if (structure) {
      if (!structure.smiles) remarks.push('The library gives no structure for this compound.');
      else if (structure.analogue) {
        remarks.push('The structure is that of the library compound. The ion in your run has another mass: it may be a related compound, or another adduct or a fragment of this one.');
        const { site } = structure;
        if (site) {
          remarks.push(`Shaded: where the two probably differ, if they differ in one place, judged from ${formatCount(site.shifted)} shifted and `
            + `${formatCount(site.unshifted)} unshifted fragments. In tests on known pairs the true place was in the shaded part in about 4 of 5.`);
        } else if (structure.isotope) {
          remarks.push('The mass difference is that of an isotope peak (13C, 37Cl or 81Br), so this may be the library compound itself.');
        } else if (structure.sited) {
          remarks.push('The matched fragments do not tell where the two differ.');
        }
      }
    }
    return remarks;
  }

  /** Lay the plot out for the width it has. */
  draw() {
    if (!this.current) return;
    const { pair, level, titles, caption, shifts, structure } = this.current;
    this.drawnWidth = this.plot.clientWidth;
    const width = Math.max(MIN_WIDTH, this.drawnWidth);
    const height = Math.round(clamp(width * 0.7, 360, 480));
    const dark = matchMedia('(prefers-color-scheme: dark)').matches;
    this.plot.replaceChildren(mirrorSvg(pair, level, titles, caption, theme(), {
      shifts, structure, dark, width, height, drawCaption: false,
    }));
  }

  showCandidates() {
    const { analysis, spectra, candidate, candidates } = this.current;
    const both = candidates ? candidates().map((annotation) => longLabel(annotation))
      : spectra.map(({ display }) => candidateText(analysis, display));
    const lines = candidate ? [candidate] : both.flatMap((text, k) => (text ? [`${k ? 'Bottom' : 'Top'}: ${text}`] : []));
    this.candidates.replaceChildren(...lines.map((line) => h('p', {}, line)));
  }

  async saveSvg() {
    if (!this.current) return;
    const { pair, level, titles, name, caption, shifts, analysis, spectra, candidates, structure } = this.current;
    const [top, bottom] = candidates ? candidates() : spectra.map(({ display }) => candidateOf(analysis, display)?.annotation);
    const lines = [titles[0], bottom ? `${titles[1]} \u00b7 ${figureCandidate(bottom)}` : titles[1]];
    const markup = new XMLSerializer().serializeToString(
      mirrorSvg(pair, level, lines, caption, PRINT, { shifts, structure, note: top ? `Top: ${figureCandidate(top)}` : '' }));
    usage.feature('export-figure');
    // Labels come from the files; keep the name to safe characters.
    try {
      await saveBlob(`${name.replace(/[^\w.-]+/g, '_')}.svg`, new Blob([markup], { type: 'image/svg+xml' }));
    } catch (error) {
      this.onError(error);
    }
  }
}
