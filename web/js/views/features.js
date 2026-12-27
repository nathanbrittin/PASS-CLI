// Features tab, "what is in my sample?": one row per precursor ion and
// chromatographic peak, with the best library candidate of its MS2 scans, the
// evidence for it and the scientist's verdict. A candidate is never an
// identification.
import { annotations, compoundKey, longLabel, shortLabel } from '../annotations.js';
import { assigned } from '../assigned.js';
import { bus } from '../bus.js';
import { featureKey, review } from '../review.js';
import { usage } from '../telemetry.js';
import { structureItem } from './analogues.js';
import { ascending, Plot } from './plot.js';
import { printRunReport } from './report.js';
import { CandidateList } from './candidates.js';
import { loadStructures } from './structure.js';
import { VirtualTable } from './table.js';
import {
  clamp, csvText, fileStem, formatCount, formatPolarity, h, saveCsv,
} from './util.js';

/** Largest gap, in minutes, between MS2 scans of one feature. */
const RT_WINDOW_MIN = 1;
/** MS2 scans listed in the evidence panel. */
const LISTED_SCANS = 100;
/** Library candidates listed there. */
const LISTED_CANDIDATES = 20;

const signOf = (polarity) => (polarity > 0 ? '+' : polarity < 0 ? '\u2212' : '');
const chargeText = ({ charge, polarity }) => `${charge || ''}${signOf(polarity)}` || '?';

const intensityText = (value) => (value >= 1e4 ? value.toExponential(2) : value.toFixed(0));
const apexText = ({ apexIntensity }) => (apexIntensity > 0 ? intensityText(apexIntensity) : 'not in MS1');

function foldText({ foldChange }) {
  if (foldChange === null) return '';
  if (foldChange === Infinity) return 'not in blank';
  return `${foldChange >= 100 ? foldChange.toFixed(0) : foldChange.toPrecision(3)}\u00d7`;
}

const STATUS_TEXT = { '': '', accepted: '\u2713 accepted', rejected: '\u2717 rejected' };

function statusText(mark) {
  const note = mark.note ? '\u270e note' : '';
  return [STATUS_TEXT[mark.status], note].filter(Boolean).join(' ');
}

/** Whether candidate `a` is better evidence than `b`: exact before analogue, then score, peaks and mass error. */
function better(a, b) {
  return (b.analog - a.analog || a.score - b.score || a.matched - b.matched
    || Math.abs(b.ppm ?? Infinity) - Math.abs(a.ppm ?? Infinity)) > 0;
}

const alternativesText = ({ annotation, others }) => [
  annotation?.alternatives ? `+${annotation.alternatives} close` : '',
  others.length ? 'scans differ' : '',
].filter(Boolean).join(', ');

/**
 * Table columns. `value` is what a column sorts by (null or '' sorts last),
 * `text` what a cell shows, `down` sorts largest first on the first click.
 */
const COLUMNS = [
  { title: 'Review', width: 16, text: (row) => statusText(review.get(row.key)), value: (row) => statusText(review.get(row.key)) },
  { title: 'Best candidate', width: 36, text: (row) => shortLabel(row.annotation), value: (row) => row.annotation?.name },
  { title: 'Precursor m/z', width: 15, text: (row) => row.feature.precursorMz.toFixed(4), value: (row) => row.feature.precursorMz },
  { title: 'z', width: 6, text: (row) => chargeText(row.feature), value: (row) => row.feature.charge || null },
  { title: 'RT (min)', width: 11, text: (row) => row.feature.rtApex.toFixed(2), value: (row) => row.feature.rtApex },
  { title: 'MS1 apex', width: 12, down: true, text: (row) => apexText(row.feature), value: (row) => row.feature.apexIntensity },
  { title: 'Over blank', width: 13, down: true, text: (row) => foldText(row.feature), value: (row) => row.feature.foldChange },
  { title: 'Score', width: 9, down: true, text: (row) => row.annotation?.score.toFixed(3) ?? '', value: (row) => row.annotation?.score },
  { title: 'Matched', width: 11, down: true, text: (row) => String(row.annotation?.matched ?? ''), value: (row) => row.annotation?.matched },
  {
    title: 'ppm', width: 8,
    text: (row) => row.annotation?.ppm?.toFixed(1) ?? '',
    value: (row) => (row.annotation?.ppm === null || !row.annotation ? null : Math.abs(row.annotation.ppm)),
  },
  { title: 'Alternatives', width: 22, down: true, text: alternativesText, value: (row) => row.annotation && row.annotation.alternatives + row.others.length },
  {
    title: 'Possible structures', width: 26, down: true,
    text: (row) => row.structures.map(({ name }) => name).join('; '), value: (row) => row.structures.length || null,
  },
  { title: 'Adduct', width: 12, text: (row) => row.annotation?.adduct ?? '', value: (row) => row.annotation?.adduct },
  { title: 'Formula', width: 14, text: (row) => row.annotation?.formula ?? '', value: (row) => row.annotation?.formula },
  { title: 'MS2 scans', width: 13, down: true, text: (row) => String(row.feature.scans.length), value: (row) => row.feature.scans.length },
];
const APEX_COLUMN = COLUMNS.findIndex(({ title }) => title === 'MS1 apex');

function compare(a, b) {
  return typeof a === 'string' ? a.localeCompare(b) : a - b;
}

/** The precursor's ion chromatogram with the times of its MS2 scans marked. */
class EvidencePlot extends Plot {
  render(painter, width, height, pal) {
    const axes = super.render(painter, width, height, pal);
    for (const { rt, best } of this.data.marks) {
      if (rt < this.x0 || rt > this.x1) continue;
      const x = axes.X(rt);
      painter.segments([x, axes.base, x, axes.base - (best ? 28 : 16)], pal.shifted, best ? 3 : 1.5);
    }
    return axes;
  }
}

const option = (value, text) => h('option', { value }, text);
const field = (id, label, control) => {
  control.id = id;
  return h('div', { class: 'field' }, h('label', { for: id }, label), control);
};
const button = (text, action, attributes = {}) => {
  const element = h('button', { type: 'button', class: 'small', ...attributes }, text);
  element.addEventListener('click', action);
  return element;
};
const facts = (rows) => rows.flatMap(([term, value]) => [h('dt', {}, term), h('dd', {}, value)]);

export class FeaturesView {
  constructor({ root, engine, mirror, onError }) {
    this.engine = engine;
    this.mirror = mirror;
    this.onError = onError;
    this.busy = false;
    /** Set while this view writes a review mark, so that the rows stay put. */
    this.marking = false;
    this.sort = { column: APEX_COLUMN, direction: -1 };
    /** Settles when the features of the current dataset are listed. */
    this.ready = null;

    root.append(this.build());
    this.clear();
    annotations.subscribe(() => this.rebuild());
    review.subscribe(() => this.marksChanged());
    assigned.subscribe(() => this.structuresChanged());
  }

  build() {
    this.show = h('select', {}, option('all', 'All features'), option('annotated', 'With a candidate'),
      option('structured', 'With possible structures'));
    this.status = h('select', {}, option('', 'Any'), option('unreviewed', 'Not reviewed'), option('accepted', 'Accepted'),
      option('rejected', 'Rejected'), option('noted', 'With a note'));
    this.minFold = h('input', { type: 'number', min: '0', step: 'any', inputmode: 'decimal' });
    this.text = h('input', { type: 'search', placeholder: 'name, formula, InChIKey, adduct, m/z, scan, note' });
    this.csv = button('Save all as CSV', () => this.export(), { class: '' });
    this.show.addEventListener('change', () => {
      this.showChosen = true;
      this.refresh();
    });
    for (const input of [this.status, this.minFold, this.text]) input.addEventListener('input', () => this.refresh());

    this.count = h('p', { class: 'help', 'aria-live': 'polite' });
    this.message = h('p', { class: 'features-message' });
    this.toAnnotate = button('Go to Annotate', () => {
      const tab = document.getElementById('tab-annotate');
      tab.click();
      tab.focus();
    });
    this.next = h('div', { class: 'notice warn features-next' }, this.message, this.toAnnotate);

    this.compoundTitle = h('summary', {});
    this.compoundRows = h('tbody');
    this.compoundList = h('details', { class: 'features-compounds' },
      this.compoundTitle,
      h('p', { class: 'help' },
        'Candidates sharing an InChIKey skeleton count as one compound. Analogue hits and rejected features are left out.'),
      h('div', { class: 'table-scroll' },
        h('table', {},
          h('thead', {}, h('tr', {}, ...['Candidate compound', 'Other names', 'Formula', 'Features', 'Accepted', 'Best score']
            .map((title) => h('th', { scope: 'col' }, title)))),
          this.compoundRows)));

    const container = h('div', { class: 'features-table' });
    this.table = new VirtualTable({
      container,
      label: 'Features of the run with their best library candidates',
      columns: COLUMNS.map(({ title, width, text }) => ({ title, width, value: text })),
      onActivate: (row) => this.select(row),
    });
    this.headings = [...this.table.table.tHead.rows[0].cells];
    this.headings.forEach((cell, column) => {
      const sorter = button(COLUMNS[column].title, () => this.sortBy(column), { class: 'features-sort' });
      // The table's own Enter and space would open the selected row instead.
      sorter.addEventListener('keydown', (event) => event.stopPropagation());
      cell.replaceChildren(sorter);
    });

    this.split = h('div', { class: 'features-split' }, container, this.buildEvidence());
    return h('div', { class: 'features' },
      h('div', { class: 'toolbar' },
        field('features-show', 'Show', this.show),
        field('features-status', 'Review', this.status),
        field('features-fold', 'Min. fold over blank', this.minFold),
        field('features-filter', 'Filter', this.text),
        this.csv),
      this.count,
      this.next,
      this.compoundList,
      this.split);
  }

  buildEvidence() {
    this.title = h('h3', {});
    this.candidate = h('p', { class: 'candidate' });
    this.caveat = h('p', { class: 'help' });
    this.facts = h('dl', { class: 'features-facts' });
    this.candidatesHint = h('p', { class: 'help' }, 'Library candidates of its MS2 scans, each compound once. Click one for its mirror plot and structure.');
    this.best = button('Open best MS2', () => bus.emit('show-spectrum', this.current.feature.bestScan));
    this.xicButton = button('XIC in Explore', () => bus.emit('show-xic', this.current.feature.precursorMz));
    this.candidates = new CandidateList({ mirror: this.mirror });
    this.structuresHint = h('p', { class: 'help' }, 'Possible structures you chose from PubChem. Their mass fits; they were not compared with the spectrum.');
    this.structures = h('ol', { class: 'analogue-list' });

    this.accept = button('Accept', () => this.toggleStatus('accepted'), { 'aria-pressed': 'false' });
    this.reject = button('Reject', () => this.toggleStatus('rejected'), { 'aria-pressed': 'false' });
    this.note = h('textarea', { rows: '2' });
    this.note.addEventListener('input', () => this.mark({ note: this.note.value }));

    const canvas = h('canvas', {
      class: 'plot', tabindex: '0', role: 'application', 'aria-label': 'Ion chromatogram of the precursor',
    });
    this.readout = h('p', { class: 'readout' });
    const live = h('p', { class: 'sr-only', 'aria-live': 'polite' });
    this.plot = new EvidencePlot({
      canvas,
      readout: this.readout,
      live,
      describe: (i) => {
        const [{ x, y }] = this.plot.data.series;
        return `${x[i].toFixed(3)} min, intensity ${intensityText(y[i])}`;
      },
      onSelect: (i) => bus.emit('show-spectrum', this.plot.data.index[i]),
    });
    this.scanTitle = h('summary', {});
    this.scanList = h('ul', { class: 'features-scans' });

    this.evidence = h('section', { class: 'features-evidence', 'aria-label': 'Evidence for the selected feature', hidden: true },
      h('div', { class: 'features-head' },
        this.title,
        h('div', { class: 'button-group' },
          button('\u25c0 Previous', () => this.step(-1), { 'aria-label': 'Previous feature' }),
          button('Next \u25b6', () => this.step(1), { 'aria-label': 'Next feature' }),
          button('Close', () => this.closeEvidence()))),
      this.candidate,
      this.caveat,
      h('div', { class: 'button-group features-review', role: 'group', 'aria-label': 'Your verdict' }, this.accept, this.reject),
      field('features-note', 'Note', this.note),
      this.candidatesHint,
      this.candidates.element,
      this.structuresHint,
      this.structures,
      h('div', { class: 'button-group features-open' }, this.best, this.xicButton),
      canvas,
      this.readout,
      live,
      h('p', { class: 'help' },
        'MS1 ion chromatogram of the precursor. Marks on the axis are its MS2 scans, the tall one the most intense. '
        + 'Click the trace to open that MS1 spectrum.'),
      this.facts,
      h('details', {}, this.scanTitle, this.scanList));
    return this.evidence;
  }

  /** List the features of a newly loaded run. */
  setDataset(dataset) {
    this.clear();
    this.dataset = dataset;
    this.message.textContent = 'Grouping MS2 scans into features\u2026';
    this.toAnnotate.hidden = true;
    this.next.hidden = false;
    this.ready = this.extract(dataset);
    return this.ready;
  }

  async extract(dataset) {
    let found;
    try {
      found = await Promise.all([this.engine.features({ rtWindow: RT_WINDOW_MIN }), this.engine.scans()]);
    } catch (error) {
      if (this.dataset === dataset) this.message.textContent = 'The feature table could not be built.';
      throw error;
    }
    if (this.dataset !== dataset) return;
    const [{ features }, scans] = found;
    this.features = features;
    this.scans = scans;
    this.rebuild();
  }

  clear() {
    this.dataset = null;
    this.features = null;
    this.scans = null;
    this.rows = [];
    this.shown = [];
    /** Whether the user chose what to show; until then candidates decide. */
    this.showChosen = false;
    this.show.value = 'all';
    this.status.value = '';
    this.minFold.value = '';
    this.text.value = '';
    this.closeEvidence();
    this.table.setRows([]);
    this.count.textContent = '';
    this.next.hidden = true;
    this.compoundList.hidden = true;
    this.compoundRows.replaceChildren();
    this.updateControls();
  }

  setBusy(busy) {
    this.busy = busy;
    this.updateControls();
  }

  updateControls() {
    this.csv.disabled = this.busy || !this.rows.length;
  }

  /** A row per feature, with the best candidate across its MS2 scans. */
  describeRow(feature) {
    let annotation;
    let scan = feature.bestScan;
    const names = new Map();
    for (const index of feature.scans) {
      const other = annotations.get(index);
      if (!other) continue;
      names.set(compoundKey(other), other.name);
      if (!annotation || better(other, annotation)) {
        annotation = other;
        scan = index;
      }
    }
    if (annotation) names.delete(compoundKey(annotation));
    /** `others`: candidates of other scans that are a different compound. */
    return {
      feature, key: featureKey(feature), annotation, scan, others: [...names.values()], structures: assigned.of(feature.scans),
    };
  }

  /** The candidates of all MS2 scans of a feature: each compound once, at its best, the row's own first. */
  candidatesOf({ feature }) {
    const best = new Map();
    for (const scan of feature.scans) {
      for (const annotation of annotations.get(scan)?.candidates ?? []) {
        const key = compoundKey(annotation);
        if (!best.has(key) || better(annotation, best.get(key).annotation)) best.set(key, { annotation, scan });
      }
    }
    return [...best.values()]
      .sort((a, b) => (better(a.annotation, b.annotation) ? -1 : better(b.annotation, a.annotation) ? 1 : 0))
      .slice(0, LISTED_CANDIDATES)
      .map((entry) => ({ ...entry, note: `scan ${this.scans.scan[entry.scan]}` }));
  }

  /** The features or their candidates changed. */
  rebuild() {
    if (!this.features) return;
    this.rows = this.features.map((feature) => this.describeRow(feature));
    // Before refreshing, which keeps the selected row by identity.
    if (this.current) this.current = this.rows[this.current.feature.id];
    if (!this.showChosen) this.show.value = this.rows.some((row) => row.annotation) ? 'annotated' : 'all';
    const blank = this.features.some((feature) => feature.blankIntensity !== null);
    this.minFold.disabled = !blank;
    this.minFold.title = blank
      ? ''
      : this.dataset?.blankName
        ? `The blank "${this.dataset.blankName}" has no MS1 spectra comparable with these features.`
        : 'Choose a blank run on the Data tab and read the file again to compare with it.';
    this.refresh();
    if (this.current) this.fillEvidence();
    this.updateControls();
  }

  matches(row, filter) {
    const { feature, annotation } = row;
    if (filter.annotated && !annotation) return false;
    if (filter.structured && !row.structures.length) return false;
    const mark = review.get(row.key);
    if (filter.status === 'unreviewed' && mark.status) return false;
    if (filter.status === 'noted' && !mark.note) return false;
    if ((filter.status === 'accepted' || filter.status === 'rejected') && mark.status !== filter.status) return false;
    if (filter.fold > 0 && !(feature.foldChange >= filter.fold)) return false;
    if (!filter.text) return true;
    if (feature.scans.some((index) => String(this.scans.scan[index]) === filter.text)) return true;
    return [
      annotation?.name, ...row.others, annotation?.formula, annotation?.inchikey, annotation?.adduct,
      annotation?.accession, feature.precursorMz.toFixed(4), mark.note, ...row.structures.map(({ name }) => name),
    ].some((value) => value?.toLowerCase().includes(filter.text));
  }

  filter() {
    return {
      annotated: this.show.value === 'annotated',
      structured: this.show.value === 'structured',
      status: this.status.value,
      fold: this.minFold.disabled ? 0 : Number(this.minFold.value) || 0,
      text: this.text.value.trim().toLowerCase(),
    };
  }

  sortBy(column) {
    const same = this.sort.column === column;
    this.sort = { column, direction: same ? -this.sort.direction : COLUMNS[column].down ? -1 : 1 };
    this.refresh();
  }

  /** Filter and sort the rows, keeping the selection. */
  refresh() {
    if (!this.features) return;
    const { column, direction } = this.sort;
    const filter = this.filter();
    const missing = (value) => value === null || value === undefined || value === '';
    this.shown = this.rows
      .filter((row) => this.matches(row, filter))
      .map((row) => [COLUMNS[column].value(row), row])
      .sort(([a, x], [b, y]) => (missing(a) || missing(b)
        ? missing(a) - missing(b)
        : direction * compare(a, b)) || x.feature.id - y.feature.id)
      .map(([, row]) => row);
    this.headings.forEach((cell, i) => {
      if (i === column) cell.setAttribute('aria-sort', direction > 0 ? 'ascending' : 'descending');
      else cell.removeAttribute('aria-sort');
    });
    this.table.setRows(this.shown);
    const at = this.shown.indexOf(this.current);
    if (at >= 0) this.table.select(at);
    this.summarize();
  }

  /** Candidate compounds over the features that were not rejected. */
  compounds() {
    const groups = new Map();
    for (const row of this.rows) {
      const { annotation } = row;
      const { status } = review.get(row.key);
      if (!annotation || annotation.analog || status === 'rejected') continue;
      const key = compoundKey(annotation);
      let group = groups.get(key);
      if (!group) groups.set(key, group = { key, best: annotation, names: new Set(), features: 0, accepted: 0 });
      if (annotation.score > group.best.score) group.best = annotation;
      group.names.add(annotation.name);
      group.features++;
      if (status === 'accepted') group.accepted++;
    }
    return [...groups.values()]
      .map((group) => ({
        ...group,
        name: group.best.name,
        synonyms: [...group.names].filter((name) => name !== group.best.name).join('; '),
      }))
      .sort((a, b) => b.features - a.features || a.name.localeCompare(b.name));
  }

  /** Counts over every feature, as shown above the table and in the report. */
  totals(compounds) {
    let annotated = 0;
    let analogues = 0;
    let accepted = 0;
    let rejected = 0;
    let structured = 0;
    for (const row of this.rows) {
      if (row.annotation) annotated++;
      if (row.annotation?.analog) analogues++;
      const { status } = review.get(row.key);
      if (status === 'accepted') accepted++;
      if (status === 'rejected') rejected++;
      if (row.structures.length) structured++;
    }
    const parts = [
      `${formatCount(this.rows.length)} features`,
      `${formatCount(annotated)} with a candidate${analogues ? ` (${formatCount(analogues)} of them analogues)` : ''}`,
      `${formatCount(compounds.length)} distinct candidate compounds`,
    ];
    if (structured) parts.push(`${formatCount(structured)} with possible structures`);
    if (accepted || rejected) parts.push(`${formatCount(accepted)} accepted, ${formatCount(rejected)} rejected`);
    return { annotated, text: parts.join(' \u00b7 ') };
  }

  summarize() {
    const compounds = this.compounds();
    const { annotated, text } = this.totals(compounds);
    this.count.textContent = `${text} \u00b7 ${formatCount(this.shown.length)} listed`;

    let message = '';
    if (!this.rows.length) {
      message = 'No MS2 scan of this run has a precursor m/z, so there are no features.';
    } else if (!annotated) {
      message = annotations.size
        ? 'No library candidate belongs to a feature. Try a lower minimum score or another library on the Annotate tab.'
        : 'No library candidates yet. Open the Annotate tab, load a library and search; the candidates then appear here. '
          + 'Until then the features are listed without names.';
    } else if (!this.shown.length) {
      message = 'No feature passes these filters.';
    }
    this.message.textContent = message;
    this.toAnnotate.hidden = Boolean(annotated) || !this.rows.length;
    this.next.hidden = !message;

    this.compoundList.hidden = !compounds.length;
    this.compoundTitle.textContent = `Candidate compounds (${formatCount(compounds.length)})`;
    this.compoundRows.replaceChildren(...compounds.map((group) => {
      const only = button(group.name, () => {
        this.text.value = group.key;
        this.showChosen = true;
        this.show.value = 'annotated';
        this.refresh();
      }, { title: 'List the features of this compound' });
      return h('tr', {},
        h('td', {}, only),
        h('td', {}, group.synonyms),
        h('td', {}, group.best.formula ?? ''),
        h('td', {}, formatCount(group.features)),
        h('td', {}, formatCount(group.accepted)),
        h('td', {}, group.best.score.toFixed(3)));
    }));
  }

  /** Show the evidence of one row. */
  select(row) {
    this.current = row;
    this.evidence.hidden = false;
    this.split.classList.add('has-evidence');
    this.evidence.scrollTop = 0;
    this.fillEvidence();
    this.showChromatogram(row.feature);
  }

  step(delta) {
    if (!this.shown.length) return;
    const at = this.shown.indexOf(this.current);
    const next = at < 0 ? 0 : clamp(at + delta, 0, this.shown.length - 1);
    this.table.select(next);
    if (this.shown[next] !== this.current) this.select(this.shown[next]);
  }

  closeEvidence() {
    this.current = null;
    this.chromatogram = null;
    this.evidence.hidden = true;
    this.split.classList.remove('has-evidence');
    this.plot.setData(null);
  }

  /** Everything of the evidence panel but the chromatogram. */
  fillEvidence() {
    const { feature, annotation, others } = this.current;
    const { scan, rt, tic } = this.scans;
    this.title.textContent = `m/z ${feature.precursorMz.toFixed(4)} (${chargeText(feature)}), ${feature.rtApex.toFixed(2)} min`;
    this.candidate.textContent = annotation ? longLabel(annotation) : 'No library candidate for this ion.';
    this.caveat.textContent = [
      annotation ? 'A candidate is a spectral match, not an identification.' : '',
      others.length ? `Other MS2 scans of this feature suggest: ${others.join('; ')}.` : '',
      annotation && !annotation.candidates ? 'Search the library again to list the candidates and see their mirror plots and structures.' : '',
    ].filter(Boolean).join(' ');
    const found = this.candidatesOf(this.current);
    this.candidates.show(found);
    this.candidatesHint.hidden = !found.length;

    const rows = [
      ['Precursor m/z', feature.precursorMz.toFixed(4)],
      ['Charge', feature.charge ? String(feature.charge) : 'unknown'],
      ['Polarity', formatPolarity(feature.polarity)],
      ['Apex retention time', `${feature.rtApex.toFixed(2)} min`],
      ['MS1 apex intensity', apexText(feature)],
    ];
    if (feature.blankIntensity !== null) {
      rows.push(['Blank intensity', intensityText(feature.blankIntensity)], ['Fold over blank', foldText(feature) || 'unknown']);
    }
    if (annotation) {
      if (annotation.formula) rows.push(['Formula', annotation.formula]);
      if (annotation.inchikey) rows.push(['InChIKey', annotation.inchikey]);
      if (annotation.accession) rows.push(['Library accession', annotation.accession]);
    }
    this.facts.replaceChildren(...facts(rows));

    this.scanTitle.textContent = `MS2 scans (${formatCount(feature.scans.length)})`;
    const items = Array.from(feature.scans.subarray(0, LISTED_SCANS), (index) => {
      const label = `Scan ${scan[index]}, ${rt[index].toFixed(2)} min, TIC ${intensityText(tic[index])}`;
      const other = annotations.get(index);
      return h('li', {},
        button(label, () => bus.emit('show-spectrum', index)),
        other ? ` ${shortLabel(other)}, score ${other.score.toFixed(2)}` : '');
    });
    if (feature.scans.length > LISTED_SCANS) {
      items.push(h('li', {}, `and ${formatCount(feature.scans.length - LISTED_SCANS)} more`));
    }
    this.scanList.replaceChildren(...items);
    this.fillStructures();
    this.updateReview();
  }

  /** The possible structures of the feature, each to be taken off again. */
  async fillStructures() {
    const { current } = this;
    this.structuresHint.hidden = !current?.structures.length;
    if (current?.structures.length) await loadStructures();
    if (current !== this.current) return;
    this.structures.replaceChildren(...(current?.structures ?? []).map((structure) => {
      const { cid, name, formula, adduct, ppm, similarity, basis } = structure;
      return structureItem(structure,
        [formula, adduct, `${ppm.toFixed(1)} ppm`, `similarity ${similarity.toFixed(2)} to ${basis}`],
        button('Remove', () => assigned.remove(current.feature.scans, cid), { 'aria-label': `Remove ${name}` }));
    }));
  }

  /** Structures were chosen or removed. The candidate list stays as it is: the mirror plot steps through it. */
  structuresChanged() {
    if (!this.features) return;
    for (const row of this.rows) row.structures = assigned.of(row.feature.scans);
    this.refresh();
    if (this.current) this.fillStructures();
  }

  updateReview() {
    if (!this.current) return;
    const mark = review.get(this.current.key);
    this.accept.setAttribute('aria-pressed', String(mark.status === 'accepted'));
    this.reject.setAttribute('aria-pressed', String(mark.status === 'rejected'));
    // Writing the same text back would move the caret.
    if (this.note.value !== mark.note) this.note.value = mark.note;
  }

  mark(change) {
    const { key } = this.current;
    this.marking = true;
    review.set(key, { ...review.get(key), ...change });
    this.marking = false;
  }

  toggleStatus(status) {
    this.mark({ status: review.get(this.current.key).status === status ? '' : status });
  }

  /** A mark made here leaves the rows where they are; marks replaced from outside filter them again. */
  marksChanged() {
    if (!this.features) return;
    if (this.marking) {
      this.table.render();
      this.summarize();
    } else {
      this.refresh();
    }
    this.updateReview();
  }

  async showChromatogram(feature) {
    // Kept as the token of this request: a later selection replaces it.
    const request = (this.chromatogram = { feature });
    this.plot.setData(null);
    this.readout.textContent = 'Extracting the ion chromatogram\u2026';
    const { dataset } = this;
    const { da, ppm } = dataset.params.ms1.tolerance;
    let xic;
    try {
      xic = await this.engine.xic({
        mz: feature.precursorMz, da, ppm, polarity: dataset.run.polarity === 'mixed' ? feature.polarity : 0,
      });
    } catch (error) {
      if (this.chromatogram !== request || error.name === 'AbortError') return;
      this.readout.textContent = '';
      this.onError(error);
      return;
    }
    if (this.chromatogram !== request) return;
    if (!xic.rt.length) {
      this.readout.textContent = 'There are no MS1 spectra to draw an ion chromatogram from.';
      return;
    }
    const { x, y } = ascending(xic.rt, xic.intensity);
    const marks = Array.from(feature.scans, (index) => ({ rt: this.scans.rt[index], best: index === feature.bestScan }));
    this.plot.idle = 'Point at the trace to read intensities.';
    this.plot.setData({
      series: [{ x, y, label: `m/z ${feature.precursorMz.toFixed(4)}` }],
      index: ascending(xic.rt, xic.index).y,
      marks,
      mode: 'line',
      xTitle: 'Retention time (min)',
      yTitle: 'Intensity',
      minSpan: 0.05,
    });
    let from = feature.rtApex;
    let to = feature.rtApex;
    for (const { rt } of marks) {
      from = Math.min(from, rt);
      to = Math.max(to, rt);
    }
    this.plot.setView(from - RT_WINDOW_MIN, to + RT_WINDOW_MIN);
  }

  /** Every feature with every column, unaffected by the filters. */
  async export() {
    if (!this.rows.length) return;
    const header = 'feature,review,note,precursor_mz,charge,polarity,rt_apex_min,ms1_apex_intensity,blank_intensity,'
      + 'fold_change_over_blank,ms2_scan_count,best_ms2_scan,ms2_scans,match_type,candidate_name,candidate_scan,score,'
      + 'reverse_score,matched,ppm_error,delta_mz,close_alternatives,adduct,formula,inchikey,accession,library,metric,'
      + 'other_candidates,possible_structures,possible_structure_cids,possible_structure_smiles';
    const { rows, scans, dataset } = this;
    try {
      await saveCsv(`${fileStem(dataset.fileName)}_features.csv`, header, rows.length, (i) => {
        const { feature, key, annotation: a, scan, others, structures } = rows[i];
        const mark = review.get(key);
        const fold = feature.foldChange === Infinity ? 'inf' : feature.foldChange?.toPrecision(5) ?? '';
        return [
          feature.id + 1, mark.status, csvText(mark.note), feature.precursorMz.toFixed(4), feature.charge || '',
          formatPolarity(feature.polarity), feature.rtApex.toFixed(4), feature.apexIntensity,
          feature.blankIntensity ?? '', fold, feature.scans.length, scans.scan[feature.bestScan],
          Array.from(feature.scans, (index) => scans.scan[index]).join(' '),
          a ? (a.analog ? 'analogue' : 'candidate') : '', csvText(a?.name ?? ''), a ? scans.scan[scan] : '',
          a?.score.toFixed(4) ?? '', a?.reverseScore?.toFixed(4) ?? '', a?.matched ?? '', a?.ppm?.toFixed(2) ?? '',
          a?.delta?.toFixed(4) ?? '', a?.alternatives ?? '', csvText(a?.adduct ?? ''), csvText(a?.formula ?? ''),
          csvText(a?.inchikey ?? ''), csvText(a?.accession ?? ''), csvText(a?.library ?? ''), a?.metric ?? '',
          csvText(others.join('; ')), csvText(structures.map(({ name }) => name).join('; ')),
          structures.map(({ cid }) => cid).join(' '), csvText(structures.map(({ smiles }) => smiles).join(' ')),
        ].join(',');
      });
    } catch (error) {
      if (error.name !== 'AbortError') this.onError(error);
    }
  }

  /**
   * Print the run, its settings, the candidate compounds and the features as
   * listed. `provenance` is that of LibraryView, if the caller has it.
   */
  async printReport(provenance = null) {
    // A failure to list the features was reported when it happened.
    await this.ready?.catch(() => {});
    if (!this.features) {
      this.onError(new Error('There is no feature table to report yet.'));
      return;
    }
    const filter = this.filter();
    const filters = [
      filter.annotated ? 'with a candidate' : '',
      filter.status ? `review: ${this.status.selectedOptions[0].textContent.toLowerCase()}` : '',
      filter.fold > 0 ? `at least ${filter.fold}\u00d7 over the blank` : '',
      filter.text ? `matching \u201c${filter.text}\u201d` : '',
    ].filter(Boolean);

    // Libraries named by the candidates themselves, which a restored session also has.
    const libraries = new Map();
    for (let index = 0; index < this.scans.level.length; index++) {
      const a = annotations.get(index);
      if (!a) continue;
      const name = a.metric ? `${a.library} (${a.metric})` : a.library;
      libraries.set(name, (libraries.get(name) ?? 0) + 1);
    }

    const compounds = this.compounds();
    const columns = COLUMNS.filter(({ title }) => title !== 'Review');
    printRunReport({
      dataset: this.dataset,
      rtWindow: RT_WINDOW_MIN,
      provenance,
      libraries: [...libraries],
      totals: this.totals(compounds).text,
      compounds: {
        header: ['Candidate compound', 'Other names', 'Formula', 'InChIKey', 'Features', 'Accepted', 'Best score'],
        rows: compounds.map((group) => [
          group.name, group.synonyms, group.best.formula ?? '', group.best.inchikey ?? '',
          String(group.features), String(group.accepted), group.best.score.toFixed(3),
        ]),
      },
      features: {
        listing: `${formatCount(this.shown.length)} of ${formatCount(this.rows.length)} features`
          + `${filters.length ? `, ${filters.join(', ')}` : ''}.`,
        header: [...columns.map(({ title }) => title), 'Review', 'Note'],
        rows: this.shown.map((row) => {
          const mark = review.get(row.key);
          return [...columns.map(({ text }) => text(row)), mark.status, mark.note];
        }),
      },
    });
  }
}
