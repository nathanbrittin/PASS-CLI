// Part of the mirror plot of a library match: compounds in PubChem that have the
// mass of the ion in the run and resemble the library compound, to be kept as
// possible structures of it. Nothing is sent before the user agrees.
import { ADDUCTS, findAdduct, MORE_ADDUCTS } from '../adducts.js';
import { compoundKey } from '../annotations.js';
import { assigned } from '../assigned.js';
import { compoundPage, RECORD_LIMIT, similarOfMass } from '../pubchem.js';
import { drawStructure, similarityTo } from './structure.js';
import { check, confirmAction, formatCount, h, onThemeChange, svg } from './util.js';

/** Compounds shown before the rest is asked for. */
const SHOWN = 20;
const PICTURE = { width: 150, height: 100 };

let agreed = false;

/** A list item for a `Structure` of assigned.js: picture, link, `facts` and a control. */
export function structureItem(structure, facts, control) {
  const { cid, name, smiles } = structure;
  const dark = matchMedia('(prefers-color-scheme: dark)').matches;
  const picture = svg('svg', { ...PICTURE, viewBox: `0 0 ${PICTURE.width} ${PICTURE.height}`, class: 'analogue-picture' });
  const drawing = drawStructure(smiles, { x: 0, y: 0, ...PICTURE, color: 'currentColor', dark, label: `Structure of ${name}` });
  if (drawing) picture.append(drawing);
  return h('li', {}, picture, h('div', {},
    h('a', { href: compoundPage(cid), rel: 'noopener noreferrer', target: '_blank' }, name),
    h('p', { class: 'help' }, facts.filter(Boolean).join(' \u00b7 ')),
    control));
}

export class AnaloguePanel {
  constructor() {
    /** The search under way. */
    this.running = null;
    this.query = null;
    this.found = [];
    this.adduct = h('select');
    this.ppm = h('input', { type: 'number', min: '0.1', max: '100', step: 'any', value: '10', required: true });
    this.similarity = h('select', {}, ...[95, 90, 80, 70, 60].map((value) =>
      h('option', { value: String(value), selected: value === 80 }, `${value}%`)));
    this.submit = h('button', { type: 'submit', class: 'small primary' }, 'Search PubChem');
    this.form = h('form', { class: 'analogue-form' },
      h('label', {}, 'Ion in your run', this.adduct),
      h('label', {}, 'Tolerance (ppm)', this.ppm),
      h('label', {}, 'Similarity at least', this.similarity),
      this.submit);
    this.form.addEventListener('submit', (event) => {
      event.preventDefault();
      this.search();
    });
    this.kept = h('p', { class: 'help', 'aria-live': 'polite' });
    this.status = h('p', { class: 'help', role: 'status' });
    this.list = h('ol', { class: 'analogue-list' });
    this.more = h('button', { type: 'button', class: 'small', hidden: true });
    this.more.addEventListener('click', () => this.render(this.found.length));
    this.element = h('details', { class: 'analogues', hidden: true },
      h('summary', {}, 'Similar compounds in PubChem'),
      h('p', { class: 'help' },
        'Finds known compounds that have the mass of your ion and a structure like the library compound. '
        + 'Sends the structure of the library compound and a mass range to PubChem (NIH, USA), nothing else from your file.'),
      this.form, this.kept, this.status, this.list, this.more);
    onThemeChange(() => this.render(this.list.childElementCount));
    assigned.subscribe(() => this.showKept());
  }

  /**
   * `query` is `{scan, label, mz, charge, polarity, smiles, adduct, inchikey, name}`:
   * the ion of the run, its MS2 scan by place and number, and the library
   * compound it matched. Null hides the panel.
   */
  show(query) {
    this.running?.abort();
    this.running = null;
    this.query = query;
    this.found = [];
    this.render(0);
    this.showKept();
    this.submit.disabled = false;
    this.status.textContent = '';
    this.element.hidden = !query;
    if (!query) return;
    const mode = query.polarity < 0 ? 'negative' : query.polarity > 0 ? 'positive' : null;
    this.adducts = [...ADDUCTS, ...MORE_ADDUCTS].filter((entry) => !mode || entry[2] === mode);
    const known = findAdduct(this.adducts, query.adduct);
    const fits = (entry) => !query.charge || entry[3] === query.charge;
    const chosen = known && fits(known) ? known : this.adducts.find(fits) ?? this.adducts[0];
    this.adduct.replaceChildren(...this.adducts.map((entry, k) =>
      h('option', { value: String(k), selected: entry === chosen }, entry[0])));
    if (query.adduct && chosen !== known) {
      this.status.textContent = `The library ion is ${query.adduct}. Check which ion yours is before searching.`;
    }
  }

  async search() {
    const { query } = this;
    const [name, shift, , charge] = this.adducts[Number(this.adduct.value)];
    const mass = query.mz * charge - shift;
    const tolerance = query.mz * charge * Number(this.ppm.value) * 1e-6;
    if (!(mass - tolerance > 0)) {
      this.status.textContent = `The ion is too light for ${name}.`;
      return;
    }
    if (!agreed) {
      agreed = await confirmAction(
        `The structure of the library compound (${query.name}) and the mass range ${(mass - tolerance).toFixed(4)} to ${(mass + tolerance).toFixed(4)} Da `
        + 'will be sent to PubChem, a public service of the US National Institutes of Health, which also sees your internet address. '
        + 'If the compound or the mass is confidential, do not continue. Later searches during this visit will not ask again.',
        'Search PubChem?');
      if (!agreed || query !== this.query) return;
    }
    const running = new AbortController();
    this.running = running;
    this.submit.disabled = true;
    this.found = [];
    this.render(0);
    this.status.textContent = 'Searching PubChem\u2026';
    try {
      const { total, records } = await similarOfMass({
        smiles: query.smiles, low: mass - tolerance, high: mass + tolerance, similarity: Number(this.similarity.value), signal: running.signal,
      });
      const found = await this.rank(records, { query, adduct: name, shift, charge, signal: running.signal });
      if (running.signal.aborted) return;
      this.found = found;
      this.render(SHOWN);
      this.status.textContent = this.summary(total, mass, name);
    } catch (error) {
      if (running.signal.aborted) return;
      this.status.textContent = error.message;
    } finally {
      if (this.running === running) {
        this.running = null;
        this.submit.disabled = false;
      }
    }
  }

  summary(total, mass, name) {
    const { length } = this.found;
    if (!length) {
      return `No compound of ${mass.toFixed(4)} Da (${name}) that is similar enough. Try a lower similarity, or another ion.`;
    }
    const cut = total > RECORD_LIMIT
      ? ` PubChem has ${formatCount(total)} records for this search and only ${formatCount(RECORD_LIMIT)} were read, so better ones may be missing: raise the similarity.` : '';
    return `${formatCount(length)} compound${length > 1 ? 's' : ''} of ${mass.toFixed(4)} Da (${name}), most similar to the library compound first. `
      + `They were not compared with your spectrum. Tick those you consider possible.${cut}`;
  }

  /** `{structure, records, same}` for those that can form the ion, stereoisomers as one compound, most similar first. */
  async rank(records, { query, adduct, shift, charge, signal }) {
    const similarity = similarityTo(query.smiles);
    const ionCharge = adduct === '[M]+' ? 1 : 0;
    const compounds = new Map();
    let pause = performance.now() + 30;
    for (const record of records) {
      // Of a salt or mixture only a part would be seen, not the whole mass.
      if (!record.SMILES || record.SMILES.includes('.') || record.Charge !== ionCharge) continue;
      const key = compoundKey({ inchikey: record.InChIKey, name: record.SMILES });
      const structure = {
        cid: record.CID,
        name: record.Title || `CID ${record.CID}`,
        formula: record.MolecularFormula,
        smiles: record.SMILES,
        inchikey: record.InChIKey,
        adduct,
        basis: query.name,
      };
      const known = compounds.get(key);
      if (known) {
        known.records++;
        // The oldest record is as a rule the one with the common name.
        if (structure.cid < known.structure.cid) Object.assign(known.structure, structure);
        continue;
      }
      const mz = (Number(record.MonoisotopicMass) + shift) / charge;
      structure.ppm = ((query.mz - mz) / mz) * 1e6;
      structure.similarity = similarity(record.SMILES);
      compounds.set(key, { structure, records: 1, same: Boolean(query.inchikey) && key === compoundKey(query) });
      if (performance.now() > pause) {
        await new Promise((resolve) => { setTimeout(resolve); });
        if (signal.aborted) return [];
        pause = performance.now() + 30;
      }
    }
    return [...compounds.values()].sort((a, b) =>
      b.same - a.same || b.structure.similarity - a.structure.similarity || a.structure.cid - b.structure.cid);
  }

  /** List the first `count` compounds. */
  render(count) {
    this.boxes = new Map();
    const scan = this.query?.scan;
    this.list.replaceChildren(...this.found.slice(0, count).map(({ structure, records, same }) => {
      const { cid, formula, ppm, similarity } = structure;
      const box = check('Possible structure', assigned.has(scan, cid));
      box.input.addEventListener('change', () => {
        if (box.input.checked) assigned.add(scan, structure);
        else assigned.remove([scan], cid);
      });
      this.boxes.set(cid, box.input);
      return structureItem(structure, [
        same ? 'the library compound itself' : `similarity ${similarity.toFixed(2)}`,
        formula,
        `${ppm.toFixed(1)} ppm`,
        records > 1 ? `${formatCount(records)} stereoisomer records` : '',
      ], box.element);
    }));
    this.more.hidden = count >= this.found.length;
    this.more.textContent = `Show all ${formatCount(this.found.length)}`;
  }

  /** What has been chosen for the scan, here or on the Features tab. */
  showKept() {
    const structures = this.query ? assigned.get(this.query.scan) : [];
    this.kept.hidden = !structures.length;
    this.kept.textContent = structures.length
      ? `Possible structures kept for scan ${this.query.label}, listed on the Features tab: ${structures.map(({ name }) => name).join('; ')}.` : '';
    for (const [cid, box] of this.boxes) box.checked = structures.some((structure) => structure.cid === cid);
  }
}
