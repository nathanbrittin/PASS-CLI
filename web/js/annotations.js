// Library candidates attached to MS2 spectra, keyed by acquisition index. The
// library view writes them; every other view reads them. A candidate is never an
// identification, and the wording here keeps that visible wherever it is shown.

/**
 * @typedef {Object} Annotation  best candidate of one query spectrum
 * @property {string} name
 * @property {number} score
 * @property {number} matched
 * @property {number|null} reverseScore
 * @property {string} adduct
 * @property {number|null} ppm          precursor error; null for analogues
 * @property {boolean} analog           precursor masses differ, or are unknown, in a modified search
 * @property {number|null} delta        query precursor m/z minus library precursor m/z
 * @property {string} library           name of the library it came from
 * @property {number} alternatives      other compounds scoring within 0.02 of the best candidate
 * @property {string} inchikey           '' when the library has none
 * @property {string} formula
 * @property {string} accession
 */

let entries = new Map();
const listeners = new Set();
const changed = () => { for (const listener of listeners) listener(); };

export const annotations = {
  /** @param {Map<number, Annotation>} next  replaces every annotation */
  set(next) {
    entries = next;
    changed();
  },

  clear() {
    if (!entries.size) return;
    entries = new Map();
    changed();
  },

  /** @returns {Annotation|undefined} */
  get(acquisitionIndex) {
    return entries.get(acquisitionIndex);
  },

  get size() {
    return entries.size;
  },

  subscribe(listener) {
    listeners.add(listener);
  },
};

const signed = (value) => `${value >= 0 ? '+' : '\u2212'}${Math.abs(value).toFixed(3)}`;

/** Whether two precursors agree within an m/z tolerance of the run, `max(da, mz * ppm * 1e-6)` as in the engine. */
export const samePrecursor = (a, b, { da, ppm }) => Math.abs(a - b) <= Math.max(da, b * ppm * 1e-6);

/** Candidates of one compound share this: the first InChIKey block, so not stereochemistry, or the name. */
export const compoundKey = ({ inchikey, name }) => inchikey?.split('-')[0] || name.trim().toLowerCase();

/** Short label that cannot be read as an identification. */
export function shortLabel(annotation) {
  if (!annotation) return '';
  if (!annotation.analog) return `cand. ${annotation.name}`;
  // A library entry without a precursor m/z has no mass difference to show.
  const delta = annotation.delta === null || annotation.delta === undefined ? '' : `, \u0394 ${signed(annotation.delta)}`;
  return `analogue of ${annotation.name}${delta}`;
}

/** Full label with the evidence: score, matched peaks, error, ties and library. */
export function longLabel(annotation) {
  if (!annotation) return '';
  const parts = [`score ${annotation.score.toFixed(2)}`, `${annotation.matched} peaks`];
  if (annotation.reverseScore !== null && annotation.reverseScore !== undefined) {
    parts.push(`reverse ${annotation.reverseScore.toFixed(2)}`);
  }
  if (annotation.ppm !== null && annotation.ppm !== undefined) parts.push(`${annotation.ppm.toFixed(1)} ppm`);
  if (annotation.adduct) parts.push(annotation.adduct);
  if (annotation.alternatives) parts.push(`+${annotation.alternatives} close alternative${annotation.alternatives > 1 ? 's' : ''}`);
  return `${shortLabel(annotation)} (${parts.join(', ')}; ${annotation.library})`;
}
