// Structures the scientist considers possible for an MS2 scan, keyed by
// acquisition index. Chosen from PubChem under a mirror plot, shown on the
// Features tab, saved and restored with the session.

/**
 * @typedef {Object} Structure
 * @property {number} cid          PubChem compound number
 * @property {string} name
 * @property {string} formula
 * @property {string} smiles
 * @property {string} inchikey
 * @property {string} adduct       ion form for which the mass fits
 * @property {number} ppm          mass error of the ion for that form
 * @property {number} similarity   to `basis`, 0 to 1
 * @property {string} basis        the library compound it was searched with
 */

let entries = new Map();
const listeners = new Set();
const changed = () => { for (const listener of listeners) listener(); };

export const assigned = {
  /** @returns {Structure[]} in the order they were chosen */
  get(scan) {
    return entries.get(scan) ?? [];
  },

  has(scan, cid) {
    return this.get(scan).some((structure) => structure.cid === cid);
  },

  add(scan, structure) {
    if (this.has(scan, structure.cid)) return;
    entries.set(scan, [...this.get(scan), structure]);
    changed();
  },

  /** Take a structure off all of `scans`. */
  remove(scans, cid) {
    for (const scan of scans) {
      const rest = this.get(scan).filter((structure) => structure.cid !== cid);
      if (rest.length) entries.set(scan, rest);
      else entries.delete(scan);
    }
    changed();
  },

  /** The structures of several scans, each once. */
  of(scans) {
    const found = new Map();
    if (entries.size) for (const scan of scans) for (const structure of this.get(scan)) found.set(structure.cid, structure);
    return [...found.values()];
  },

  /** @returns {[number, Structure][]} */
  entries() {
    return [...entries].flatMap(([scan, structures]) => structures.map((structure) => [scan, structure]));
  },

  /** @param {[number, Structure][]} list */
  replace(list) {
    entries = new Map();
    for (const [scan, structure] of list) entries.set(scan, [...this.get(scan), structure]);
    changed();
  },

  subscribe(listener) {
    listeners.add(listener);
  },
};
