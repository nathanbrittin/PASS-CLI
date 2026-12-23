// The scientist's verdict on each feature. Written by the feature table, saved
// and restored with the session.

/** @typedef {{status: ''|'accepted'|'rejected', note: string}} Mark */

let marks = new Map();
const listeners = new Set();
const changed = () => { for (const listener of listeners) listener(); };

/**
 * Stable key of a feature across sessions of the same file. Charge is part of
 * it: features of one m/z and time can differ only in charge.
 */
export const featureKey = (feature) =>
  `${feature.polarity}:${feature.charge}:${feature.precursorMz.toFixed(4)}@${feature.rtApex.toFixed(2)}`;

export const review = {
  /** @returns {Mark} */
  get(key) {
    return marks.get(key) ?? { status: '', note: '' };
  },

  set(key, mark) {
    if (!mark.status && !mark.note) marks.delete(key);
    else marks.set(key, { status: mark.status, note: mark.note });
    changed();
  },

  /** @returns {[string, Mark][]} */
  entries() {
    return [...marks];
  },

  /** @param {[string, Mark][]} entries */
  replace(entries) {
    marks = new Map(entries);
    changed();
  },

  clear() {
    if (!marks.size) return;
    marks = new Map();
    changed();
  },

  subscribe(listener) {
    listeners.add(listener);
  },
};
