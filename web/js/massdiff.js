// Common mass differences between precursors. A match is a hypothesis about how
// two ions may be related, never an assignment: many transformations share a
// mass, and unrelated compounds can differ by any of them.

/**
 * Monoisotopic neutral mass differences: [Da, short label, wording].
 * Adduct exchanges are listed as the change from the proton-bearing ion.
 */
export const MASS_DIFFERENCES = [
  [0.984016, 'deamid.', 'deamidation (NH to O)'],
  [1.003355, '13C', 'a 13C isotope peak picked as precursor'],
  [2.01565, 'H2', 'one degree of unsaturation (H2)'],
  [14.01565, 'CH2', 'methylation or a CH2 homologue'],
  [15.973939, 'K/Na', 'a potassium / sodium adduct pair'],
  [15.994915, 'O', 'oxidation or hydroxylation (O)'],
  [17.026549, 'NH3', 'an ammonium / proton adduct pair or ammonia (NH3)'],
  [18.010565, 'H2O', 'water loss or hydration (H2O)'],
  [21.981944, 'Na/H', 'a sodium / proton adduct pair'],
  [27.994915, 'CO', 'carbon monoxide (CO)'],
  [28.0313, 'C2H4', 'two CH2 units (ethyl or chain length)'],
  [31.989829, '2 O', 'two oxidations (2 O)'],
  [37.955882, 'K/H', 'a potassium / proton adduct pair'],
  [41.026549, 'ACN', 'an acetonitrile adduct'],
  [42.010565, 'acetyl', 'acetylation (C2H2O)'],
  [43.005814, 'carbamyl', 'carbamylation (CHNO)'],
  [43.989829, 'CO2', 'carboxylation or decarboxylation (CO2)'],
  [44.026215, 'C2H4O', 'an ethylene oxide unit (PEG-like polymer)'],
  [57.021464, 'glycine', 'glycine conjugation (C2H3NO)'],
  [79.956815, 'sulfate', 'sulfation (SO3)'],
  [79.966331, 'phosphate', 'phosphorylation (HPO3)'],
  [86.000394, 'malonyl', 'malonylation (C3H2O3)'],
  [107.004099, 'taurine', 'taurine conjugation (C2H5NO2S)'],
  [132.042259, 'pentose', 'a pentose (C5H8O4)'],
  [146.057909, 'deoxyhex.', 'a deoxyhexose (C6H10O4)'],
  [162.052824, 'hexose', 'a hexose (C6H10O5)'],
  [176.032088, 'glucuronide', 'glucuronidation (C6H8O6)'],
  [305.068156, 'glutathione', 'glutathione conjugation (C10H15N3O6S)'],
];

/** Bounds of the matching tolerance in Da: below, rounding; above, too many matches to mean anything. */
const TOLERANCE_RANGE = [0.002, 0.02];

/**
 * How precursor B differs from precursor A. Neutral mass differences, and so
 * hypotheses, are given only when both charges are known and equal.
 * @param {{mz: number, charge: number}} a  0 means unknown
 * @param {{mz: number, charge: number}} b
 * @param {{da: number, ppm: number}} tolerance  precursor m/z tolerance of the run
 * @returns {null | {mz: number, neutral: number|null, charge: number,
 *   matches: {short: string, text: string, error: number}[]}}
 *   `mz` and `neutral` are signed, B minus A; null without both precursors.
 *   `matches` are closest first.
 */
export function massDifference(a, b, { da, ppm }) {
  if (!(a.mz > 0 && b.mz > 0)) return null;
  const mz = b.mz - a.mz;
  const charge = a.charge && a.charge === b.charge ? a.charge : 0;
  if (!charge) return { mz, neutral: null, charge, matches: [] };
  const neutral = mz * charge;
  const [least, most] = TOLERANCE_RANGE;
  const tolerance = Math.min(most, Math.max(least, da, Math.max(a.mz, b.mz) * ppm * 1e-6)) * charge;
  const size = Math.abs(neutral);
  const matches = [];
  if (size <= tolerance) {
    matches.push({ short: 'same mass', text: 'the same mass: isomers, repeat scans or the same ion', error: size });
  } else {
    for (const [mass, short, text] of MASS_DIFFERENCES) {
      const error = Math.abs(size - mass);
      if (error <= tolerance) matches.push({ short, text, error });
    }
    matches.sort((x, y) => x.error - y.error);
  }
  return { mz, neutral, charge, matches };
}

const fixed = (value) => `${value >= 0 ? '+' : '\u2212'}${Math.abs(value).toFixed(4)}`;

/** Edge label: the size of the m/z difference, with the closest hypothesis marked as one. */
export function shortDifference(difference) {
  if (!difference) return '';
  const [best] = difference.matches;
  const size = `\u0394 ${Math.abs(difference.mz).toFixed(4)}`;
  return best ? `${size} (${best.short}?)` : size;
}

/** Signed m/z difference, the neutral mass difference when known, and every hypothesis. */
export function describeDifference(difference) {
  if (!difference) return '\u0394m/z unknown';
  let text = `\u0394m/z ${fixed(difference.mz)}`;
  if (difference.neutral === null) return `${text} (charges unknown or unequal)`;
  if (difference.charge > 1) text += `, \u0394mass ${fixed(difference.neutral)} at charge ${difference.charge}`;
  if (difference.matches.length) {
    text += `; could be ${difference.matches.map((match) => match.text).join(', or ')}`;
  }
  return text;
}
