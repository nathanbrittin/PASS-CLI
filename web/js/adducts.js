// Ion forms: [name, m/z * charge minus neutral monoisotopic mass, ion mode, charge].

export const ADDUCTS = [
  ['[M+H]+', 1.007276, 'positive', 1],
  ['[M+Na]+', 22.989218, 'positive', 1],
  ['[M+NH4]+', 18.033823, 'positive', 1],
  ['[M\u2212H]\u2212', -1.007276, 'negative', 1],
  ['[M+Cl]\u2212', 34.969402, 'negative', 1],
];

/** Less common forms. `[M]+` is a compound that is itself a cation, not a radical. */
export const MORE_ADDUCTS = [
  ['[M+K]+', 38.963158, 'positive', 1],
  ['[M+H\u2212H2O]+', -17.003289, 'positive', 1],
  ['[M+2H]2+', 2.014552, 'positive', 2],
  ['[M]+', -0.000549, 'positive', 1],
  ['[M+HCOO]\u2212', 44.998203, 'negative', 1],
];

/** Other spellings in libraries. */
const SPELLINGS = {
  '[M-H2O+H]+': '[M+H-H2O]+',
  '[M+FA-H]-': '[M+HCOO]-',
  '[M+CHO2]-': '[M+HCOO]-',
  '[M+HCOOH-H]-': '[M+HCOO]-',
  '[M+2H]++': '[M+2H]2+',
};

const plain = (name) => {
  const text = name.replace(/\u2212/g, '-').replace(/\s/g, '');
  return SPELLINGS[text] ?? text;
};

/** The entry of `list` for an adduct as a library writes it, if there is one. */
export const findAdduct = (list, name) => list.find(([known]) => plain(known) === plain(name));
