// Structural formulas from SMILES, drawn in this browser with OpenChemLib. The
// library is large, so it is fetched from this site when first needed.
import { svg } from './util.js';

let chemistry = null;
let loading = null;

/** Make `drawStructure` usable. Never rejects: without the library there are no structures. */
export function loadStructures() {
  loading ??= import('../../vendor/openchemlib/openchemlib.js').then(
    (module) => { chemistry = module; },
    (error) => {
      console.warn(error);
      // The next match tries again.
      loading = null;
    });
  return loading;
}

/**
 * Similarity of other structures to `smiles`, 0 to 1: the Tanimoto coefficient of
 * OpenChemLib's substructure fingerprints. 0 for a structure it cannot read.
 */
export function similarityTo(smiles) {
  const { Molecule, SSSearcherWithIndex } = chemistry;
  const searcher = new SSSearcherWithIndex();
  const fingerprint = (text) => searcher.createIndex(Molecule.fromSmiles(text));
  const reference = fingerprint(smiles);
  return (other) => {
    try {
      return SSSearcherWithIndex.getSimilarityTanimoto(reference, fingerprint(other));
    } catch {
      return 0;
    }
  };
}

/** Colour of the bonds and carbon atoms in the depiction. */
const BLACK = 'rgb(0,0,0)';

/** An atom colour, darkened on white or lightened on a dark ground to a contrast of about 4.5. */
function readable(rgb, dark) {
  const linear = rgb.match(/\d+/g).map((value) => (value / 255) ** 2.2);
  const luminance = 0.2126 * linear[0] + 0.7152 * linear[1] + 0.0722 * linear[2];
  const shade = dark
    ? (value) => value + (1 - value) * Math.max(0, (0.24 - luminance) / (1 - luminance))
    : (value) => value * Math.min(1, 0.18 / luminance);
  return `rgb(${linear.map((value) => Math.round(255 * shade(value) ** (1 / 2.2))).join(',')})`;
}

/**
 * The structure of `smiles` as an SVG element of the given place and size, with
 * presentation attributes only so that it also works in a saved figure. Null
 * when it cannot be drawn.
 */
export function drawStructure(smiles, { x, y, width, height, color, dark, label }) {
  if (!chemistry || !smiles) return null;
  let markup;
  try {
    markup = chemistry.Molecule.fromSmiles(smiles).toSVG(Math.round(width), Math.round(height), 'structure', {
      suppressChiralText: true, suppressCIPParity: true, suppressESR: true,
    });
  } catch {
    return null;
  }
  const source = new DOMParser().parseFromString(markup, 'image/svg+xml').documentElement;
  const root = svg('svg', {
    x, y, width: Math.round(width), height: Math.round(height), viewBox: source.getAttribute('viewBox'),
    'font-family': 'sans-serif', 'stroke-linecap': 'round', 'stroke-linejoin': 'round', role: 'img', 'aria-label': label,
  });
  for (const child of [...source.children]) {
    // The page's security policy forbids the style sheet; the rest are invisible pointer targets.
    if (child.localName === 'style' || child.classList.contains('event')) continue;
    for (const name of ['fill', 'stroke']) {
      const value = child.getAttribute(name);
      if (value?.startsWith('rgb')) child.setAttribute(name, value === BLACK ? color : readable(value, dark));
    }
    root.append(document.importNode(child, true));
  }
  return root;
}
