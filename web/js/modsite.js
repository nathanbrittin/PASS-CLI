// Where on a known compound an analogue is likely to differ from it, judged from
// the two MS2 spectra. A fragment of the known compound that the analogue shows
// shifted by the precursor mass difference holds the changed atom; one that the
// analogue shows unshifted does not. The fragments are explained by breaking
// bonds of the known structure, and each atom gets the probability of being the
// changed one under these observations. A single change is assumed.
//
// The question and the use of shifted fragments are those of ModiFinder
// (doi:10.1021/jasms.4c00061); fragmentation and scoring are PASS's own. The
// constants were chosen on 539 pairs of library compounds that differ by one
// group and checked on 594 others.

const HYDROGEN = 1.00782503;
const ELECTRON = 0.00054858;
/** Monoisotopic masses by atomic number. */
const MASSES = {
  1: HYDROGEN, 3: 7.0160034, 5: 11.0093054, 6: 12, 7: 14.0030740, 8: 15.9949146, 9: 18.9984032, 11: 22.9897693,
  12: 23.9850417, 14: 27.9769265, 15: 30.9737620, 16: 31.9720712, 17: 34.9688527, 19: 38.9637065, 26: 55.9349363,
  30: 63.9291422, 33: 74.9215965, 34: 79.9165213, 35: 78.9183371, 53: 126.9044727,
};
/** Structures with more atoms take too long to break up. */
const MOST_ATOMS = 70;
const MOST_FRAGMENTS = 20000;
/** Bonds cut one after the other, and the most that may separate a fragment from the rest. */
const STEPS = 2;
const MOST_CUTS = 4;
/** A fragment is less likely with each further cut bond, and as a radical ion. */
const PER_CUT = 0.4;
const RADICAL = 0.3;
/** Chance that a peak is explained wrongly, or that a fragment changed more than by the modification. */
const DOUBT = 0.1;
/** Weight of an added group on an atom without a hydrogen, against one with. */
const NO_HYDROGEN = 0.05;
/** The peaks of a spectrum are not independent evidence; with this, REGION holds the true atom about that often. */
const CAUTION = 0.6;
const REGION = 0.8;
/** For explaining peaks of the library spectrum, whichever is larger. */
const TOLERANCE_DA = 0.005;
const TOLERANCE_PPM = 10;

/** Heavy atoms and bonds of an OpenChemLib molecule, or null if it cannot be broken up here. */
function graphOf(molecule) {
  molecule.ensureHelperArrays(1);
  const n = molecule.getAtoms();
  if (n < 3 || n > MOST_ATOMS) return null;
  const mass = new Float64Array(n);
  for (let i = 0; i < n; i++) {
    const own = MASSES[molecule.getAtomicNo(i)];
    if (!own || molecule.getAtomMass(i) || molecule.getAtomCharge(i) && !balanced(molecule, i)) return null;
    mass[i] = own + molecule.getAllHydrogens(i) * HYDROGEN;
  }
  const bonds = [];
  const links = Array.from({ length: n }, () => []);
  for (let b = 0; b < molecule.getBonds(); b++) {
    const [x, y] = [molecule.getBondAtom(0, b), molecule.getBondAtom(1, b)];
    links[x].push([y, bonds.length]);
    links[y].push([x, bonds.length]);
    bonds.push([x, y]);
  }
  return { n, mass, bonds, links };
}

/** Whether the charge of an atom is that of a drawn nitro group, N-oxide or the like. */
function balanced(molecule, i) {
  for (let k = 0; k < molecule.getConnAtoms(i); k++) {
    if (molecule.getAtomCharge(molecule.getConnAtom(i, k)) === -molecule.getAtomCharge(i)) return true;
  }
  return false;
}

/** The atoms reached from `start` within `atoms` without the bonds `a` and `b`. */
function reach({ links }, atoms, start, a, b) {
  const found = new Uint8Array(atoms.length);
  const stack = [start];
  found[start] = 1;
  let size = 1;
  while (stack.length) {
    for (const [next, bond] of links[stack.pop()]) {
      if (bond === a || bond === b || !atoms[next] || found[next]) continue;
      found[next] = 1;
      size++;
      stack.push(next);
    }
  }
  return { found, size };
}

/** Connected parts of the molecule after cutting at most `STEPS` times one bond, or two of a ring. */
export function fragments(graph) {
  const { n, bonds, mass } = graph;
  const whole = { atoms: new Uint8Array(n).fill(1), size: n };
  const seen = new Map([[whole.atoms.join(''), whole]]);
  let frontier = [whole];
  for (let step = 0; step < STEPS; step++) {
    const next = [];
    const add = (atoms, size) => {
      const key = atoms.join('');
      if (size < 2 || seen.has(key) || seen.size >= MOST_FRAGMENTS) return;
      const part = { atoms, size };
      seen.set(key, part);
      next.push(part);
    };
    const split = (part, { found, size }) => {
      add(found, size);
      add(part.atoms.map((inside, i) => inside && !found[i] ? 1 : 0), part.size - size);
    };
    for (const part of frontier) {
      const ring = [];
      bonds.forEach(([x, y], b) => {
        if (!part.atoms[x] || !part.atoms[y]) return;
        const side = reach(graph, part.atoms, x, b, -1);
        if (side.size < part.size) split(part, side);
        else ring.push(b);
      });
      for (let i = 0; i < ring.length; i++) {
        for (let j = i + 1; j < ring.length; j++) {
          const side = reach(graph, part.atoms, bonds[ring[i]][0], ring[i], ring[j]);
          if (side.size < part.size) split(part, side);
        }
      }
    }
    frontier = next;
  }
  const parts = [];
  for (const { atoms, size } of seen.values()) {
    let cuts = 0;
    for (const [x, y] of bonds) cuts += atoms[x] !== atoms[y];
    if (cuts > MOST_CUTS) continue;
    let sum = 0;
    for (let i = 0; i < n; i++) if (atoms[i]) sum += mass[i];
    parts.push({ atoms, size, cuts, mass: sum });
  }
  return parts;
}

/** For every atom, the share of the explanations of an ion of m/z `mz` that hold it; null if there are none. */
function explain(parts, n, mz, polarity) {
  const tolerance = Math.max(TOLERANCE_DA, mz * TOLERANCE_PPM * 1e-6);
  const share = new Float64Array(n);
  let total = 0;
  for (const { atoms, cuts, mass } of parts) {
    // Each cut bond can move a hydrogen to or from the fragment; the ion has a proton more or less.
    const hydrogens = Math.round((mz + polarity * ELECTRON - mass) / HYDROGEN);
    if (Math.abs(hydrogens - polarity) > cuts) continue;
    if (Math.abs(mass + hydrogens * HYDROGEN - polarity * ELECTRON - mz) > tolerance) continue;
    const weight = PER_CUT ** cuts * ((hydrogens - polarity - cuts) % 2 ? RADICAL : 1);
    total += weight;
    for (let i = 0; i < n; i++) if (atoms[i]) share[i] += weight;
  }
  if (!total) return null;
  for (let i = 0; i < n; i++) share[i] /= total;
  return share;
}

/**
 * Where on `molecule`, the known compound, the analogue is likely to differ.
 * `peaks` are its matched peaks, `{mz, shifted}`; `polarity` is 1 or -1 for
 * [M+H]+ or [M-H]-; `heavier` tells whether the analogue has the larger mass.
 * @returns {{atoms: Float64Array, region: Uint8Array, shifted: number, unshifted: number}|null}
 * the share of each heavy atom, the fewest atoms that hold REGION of it, and the
 * numbers of peaks behind it; null if the structure or the peaks allow no statement
 */
export function modificationSite(molecule, peaks, polarity, heavier) {
  const graph = graphOf(molecule);
  if (!graph || !peaks.some((peak) => peak.shifted)) return null;
  const parts = fragments(graph);
  const { n } = graph;
  const log = new Float64Array(n);
  // A group can only be added where a hydrogen makes room for it.
  if (heavier) for (let i = 0; i < n; i++) if (!molecule.getAllHydrogens(i)) log[i] = Math.log(NO_HYDROGEN);
  const used = { shifted: 0, unshifted: 0 };
  for (const { mz, shifted } of peaks) {
    const share = explain(parts, n, mz, polarity);
    if (!share) continue;
    used[shifted ? 'shifted' : 'unshifted']++;
    for (let i = 0; i < n; i++) log[i] += CAUTION * Math.log(DOUBT + (1 - 2 * DOUBT) * (shifted ? share[i] : 1 - share[i]));
  }
  if (!used.shifted) return null;
  const most = Math.max(...log);
  const weights = log.map((value) => Math.exp(value - most));
  const sum = weights.reduce((a, b) => a + b, 0);
  const atoms = weights.map((value) => value / sum);
  const region = new Uint8Array(n);
  let held = 0;
  let last = 0;
  for (const i of [...atoms.keys()].sort((a, b) => atoms[b] - atoms[a])) {
    // Atoms the evidence cannot tell apart are in or out together.
    if (held >= REGION && atoms[i] < last * 0.999) break;
    region[i] = 1;
    held += atoms[i];
    last = atoms[i];
  }
  return { atoms, region, ...used };
}
