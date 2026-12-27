// A session file: what was decided about one run, so that the work can be taken
// up again after the same file is opened. It never holds spectra.
import { annotations } from './annotations.js';
import { assigned } from './assigned.js';
import { review } from './review.js';

const FORMAT = 'pass-session';
const FORMAT_VERSION = 1;
const STATUSES = ['', 'accepted', 'rejected'];

/**
 * The text of a session file for the loaded run. `loaded` is {dataset, params,
 * file, blank}; `thresholds` are those of the network, or null before a
 * comparison; `library` is the provenance of the candidates, or null.
 */
export function createSession({ dataset, params, file, blank }, thresholds, library) {
  const { spectra, ms1, ms2 } = dataset.run;
  const candidates = [];
  for (let i = 0; i < spectra; i++) {
    const annotation = annotations.get(i);
    // Without what refers to the loaded library, which is not part of a session.
    if (annotation) candidates.push([i, annotationOf(annotation)]);
  }
  const session = {
    format: FORMAT,
    formatVersion: FORMAT_VERSION,
    saved: new Date().toISOString(),
    file: { name: dataset.fileName, size: file.size, spectra, ms1, ms2 },
    blank: blank?.name ?? null,
    params,
    network: thresholds,
    library,
    annotations: candidates,
    review: review.entries(),
    structures: assigned.entries(),
  };
  return `${JSON.stringify(session, null, 2)}\n`;
}

const isObject = (value) => typeof value === 'object' && value !== null && !Array.isArray(value);
const text = (value) => (typeof value === 'string' ? value : '');
const number = (value) => (Number.isFinite(value) ? value : 0);
const optional = (value) => (Number.isFinite(value) ? value : null);
const pairs = (value) => (Array.isArray(value) ? value.filter((entry) => Array.isArray(entry) && isObject(entry[1])) : []);

const annotationOf = (a) => ({
  name: text(a.name),
  score: number(a.score),
  matched: number(a.matched),
  reverseScore: optional(a.reverseScore),
  adduct: text(a.adduct),
  ppm: optional(a.ppm),
  analog: a.analog === true,
  delta: optional(a.delta),
  library: text(a.library),
  alternatives: number(a.alternatives),
  inchikey: text(a.inchikey),
  formula: text(a.formula),
  accession: text(a.accession),
});

const structureOf = (s) => ({
  cid: s.cid,
  name: text(s.name) || `CID ${s.cid}`,
  formula: text(s.formula),
  smiles: text(s.smiles),
  inchikey: text(s.inchikey),
  adduct: text(s.adduct),
  ppm: number(s.ppm),
  similarity: number(s.similarity),
  basis: text(s.basis),
});

/**
 * Read a session file, keeping only well-formed fields. The network thresholds
 * are folded into `params.network`, from which the next comparison takes them.
 */
export function parseSession(source) {
  let data;
  try {
    data = JSON.parse(source);
  } catch {
    throw new Error('This is not a PASS session file: it is not valid JSON.');
  }
  if (!isObject(data) || data.format !== FORMAT || !isObject(data.file) || !isObject(data.params)) {
    throw new Error('This is not a PASS session file.');
  }
  if (data.formatVersion !== FORMAT_VERSION) {
    throw new Error('This session was saved by a different version of PASS and cannot be read.');
  }
  const { params, network } = data;
  if (isObject(network)) {
    params.network = {
      ...params.network,
      min_score: network.minScore,
      min_matched: network.minMatched,
      top_k: network.topK,
      max_component: network.maxComponent,
    };
  }
  const provenanceOf = (value) => {
    if (!isObject(value) || !isObject(value.search)) return null;
    const { metric, precursorDa, precursorPpm, minScore, minMatched, topK } = value.search;
    return {
      name: text(value.name),
      version: text(value.version),
      search: {
        metric: text(metric),
        precursorDa: number(precursorDa),
        precursorPpm: number(precursorPpm),
        minScore: number(minScore),
        minMatched: number(minMatched),
        topK: number(topK),
      },
    };
  };
  const { name, size, ms1, ms2 } = data.file;
  return {
    file: { name: text(name), size: number(size), ms1: number(ms1), ms2: number(ms2) },
    blank: typeof data.blank === 'string' ? data.blank : null,
    params,
    library: provenanceOf(data.library),
    annotations: pairs(data.annotations)
      .filter(([index]) => Number.isInteger(index) && index >= 0)
      .map(([index, annotation]) => [index, annotationOf(annotation)]),
    review: pairs(data.review)
      .filter(([key, mark]) => typeof key === 'string' && STATUSES.includes(mark.status))
      .map(([key, mark]) => [key, { status: mark.status, note: text(mark.note) }]),
    // Absent in older sessions.
    structures: pairs(data.structures)
      .filter(([scan, { cid }]) => Number.isInteger(scan) && scan >= 0 && Number.isInteger(cid) && cid > 0)
      .map(([scan, structure]) => [scan, structureOf(structure)]),
  };
}

/** How the loaded run differs from the one the session was saved for; empty when it is the same. */
export function mismatches({ file }, { dataset, file: loaded }) {
  const found = [];
  if (file.name !== dataset.fileName) found.push('file name');
  if (file.size !== loaded.size) found.push('file size');
  if (file.ms1 !== dataset.run.ms1 || file.ms2 !== dataset.run.ms2) found.push('spectrum counts');
  return found;
}

/** Put the session's candidates, review marks and possible structures on the loaded run. */
export function applySession(session) {
  annotations.set(new Map(session.annotations));
  review.replace(session.review);
  assigned.replace(session.structures);
}
