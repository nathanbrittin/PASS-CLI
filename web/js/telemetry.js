// Opt-in usage statistics. Only fixed words and size ranges ever leave the browser:
// no file names, file content, error texts or identifiers. The collector
// (collector/worker.js) imports the allow-lists below, so the two cannot drift.
import { COLLECTOR_URL } from './config.js';

const STORAGE_KEY = 'pass-usage-consent';
export const PROTOCOL_VERSION = 1;

export const FEATURES = Object.freeze([
  'compare', 'heatmap-zoom', 'mirror', 'network', 'histogram', 'cluster-order', 'export-matrix',
  'export-network', 'export-figure', 'explorer', 'xic', 'library-load', 'library-search',
]);

/** Upper bounds (inclusive) in MB of 10^6 bytes, with the label of each range. */
const SIZE_BUCKETS = [[10, '0-10MB'], [50, '10-50MB'], [100, '50-100MB'], [250, '100-250MB'], [500, '250-500MB']];
const COUNT_BUCKETS = [[0, '0'], [100, '1-100'], [1000, '101-1000'], [5000, '1001-5000'], [20000, '5001-20000']];

/** Instrument families by model name; the first matching pattern wins. */
const INSTRUMENTS = [
  ['thermo-astral', /astral/],
  ['thermo-exploris', /exploris/],
  ['thermo-q-exactive', /q[ -]?exactive|exactive/],
  ['thermo-tribrid', /fusion|eclipse|ascend|tribrid/],
  ['thermo-ltq-orbitrap', /orbitrap/],
  ['thermo-triple-quad', /\btsq\b/],
  ['thermo-ion-trap', /\b(ltq|lcq|lxq)\b|velos/],
  ['sciex-tof', /tripletof|zenotof|x500|qstar/],
  ['sciex-quad', /qtrap|triple quad [3-7]\d00|\bapi \d/],
  ['bruker-timstof', /timstof/],
  ['bruker-other', /maxis|impact|compact|microtof|amazon|solarix|scimax/],
  ['waters-tof', /synapt|q-?tof (premier|micro|ultima)|xevo g\d|vion|select series/],
  ['waters-quad', /xevo|quattro|acquity/],
  ['shimadzu', /lcms-|shimadzu/],
  ['agilent-tof', /\b6[25]\d\d[a-z]?\b.*tof|\b65\d\d[a-z]?\b/],
  ['agilent-quad', /\b6[14]\d\d[a-z]?\b/],
];

const COUNT_LABELS = [...COUNT_BUCKETS.map(([, label]) => label), '>20000', 'unknown'];
const YES_NO = ['yes', 'no', 'unknown'];

/** Every field of a file-load report with the only values it may take. */
export const LOAD_FIELDS = Object.freeze({
  outcome: ['ok', 'bad_file', 'truncated', 'out_of_memory', 'other'],
  size: [...SIZE_BUCKETS.map(([, label]) => label), '>500MB', 'unknown'],
  ms1: COUNT_LABELS,
  ms2: COUNT_LABELS,
  gzip: YES_NO,
  profile: YES_NO,
  polarity: ['positive', 'negative', 'mixed', 'unknown'],
  instrument: [...INSTRUMENTS.map(([family]) => family), 'other', 'unknown'],
});

function bucket(value, buckets, above) {
  if (!Number.isFinite(value) || value < 0) return 'unknown';
  return buckets.find(([limit]) => value <= limit)?.[1] ?? above;
}

const yesNo = (value) => (typeof value === 'boolean' ? (value ? 'yes' : 'no') : 'unknown');
const allowed = (field, value, fallback) => (LOAD_FIELDS[field].includes(value) ? value : fallback);

function instrumentFamily(name) {
  if (typeof name !== 'string' || name === '') return 'unknown';
  const lower = name.toLowerCase();
  return INSTRUMENTS.find(([, pattern]) => pattern.test(lower))?.[0] ?? 'other';
}

export function featurePayload(name) {
  return { v: PROTOCOL_VERSION, feature: name };
}

/** Reduces the raw description of a load to allow-listed words. */
export function loadPayload({ outcome, sizeBytes, ms1, ms2, gzip, profile, polarity, instrument } = {}) {
  return {
    v: PROTOCOL_VERSION,
    load: {
      outcome: allowed('outcome', outcome, 'other'),
      size: bucket(sizeBytes / 1e6, SIZE_BUCKETS, '>500MB'),
      ms1: bucket(ms1, COUNT_BUCKETS, '>20000'),
      ms2: bucket(ms2, COUNT_BUCKETS, '>20000'),
      gzip: yesNo(gzip),
      profile: yesNo(profile),
      polarity: allowed('polarity', polarity, 'unknown'),
      instrument: instrumentFamily(instrument),
    },
  };
}

/** The choice for this page when localStorage is unavailable. */
let unsavedChoice = null;

function storedChoice() {
  try {
    return localStorage.getItem(STORAGE_KEY) ?? unsavedChoice;
  } catch {
    return unsavedChoice;
  }
}

function storeChoice(choice) {
  unsavedChoice = choice;
  try {
    localStorage.setItem(STORAGE_KEY, choice);
  } catch {
    // Storage is blocked: the choice lasts until the page is closed.
  }
}

const privacySignal = () => globalThis.navigator?.globalPrivacyControl === true;
const consented = () => COLLECTOR_URL !== '' && !privacySignal() && storedChoice() === 'granted';

function send(payload) {
  fetch(COLLECTOR_URL, {
    method: 'POST',
    headers: { 'Content-Type': 'text/plain' },
    body: JSON.stringify(payload),
    credentials: 'omit',
    referrerPolicy: 'no-referrer',
    keepalive: true,
  }).catch(() => {
    // Statistics are optional: a blocked or unreachable collector must not affect the app.
  });
}

function element(tag, text, className) {
  const node = document.createElement(tag);
  if (text) node.textContent = text;
  if (className) node.className = className;
  return node;
}

function exampleJson() {
  const load = loadPayload({
    outcome: 'ok', sizeBytes: 84e6, ms1: 1200, ms2: 6400, gzip: false, profile: false,
    polarity: 'positive', instrument: 'Q Exactive HF',
  });
  return `${JSON.stringify(load)}\n${JSON.stringify(featurePayload('mirror'))}`;
}

function mount(container) {
  if (COLLECTOR_URL === '') return;
  const toggle = element('button', '', 'usage-toggle');
  toggle.type = 'button';
  let card = null;

  const update = () => {
    toggle.textContent = `Usage statistics: ${consented() ? 'on' : 'off'}`;
  };
  const close = () => {
    card?.remove();
    card = null;
    update();
  };
  const choose = (choice) => {
    storeChoice(choice);
    close();
    toggle.focus({ preventScroll: true });
  };
  const open = () => {
    card = element('dialog', '', 'usage-card');
    card.setAttribute('aria-label', 'Usage statistics');
    card.append(
      element('h2', 'Share anonymous usage statistics?'),
      element('p', 'Optional and off unless you accept. It tells the author which features are used and which '
        + 'kinds of file load successfully. Your files and results stay on this computer: no file names, '
        + 'content, error messages or identifiers are sent. The collector keeps only daily totals.'),
      element('p', 'Exactly this kind of message is sent, one per file load and one the first time a feature '
        + 'is used:'),
      element('pre', exampleJson()),
    );
    if (privacySignal()) {
      const dismiss = element('button', 'Close');
      dismiss.type = 'button';
      dismiss.addEventListener('click', () => {
        close();
        toggle.focus({ preventScroll: true });
      });
      card.append(element('p', 'Your browser sends Global Privacy Control, so statistics stay off.'), dismiss);
    } else {
      const accept = element('button', 'Accept');
      const decline = element('button', 'Decline');
      accept.type = decline.type = 'button';
      accept.addEventListener('click', () => choose('granted'));
      decline.addEventListener('click', () => choose('denied'));
      card.append(element('p', 'You can change this at any time with the “Usage statistics” button.'),
        accept, decline);
    }
    // Modal, so the question is answered before the site is used. Escape only
    // dismisses it once there is an earlier answer to keep.
    card.addEventListener('cancel', (event) => {
      if (storedChoice() === null && !privacySignal()) event.preventDefault();
    });
    card.addEventListener('close', close);
    container.append(card);
    card.showModal();
    // Neither answer is preselected, so a stray Enter cannot consent.
    card.tabIndex = -1;
    card.focus();
    update();
  };

  toggle.addEventListener('click', open);
  container.append(toggle);
  if (storedChoice() === null && !privacySignal()) open();
  else update();
}

/** Features already reported by this page: each counts once per visit, however often it is used. */
const reported = new Set();

export const usage = {
  get consented() {
    return consented();
  },

  /** Mounts the settings button into `container` and, until answered, asks for consent in a modal dialog. */
  init(container) {
    mount(container);
  },

  feature(name) {
    if (!consented() || !FEATURES.includes(name) || reported.has(name)) return;
    reported.add(name);
    send(featurePayload(name));
  },

  load(details) {
    if (consented()) send(loadPayload(details));
  },
};
