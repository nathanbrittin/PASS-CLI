// Shared helpers for the views. Text taken from files only ever reaches the DOM
// through text nodes or canvas fillText.

export const $ = (selector) => document.querySelector(selector);

/** Create an element. String children become text nodes. */
export function h(tag, attributes = {}, ...children) {
  const element = document.createElement(tag);
  for (const [name, value] of Object.entries(attributes)) {
    if (value !== false && value !== null && value !== undefined) {
      element.setAttribute(name, value === true ? '' : value);
    }
  }
  element.append(...children);
  return element;
}

/** A labelled checkbox: `{input, element}`. */
export function check(label, checked) {
  const input = h('input', { type: 'checkbox', checked });
  return { input, element: h('label', { class: 'check' }, input, label) };
}

/** A closed part of a sidebar: `{element, note}`, the note being a few words on its state beside the title. */
export function section(title, ...children) {
  const note = h('span', { class: 'summary-note' });
  return { note, element: h('details', { class: 'sidebar-section' }, h('summary', {}, `${title} `, note), ...children) };
}

export function svg(tag, attributes = {}, ...children) {
  const element = document.createElementNS('http://www.w3.org/2000/svg', tag);
  for (const [name, value] of Object.entries(attributes)) element.setAttribute(name, value);
  element.append(...children);
  return element;
}

const METRIC_LABELS = {
  cosine: 'Cosine',
  'weighted-cosine': 'Weighted cosine',
  entropy: 'Spectral entropy',
  'bray-curtis': 'Bray\u2013Curtis similarity',
};

export function metricLabel(name) {
  if (!name.startsWith('modified-')) return METRIC_LABELS[name] ?? name;
  const base = metricLabel(name.slice('modified-'.length));
  return `Modified ${base.startsWith('Bray') ? base : base.toLowerCase()}`;
}

const integers = new Intl.NumberFormat('en-US', { maximumFractionDigits: 0 });
export const formatCount = (value) => integers.format(value);

export const matchedPeaks = (count) => `${formatCount(count)} matched peak${count === 1 ? '' : 's'}`;

export function formatBytes(bytes) {
  if (bytes < 1e3) return `${Math.round(bytes)} B`;
  if (bytes < 1e6) return `${(bytes / 1e3).toFixed(0)} kB`;
  if (bytes < 1e9) return `${(bytes / 1e6).toFixed(bytes < 1e7 ? 1 : 0)} MB`;
  return `${(bytes / 1e9).toFixed(1)} GB`;
}

export const formatPrecursor = (mz) => (mz > 0 ? mz.toFixed(4) : 'unknown');

export const formatPolarity = (polarity) => (polarity > 0 ? 'positive' : polarity < 0 ? 'negative' : 'unknown');

/** Names of files that can be opened as a run; the engine tells the format from the content. */
export const RUN_FILE = /\.((mzml|mzxml|mzdata(\.xml)?|cdf|mgf|ms1|ms2)(\.gz)?|raw|lcd)$/i;

/** A run's file name without its extensions, for naming exports. A SCIEX run is named after its .wiff. */
export const fileStem = (name) => name.replace(RUN_FILE, '').replace(/\.wiff$/i, '');

/**
 * A CSV field of text from a file or library. As in the engine's exports, a
 * leading formula sign gets a `'`, also after `;`, where some locales split cells.
 */
export function csvText(value) {
  const formula = /^[=+\-@\t\r]/.test(value);
  if (!formula && !/[",;\r\n]/.test(value)) return value;
  const escaped = value.replaceAll('"', '""').replace(/;([=+\-@])/g, ";'$1");
  return `"${formula ? "'" : ''}${escaped}"`;
}

/** Smallest of 1, 2, 5 x 10^k that is >= raw. */
export function niceStep(raw) {
  if (!(raw > 0)) return 1;
  const power = 10 ** Math.floor(Math.log10(raw));
  const unit = raw / power;
  return (unit <= 1 ? 1 : unit <= 2 ? 2 : unit <= 5 ? 5 : 10) * power;
}

export const clamp = (value, low, high) => Math.min(high, Math.max(low, value));

/** Run `draw` once on the next frame however often the result is called. */
export function frame(draw) {
  let pending = 0;
  return () => {
    if (!pending) {
      pending = requestAnimationFrame(() => {
        pending = 0;
        draw();
      });
    }
  };
}

/** Palette for exported figures, independent of the screen theme. */
export const PRINT = {
  bg: '#ffffff', fg: '#1b1e27', muted: '#555c6e', border: '#8d93a3',
  accent: '#4b3fb5', direct: '#1f6fd1', shifted: '#c2560a', unmatched: '#8d93a3',
  series: ['#4b3fb5', '#c2560a', '#0f766e', '#be185d', '#1f6fd1', '#4d7c0f', '#7c2d12', '#374151'],
};

/** Palette of the current light or dark theme, for canvas and SVG drawing. */
export function theme() {
  const style = getComputedStyle(document.documentElement);
  const value = (name) => style.getPropertyValue(name).trim();
  return {
    bg: value('--surface'), fg: value('--fg'), muted: value('--muted'), border: value('--border'),
    accent: value('--accent'), direct: value('--direct'), shifted: value('--shifted'),
    unmatched: value('--unmatched'),
    series: PRINT.series.map((_, i) => value(`--series-${i + 1}`)),
  };
}

export function onThemeChange(listener) {
  matchMedia('(prefers-color-scheme: dark)').addEventListener('change', listener);
}

/** Size a canvas to CSS pixels and return a context that draws in CSS pixels. */
export function sizeCanvas(canvas, width, height, dpr = window.devicePixelRatio || 1) {
  const w = Math.max(1, Math.round(width * dpr));
  const hh = Math.max(1, Math.round(height * dpr));
  if (canvas.width !== w) canvas.width = w;
  if (canvas.height !== hh) canvas.height = hh;
  const context = canvas.getContext('2d');
  context.setTransform(dpr, 0, 0, dpr, 0, 0);
  context.clearRect(0, 0, width, height);
  return context;
}

/** 768 RGB bytes to 256 little-endian RGBA words for ImageData. */
export function packLut(bytes) {
  const words = new Uint32Array(256);
  for (let i = 0; i < 256; i++) {
    words[i] = (0xff000000 | (bytes[3 * i + 2] << 16) | (bytes[3 * i + 1] << 8) | bytes[3 * i]) >>> 0;
  }
  return words;
}

export function lutColor(bytes, t) {
  const i = 3 * Math.round(clamp(t, 0, 1) * 255);
  return `rgb(${bytes[i]},${bytes[i + 1]},${bytes[i + 2]})`;
}

function download(blob, name) {
  const url = URL.createObjectURL(blob);
  const link = h('a', { href: url, download: name });
  document.body.append(link);
  link.click();
  link.remove();
  setTimeout(() => URL.revokeObjectURL(url), 60_000);
}

export const canSaveToDisk = () => typeof window.showSaveFilePicker === 'function';

/**
 * Destination for a saved file: the File System Access API when available, else
 * an in-memory download. Must be called from a user gesture. Resolves to null
 * if the user dismisses the file picker.
 */
export async function openSink(name, mime) {
  if (canSaveToDisk()) {
    try {
      const handle = await window.showSaveFilePicker({
        suggestedName: name,
        types: [{ accept: { [mime]: [name.slice(name.lastIndexOf('.'))] } }],
      });
      const stream = await handle.createWritable();
      return {
        write: (chunk) => stream.write(chunk),
        close: () => stream.close(),
        abort: () => stream.abort(),
      };
    } catch (error) {
      if (error.name === 'AbortError') return null;
      // Sandboxed frames expose the picker but refuse to open it.
      if (error.name !== 'SecurityError' && error.name !== 'NotAllowedError') throw error;
    }
  }
  let parts = [];
  return {
    // Each chunk is copied at once because the sender may reuse its buffer.
    write: async (chunk) => { parts.push(new Blob([chunk])); },
    close: async () => download(new Blob(parts, { type: mime }), name),
    abort: async () => { parts = []; },
  };
}

export async function saveBlob(name, blob) {
  const sink = await openSink(name, blob.type);
  if (!sink) return;
  await sink.write(blob);
  await sink.close();
}

export function canvasBlob(canvas) {
  return new Promise((resolve, reject) => {
    canvas.toBlob(
      (blob) => (blob ? resolve(blob) : reject(new Error('The browser could not create the image.'))),
      'image/png',
    );
  });
}

/** Write a CSV of numbers and fixed words in chunks. Call from a user gesture. */
export async function saveCsv(name, header, count, line) {
  const sink = await openSink(name, 'text/csv');
  if (!sink) return;
  try {
    let text = `${header}\n`;
    for (let i = 0; i < count; i++) {
      text += `${line(i)}\n`;
      if (text.length > 1 << 20) {
        await sink.write(text);
        text = '';
      }
    }
    await sink.write(text);
    await sink.close();
  } catch (error) {
    await sink.abort().catch(() => {});
    throw error;
  }
}

export function saveSvg(name, element) {
  const markup = new XMLSerializer().serializeToString(element);
  return saveBlob(name, new Blob([markup], { type: 'image/svg+xml' }));
}

/**
 * Arrow-key tabs for one tablist. Returns a function that selects a tab. A tab
 * marked `aria-disabled="true"` can take focus but cannot be chosen.
 */
export function setupTabs(list, onSelect) {
  const tabs = [...list.querySelectorAll('[role="tab"]')];
  const select = (tab) => {
    for (const other of tabs) {
      const selected = other === tab;
      other.setAttribute('aria-selected', String(selected));
      other.tabIndex = selected ? 0 : -1;
      $(`#${other.getAttribute('aria-controls')}`).hidden = !selected;
    }
  };
  const choose = (tab) => {
    if (tab.getAttribute('aria-disabled') === 'true') return;
    select(tab);
    onSelect?.(tab);
  };
  tabs.forEach((tab, i) => {
    tab.addEventListener('click', () => choose(tab));
    tab.addEventListener('keydown', (event) => {
      const target = {
        ArrowLeft: tabs[(i + tabs.length - 1) % tabs.length],
        ArrowRight: tabs[(i + 1) % tabs.length],
        Home: tabs[0],
        End: tabs[tabs.length - 1],
      }[event.key];
      if (!target) return;
      event.preventDefault();
      choose(target);
      target.focus();
    });
  });
  return select;
}

/** Ask before a costly or irreversible action. The confirming click is a fresh user gesture. */
export function confirmAction(message, title = 'Large file') {
  const dialog = $('#confirm-dialog');
  $('#confirm-title').textContent = title;
  $('#confirm-text').textContent = message;
  dialog.returnValue = 'cancel';
  dialog.showModal();
  return new Promise((resolve) => {
    dialog.addEventListener('close', () => resolve(dialog.returnValue === 'ok'), { once: true });
  });
}

/** How the canvases are moved about, for their help texts. */
export const GESTURES = matchMedia('(pointer: coarse)').matches
  ? 'Pinch: zoom. Drag: pan.'
  : 'Wheel: zoom. Drag: pan. Shift-drag: zoom to a box.';

/**
 * Drag, pinch, wheel and click handling shared by the canvases. Coordinates are
 * CSS pixels relative to the element.
 */
export function pointerGestures(element, handlers) {
  const pointers = new Map();
  let drag = null;
  const position = (event) => {
    const box = element.getBoundingClientRect();
    return { x: event.clientX - box.left, y: event.clientY - box.top };
  };

  element.addEventListener('pointerdown', (event) => {
    if (event.button !== 0) return;
    const at = position(event);
    if (handlers.accepts && !handlers.accepts(at)) return;
    element.setPointerCapture(event.pointerId);
    pointers.set(event.pointerId, at);
    if (pointers.size === 1) drag = { start: at, last: at, moved: false, box: event.shiftKey };
    else if (drag) drag.moved = true;
  });

  element.addEventListener('pointermove', (event) => {
    const at = position(event);
    if (!pointers.has(event.pointerId)) {
      handlers.hover?.(at);
      return;
    }
    const previous = pointers.get(event.pointerId);
    pointers.set(event.pointerId, at);
    if (pointers.size === 2) {
      const [other] = [...pointers].filter(([id]) => id !== event.pointerId).map(([, p]) => p);
      const before = Math.hypot(previous.x - other.x, previous.y - other.y);
      const after = Math.hypot(at.x - other.x, at.y - other.y);
      if (before > 0 && after > 0) {
        handlers.zoom(after / before, { x: (at.x + other.x) / 2, y: (at.y + other.y) / 2 });
      }
      return;
    }
    if (!drag) return;
    if (!drag.moved && Math.hypot(at.x - drag.start.x, at.y - drag.start.y) < 4) return;
    drag.moved = true;
    if (drag.box && handlers.box) handlers.box(drag.start, at, false);
    else handlers.pan(at.x - drag.last.x, at.y - drag.last.y);
    drag.last = at;
  });

  const end = (event) => {
    if (!pointers.delete(event.pointerId) || !drag) return;
    if (pointers.size > 0) {
      drag.last = [...pointers.values()][0];
      return;
    }
    const cancelled = event.type === 'pointercancel';
    if (drag.box && drag.moved && handlers.box) handlers.box(drag.start, position(event), !cancelled);
    else if (!drag.moved && !cancelled) handlers.click?.(position(event));
    drag = null;
  };
  element.addEventListener('pointerup', end);
  element.addEventListener('pointercancel', end);
  element.addEventListener('pointerleave', () => { if (!pointers.size) handlers.leave?.(); });

  element.addEventListener('wheel', (event) => {
    const at = position(event);
    if (handlers.accepts && !handlers.accepts(at)) return;
    const pixels = event.deltaY * (event.deltaMode === 1 ? 16 : event.deltaMode === 2 ? 400 : 1);
    const factor = Math.exp(-clamp(pixels, -300, 300) * 0.0025);
    // When there is nothing left to zoom out of, the wheel scrolls the page.
    if (handlers.canZoom && !handlers.canZoom(factor)) return;
    event.preventDefault();
    handlers.zoom(factor, at);
  }, { passive: false });
}
