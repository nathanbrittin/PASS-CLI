// Cross-view requests, so that views do not need references to each other.
//
// Events and their payloads:
//   'show-spectrum'  acquisition index: open that scan in the Explore tab
//   'show-xic'       m/z: extract that ion chromatogram in the Explore tab

const listeners = new Map();

export const bus = {
  on(event, listener) {
    if (!listeners.has(event)) listeners.set(event, new Set());
    listeners.get(event).add(listener);
  },

  emit(event, payload) {
    for (const listener of listeners.get(event) ?? []) listener(payload);
  },
};
