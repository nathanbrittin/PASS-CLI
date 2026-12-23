// WebAssembly start-up and error translation shared by the core and score workers.

import init from '../../pkg/pass_wasm.js';

export * as wasm from '../../pkg/pass_wasm.js';

const OUT_OF_MEMORY =
  'The browser ran out of memory. Try a smaller file, stricter peak filtering or fewer open tabs.';

let panic = null;
// Called by the Rust panic hook just before the trap that reaches JavaScript.
globalThis.__passPanic = (message) => {
  panic = message;
};

/** Resolves once the module can be used; rejects if it cannot be loaded. */
export const ready = init().catch((error) => {
  const message = `Could not start the calculation engine: ${error?.message ?? error}`;
  throw Object.assign(new Error(message), { fatal: true });
});

/**
 * Turns anything thrown into `{name, message, fatal}`. `fatal` means this
 * worker's WebAssembly instance can no longer be trusted.
 */
export function describeError(error) {
  const panicMessage = panic;
  panic = null;
  const name = error?.name ?? 'Error';
  if (error instanceof WebAssembly.RuntimeError) {
    // A trap with no panic message is how a failed allocation surfaces.
    const message = panicMessage ? `Internal error: ${panicMessage}` : OUT_OF_MEMORY;
    return { name: 'Error', message, fatal: true };
  }
  if (name === 'DataCloneError' || (error instanceof RangeError && /memory|alloc|array|buffer/i.test(error.message))) {
    return { name: 'Error', message: OUT_OF_MEMORY, fatal: true };
  }
  const text = String(error?.message ?? error);
  return { name, message: text.charAt(0).toUpperCase() + text.slice(1), fatal: Boolean(error?.fatal) };
}
