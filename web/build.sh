#!/usr/bin/env bash
# Build the WebAssembly package into web/pkg. The site is then the web/ directory.
# Needs the wasm32-unknown-unknown target and wasm-bindgen-cli 0.2.130.
set -euo pipefail
cd "$(dirname "$0")/.."

cargo build --release -p pass-wasm --target wasm32-unknown-unknown
wasm-bindgen --target web --no-typescript --out-dir web/pkg \
  "${CARGO_TARGET_DIR:-target}/wasm32-unknown-unknown/release/pass_wasm.wasm"
