# PASS 2.0 plan

Goal: a public website that runs all-vs-all spectral similarity on mzML files of a
few MB to 500 MB, entirely in the user's browser, with scores that match
established reference libraries.

## Architecture

```
crates/pass-core   all calculations; no file-system, thread or UI assumptions
crates/pass-cli    native command line over pass-core (batch use, testing)
crates/pass-wasm   WebAssembly bindings over pass-core
web/               static site: no framework, no bundler, no server code
```

- **No upload.** Files are read locally; a Content-Security-Policy blocks
  requests to any other origin except PubChem, which gets a structure and a mass
  range when the user starts that search and agrees.
- **No special hosting.** Parallelism uses several plain Web Workers, so no
  `SharedArrayBuffer`, COOP/COEP headers or nightly Rust. GitHub Pages works.
- **Bounded memory.** The file is parsed as a stream and each spectrum is cleaned
  immediately. Scores are computed block pair by block pair and reduced to a
  max-pooled overview, network candidates and a histogram. The n x n matrix is
  never held; zoom recomputes exact windows; exports are streamed.
- **mzML reading** uses the `mzdata` crate (handles numpress, parameter groups),
  with pure-Rust zlib so no C toolchain is needed.

## Calculation fixes

| Issue in 1.3 | 2.0 behaviour |
|---|---|
| "Modified cosine" scores only the fully shifted spectrum | Union of direct and precursor-shifted peak matches, one-to-one |
| Fixed bins; same-bin peaks not summed; shift rounding off by one bin | Tolerance matching `max(Da, ppm)`; peaks within 2x tolerance merged |
| 30% prevalence pruning on by default; wipes runs of <= 3 spectra | Off by default, MS1 only, needs >= 10 spectra |
| Cosine not renormalised after pruning | Weights are computed after all filtering |
| 5 x MAD noise floor always applied | Removed. Relative (1% MS2, 0.1% MS1), absolute, top-N, factor-of-lowest |
| Profile data used as if centroided | Profile spectra are centroided |
| No precursor-peak removal | On by default for MS2 (charge-aware) |
| Precursor taken from isolation target | Selected-ion m/z, isolation target as fallback |
| PQN does nothing but costs most of the memory | Removed |
| Entropy unweighted | Weighted entropy (Li et al. 2021) |
| Linear-intensity cosine | Square-root intensity by default (GNPS, MZmine); configurable |
| `hellinger` | Removed: identical to square-root cosine. Name kept as an alias |
| Blank subtraction coded but never wired up | Optional blank file |
| Post-similarity pruning zeroes real clusters | Replaced by an optional "hide promiscuous spectra" toggle |
| MS2-only file crashes | Absent MS levels are skipped |
| Truncated or undecodable input silently accepted | Clear error |
| No matched-peak count | Reported; networks require >= 6 matches and score >= 0.7 |
| `config.toml` omits settings | Complete, replayable config |
| mzXML advertised, never implemented | Claim removed; convert with msconvert |

## Visual improvements

- One cell per pair; explicit max-pooling when spectra outnumber pixels.
- Axes with retention time, colour bar, real perceptually uniform colormaps.
- TIC/BPI trace of the same MS level aligned to each axis; no hidden scans.
- Zoom and pan with exact rescoring, hover readout, click for a mirror plot.
- Ordering by run order, precursor m/z or hierarchical clustering.
- Molecular network view and score histogram.
- PNG export of figures, text export of data; keyboard and dark-mode support.

## Project fixes

- Remove `index.html` (a saved GitHub page), committed binaries (`dist/`,
  `releases/`) and stale example outputs (`examples/`). Git history is not
  rewritten.
- Remove unused dependencies; no CMake needed.
- CI: format, lint, test on three systems, WebAssembly build. Releases build the
  CLI; a Pages workflow publishes the site.
- README rewritten to match behaviour; changelog; methods and privacy text in the app.

## Work plan

| Phase | Workstream | Owns |
|---|---|---|
| 0 | Contracts (module signatures, engine API) | lead |
| 1 | mzML reading | `pass-core/src/mzml.rs` |
| 1 | Preprocessing and similarity | `preprocess.rs`, `similarity.rs` |
| 1 | Block scoring, network, colour, export | `tile.rs`, `graph.rs`, `color.rs`, `export.rs` |
| 1 | Command line | `crates/pass-cli` |
| 1 | WebAssembly and worker engine | `crates/pass-wasm`, `web/js/engine.js`, `web/js/workers` |
| 1 | User interface | rest of `web/` |
| 2 | Cleanup, CI, documentation | repository root, `.github/` |
| 3 | Integration, reference validation, review, browser testing | all |

## Release criteria

1. Tests pass; known-score tests cover every metric.
2. Cosine, modified cosine and entropy agree with matchms and ms_entropy on real
   spectra within 0.001.
3. A ~500 MB mzML file completes in the browser without exhausting memory.
4. The site works as static files and makes no third-party requests.
5. A code review finds no open correctness or data-loss defects.

## Not in this release

MS2DeepScore/Spec2Vec (needs a model server or a 400 MB download), mzXML, vendor
formats, comparison across several runs, deisotoping, charge-scaled fragment
shifts.

## Owner actions to publish

1. Push to GitHub and enable Pages with "GitHub Actions" as the source.
2. Tag `v2.0.0` to publish command-line binaries.
