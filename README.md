# PASS

<p align="center">
  <img src="assets/pass-logo.png" alt="PASS logo" width="360" />
</p>

[![CI](https://img.shields.io/github/actions/workflow/status/nathanbrittin/PASS-CLI/rust.yml?label=CI)](https://github.com/nathanbrittin/PASS-CLI/actions) [![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE.md)

**PASS** (**P**airwise **A**nalyzer for **S**pectral **S**imilarity) compares every spectrum in an LC-MS run with every other one, for MS1 and MS2. It runs as a website that does all the work inside your browser, and as a command-line tool.

![PASS web app](docs/images/pass-web.png)

## Use it in the browser

Open the site, drop an `.mzML` or `.mzML.gz` file, and explore it or compare its spectra. **Your files are never uploaded**: they are read and analysed on your own computer.

- Run summary: MS levels, retention-time and m/z range, polarity, profile or centroid data, instrument
- Raw-data explorer: TIC and base-peak chromatograms, MS1 and MS2 spectrum viewer, scan table searchable by scan number, retention time or precursor m/z
- Extracted-ion chromatograms for several m/z values (ppm or Da), with an adduct calculator
- Spectral library search against your own MSP or MGF file, including analog search; hits are candidates, not identifications
- Heatmap with retention-time axes, colour bar and TIC/BPI traces; zoom to exact cells
- Mirror plot of any pair, showing direct and precursor-shifted peak matches
- Molecular network and score histogram
- Ordering by retention time, precursor m/z or hierarchical clustering
- Export of the score matrix (CSV, TSV, JSON), network (CSV, GraphML), spectrum table, chromatograms, spectra, library candidates (CSV) and figures

"Try an example" loads a small synthetic run if you have no file to hand.

### Usage statistics

The site can optionally count which features are used and what kinds of file load. It is off unless the person who deploys the site configures a collector **and** the visitor accepts; Global Privacy Control keeps it off. Only fixed categories are sent: load outcome, ranges for file size and spectrum counts, gzip, profile and polarity, instrument family, and the names of features used. No file names, file content, results, error messages or identifiers leave the browser. What is collected, and how to run the collector, is described in [collector/README.md](collector/README.md).

## Use the command line

Download a binary from [Releases](https://github.com/nathanbrittin/PASS-CLI/releases), or build one with `cargo build --release -p pass-cli`.

```sh
pass-cli                      # answer questions interactively
pass-cli --config run.toml    # run without questions
pass-cli --help               # all settings
```

A minimal `run.toml`:

```toml
input = 'sample.mzML'
output = 'results.csv'                 # csv, tsv or json
ms1_metrics = ["cosine"]
ms2_metrics = ["cosine", "modified-cosine"]
network = true                         # edges CSV and GraphML

[heatmap]
format = 'png'                         # png, svg or jpeg
```

Each run writes `<output>_config.toml`, which replays it exactly.

## Methods

### Input

mzML or gzipped mzML, centroided or profile, including numpress-compressed arrays. Profile spectra are centroided, but centroiding during conversion with the vendor's algorithm is preferable:

```sh
msconvert input.raw --mzML --filter "peakPicking vendor msLevel=1-"
```

mzXML and vendor formats are not read; convert them with msconvert.

### Preprocessing

Each spectrum, in order:

1. Centroid, if the file declares profile data.
2. Merge peaks closer than twice the m/z tolerance (intensities summed).
3. MS2 only: remove the precursor region. For charge 1 or unknown, peaks above `precursor − 1.6` are dropped; for charge 2 or higher, only peaks within ±1.6.
4. Intensity filters: 1 % of base peak for MS2 and 0.1 % for MS1 by default; optional absolute floor, noise factor and top-N (500 for MS1).

Then, for MS1 only and both optional: blank subtraction (keep a peak only if it is at least 3× the strongest matching blank peak) and removal of background ions present in a chosen fraction of spectra.

### Similarity metrics

Peaks match if their m/z differ by at most `max(Da, ppm)` (default 0.01 Da or 10 ppm), one to one. All scores run from 0 to 1.

| Metric | Definition |
|---|---|
| `cosine` | Cosine of square-root intensities (exponents configurable) |
| `weighted-cosine` | Cosine of `m/z² × √intensity` |
| `entropy` | Weighted spectral entropy similarity ([Li et al. 2021](https://doi.org/10.1038/s41592-021-01331-z)) |
| `bray-curtis` | `Σ min(p, q)` on sum-normalised intensities, that is 1 − Bray-Curtis dissimilarity |

For MS2, each metric has a `modified-` form that also matches peaks offset by the precursor m/z difference, as in GNPS molecular networking. `hellinger` is accepted as a name for `cosine`: with square-root intensities the two are identical.

Cosine, weighted cosine and their modified forms agree with [matchms](https://github.com/matchms/matchms), and entropy with [ms_entropy](https://github.com/YuanyueLi/MSEntropy), to the 4 decimals exported.

Spectra of opposite polarity, when both polarities are known, score 0 in every all-vs-all metric.

### Networks

An edge needs a score of at least 0.7, at least 6 matched peaks, and each spectrum in the other's 10 best. Edges are added strongest first, skipping any that would make a cluster larger than 100.

### Library search

MS2 spectra are compared with the entries of an MSP or MGF file, after the MS2 preprocessing below is applied to both. `cosine` and `entropy` consider entries of compatible ion mode within the precursor tolerance; `modified-cosine` and `modified-entropy` search for analogues without a precursor filter. A high score marks a candidate, not a confirmed identification.

## Large files

The score matrix is never held in memory, so runs of tens of thousands of spectra fit in a browser tab. Time grows with the square of the number of spectra. A full matrix export is large: 16,000 spectra give a file of more than 1 GB.

A desktop browser is recommended for files over about 100 MB.

## Build and deploy the website

```sh
rustup target add wasm32-unknown-unknown
cargo install wasm-bindgen-cli --version 0.2.130 --locked
bash web/build.sh
python -m http.server --directory web     # http://localhost:8000
```

`web/` is then a self-contained static site that needs no server code or special headers. `.github/workflows/pages.yml` publishes it to GitHub Pages on a version tag or a manual run; enable Pages with "GitHub Actions" as the source first.

## Development

```
crates/pass-core   calculations
crates/pass-cli    command line
crates/pass-wasm   WebAssembly bindings
web/               the website (plain JavaScript modules)
collector/         optional usage-statistics collector (Cloudflare Worker)
```

Before a pull request: `cargo fmt --all`, `cargo clippy --workspace --all-targets -- -D warnings`, `cargo test --workspace --release`.

## Upgrading from 1.x

Scores differ from 1.x, which had errors in modified cosine, peak matching and background removal. See [CHANGELOG.md](CHANGELOG.md). Do not mix results from the two versions.

## Contact

[GitHub Issues](https://github.com/nathanbrittin/PASS-CLI/issues) · Nathan Brittin, <nathanbrittin@gmail.com>

## License

[MIT](LICENSE.md)
