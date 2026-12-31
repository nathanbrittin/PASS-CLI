# PASS

<p align="center">
  <img src="assets/pass-logo.png" alt="PASS logo" width="360" />
</p>

[![CI](https://img.shields.io/github/actions/workflow/status/nathanbrittin/pass-ms/rust.yml?label=CI)](https://github.com/nathanbrittin/pass-ms/actions) [![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE.md)

**PASS** (**P**airwise **A**nalyzer for **S**pectral **S**imilarity) is a website for looking into an LC-MS run: browse its spectra, label them with a spectral library, and compare every spectrum with every other one. **Use it at [passms.org](https://passms.org/).** All the work happens inside your browser. **Your files are never uploaded.** A [command-line tool](docs/CLI.md) does the all-vs-all comparison unattended. The [documentation](https://passms.org/docs/) explains every view, setting and method.

![PASS web app](docs/images/pass-web.png)

## Use it in the browser

Open the site and drop a run (mzML, mzXML, mzData, netCDF, MGF, MS1 or MS2), or choose "Try an example" to load a small synthetic run. In the example, cosine links two of its four compound families and modified cosine links all four, which shows what the choice of metric does. The tabs follow the order of an analysis.

| Tab | What it does |
|---|---|
| **Data** | Open a run and an optional blank; set preprocessing. After loading, the comparison starts by itself and its plot takes the page: **Heatmap**, **Elution map** (one block per match of two ions, over the time they elute, scored once from their averaged MS2 spectra), **Score histogram** and **Network**. One column on the left holds everything else in closed sections: warnings, the comparison, the top pairs, display and filters, the TIC or base-peak chromatogram, processing settings, and the run overview (MS levels, retention-time and m/z range, polarity, instrument, precursor charge and purity) |
| **Explore** | TIC and base-peak chromatograms above an MS1/MS2 spectrum viewer; searchable scan table; extracted-ion chromatograms with an adduct calculator; search for fragments and neutral losses |
| **Annotate** | Label MS2 spectra from your own MSP or MGF library or a preloaded public one, including analog search; click through the candidates of a spectrum to compare mirror plots, each with the structure of the library compound |
| **Features** | "What is in my sample?": one row per fragmented ion with its best library candidate, retention time, MS1 apex intensity and fold change over the blank; grouping of synonyms, filters, evidence plots, accept/reject marks with notes, CSV |

Clicking a pair opens its mirror plot, with direct and precursor-shifted peak matches. Matrices (CSV, TSV, JSON), networks (CSV, GraphML), tables, chromatograms, spectra, library candidates and figures can be exported. Network and spectrum exports carry the library candidates, and the analysis record names the library and search settings.

**Export → Run report** prints the run, its settings, the library and the feature table (or saves them as PDF from the print dialog). **Save session** writes the settings, candidates, review marks and network thresholds to a small JSON file without any spectra; **Open session** restores them once the same mzML file is open again, and warns if it looks different.

Library hits are **candidates**, not identifications: they are shown as "cand." wherever a spectrum appears, or as "analogue of" when a modified metric matched a compound whose precursor m/z differs by more than the MS1 tolerance in Processing settings.

**Ion-trap MS2** needs a wider tolerance than the default. Choose the ion-trap preset (0.35 Da, 0 ppm) under Processing settings on the Data tab. PASS warns when a file says its MS2 spectra come from an ion trap but they are read narrowly, and when other data are read with 0.1 Da or more; a preset chosen for one file is not carried to the next.

A desktop window is recommended. In small, narrow or zoomed windows the page scrolls instead of filling the window.

### Libraries

Your own library is read in the browser and never uploaded. Preloaded public libraries are downloaded from the site itself, only when you choose one, and each hit shows its accession and licence. See [NOTICE.md](NOTICE.md).

### Where an analogue differs

When a library match is an analogue, the mirror plot shades the part of the library structure where the two probably differ, judged from which fragments are shifted by the mass difference. It is a hint, tested on pairs of library compounds; the Methods section on the website gives the method and its accuracy.

### Similar compounds in PubChem

Under the mirror plot of a library match, PASS can look in PubChem for compounds that have the mass of the ion in your run and resemble the library compound, which helps to follow up an analogue. The ones you tick are kept as possible structures on the Features tab. This is the only function that sends anything about a result to another service: the SMILES of the library compound and a mass range. It asks first and never runs on its own.

### Usage statistics

The site can optionally count which features are used and what kinds of file load. It is off unless the person who deploys the site configures a collector **and** the visitor accepts; Global Privacy Control keeps it off. Only fixed categories are sent: load outcome, ranges for file size and spectrum counts, gzip, profile and polarity, instrument family, and the names of features used. No file names, file content, results, error messages or identifiers leave the browser. What is collected, and how to run the collector, is described in [collector/README.md](collector/README.md).

## Command line

See [docs/CLI.md](docs/CLI.md).

## Methods

### Input

mzML, mzXML, mzData, ANDI-MS netCDF (`.cdf`), MGF, MS1 and MS2, each also gzipped. The format is recognised from the content. MGF, MS1 and MS2 hold one MS level and name no polarity unless MGF states it, so a run from them has less to show than mzML. Profile spectra are centroided, but centroiding during conversion with the vendor's algorithm is preferable:

```sh
msconvert input.raw --mzML --filter "peakPicking vendor msLevel=1-"
```

Thermo `.raw` files are also read directly (not gzipped): PASS takes the centroids the instrument stored, and the precursor m/z as ThermoRawFileParser chooses it. Bruker (timsTOF and BAF) and Agilent MassHunter `.d` folders are read too: on the website, **Choose a .d folder** or drop the folder; on the command line, give its path. A timsTOF MS2 spectrum is summed over the frames of its precursor, so there are fewer MS2 spectra than msconvert writes by default. Targeted (prm-PASEF or MRM) timsTOF runs and Agilent ion-mobility runs are refused, and diaPASEF runs are read with a warning because they are unchecked. Shimadzu `.lcd` files, Waters `.raw` folders and SCIEX runs are read too: choose or drop the folder, or the `.wiff` and `.wiff.scan` together (on the command line, give the folder, the `.lcd` or the `.wiff`). They give the spectra of msconvert without filters, so Waters runs get no lock-mass correction. PASS has checked Shimadzu on Q-TOF data only and SCIEX on TripleTOF and ZenoTOF data only, and says so for other instruments; ZenoTOF precursor charges are not read; ion-mobility scans are summed over drift time. SCIEX `.wiff2` files, SONAR runs and runs holding only chromatograms (MRM) are refused. A truncated or inconsistent file is refused. For one that is cut off, the message says how many spectra are still complete, and you can ask for them: **Read what can be recovered** on the website, `read_partial = true` under `[params]` on the command line. The run is then labelled as partial. A Thermo `.raw` file can be recovered only if the cut is in its last tables, because the index of its scans sits near the end. MS1 and MS2 text files declare no length, so their truncation cannot be detected.

### Preprocessing

Each spectrum, in order:

1. Centroid, if the file declares profile data.
2. Merge peaks closer than twice the m/z tolerance (intensities summed).
3. MS2 only: remove the precursor region. For charge 1 or unknown, peaks above `precursor − 1.6` are dropped; for charge 2 or higher, only peaks within ±1.6.
4. Intensity filters: 1 % of base peak for MS2 and 0.1 % for MS1 by default; optional absolute floor, noise factor and top-N (500 for MS1).

Then, for MS1 only and both optional: blank subtraction (keep a peak only if it is at least 3× the strongest matching blank peak) and removal of background ions present in a chosen fraction of spectra.

The precursor purity of an MS2 spectrum is the precursor intensity divided by the total intensity in its isolation window in the preceding MS1 spectrum; it is unknown without an isolation window.

### Similarity metrics

Peaks match if their m/z differ by at most `max(Da, ppm)` (default 0.01 Da or 10 ppm), one to one. All scores run from 0 to 1.

| Metric | Definition |
|---|---|
| `cosine` | Cosine of square-root intensities (exponents configurable) |
| `weighted-cosine` | Cosine of `m/z² × √intensity` |
| `entropy` | Weighted spectral entropy similarity ([Li et al. 2021](https://doi.org/10.1038/s41592-021-01331-z)) |
| `bray-curtis` | `Σ min(p, q)` on sum-normalised intensities, that is 1 − Bray-Curtis dissimilarity |

For MS2, each metric has a `modified-` form that also matches peaks offset by the precursor m/z difference, as in GNPS molecular networking. The offset is that m/z difference whatever the charges, so for multiply charged precursors some modified fragments are missed. `hellinger` is accepted as a name for `cosine`: with square-root intensities the two are identical.

Cosine, weighted cosine and their modified forms agree with [matchms](https://github.com/matchms/matchms), and entropy with [ms_entropy](https://github.com/YuanyueLi/MSEntropy), to the 4 decimals exported.

Spectra of opposite polarity, when both polarities are known, score 0 in every all-vs-all metric.

### Comparisons on the website

A minimum number of matched peaks can be required: pairs with fewer count as 0 in the heatmap overview, histogram and candidate lists, but not in matrix exports. Repeat MS2 scans can be merged before scoring: same polarity and charge, precursor within tolerance, retention time within 0.5 min and cosine of at least 0.9 with the group's most intense scan, which stands for the group.

### Features and blank fold change

A feature is one fragmented ion: MS2 scans of the same polarity and charge, with a precursor m/z within the MS1 tolerance and retention times chained within 1 min. Its apex time and intensity come from the precursor's ion chromatogram in MS1, and its candidate is the best library candidate of any of its scans. Candidates sharing the first InChIKey block count as one compound.

With a blank run, the same ion is extracted from the blank's unprocessed MS1 spectra in the same time window. The fold change is the sample apex over the blank apex, infinite for an ion absent from the blank. It compares one run with one blank and is not a quantitation.

### Networks

An edge needs a score of at least 0.7, at least 6 matched peaks, and each spectrum in the other's 10 best. Edges are added strongest first, skipping any that would make a cluster larger than 100.

### Fragment and neutral-loss search

Lists the MS2 spectra whose unprocessed peaks contain every requested fragment and neutral loss (precursor m/z minus the loss), within tolerance and above a chosen relative intensity.

### Library search

MS2 spectra are compared with the entries of an MSP or MGF file, after the MS2 preprocessing above is applied to both. `cosine` and `entropy` consider entries of compatible ion mode within the precursor tolerance; `modified-cosine` and `modified-entropy` search for analogues without a precursor filter. Each hit also has a reverse score, which counts only the library's peaks, and the fraction of the query intensity it explains. A high score marks a candidate, not a confirmed identification.

## Large files

The score matrix is never held in memory, so runs of tens of thousands of spectra fit in a browser tab. Time grows with the square of the number of spectra. A full matrix export is large: 16,000 spectra give a file of more than 1 GB.

A desktop browser is recommended for files over about 100 MB.

## Build and deploy the website

Building needs Rust 1.97 or newer.

```sh
rustup target add wasm32-unknown-unknown
cargo install wasm-bindgen-cli --version 0.2.130 --locked
bash web/build.sh
python tools/serve.py     # http://localhost:8080, without caching
```

`web/` is then a self-contained static site that needs no server code or special headers. `.github/workflows/pages.yml` publishes it to GitHub Pages on a version tag or a manual run; enable Pages with "GitHub Actions" as the source first. Before publishing, it runs `tools/version-assets.mjs`, which moves the code into a folder named after its content, so that browsers never mix cached files of two releases. If you publish the site another way, run the script on a copy of `web/` as the last step.

## Development

```
crates/pass-core   calculations
crates/pass-cli    command line
crates/pass-wasm   WebAssembly bindings
web/               the website (plain JavaScript modules)
collector/         optional usage-statistics collector (Cloudflare Worker)
```

Before a pull request: `cargo fmt --all`, `cargo clippy --workspace --all-targets -- -D warnings`, `cargo test --workspace --release`. After `bash web/build.sh`, `node tools/browser-test.mjs` runs the website in an installed Chrome or Edge.

## Upgrading from 1.x

Scores differ from 1.x, which had errors in modified cosine, peak matching and background removal. See [CHANGELOG.md](CHANGELOG.md). Do not mix results from the two versions.

## Citation

See [CITATION.cff](CITATION.cff), or "Cite this repository" on the GitHub page.

## Contact

[GitHub Issues](https://github.com/nathanbrittin/pass-ms/issues) · Nathan Brittin, <nathanbrittin@gmail.com>

## License

[MIT](LICENSE.md)
