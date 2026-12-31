# PASS command line

`pass-cli` compares every spectrum of a run (mzML, mzXML, mzData, netCDF, MGF, MS1 or MS2, also gzipped, or Thermo `.raw`) with every other one and writes the results to files. It shares its calculations with the [website](../README.md); [Methods](../README.md#methods) describes the preprocessing and the similarity metrics.

Download a binary from [Releases](https://github.com/nathanbrittin/pass-ms/releases), or build one with `cargo build --release -p pass-cli`.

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

The default MS2 tolerance (0.01 Da or 10 ppm) suits high-resolution fragment spectra. Ion-trap MS2 needs about 0.35 Da with 0 ppm.
