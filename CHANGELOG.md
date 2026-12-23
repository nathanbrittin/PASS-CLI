# Changelog

## 2.1.1

- The optional usage-statistics question is now a dialog answered before using the site, instead of a card below everything else. Declining leaves every feature available.

## 2.1.0

**Scores of mixed-polarity runs differ from 2.0.0.**

### Added
- Run summary after loading: spectrum counts, retention-time and m/z range, polarity, profile or centroid data, instrument.
- Raw-data explorer: TIC and base-peak chromatograms, spectrum viewer and searchable scan table, with CSV and SVG export.
- Extracted-ion chromatograms for several m/z values, with an adduct calculator.
- Spectral library search against local MSP or MGF files, including analog search; hits are listed as candidates.
- Optional usage statistics, off unless a collector is configured and the visitor opts in.
- Clearer guidance when a file cannot be opened, for example vendor or mzXML files.

### Fixed
- Spectra of opposite polarity now score 0 instead of being compared with each other; a mixed-polarity run is flagged.

## 2.0.0

**Scores are not comparable with 1.x.**

### Added
- Website that runs the whole analysis in the browser, for files up to about 500 MB.
- `pass-cli --config` for unattended, reproducible runs.
- Weighted spectral entropy, matched-peak counts, molecular networks, hierarchical clustering order.
- Blank subtraction, profile-data centroiding, precursor-peak removal, gzip and numpress input.

### Fixed
- Modified cosine now combines direct and precursor-shifted peak matches.
- Peaks are matched by tolerance instead of fixed bins; nearby peaks are summed.
- Precursor m/z comes from the selected ion, not the isolation window target.
- Background removal no longer runs by default, and no longer erases small runs.
- MS2-only files no longer fail.
- Truncated or undecodable files are rejected instead of silently read in part.
- Heatmaps show every spectrum, with labelled axes and traces that line up.

### Changed
- `cosine` uses square-root intensities by default.
- `bray-curtis` is documented as the similarity it always returned.
- Default noise filtering is relative to the base peak; the fixed 5 × MAD floor is gone.
- The matrix export labels spectra by scan number instead of file index.

### Removed
- PQN normalisation (it could not change any score).
- The separate `hellinger` metric (identical to square-root cosine; the name still works).
- The mzXML claim: it was never implemented.
