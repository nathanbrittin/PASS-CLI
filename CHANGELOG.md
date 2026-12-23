# Changelog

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
