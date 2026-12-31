# Changelog

## Unreleased

### Added
- Comparing a large run that would take over a minute now says how long first, and offers to keep only the 50 or 25 strongest peaks per spectrum.
- A file that is cut off can be read as far as it is complete, on request: the refusal says how many spectra that is, and the run is labelled as partial. A `.raw` file cut in its last tables keeps every peak; one cut before its scan index cannot be recovered.
- Runs can be mzXML, mzData, ANDI-MS netCDF (`.cdf`), MGF, MS1 or MS2 files as well as mzML, on the website and the command line.
- Thermo `.raw` files open directly, without conversion.
- Bruker (timsTOF and BAF) and Agilent MassHunter `.d` folders open directly: choose or drop the folder on the website, give its path on the command line. Targeted timsTOF runs and Agilent ion-mobility runs are refused.
- Shimadzu `.lcd` files, Waters `.raw` folders and SCIEX `.wiff` with `.wiff.scan` open directly (choose or drop both SCIEX files together). Shimadzu is checked on Q-TOF data only. SCIEX `.wiff2`, Waters SONAR and chromatogram-only (MRM) runs are refused.
- A citation file, a link preview and a "page not found" page.
- On phones, all tabs of the Data tab are visible and the plot help describes touch.
- Enveda-180 as a preloaded library: 245,883 spectra of about 171,000 synthetic screening compounds.
- Documentation pages for the website and the command line, linked as Docs in the header.
- The structure of the library compound is shaded where an analogue probably differs from it, judged from the shifted and unshifted fragments; also in the saved figure. A mass difference of an isotope peak is pointed out instead.
- Compounds found in PubChem can be ticked as possible structures of the ion, one or several. The Features tab lists them with their structures, and has a column and a filter for them; they are in its CSV file, the run report and the session file.

### Changed
- Comparing spectra is several times faster, with identical scores: a run of 38,254 MS2 spectra that took 12½ minutes in the browser now takes about 70 seconds on the same 4-core computer.
- The website moves to https://passms.org and the repository is renamed from PASS-CLI to pass-ms. The command-line program keeps its name, `pass-cli`.
- The plot takes the Data tab. All controls, lists and the run overview are closed sections of one column on the left, which can be hidden, and which changes with the view shown.

### Fixed
- netCDF files whose per-scan point counts are larger than the space between scan starts gave each scan points of the following ones. The scan starts are now used, with a warning.
- Matches of a modified metric are called analogues only when the precursor m/z differs from the library's by more than the MS1 tolerance. The others are candidates like those of an ordinary search, with their mass error, and count as candidate compounds on the Features tab.

## 3.0.0

### Added
- Tabs in workflow order (Data, Explore, Annotate, Features) in a page that fills the window; small and zoomed windows scroll as before.
- The Data tab is centred on the pairwise comparison, which starts when a run is read: heatmap, score histogram and network subtabs, the run overview in a side panel, and the chromatogram and processing settings in drop-downs.
- Feature table: one row per fragmented ion with its best library candidate, MS1 apex, fold change over the blank, synonym grouping by InChIKey, evidence plots, review marks with notes and CSV export.
- Printable run report, and session files that restore settings, candidates, review marks and network thresholds for the same run, without storing spectra.
- Library candidates and repeat-scan counts in network and spectrum exports; library provenance in the analysis record.
- Run overview with precursor charge and purity, a TIC preview and next steps.
- MS2 resolution presets, and a warning with a one-click fix when the MS2 tolerance does not suit the analyser, in either direction. An ion-trap preset is not carried over to the next file.
- Search for the MS2 spectra that contain given fragments and neutral losses.
- Preloaded public spectral libraries, downloaded from the site only when chosen; hits show accession, licence, reverse score and explained intensity.
- Library candidates are labelled across the explorer and the comparison views.
- The structure of the library compound beside its spectrum in the mirror plot and in the saved figure, and candidate lists on the Annotate and Features tabs to click or step through. Close alternatives count other compounds, not further library spectra of the same one.
- Search PubChem, from the mirror plot of a library match, for compounds with the mass of the ion and a structure like the library compound. It asks before the structure and mass range are sent.
- Minimum matched peaks and merging of repeat MS2 scans for comparisons, a list of the top pairs, and more control over the heatmap and network.
- Elution map: ions against ions in retention time. A match is one solid block, as large as the ions elute and coloured by the score of their averaged MS2 spectra; clicking it shows the mirror plot, both ion chromatograms and the scans behind it. Colour, trace and block options, an outline for matches whose precursors differ by more than a chosen m/z, PNG and CSV export.
- The absolute minimum intensity is a main setting next to the relative one. The run overview gives the median base peak to choose it by, and warns when the limit empties half of the spectra or more.
- Guidance where it is needed: how to read the heatmap and the network, what each metric measures, what shifted peaks mean, the next step in Annotate, and why a list or network is empty, with a button that repeats the comparison with the modified metric.

### Changed
- The mirror plot is a docked panel instead of a window that covers the results.
- In runs with more spectra than the heatmap has pixels, the readout gives the score that the point shows, and a click opens the best pair there instead of zooming in.
- An absolute minimum intensity no longer removes peaks from library spectra, whose intensities are only relative.
- The built-in example has compound families that plain cosine links and others that need modified cosine.
- Command-line documentation moved to `docs/CLI.md`.

### Fixed
- After an update of the website, browsers could combine cached files of the old version with new ones. The code of each version now has its own address.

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
