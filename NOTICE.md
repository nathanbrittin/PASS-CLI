# Third-party data

The PASS software is under the [MIT licence](LICENSE.md). The spectral libraries that the website offers for download are **not**: they are derived from the works below and keep their licences. Their authors do not endorse PASS. Enveda-180 and the GNPS community libraries are offered separately and are never merged with MassBank and MSnLib.

The libraries are not stored in this repository. `tools/build-libraries.mjs` builds them when the website is deployed, and writes `web/libraries/built/attribution.html`, which the website links to. That page names the authors, copyright holders and publications of every MassBank contributor whose records are included.

## OpenChemLib JS 9.26.0

Draws the structures of library compounds. Copyright (c) 2015-2017, cheminfo, under the BSD 3-Clause licence in [`web/vendor/openchemlib/LICENSE`](web/vendor/openchemlib/LICENSE). `web/vendor/openchemlib/openchemlib.js` is the unmodified `dist/openchemlib.js` of the npm package `openchemlib`; [source code](https://github.com/cheminfo/openchemlib-js).

## OpenTFRaw 2.0.0, as modified by mzLab

Reads Thermo `.raw` files, on the website and the command line. OpenTFRaw is by Nathan Riley / Sigilweaver under the Apache License 2.0 ([`LICENSE`](crates/vendor/opentfraw/LICENSE)); the modifications are mzLab's, Copyright (c) 2026 Federico Cristaudo, under the MIT licence ([`LICENSE-MZLAB`](crates/vendor/opentfraw/LICENSE-MZLAB)) and described in [`MODIFICHE-MZLAB.md`](crates/vendor/opentfraw/MODIFICHE-MZLAB.md). Copied from [mzLab](https://github.com/mzCommons/mzlab) with its sources unchanged. Neither is affiliated with Thermo Fisher Scientific, and no Thermo software is used or included.

## mzLab readers

Read Shimadzu `.lcd` files, Waters `.raw` folders and SCIEX `.wiff` runs, on the website and the command line. Copyright (c) 2026 Federico Cristaudo, under the MIT licence ([`LICENSE`](crates/vendor/mzlab/LICENSE)). The crates `mzlab-core`, `mzlab-lettori`, `mzlab-picchi` and `mzlab-parquet` are copied from [mzLab](https://github.com/mzCommons/mzlab) at commit `92ced82`, without tests and examples; changes by PASS are marked `PASS:` in the sources and described in each `Cargo.toml`. mzLab's readers were written from the files and public documentation, with OpenWRaw, OpenSXRaw and OpenSZRaw (Apache-2.0) as guides and the Shimadzu Q-TOF layout from rawbridge's `sage-plus-shimadzu` (Apache-2.0). Neither PASS nor mzLab is affiliated with Waters, SCIEX or Shimadzu, and no software of theirs is used or included.

## OpenReadout 0.5.0

Reads Bruker (timsTOF and BAF) and Agilent MassHunter `.d` folders, on the website and the command line. Copyright (c) 2026 The OpenReadout Authors, under the [MIT](crates/vendor/openreadout/LICENSE-MIT) or [Apache 2.0](crates/vendor/openreadout/LICENSE-APACHE) licence, at your option; the project's own notice is [`NOTICE`](crates/vendor/openreadout/NOTICE). Four crates are copied from [OpenReadout](https://github.com/openreadout/openreadout) with their sources unchanged, without tests, examples and unused codecs. Neither PASS nor OpenReadout is affiliated with Bruker or Agilent, and no software of theirs is used or included.

## MSnLib v7

Corinna Brungs, Robin Schmid and Tomáš Pluskal, *MSnLib mass spectral libraries*, [doi:10.5281/zenodo.21105617](https://doi.org/10.5281/zenodo.21105617), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

Please cite the publication if you use these spectra: *Nature Methods* 22, 2028–2031 (2025), [doi:10.1038/s41592-025-02813-0](https://doi.org/10.1038/s41592-025-02813-0).

## MassBank 2026.11

MassBank consortium and contributors, *MassBank data release 2026.11*, [doi:10.5281/zenodo.24082491](https://doi.org/10.5281/zenodo.24082491).

Every MassBank record states its own licence. Only records under [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) or [Data licence Germany, attribution 2.0 (dl-de/by-2-0)](https://www.govdata.de/dl-de/by-2-0) are included. Each entry of the built libraries carries its accession and licence.

## Enveda-180

Christoph A. Krettler, Tobias Kind, Erik DeBloois, Marie Killian, John Prince, James Taylor, Yojana Gadiya, Daniel Domingo-Fernández, August Allen, Viswa Colluru and David Healey, *Enveda-180: generation of a large open multimodal MS/MS and ion mobility spectral library for drug-like small molecules*, release of 2026-07-13, [doi:10.5281/zenodo.21346580](https://doi.org/10.5281/zenodo.21346580), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The filtered release is used.

## GNPS community libraries

Spectra that the community deposited at [GNPS](https://library.gnps2.org/). [GNPS states](https://ccms-ucsd.github.io/GNPSDocumentation/browselibraries/) that reference spectra contributed directly to GNPS are under [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/) by default. Imported, propagated, synthesis and aggregated libraries, the NIST match set and the MSnLib copies are not included; `tools/build-libraries.mjs` lists the libraries that are.

GNPS publishes no versions, so each build holds a snapshot; its download date and the checksum of every file are recorded in `web/libraries/catalog.json`. The entries are of variable quality and are not curated by PASS. Please cite *Nature Biotechnology* 34, 828–837 (2016), [doi:10.1038/nbt.3597](https://doi.org/10.1038/nbt.3597).

## Changes made

Only MS2 records are kept, and from MassBank only those of electrospray-type instruments that are not deprecated. Each peak list is reduced to the peaks of at least 1% of the base peak, at most the 100 most intense, with m/z rounded to 4 decimals and intensity scaled to 1–999. Metadata is reduced to name, precursor m/z, ion mode, adduct, formula, SMILES, InChIKey, collision energy, accession and licence. MSnLib and Enveda-180 are reduced to one spectrum per compound, adduct and ion mode, and Enveda-180 to common ion forms without dimers; GNPS records are not deduplicated.
