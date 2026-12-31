//! What the readers of this crate leave out of the mzML (`Lettore::not_carried`), with the reason; written in `conversion/1` (docs/agenti/extending.md).

use mzlab_core::conv::{IDENTITY, NOT_DECODED, OUT_OF_MODEL, WITHOUT_TERM};

/// Gaps of the numpress reader.
pub const NUMPRESS: &[(&str, &str)] = &[
    (
        "dataProcessing, referenceableParamGroup and scanSettings of the source",
        OUT_OF_MODEL,
    ),
    (
        "cvParams the writer does not know (carried as userParam)",
        WITHOUT_TERM,
    ),
];

/// Gaps of the reader of `analysis.baf`.
pub const BRUKER_BAF: &[(&str, &str)] = &[
    (
        "lines of a spectrum that has a profile, and the third array of the lines",
        OUT_OF_MODEL,
    ),
    (
        "variables of each spectrum beyond isolation, energy, charge and scan range",
        OUT_OF_MODEL,
    ),
    (
        "analysis.baf_xtr, .mcf and result files next to the data",
        OUT_OF_MODEL,
    ),
];

/// Gaps of the reader of the flex series.
pub const BRUKER_FLEX: &[(&str, &str)] = &[
    (
        "parameters of each spectrum beyond spot, laser shots, precursor and polarity",
        OUT_OF_MODEL,
    ),
    (
        "processed spectra and peak lists of the maker (pdata: 1r, peaklist.xml; the .mcf containers after the raw ones)",
        OUT_OF_MODEL,
    ),
];

/// Gaps of the reader of the FT-ICR runs kept in `.mcf` containers (docs/agenti/bruker-mcf.md).
pub const BRUKER_MCF: &[(&str, &str)] = &[
    ("lines of a spectrum that has a profile", OUT_OF_MODEL),
    (
        "parameters of each spectrum beyond spot, precursor and polarity",
        OUT_OF_MODEL,
    ),
    (
        "results of the maker's programs next to the data (the containers after the raw ones, peaks.sqlite)",
        OUT_OF_MODEL,
    ),
];

/// `.UIMF` files (docs/agenti/uimf.md).
pub const UIMF: &[(&str, &str)] = &[
    ("spectrum and drift time of each single scan", OUT_OF_MODEL),
    (
        "parameters of each frame beyond number, type and start (pressures, voltages, temperatures)",
        OUT_OF_MODEL,
    ),
    (
        "residual mass error coefficients a2 to f2, and the tables of the binary logs",
        NOT_DECODED,
    ),
];

/// `.mbi` files (docs/agenti/mobilion-mbi.md).
pub const MBI: &[(&str, &str)] = &[
    ("spectrum and drift time of each single scan", OUT_OF_MODEL),
    (
        "attributes of each frame beyond polarity, start, collision energy and time between scans",
        OUT_OF_MODEL,
    ),
    (
        "calibrations of the drift time and of the collision cross section",
        NOT_DECODED,
    ),
];

/// Labelled text files (docs/agenti/jcamp.md).
pub const JCAMP: &[(&str, &str)] = &[
    ("blocks that are not mass spectra", OUT_OF_MODEL),
    (
        "labels that only describe how the points are written",
        OUT_OF_MODEL,
    ),
    ("owner and origin", IDENTITY),
];

/// Spectra saved as plain text (docs/agenti/peak-text.md).
pub const PEAK_TEXT: &[(&str, &str)] = &[
    ("charge written after a fragment", OUT_OF_MODEL),
    ("comments", OUT_OF_MODEL),
];

/// IONTOF files (docs/agenti/iontof.md).
pub const IONTOF: &[(&str, &str)] = &[
    (
        "the pixel of each ion: the spectra add up the whole surface",
        OUT_OF_MODEL,
    ),
    (
        "images, depth profiles and peak lists of the maker's program, counts corrected for the dead time",
        OUT_OF_MODEL,
    ),
    (
        "readings of the instrument over the run (PropertyTrends)",
        OUT_OF_MODEL,
    ),
];

/// TofDaq `.h5` files (docs/agenti/tofwerk.md).
pub const TOFWERK: &[(&str, &str)] = &[
    (
        "readings of the instrument over the run (TwData: voltages, pressures, temperatures)",
        OUT_OF_MODEL,
    ),
    (
        "segments of a buffer that adds up many blocks: their sum is the spectrum",
        OUT_OF_MODEL,
    ),
    (
        "events of the detector (EventList), images and raw data of the acquisition card",
        NOT_DECODED,
    ),
    (
        "saturation warnings, integration limits of the peaks, the acquisition log and the configuration file",
        OUT_OF_MODEL,
    ),
];

/// `.spc` files (docs/agenti/small-formats.md).
pub const SPC: &[(&str, &str)] = &[
    ("log of what the program did to the file", IDENTITY),
    ("noise and peak point of each sub-file", OUT_OF_MODEL),
];

/// `.mea` files (docs/agenti/small-formats.md).
pub const GAS_MEA: &[(&str, &str)] = &[(
    "map of the signal over drift time and retention time",
    OUT_OF_MODEL,
)];

/// `ser` and `fid` of the FT-ICR instruments (docs/agenti/bruker-ftms.md).
pub const BRUKER_FTMS: &[(&str, &str)] = &[
    (
        "the signal itself: the spectrum computed from it is given",
        OUT_OF_MODEL,
    ),
    (
        "the ion chosen for each spectrum by a run that chooses them by itself (Auto MS/MS)",
        OUT_OF_MODEL,
    ),
    (".mcf and result files next to the data", OUT_OF_MODEL),
];

/// `.run` files of the Axima instruments (docs/agenti/axima-run.md).
pub const AXIMA_RUN: &[(&str, &str)] = &[
    ("peaks and labels of the maker's program", OUT_OF_MODEL),
    ("voltages and laser settings", NOT_DECODED),
    ("points of the calibration", OUT_OF_MODEL),
];

/// `MsData.FFC` and `MsData.FFT` of the first AccuTOF (docs/agenti/fastflight.md).
pub const FASTFLIGHT: &[(&str, &str)] = &[
    ("tables of the run (AcquisitionData)", NOT_DECODED),
    ("analog traces (Analog1, Analog2)", NOT_DECODED),
    ("settings of the digitizer", NOT_DECODED),
];

/// `.raw` files of TotalChrom (docs/agenti/small-formats.md).
pub const TOTALCHROM: &[(&str, &str)] = &[
    ("settings of the chromatograph in the method", NOT_DECODED),
    ("sums of the file", OUT_OF_MODEL),
];

/// `.mzDB` files (docs/agenti/small-formats.md).
pub const MZDB: &[(&str, &str)] = &[
    ("chromatograms of the file", NOT_DECODED),
    ("half widths of the fitted peaks", OUT_OF_MODEL),
    ("list of the programs that wrote the file", OUT_OF_MODEL),
];

/// `.gaml` files (docs/agenti/small-formats.md).
pub const GAML: &[(&str, &str)] = &[
    (
        "table of the peaks found by the maker's program",
        OUT_OF_MODEL,
    ),
    ("log of the state of the instrument", OUT_OF_MODEL),
    ("traces and spectra of other techniques", OUT_OF_MODEL),
];

/// `.animl` files (docs/agenti/small-formats.md).
pub const ANIML: &[(&str, &str)] = &[
    ("tables of the method", OUT_OF_MODEL),
    ("audit trail and signatures", IDENTITY),
    ("results of other techniques", OUT_OF_MODEL),
];

/// `.xms` files (docs/agenti/varian-xms.md).
pub const VARIAN_XMS: &[(&str, &str)] = &[
    (
        "names of the compounds, their retention times and the results of the maker's program",
        OUT_OF_MODEL,
    ),
    (
        "resolution and detector settings of each event",
        OUT_OF_MODEL,
    ),
    (
        "tables of the tuning and method of the chromatograph",
        OUT_OF_MODEL,
    ),
];

/// `.uep` packages (docs/agenti/waters-uep.md).
pub const UEP: &[(&str, &str)] = &[
    ("flags of each point", NOT_DECODED),
    (
        "methods of the instruments, mass calibration and tuning",
        OUT_OF_MODEL,
    ),
    (
        "peaks, components and results of the maker's program",
        OUT_OF_MODEL,
    ),
];

/// `.peg` and `.smp` files (docs/agenti/leco.md).
pub const LECO: &[(&str, &str)] = &[
    ("status of each spectrum", NOT_DECODED),
    (
        "methods of the chromatograph and of the autosampler, mass calibration and tuning",
        OUT_OF_MODEL,
    ),
    (
        "peaks, compounds and results of the maker's program",
        OUT_OF_MODEL,
    ),
];

/// `.sms` files (docs/agenti/varian-sms.md).
pub const VARIAN_SMS: &[(&str, &str)] = &[
    (
        "kind of the scans (MS/MS, selected ions) and the precursor: every scan is written as MS1",
        NOT_DECODED,
    ),
    (
        "names of the compounds and the results of the maker's program",
        OUT_OF_MODEL,
    ),
    (
        "tables of the tuning and method of the chromatograph",
        OUT_OF_MODEL,
    ),
];

/// `.t2d` files (docs/agenti/sciex-t2d.md).
pub const SCIEX_T2D: &[(&str, &str)] = &[
    (
        "calibration the instrument started from, when another is in use",
        OUT_OF_MODEL,
    ),
    (
        "header values with no known meaning, or known only in part (plate position, laser)",
        NOT_DECODED,
    ),
];

/// Isodat files (docs/agenti/isodat.md).
pub const ISODAT: &[(&str, &str)] = &[
    (
        "ratio traces of the maker, computed from the intensities",
        OUT_OF_MODEL,
    ),
    (
        "methods, gas configuration, background and peak detection settings",
        NOT_DECODED,
    ),
];

/// `.iarc` files (docs/agenti/iarc.md).
pub const IARC: &[(&str, &str)] = &[
    (
        "methods, tuning of the source, amplifier offsets, integration settings and messages of the run",
        NOT_DECODED,
    ),
    (
        "signals of the elemental analyser that the archive names without their points",
        OUT_OF_MODEL,
    ),
];

/// ELEMENT `.dat` files (docs/agenti/element-dat.md).
pub const ELEMENT: &[(&str, &str)] = &[
    (
        "each reading over the top of a peak: a point is their mean",
        OUT_OF_MODEL,
    ),
    (
        "method, tune parameters and names of the isotopes (.met, .tpf, .inf)",
        NOT_DECODED,
    ),
];

/// Gaps of the reader of the ion traps.
pub const BRUKER_YEP: &[(&str, &str)] = &[
    ("line spectra beside the profiles", OUT_OF_MODEL),
    (
        "electron transfer: the spectra of a run with the reagent source on name no dissociation",
        NOT_DECODED,
    ),
];

/// Gaps of the timsTOF reader.
pub const BRUKER: &[(&str, &str)] = &[
    (
        "image positions, regions and tables beyond Frames and GlobalMetadata (TSF)",
        OUT_OF_MODEL,
    ),
    (
        "chromatography-data-pre.sqlite, .mcf and .baf next to the data",
        OUT_OF_MODEL,
    ),
];

/// Gaps of a timsTOF run with frames whose `TimsCalibration` gives no 1/K0.
pub const BRUKER_NO_MOBILITY: &[(&str, &str)] = &[
    ("inverse mobility 1/K0 of each point", NOT_DECODED),
    (
        "image positions, regions and tables beyond Frames and GlobalMetadata (TSF)",
        OUT_OF_MODEL,
    ),
    (
        "chromatography-data-pre.sqlite, .mcf and .baf next to the data",
        OUT_OF_MODEL,
    ),
];

/// Gaps of the reader of an LCMS-IT-TOF `.lcd`.
pub const SHIMADZU_ITTOF: &[(&str, &str)] = &[
    (
        "charge of the precursor, collision energy and isolation width, method, tuning, temperature and error logs",
        NOT_DECODED,
    ),
    ("operator, computer, paths and file names", IDENTITY),
];

/// Gaps of the reader of a Q-TOF `.lcd`.
pub const SHIMADZU_QTOF: &[(&str, &str)] = &[
    ("centroids of a scan that has a profile", OUT_OF_MODEL),
    (
        "collision energy and isolation width of the dependent scans, method, Acquisition Status, temperature and vacuum logs",
        NOT_DECODED,
    ),
    ("operator, computer, paths and file names", IDENTITY),
];

/// `.epos` and `.pos` files of an atom probe (docs/agenti/rare.md, also for the formats below).
pub const ATOMPROBE: &[(&str, &str)] = &[
    (
        "place of each ion in the specimen and on the detector, and its own m/z",
        OUT_OF_MODEL,
    ),
    (
        "flight time, voltages, pulses and multiplicity of each ion",
        OUT_OF_MODEL,
    ),
];

/// `.bin` files of the MIBIscope.
pub const MIBI: &[(&str, &str)] = &[
    (
        "spectrum of each pixel: a spectrum is a row of the image",
        OUT_OF_MODEL,
    ),
    ("width and height of each pulse", OUT_OF_MODEL),
];

/// `.raw` files of the TRIFT instruments.
pub const TRIFT: &[(&str, &str)] = &[
    (
        "point of the surface of each ion: a spectrum is a pass over the whole surface",
        NOT_DECODED,
    ),
    ("points of the calibration", OUT_OF_MODEL),
];

/// `.mcd` files of the imaging mass cytometers.
pub const HYPERION: &[(&str, &str)] = &[
    (
        "pictures of the slide: panoramas, before and after the ablation",
        OUT_OF_MODEL,
    ),
    ("place of the regions on the slide", OUT_OF_MODEL),
];

/// Runs of the ICP-TOF instruments of Nu Instruments.
pub const NU: &[(&str, &str)] = &[
    (
        "raw samples, pulses and blanked masses (.raw, .pulse, .autob): the areas of the peaks are read",
        OUT_OF_MODEL,
    ),
    ("the limits between which each peak was added up", OUT_OF_MODEL),
    ("path of the laser (laser.info)", OUT_OF_MODEL),
];

/// `.im` files of the CAMECA ion microprobes.
pub const CAMECA: &[(&str, &str)] = &[
    (
        "count of each pixel: a spectrum is a whole image of the depth profile",
        OUT_OF_MODEL,
    ),
    ("settings of the magnet and of the detectors", NOT_DECODED),
    (
        "images of a detector that has no mass (secondary electrons)",
        OUT_OF_MODEL,
    ),
];

/// `.sac` files of Quadstar.
pub const QUADSTAR: &[(&str, &str)] = &[
    (
        "blocks of a cycle that are not a range of masses (state of the instrument, digital inputs)",
        NOT_DECODED,
    ),
    (
        "values over the full scale of the detector: the file has no number for them",
        OUT_OF_MODEL,
    ),
];

/// `.datx` files of the Advion expression CMS.
pub const ADVION: &[(&str, &str)] = &[
    (
        "points of zero between the first and the last of a run of them",
        OUT_OF_MODEL,
    ),
    ("log of the run", OUT_OF_MODEL),
    (
        "traces the maker's program computes (.scalar)",
        OUT_OF_MODEL,
    ),
];

/// `.op` and `.xml` files of the SHRIMP ion microprobes.
pub const SHRIMP: &[(&str, &str)] = &[
    (
        "parts of a count: a point is the sum of the parts of one scan",
        OUT_OF_MODEL,
    ),
    (
        "settings of each mass beyond its value and its counting time",
        OUT_OF_MODEL,
    ),
];

/// `.icp` files of the ICP-MS ChemStation (docs/agenti/agilent-icp.md).
pub const ICPCHEM: &[(&str, &str)] = &[
    (
        "a number for each mass in the table of the elements, not known",
        NOT_DECODED,
    ),
    (
        "steps of the tune (acqinfo.icp) and results of the quantitation (quant.01)",
        NOT_DECODED,
    ),
];

/// Quadera measurement files (docs/agenti/small-formats.md).
pub const QMP: &[(&str, &str)] = &[
    ("instrument settings", NOT_DECODED),
    ("display layout", OUT_OF_MODEL),
];

/// Hiden MASsoft experiments (docs/agenti/small-formats.md).
pub const HIDEN: &[(&str, &str)] = &[
    (
        "sweeps over a quantity that is not the mass: a trace has the sum of each",
        OUT_OF_MODEL,
    ),
    ("ranges of the amplifier", NOT_DECODED),
    ("notes and look of the plots (.ann)", NOT_DECODED),
];
