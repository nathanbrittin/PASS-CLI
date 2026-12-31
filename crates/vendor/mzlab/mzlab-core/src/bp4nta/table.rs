//! The fields of the sheet, in the order of the Study Reporting Tool (methods: study design, data acquisition, data processing and analysis; results:
//! data outputs, QA/QC metrics), each with what the tool asks for; and the step ids counted as statistics or annotation.

/// One row of `FIELDS`: `f!(id, section, category, subcategory, asks)`.
macro_rules! f {
    ($id:expr, $section:expr, $category:expr, $sub:expr, $asks:expr $(,)?) => {
        Field {
            id: $id,
            section: $section,
            category: $category,
            sub: $sub,
            asks: $asks,
        }
    };
}

const M: &str = "Methods";
const R: &str = "Results";
const SD: &str = "Study Design";
const DA: &str = "Data Acquisition";
const DP: &str = "Data Processing & Analysis";
const DO: &str = "Data Outputs";
const QC: &str = "QA/QC Metrics";

pub const FIELDS: &[Field] = &[
    f!(
        "objectives",
        M,
        SD,
        "Objectives & Scope",
        "study objectives and the chemical space in scope"
    ),
    f!(
        "samples",
        M,
        SD,
        "Sample Information & Preparation",
        "samples analysed: number, kinds, replicates, series"
    ),
    f!(
        "sample_prep",
        M,
        SD,
        "Sample Information & Preparation",
        "collection, storage, extraction and clean-up"
    ),
    f!(
        "qc_samples",
        M,
        SD,
        "QC Spikes & Samples",
        "blanks and QC samples run with the study"
    ),
    f!(
        "qc_spikes",
        M,
        SD,
        "QC Spikes & Samples",
        "spiked standards: names, levels, when added"
    ),
    f!(
        "sequence",
        M,
        DA,
        "Analytical Sequence",
        "injection order, randomisation, replicate injections"
    ),
    f!(
        "chromatography",
        M,
        DA,
        "Chromatography",
        "column, mobile phases, gradient, flow, temperature"
    ),
    f!(
        "instrument",
        M,
        DA,
        "Mass Spectrometry",
        "instrument, ion source, resolution, scan modes"
    ),
    f!(
        "polarity",
        M,
        DA,
        "Mass Spectrometry",
        "ionisation polarity of each file"
    ),
    f!(
        "conversion",
        M,
        DA,
        "Mass Spectrometry",
        "conversion of the vendor files (program, version)"
    ),
    f!(
        "software",
        M,
        DP,
        "Data Processing",
        "software, version and build"
    ),
    f!(
        "workflow",
        M,
        DP,
        "Data Processing",
        "processing steps and their algorithms, in order"
    ),
    f!(
        "parameters",
        M,
        DP,
        "Data Processing",
        "every processing parameter, with its fingerprint"
    ),
    f!(
        "resources",
        M,
        DP,
        "Data Processing",
        "libraries, suspect lists and rule sets, with versions"
    ),
    f!(
        "decisions",
        M,
        DP,
        "Data Processing",
        "manual acts of the analyst"
    ),
    f!(
        "statistics",
        M,
        DP,
        "Statistical & Chemometric Analysis",
        "statistical and chemometric methods"
    ),
    f!(
        "annotation",
        M,
        DP,
        "Annotation & Identification",
        "annotation steps and the sources searched"
    ),
    f!(
        "confidence_scale",
        M,
        DP,
        "Annotation & Identification",
        "the confidence scale used for identifications"
    ),
    f!(
        "stat_outputs",
        R,
        DO,
        "Statistical & Chemometric Outputs",
        "the statistical results produced"
    ),
    f!(
        "identifications",
        R,
        DO,
        "Identification & Confidence Levels",
        "identified features and their confidence levels"
    ),
    f!(
        "acquisition_qaqc",
        R,
        QC,
        "Data Acquisition QA/QC",
        "QC sample measures: mass error, RT and area spread"
    ),
    f!(
        "reproducibility",
        R,
        QC,
        "Data Processing & Analysis QA/QC",
        "fingerprints that let the run be checked and repeated"
    ),
    f!(
        "limits",
        R,
        QC,
        "Data Processing & Analysis QA/QC",
        "known limits of the run"
    ),
];

/// The steps counted as statistics, and the prefixes counted as annotation.
pub(super) const STAT_STEPS: &[&str] = &[
    "table.stats",
    "table.pca",
    "table.kmd",
    "table.compare",
    "table.kinetic_class",
    "table.halogen",
];
pub(super) const ANNOT_PREFIX: &[&str] = &[
    "formula.",
    "spectra.lookup",
    "attributio",
    "structure.",
    "tp.",
];
pub(super) const ANNOT_RESOURCES: &[&str] = &["library", "suspects", "transformations", "rules"];

/// One field of the sheet (declared last: the size check measures a struct up to the next item).
pub struct Field {
    pub id: &'static str,
    pub section: &'static str,
    pub category: &'static str,
    pub sub: &'static str,
    /// What the reporting tool asks for, in one line.
    pub asks: &'static str,
}
