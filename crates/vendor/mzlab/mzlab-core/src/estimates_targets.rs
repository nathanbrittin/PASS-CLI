//! The plan parameters the measures of `estimate/1` can set (`TARGETS`): the step, the parameter, the axis and algorithm it needs and how the
//! value is made from the measure. `estimates.rs` walks the table to write the proposals; a test of the CLI checks every entry against the registry.

use super::drift;

/// How a measure becomes the value of its parameter: as it is, or as the band from half to twice the measure, in seconds (a width in minutes).
#[derive(PartialEq)]
pub(super) enum Via {
    Same,
    Band,
    /// Half the points a peak has (median FWHM over median MS1 cycle), at least 3 (R-pts-1 of `llm params`); needs the `cycle` measure too.
    Points,
}

/// A parameter of a step a measure can set: the measure, the step id, the parameter, the axis it needs (`""` any), how the value is made and
/// the algorithm the parameter belongs to (`""` none).
pub(super) struct Target {
    pub(super) measure: &'static str,
    pub(super) step: &'static str,
    pub(super) param: &'static str,
    pub(super) axis: &'static str,
    pub(super) via: Via,
    pub(super) algorithm: &'static str,
}

const fn t(
    measure: &'static str,
    step: &'static str,
    param: &'static str,
    axis: &'static str,
) -> Target {
    Target {
        measure,
        step,
        param,
        axis,
        via: Via::Same,
        algorithm: "",
    }
}

/// The parameters the measures map to (each exists in the descriptor of its step; a test of the CLI walks the registry).
pub(super) const TARGETS: &[Target] = &[
    t("noise_floor", "features.detect", "floor", ""),
    t("min_height", "features.detect", "min_height", ""),
    t("defect", "features.detect", "mass_defect", "Da"),
    t("noise_floor", "features.gapfill", "floor", ""),
    t("ppm", "features.align", "ppm", "ppm"),
    t("ppm", "features.gapfill", "ppm", "ppm"),
    t("da", "features.align", "tol_da", "Da"),
    t("da", "features.gapfill", "tol_da", "Da"),
    t("rt_tol", "features.gapfill", "rt_tol", ""),
    // the width a CentWave peak may have: the other algorithms have no width parameter (`min_width` is already a multiple of the FWHM)
    Target {
        via: Via::Band,
        algorithm: "centwave",
        ..t("fwhm", "features.detect", "peak_width_s", "")
    },
    // every algorithm has `min_points`
    Target {
        via: Via::Points,
        ..t("fwhm", "features.detect", "min_points", "")
    },
    // the end of the dead volume of the unit-resolution series (the void front is not chromatography)
    t("dead", "tp.dig_lr", "rt_min", "Da"),
];

/// The `(step, param, algorithm)` triples the proposals can set (`""`: a common parameter), for the test that checks them against the registry.
pub fn targets() -> Vec<(&'static str, &'static str, &'static str)> {
    let drift = drift::STEPS.iter().map(|&s| (s, "rt_warp", ""));
    TARGETS
        .iter()
        .map(|t| (t.step, t.param, t.algorithm))
        .chain(drift)
        .collect()
}

/// What a named preset writes for a parameter a measure can set: `(step, preset, param, value)`. Core cannot see the registry of the steps (the
/// `.wasm` that answers `estimate_set` has none), so the values are copied here; a test of the CLI checks every row against the registry.
pub const PRESET_VALUES: &[(&str, &str, &str, f64)] = &[
    ("features.detect", "hr", "floor", 20_000.0),
    ("features.detect", "hr", "min_height", 200_000.0),
    ("features.detect", "orbitrap", "floor", 20_000.0),
    ("features.detect", "orbitrap", "min_height", 200_000.0),
    ("features.detect", "nominal", "floor", 1_000.0),
    ("features.detect", "nominal", "min_height", 2_500.0),
    ("features.align", "unit", "tol_da", 0.5),
    ("features.align", "orbitrap", "ppm", 5.0),
    ("features.gapfill", "unit", "tol_da", 0.5),
    ("features.gapfill", "orbitrap", "ppm", 5.0),
];

/// The value the preset a plan names writes for `param` of `step`, when it writes one.
pub(super) fn preset_value(step: &str, preset: &str, param: &str) -> Option<f64> {
    PRESET_VALUES
        .iter()
        .find(|r| r.0 == step && r.1 == preset && r.2 == param)
        .map(|r| r.3)
}
