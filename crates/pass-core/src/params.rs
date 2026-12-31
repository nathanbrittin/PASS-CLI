//! Analysis parameters. This is the JSON/TOML shape shared by the CLI and the web app.

use serde::{Deserialize, Serialize};
use std::str::FromStr;

/// m/z matching tolerance: `max(da, mz * ppm * 1e-6)`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Tolerance {
    pub da: f32,
    pub ppm: f32,
}

impl Default for Tolerance {
    fn default() -> Self {
        Self { da: 0.01, ppm: 10.0 }
    }
}

impl Tolerance {
    #[inline]
    pub fn at(&self, mz: f32) -> f32 {
        self.da.max(mz * self.ppm * 1e-6)
    }
}

/// How fragment peaks near the precursor are removed (MS2 only).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum PrecursorRemoval {
    /// Charge <= 1 or unknown: drop peaks above `precursor - window`.
    /// Charge >= 2: drop only peaks within `precursor ± window`, because
    /// singly charged fragments can lie above the precursor m/z.
    Auto,
    /// Drop only peaks within `precursor ± window`.
    Window,
    Off,
}

/// Per MS level preprocessing and weighting.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LevelParams {
    pub tolerance: Tolerance,
    /// Keep peaks >= this fraction of the spectrum's base peak.
    pub min_relative: f32,
    /// Absolute intensity floor.
    pub min_intensity: f32,
    /// Keep peaks >= factor * lowest non-zero intensity of the scan.
    pub noise_factor: Option<f32>,
    /// Keep only the N most intense peaks.
    pub top_n: Option<u32>,
    pub precursor_removal: PrecursorRemoval,
    pub precursor_window_da: f32,
    /// MS1 only: remove ions present in at least this fraction of spectra.
    pub background_fraction: Option<f32>,
    /// Intensity exponent used by `cosine`.
    pub intensity_power: f32,
    /// m/z exponent used by `cosine`.
    pub mz_power: f32,
}

impl LevelParams {
    pub fn ms1() -> Self {
        Self {
            tolerance: Tolerance::default(),
            min_relative: 0.001,
            min_intensity: 0.0,
            noise_factor: None,
            top_n: Some(500),
            precursor_removal: PrecursorRemoval::Off,
            precursor_window_da: 1.6,
            background_fraction: None,
            intensity_power: 0.5,
            mz_power: 0.0,
        }
    }

    pub fn ms2() -> Self {
        Self {
            min_relative: 0.01,
            top_n: None,
            precursor_removal: PrecursorRemoval::Auto,
            ..Self::ms1()
        }
    }
}

/// Molecular-network edge selection (GNPS-like defaults).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct NetworkParams {
    pub min_score: f32,
    pub min_matched: u32,
    /// An edge is kept only if each end is among the other's top K.
    pub top_k: u32,
    /// Edges are added strongest first; one that would make a cluster exceed this many spectra is skipped
    /// (0 = no limit).
    pub max_component: u32,
}

impl Default for NetworkParams {
    fn default() -> Self {
        Self {
            min_score: 0.7,
            min_matched: 6,
            top_k: 10,
            max_component: 100,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Params {
    pub ms1: LevelParams,
    pub ms2: LevelParams,
    /// Centroid spectra that the file declares as profile.
    pub centroid_profile: bool,
    /// With a blank file, keep an MS1 peak only if it is at least this many
    /// times more intense than the most intense matching blank peak.
    pub blank_fold: f32,
    pub network: NetworkParams,
    /// Read what is complete of a file that is cut off, instead of refusing it.
    pub read_partial: bool,
}

impl Default for Params {
    fn default() -> Self {
        Self {
            ms1: LevelParams::ms1(),
            ms2: LevelParams::ms2(),
            centroid_profile: true,
            blank_fold: 3.0,
            network: NetworkParams::default(),
            read_partial: false,
        }
    }
}

impl Params {
    pub fn level(&self, ms_level: u8) -> &LevelParams {
        if ms_level == 1 {
            &self.ms1
        } else {
            &self.ms2
        }
    }

    /// Reject values that would silently destroy data or make no sense.
    // `!(x >= 0.0)` is deliberate: unlike `x < 0.0` it also rejects NaN.
    #[allow(clippy::neg_cmp_op_on_partial_ord)]
    pub fn validate(&self) -> Result<(), String> {
        for (name, l) in [("ms1", &self.ms1), ("ms2", &self.ms2)] {
            let t = l.tolerance;
            if !(t.da >= 0.0 && t.ppm >= 0.0 && (t.da > 0.0 || t.ppm > 0.0) && t.da.is_finite() && t.ppm.is_finite()) {
                return Err(format!("{name}.tolerance: da and ppm must be >= 0 and not both zero"));
            }
            if !(0.0..1.0).contains(&l.min_relative) {
                return Err(format!("{name}.min_relative must be in [0, 1)"));
            }
            if !(l.min_intensity >= 0.0) || !(l.precursor_window_da >= 0.0) {
                return Err(format!("{name}: intensity floor and precursor window must be >= 0"));
            }
            if l.noise_factor.is_some_and(|f| !(f >= 0.0)) {
                return Err(format!("{name}.noise_factor must be >= 0"));
            }
            if l.top_n == Some(0) {
                return Err(format!("{name}.top_n must be >= 1"));
            }
            if l.background_fraction.is_some_and(|f| !(f > 0.0 && f <= 1.0)) {
                return Err(format!("{name}.background_fraction must be in (0, 1]"));
            }
            if !(l.intensity_power > 0.0) || !(l.mz_power >= 0.0) {
                return Err(format!("{name}: intensity_power must be > 0 and mz_power >= 0"));
            }
        }
        if !(self.blank_fold >= 0.0) {
            return Err("blank_fold must be >= 0".into());
        }
        if !(0.0..=1.0).contains(&self.network.min_score) || self.network.top_k == 0 {
            return Err("network: min_score must be in [0, 1] and top_k >= 1".into());
        }
        Ok(())
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum MetricKind {
    /// Cosine on `intensity^p * mz^m` (p, m from [`LevelParams`]; default sqrt intensity).
    Cosine,
    /// MassBank preset: cosine on `mz^2 * sqrt(intensity)`.
    WeightedCosine,
    /// Weighted spectral entropy similarity (Li et al. 2021).
    Entropy,
    /// `sum(min(p, q))` on sum-normalised intensities (1 - Bray-Curtis dissimilarity).
    BrayCurtis,
}

/// A metric plus whether precursor-shifted peak matches are allowed (MS2 only).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Metric {
    pub kind: MetricKind,
    pub modified: bool,
}

impl Metric {
    /// Canonical names, in the order shown to users.
    pub const NAMES: [&'static str; 8] = [
        "cosine",
        "weighted-cosine",
        "entropy",
        "bray-curtis",
        "modified-cosine",
        "modified-weighted-cosine",
        "modified-entropy",
        "modified-bray-curtis",
    ];

    pub fn name(&self) -> &'static str {
        let base = match self.kind {
            MetricKind::Cosine => 0,
            MetricKind::WeightedCosine => 1,
            MetricKind::Entropy => 2,
            MetricKind::BrayCurtis => 3,
        };
        Self::NAMES[base + if self.modified { 4 } else { 0 }]
    }
}

impl FromStr for Metric {
    type Err = String;

    /// Accepts canonical names plus the v1 names. `hellinger`/`bhattacharyya`
    /// map to cosine: it is identical to cosine on square-root intensities.
    fn from_str(s: &str) -> Result<Self, String> {
        let s = s.trim().to_ascii_lowercase().replace('_', "-");
        let (modified, base) = match s.strip_prefix("modified-").or_else(|| s.strip_prefix("mod-")) {
            Some(rest) => (true, rest),
            None => (false, s.as_str()),
        };
        let kind = match base {
            "cosine" | "hellinger" | "bhattacharyya" => MetricKind::Cosine,
            "weighted-cosine" | "weighted" => MetricKind::WeightedCosine,
            "entropy" | "spectral-entropy" => MetricKind::Entropy,
            "bray-curtis" | "bray" => MetricKind::BrayCurtis,
            _ => return Err(format!("unknown metric '{s}'; valid: {}", Self::NAMES.join(", "))),
        };
        Ok(Self { kind, modified })
    }
}
