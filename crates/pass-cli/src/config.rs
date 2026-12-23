//! The run configuration: what `--config` reads and every run writes back.

use pass_core::export::MatrixFormat;
use pass_core::{color, Metric, MetricKind, Params};
use serde::{Deserialize, Serialize};
use std::ffi::OsStr;
use std::path::{is_separator, Path, PathBuf};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum ImageFormat {
    Png,
    Svg,
    #[serde(alias = "jpg")]
    Jpeg,
}

impl ImageFormat {
    pub fn from_name(name: &str) -> Option<Self> {
        match name.to_ascii_lowercase().as_str() {
            "png" => Some(Self::Png),
            "svg" => Some(Self::Svg),
            "jpg" | "jpeg" => Some(Self::Jpeg),
            _ => None,
        }
    }

    pub fn extension(self) -> &'static str {
        match self {
            Self::Png => "png",
            Self::Svg => "svg",
            Self::Jpeg => "jpeg",
        }
    }
}

/// Chromatogram drawn along the heatmap axes.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Trace {
    Tic,
    #[default]
    Bpi,
}

impl Trace {
    pub fn name(self) -> &'static str {
        match self {
            Self::Tic => "TIC",
            Self::Bpi => "BPI",
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Heatmap {
    /// Image base path; defaults to the output base.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub path: Option<PathBuf>,
    /// Defaults to the extension of `path`, else PNG.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub format: Option<ImageFormat>,
    pub colormap: String,
    pub trace: Trace,
    pub smoothing: bool,
}

impl Default for Heatmap {
    fn default() -> Self {
        Self {
            path: None,
            format: None,
            colormap: color::COLORMAPS[0].to_string(),
            trace: Trace::default(),
            smoothing: false,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RunConfig {
    pub input: PathBuf,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub blank: Option<PathBuf>,
    /// Base of every output file; a `csv`, `tsv` or `json` extension selects the matrix format.
    pub output: PathBuf,
    #[serde(default = "default_metrics", with = "metric_names")]
    pub ms1_metrics: Vec<Metric>,
    #[serde(default = "default_metrics", with = "metric_names")]
    pub ms2_metrics: Vec<Metric>,
    /// Write network edges (CSV and GraphML).
    #[serde(default)]
    pub network: bool,
    /// Hide spectra similar to at least this fraction of the others from heatmaps and networks.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mask_promiscuous: Option<f32>,
    /// Absent: no heatmaps.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub heatmap: Option<Heatmap>,
    #[serde(default)]
    pub params: Params,
}

pub fn default_metrics() -> Vec<Metric> {
    vec![Metric {
        kind: MetricKind::Cosine,
        modified: false,
    }]
}

mod metric_names {
    use pass_core::Metric;
    use serde::{de::Error, Deserialize, Deserializer, Serializer};

    pub fn serialize<S: Serializer>(metrics: &[Metric], serializer: S) -> Result<S::Ok, S::Error> {
        serializer.collect_seq(metrics.iter().map(Metric::name))
    }

    pub fn deserialize<'de, D: Deserializer<'de>>(deserializer: D) -> Result<Vec<Metric>, D::Error> {
        Vec::<String>::deserialize(deserializer)?
            .iter()
            .map(|name| name.parse().map_err(D::Error::custom))
            .collect()
    }
}

/// `base` with `suffix` appended to its file name.
pub fn suffixed(base: &Path, suffix: &str) -> PathBuf {
    let mut path = base.as_os_str().to_owned();
    path.push(suffix);
    path.into()
}

fn lowercase_extension(path: &Path) -> Option<String> {
    path.extension().and_then(OsStr::to_str).map(str::to_ascii_lowercase)
}

/// Output base and matrix format named by an output path.
fn split_output(path: &Path) -> (PathBuf, MatrixFormat) {
    match lowercase_extension(path).as_deref() {
        Some("csv") => (path.with_extension(""), MatrixFormat::Csv),
        Some("tsv") => (path.with_extension(""), MatrixFormat::Tsv),
        Some("json") => (path.with_extension(""), MatrixFormat::Json),
        _ => (path.to_path_buf(), MatrixFormat::Csv),
    }
}

pub fn extension_of(format: MatrixFormat) -> &'static str {
    match format {
        MatrixFormat::Csv => "csv",
        MatrixFormat::Tsv => "tsv",
        MatrixFormat::Json => "json",
    }
}

/// Fail unless `path` names a file inside an existing directory.
pub fn check_output_path(path: &Path) -> Result<(), String> {
    let trailing_separator = path
        .as_os_str()
        .as_encoded_bytes()
        .last()
        .is_some_and(|&b| is_separator(char::from(b)));
    if trailing_separator || path.file_name().is_none() {
        return Err(format!(
            "output path must name a file, not a directory: '{}'",
            path.display()
        ));
    }
    match path.parent() {
        Some(dir) if !dir.as_os_str().is_empty() && !dir.is_dir() => {
            Err(format!("output directory does not exist: {}", dir.display()))
        }
        _ => Ok(()),
    }
}

fn absolute(path: &Path) -> Result<PathBuf, String> {
    std::path::absolute(path).map_err(|e| format!("invalid path '{}': {e}", path.display()))
}

impl RunConfig {
    pub fn from_file(path: &Path) -> Result<Self, String> {
        let text = std::fs::read_to_string(path).map_err(|e| format!("cannot read {}: {e}", path.display()))?;
        toml::from_str(&text).map_err(|e| format!("invalid configuration {}: {e}", path.display()))
    }

    /// Validate, make every path absolute and fill in the derived settings, so
    /// that the written configuration replays the run from any directory.
    pub fn resolve(mut self) -> Result<Self, String> {
        self.params.validate().map_err(|e| format!("invalid parameters: {e}"))?;
        if let Some(metric) = self.ms1_metrics.iter().find(|m| m.modified) {
            return Err(format!("{} is only available for MS2 spectra", metric.name()));
        }
        for metrics in [&mut self.ms1_metrics, &mut self.ms2_metrics] {
            let mut seen = Vec::with_capacity(metrics.len());
            metrics.retain(|m| {
                let new = !seen.contains(m);
                seen.push(*m);
                new
            });
        }
        if self.mask_promiscuous.is_some_and(|f| !(f > 0.0 && f <= 1.0)) {
            return Err("mask_promiscuous must be in (0, 1]".into());
        }

        check_output_path(&self.output)?;
        self.input = absolute(&self.input)?;
        self.blank = self.blank.as_deref().map(absolute).transpose()?;
        let (base, format) = split_output(&absolute(&self.output)?);
        check_output_path(&base)?;
        self.output = suffixed(&base, &format!(".{}", extension_of(format)));

        if let Some(heatmap) = &mut self.heatmap {
            if color::lut(&heatmap.colormap).is_none() {
                return Err(format!(
                    "unknown colormap '{}'; valid: {}",
                    heatmap.colormap,
                    color::COLORMAPS.join(", ")
                ));
            }
            let mut image = match &heatmap.path {
                Some(path) => {
                    check_output_path(path)?;
                    absolute(path)?
                }
                None => base,
            };
            // Strip every image extension, not just the last: the written
            // configuration must resolve to the same names when replayed.
            while let Some(named) = lowercase_extension(&image).and_then(|e| ImageFormat::from_name(&e)) {
                image = image.with_extension("");
                heatmap.format.get_or_insert(named);
            }
            check_output_path(&image)?;
            heatmap.path = Some(image);
            heatmap.format.get_or_insert(ImageFormat::Png);
        }
        Ok(self)
    }

    pub fn output_base(&self) -> PathBuf {
        split_output(&self.output).0
    }

    pub fn matrix_format(&self) -> MatrixFormat {
        split_output(&self.output).1
    }

    pub fn metrics(&self, ms_level: u8) -> &[Metric] {
        if ms_level == 1 {
            &self.ms1_metrics
        } else {
            &self.ms2_metrics
        }
    }

    pub fn to_toml(&self) -> Result<String, String> {
        let error = |e: toml::ser::Error| format!("cannot write the configuration: {e}");
        let mut value = toml::Value::try_from(self).map_err(error)?;
        shorten_floats(&mut value);
        let body = toml::to_string(&value).map_err(error)?;
        Ok(format!(
            "# PASS {} run configuration. Replay with: pass-cli --config <this file>\n{body}",
            pass_core::VERSION
        ))
    }
}

/// TOML stores f64, so an f32 of 0.01 would print as 0.009999999776482582.
/// The shortest decimal of the f32 reads back as the same f32.
fn shorten_floats(value: &mut toml::Value) {
    match value {
        toml::Value::Float(v) => {
            let narrow = *v as f32;
            if f64::from(narrow) == *v {
                if let Ok(short) = narrow.to_string().parse() {
                    *v = short;
                }
            }
        }
        toml::Value::Array(items) => items.iter_mut().for_each(shorten_floats),
        toml::Value::Table(table) => table.iter_mut().for_each(|(_, v)| shorten_floats(v)),
        _ => {}
    }
}
