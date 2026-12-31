//! Interactive setup: asks for every setting and returns a resolved [`RunConfig`].

use crate::config::{check_output_path, default_metrics, Heatmap, ImageFormat, RunConfig, Trace};
use pass_core::{color, input::EXTENSIONS, LevelParams, Metric, Params, PrecursorRemoval, Tolerance};
use std::fmt::Display;
use std::io::{self, BufRead, Write};
use std::path::{Path, PathBuf};
use std::str::FromStr;

const DIVIDER: &str = "----------------------------------------------------------------------------------------------";
const BANNER: &str = r"  ____   _    ____ ____         ____ _     ___
 |  _ \ / \  / ___/ ___|       / ___| |   |_ _|
 | |_) / _ \ \___ \___ \ _____| |   | |    | |
 |  __/ ___ \ ___) |__) |_____| |___| |___ | |
 |_| /_/   \_\____/____/       \____|_____|___|
";

struct Prompter<R> {
    input: R,
}

fn section(title: &str) {
    println!("{DIVIDER}");
    println!("||    {title}");
}

fn unquote(answer: &str) -> &str {
    answer.trim_matches(['"', '\''])
}

impl<R: BufRead> Prompter<R> {
    /// Ask until `parse` accepts the trimmed answer (empty means the default).
    fn ask<T>(&mut self, prompt: &str, mut parse: impl FnMut(&str) -> Result<T, String>) -> Result<T, String> {
        loop {
            print!("||    {prompt}: ");
            io::stdout()
                .flush()
                .map_err(|e| format!("cannot write to the terminal: {e}"))?;
            let mut line = String::new();
            let read = self
                .input
                .read_line(&mut line)
                .map_err(|e| format!("cannot read the answer: {e}"))?;
            if read == 0 {
                return Err("input ended before all questions were answered".into());
            }
            match parse(line.trim()) {
                Ok(value) => return Ok(value),
                Err(message) => println!("||      {message}"),
            }
        }
    }

    fn yes_no(&mut self, prompt: &str, default: bool) -> Result<bool, String> {
        let hint = if default { "Y/n" } else { "y/N" };
        self.ask(&format!("{prompt} [{hint}]"), |a| {
            match a.to_ascii_lowercase().as_str() {
                "" => Ok(default),
                "y" | "yes" => Ok(true),
                "n" | "no" => Ok(false),
                _ => Err("Please answer y or n.".into()),
            }
        })
    }

    fn number<T: FromStr + Display + Copy>(
        &mut self,
        prompt: &str,
        default: T,
        valid: impl Fn(T) -> bool,
        rule: &str,
    ) -> Result<T, String> {
        self.ask(&format!("{prompt} [{default}]"), |a| {
            if a.is_empty() {
                return Ok(default);
            }
            a.parse()
                .ok()
                .filter(|&v| valid(v))
                .ok_or_else(|| format!("Invalid value: {rule}."))
        })
    }

    /// Like [`Prompter::number`], where `off` means no value.
    fn optional<T: FromStr + Display + Copy>(
        &mut self,
        prompt: &str,
        default: Option<T>,
        valid: impl Fn(T) -> bool,
        rule: &str,
    ) -> Result<Option<T>, String> {
        let shown = default.map_or_else(|| "off".to_string(), |v| v.to_string());
        self.ask(&format!("{prompt} [{shown}]"), |a| match a {
            "" => Ok(default),
            "off" => Ok(None),
            _ => a
                .parse()
                .ok()
                .filter(|&v| valid(v))
                .map(Some)
                .ok_or_else(|| format!("Invalid value: {rule}, or off.")),
        })
    }

    fn run_path(&mut self, prompt: &str, optional: bool) -> Result<Option<PathBuf>, String> {
        self.ask(prompt, |a| {
            let path = unquote(a);
            if path.is_empty() {
                return if optional {
                    Ok(None)
                } else {
                    Err("Path cannot be empty.".into())
                };
            }
            let lower = path.to_ascii_lowercase();
            let name = lower.strip_suffix(".gz").unwrap_or(&lower);
            if Path::new(path).is_dir() {
                // A vendor's folder; reading it says if it is one PASS reads.
                Ok(Some(PathBuf::from(path)))
            } else if !Path::new(path).is_file() {
                Err(format!("File does not exist: {path}"))
            } else if !lower.ends_with(".wiff")
                && !EXTENSIONS
                    .iter()
                    .any(|e| name.strip_suffix(e).is_some_and(|stem| stem.ends_with('.')))
            {
                Err(format!(
                    "Unsupported file type. Supported: {}, also gzipped; SCIEX .wiff with .wiff.scan",
                    EXTENSIONS.join(", ")
                ))
            } else {
                Ok(Some(PathBuf::from(path)))
            }
        })
    }

    fn metrics(&mut self, level: u8) -> Result<Vec<Metric>, String> {
        const HELP: [&str; 4] = [
            "dot product of square-root intensities (default)",
            "mz^2 x sqrt(intensity) weighting (MassBank)",
            "weighted spectral entropy similarity",
            "shared fraction of total intensity",
        ];
        let all: &'static [&'static str; 8] = &Metric::NAMES;
        let listed = if level == 1 { &all[..4] } else { &all[..] };
        section(&format!(
            "MS{level} similarity metrics: numbers or names, comma-separated (e.g. 1,3), or none"
        ));
        for (i, name) in listed.iter().enumerate() {
            match HELP.get(i) {
                Some(help) => println!("||      {}) {name:<16} {help}", i + 1),
                None => println!("||      {}) {name}  (precursor-shifted peak matches)", i + 1),
            }
        }
        self.ask("Metric(s) [1 / cosine]", |a| match a.to_ascii_lowercase().as_str() {
            "" => Ok(default_metrics()),
            "none" => Ok(Vec::new()),
            _ => a
                .split(',')
                .map(|token| -> Result<Metric, String> {
                    let token = token.trim();
                    let metric: Metric = match token.parse::<usize>() {
                        Ok(number) => number
                            .checked_sub(1)
                            .and_then(|i| listed.get(i))
                            .ok_or_else(|| format!("There is no metric number {number}."))?
                            .parse()?,
                        Err(_) => token.parse()?,
                    };
                    if level == 1 && metric.modified {
                        return Err("modified-* metrics are only available for MS2 spectra.".into());
                    }
                    Ok(metric)
                })
                .collect(),
        })
    }

    fn noise_filters(&mut self, level: u8, params: &mut LevelParams) -> Result<(), String> {
        section(&format!(
            "MS{level} noise filters: enter the numbers or names to change, or press Enter to keep the defaults"
        ));
        let top_n = params.top_n.map_or_else(|| "off".to_string(), |n| n.to_string());
        let factor = params.noise_factor.map_or_else(|| "off".to_string(), |f| f.to_string());
        println!(
            "||      1) absolute      intensity floor (now {})",
            params.min_intensity
        );
        println!(
            "||      2) percent       fraction of the base peak (now {})",
            params.min_relative
        );
        println!("||      3) topn          N most intense peaks (now {top_n})");
        println!("||      4) noise-factor  multiple of the lowest intensity in the scan (now {factor})");
        let chosen = self.ask("Filters to change [keep]", |a| {
            let mut chosen = [false; 4];
            for token in a.split(',').map(str::trim).filter(|t| !t.is_empty()) {
                let index = match token.to_ascii_lowercase().as_str() {
                    "1" | "absolute" | "abs" => 0,
                    "2" | "percent" | "pbp" | "percentbasepeak" | "percent-base-peak" | "percent_base_peak" => 1,
                    "3" | "topn" | "top-n" | "top_n" | "top" => 2,
                    "4" | "noise-factor" | "noise_factor" | "noise" => 3,
                    _ => return Err(format!("Unrecognised filter '{token}'.")),
                };
                chosen[index] = true;
            }
            Ok(chosen)
        })?;
        if chosen[0] {
            params.min_intensity = self.number(
                &format!("MS{level} absolute intensity floor"),
                params.min_intensity,
                |v: f32| v >= 0.0 && v.is_finite(),
                "a number >= 0",
            )?;
        }
        if chosen[1] {
            params.min_relative = self.number(
                &format!("MS{level} keep peaks >= this fraction of the base peak"),
                params.min_relative,
                |v: f32| (0.0..1.0).contains(&v),
                "a fraction from 0 up to, but not including, 1",
            )?;
        }
        if chosen[2] {
            params.top_n = self.optional(
                &format!("MS{level} number of most intense peaks to keep"),
                params.top_n,
                |n: u32| n >= 1,
                "a whole number >= 1",
            )?;
        }
        if chosen[3] {
            params.noise_factor = self.optional(
                &format!("MS{level} keep peaks >= this multiple of the lowest intensity"),
                params.noise_factor,
                |v: f32| v >= 0.0 && v.is_finite(),
                "a number >= 0",
            )?;
        }
        Ok(())
    }

    fn params(&mut self, has_blank: bool) -> Result<Params, String> {
        let mut params = Params::default();

        section("Mass tolerance: the larger of the Da and ppm values applies");
        let non_negative = |v: f32| v >= 0.0 && v.is_finite();
        let mut tolerance = Tolerance::default();
        loop {
            tolerance.da = self.number("Tolerance in Da", tolerance.da, non_negative, "a number >= 0")?;
            tolerance.ppm = self.number("Tolerance in ppm", tolerance.ppm, non_negative, "a number >= 0")?;
            if tolerance.da > 0.0 || tolerance.ppm > 0.0 {
                break;
            }
            println!("||      Da and ppm cannot both be zero.");
        }
        params.ms1.tolerance = tolerance;
        params.ms2.tolerance = tolerance;

        self.noise_filters(1, &mut params.ms1)?;
        self.noise_filters(2, &mut params.ms2)?;

        section("MS2 precursor peak removal: 1) auto  2) window  3) off");
        params.ms2.precursor_removal = self.ask("Choice [1 / auto]", |a| match a.to_ascii_lowercase().as_str() {
            "" | "1" | "auto" => Ok(PrecursorRemoval::Auto),
            "2" | "window" => Ok(PrecursorRemoval::Window),
            "3" | "off" => Ok(PrecursorRemoval::Off),
            _ => Err("Enter 1/auto, 2/window or 3/off.".into()),
        })?;
        if params.ms2.precursor_removal != PrecursorRemoval::Off {
            params.ms2.precursor_window_da = self.number(
                "Precursor window in Da",
                params.ms2.precursor_window_da,
                non_negative,
                "a number >= 0",
            )?;
        }

        section("MS1 background removal: drop ions present in at least this fraction of spectra");
        params.ms1.background_fraction = self.optional(
            "Fraction (needs at least 10 spectra)",
            params.ms1.background_fraction,
            |f: f32| f > 0.0 && f <= 1.0,
            "a fraction above 0 and up to 1",
        )?;

        if has_blank {
            params.blank_fold = self.number(
                "Keep MS1 peaks at least this many times more intense than the blank",
                params.blank_fold,
                non_negative,
                "a number >= 0",
            )?;
        }
        Ok(params)
    }

    fn heatmap(&mut self) -> Result<Heatmap, String> {
        section("Heatmap image path; each level and metric adds its own suffix");
        let path = self.ask("Path [same as the output file]", |a| {
            let path = unquote(a);
            if path.is_empty() {
                return Ok(None);
            }
            let path = PathBuf::from(path);
            check_output_path(&path)?;
            Ok(Some(path))
        })?;

        let named = path
            .as_ref()
            .and_then(|p| p.extension())
            .and_then(|e| e.to_str())
            .and_then(ImageFormat::from_name);
        let default_format = named.unwrap_or(ImageFormat::Png);
        section("Output image format: png, svg or jpeg");
        let format = self.ask(&format!("Format [{}]", default_format.extension()), |a| {
            if a.is_empty() {
                return Ok(default_format);
            }
            ImageFormat::from_name(a).ok_or_else(|| "Invalid format. Try png, svg or jpeg.".into())
        })?;

        section("Colormap");
        for (i, name) in color::COLORMAPS.iter().enumerate() {
            println!("||      {}) {name}", i + 1);
        }
        let colormap = self.ask(&format!("Colormap [{}]", color::COLORMAPS[0]), |a| {
            let name = match a.parse::<usize>() {
                Ok(number) => number
                    .checked_sub(1)
                    .and_then(|i| color::COLORMAPS.get(i).copied())
                    .ok_or_else(|| format!("There is no colormap number {number}."))?,
                Err(_) if a.is_empty() => color::COLORMAPS[0],
                Err(_) => a,
            };
            let name = name.to_ascii_lowercase();
            color::lut(&name)
                .map(|_| name)
                .ok_or_else(|| "Unknown colormap.".into())
        })?;

        section("Chromatogram along the axes: 1) BPI (base peak intensity)  2) TIC (total ion current)");
        let trace = self.ask("Choice [1 / BPI]", |a| match a.to_ascii_lowercase().as_str() {
            "" | "1" | "bpi" => Ok(Trace::Bpi),
            "2" | "tic" => Ok(Trace::Tic),
            _ => Err("Enter 1/BPI or 2/TIC.".into()),
        })?;
        let smoothing = self.yes_no("Smooth the chromatogram (3-point moving average)?", false)?;

        Ok(Heatmap {
            path,
            format: Some(format),
            colormap,
            trace,
            smoothing,
        })
    }

    fn config(&mut self) -> Result<RunConfig, String> {
        section(
            "Input run (mzML, mzXML, mzData, netCDF, MGF, MS1, MS2, Thermo .raw, Shimadzu .lcd, SCIEX .wiff, or a Bruker, Agilent or Waters folder)",
        );
        let input = self.run_path("Path", false)?.unwrap_or_default();

        section("Blank run to subtract from MS1 (optional)");
        let blank = self.run_path("Path [none]", true)?;

        section("Output file; its extension selects csv, tsv or json");
        let output = self.ask("Path [output.csv]", |a| {
            let path = match unquote(a) {
                "" => PathBuf::from("output.csv"),
                other => PathBuf::from(other),
            };
            check_output_path(&path)?;
            Ok(path)
        })?;

        let ms1_metrics = self.metrics(1)?;
        let ms2_metrics = self.metrics(2)?;
        let params = self.params(blank.is_some())?;

        section("Molecular network edges (CSV and GraphML)");
        let network = self.yes_no("Write network files?", false)?;

        section("Similarity heatmaps");
        let heatmap = if self.yes_no("Generate heatmaps?", true)? {
            Some(self.heatmap()?)
        } else {
            None
        };

        let mask_promiscuous = if network || heatmap.is_some() {
            section("Hide spectra similar to at least this fraction of the others (heatmap and network only)");
            self.optional(
                "Fraction",
                None,
                |f: f32| f > 0.0 && f <= 1.0,
                "a fraction above 0 and up to 1",
            )?
        } else {
            None
        };

        Ok(RunConfig {
            input,
            blank,
            output,
            ms1_metrics,
            ms2_metrics,
            network,
            mask_promiscuous,
            heatmap,
            params,
        })
    }
}

/// `None` when the user declines to continue.
pub fn interactive(input: impl BufRead) -> Result<Option<RunConfig>, String> {
    println!("{BANNER}");
    println!(
        "Welcome to PASS-CLI (Pairwise Analyzer for Spectral Similarity) {}",
        pass_core::VERSION
    );
    println!("All-vs-all spectral similarity of the MS1 and MS2 spectra of a run.");
    println!("Press Enter to accept the value in brackets.");

    let mut prompter = Prompter { input };
    let config = prompter.config()?.resolve()?;

    section("CONFIGURATION SUMMARY");
    println!("{DIVIDER}");
    print!("{}", config.to_toml()?);
    println!("{DIVIDER}");
    Ok(prompter.yes_no("Continue with processing?", true)?.then_some(config))
}
