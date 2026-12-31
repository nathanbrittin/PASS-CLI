//! Command line for PASS: interactive by default, `--config` for batch use.

mod config;
mod heatmap;
mod prompt;
mod run;

use config::RunConfig;
use std::ffi::OsString;
use std::path::PathBuf;
use std::process::ExitCode;

const USAGE: &str = "All-vs-all spectral similarity for LC-MS runs.
The input may be mzML, mzXML, mzData, netCDF (.cdf), MGF, MS1 or MS2, also gzipped,
a Thermo .raw or Shimadzu .lcd file, a SCIEX .wiff with its .wiff.scan beside it,
or a Bruker or Agilent .d or Waters .raw folder.

Usage:
  pass-cli                      answer questions interactively
  pass-cli --config <run.toml>  run without questions
  pass-cli --help               show this help
  pass-cli --version            show the version

Every run writes <output base>_config.toml, which --config replays exactly.

A minimal run.toml:

  input = 'sample.mzML'
  output = 'results.csv'          # csv, tsv or json

Optional settings, with their defaults:

  blank = 'blank.mzML'            # default: no blank subtraction
  ms1_metrics = [\"cosine\"]
  ms2_metrics = [\"cosine\"]
  network = false                 # edges CSV and GraphML
  mask_promiscuous = 0.9          # default: off

  [heatmap]                       # default: no heatmaps
  path = 'results'                # default: the output base
  format = 'png'                  # png, svg or jpeg
  colormap = 'viridis'
  trace = 'bpi'                   # bpi or tic
  smoothing = false

  [params]                        # see the written _config.toml for all of them

Metrics: cosine, weighted-cosine, entropy, bray-curtis, and for MS2 also
modified-cosine, modified-weighted-cosine, modified-entropy, modified-bray-curtis.
Relative paths are resolved against the current directory.";

enum Command {
    Interactive,
    Config(PathBuf),
    Help,
    Version,
}

fn parse(args: Vec<OsString>) -> Result<Command, String> {
    let mut args = args.into_iter();
    let Some(first) = args.next() else {
        return Ok(Command::Interactive);
    };
    let command = match first.to_str() {
        Some("--help" | "-h") => Command::Help,
        Some("--version" | "-V") => Command::Version,
        Some("--config") => Command::Config(args.next().ok_or("--config needs a file path")?.into()),
        Some(other) if other.starts_with("--config=") => Command::Config(other["--config=".len()..].into()),
        _ => return Err(format!("unknown argument '{}'", first.to_string_lossy())),
    };
    match args.next() {
        Some(extra) => Err(format!("unexpected argument '{}'", extra.to_string_lossy())),
        None => Ok(command),
    }
}

fn execute(command: Command) -> Result<(), String> {
    match command {
        Command::Help => println!("{USAGE}"),
        Command::Version => println!("pass-cli {}", pass_core::VERSION),
        Command::Config(path) => run::run(&RunConfig::from_file(&path)?.resolve()?)?,
        Command::Interactive => match prompt::interactive(std::io::stdin().lock())? {
            Some(config) => run::run(&config)?,
            None => println!("||    Processing cancelled."),
        },
    }
    Ok(())
}

fn main() -> ExitCode {
    let command = match parse(std::env::args_os().skip(1).collect()) {
        Ok(command) => command,
        Err(message) => {
            eprintln!("Error: {message}\n\n{USAGE}");
            return ExitCode::from(2);
        }
    };
    match execute(command) {
        Ok(()) => ExitCode::SUCCESS,
        Err(message) => {
            eprintln!("Error: {message}");
            ExitCode::FAILURE
        }
    }
}
