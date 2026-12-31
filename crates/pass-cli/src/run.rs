//! Executes a resolved [`RunConfig`]. The n x n matrix is never held: matrix
//! files are written a block of rows at a time, and heatmaps and networks come
//! from block-pair reductions.

use crate::config::{check_output_path, extension_of, suffixed, Heatmap, ImageFormat, RunConfig};
use crate::heatmap::{self, Figure, PLOT_PX};
use pass_core::export::{self, MatrixFormat};
use pass_core::input::{ByteSource, Folder, LocalFile, RunInfo, RunSource};
use pass_core::preprocess::{self, Dataset};
use pass_core::similarity::{weigh, Scorer, Weighted};
use pass_core::tile::{self, Accumulator, Analysis, ReduceOptions, Tile};
use pass_core::{color, graph, LevelParams, Metric, RawSpectrum, SpectrumSet};
use rayon::prelude::*;
use std::fs::File;
use std::io::{self, BufReader, BufWriter, Write};
use std::path::Path;
use std::sync::Arc;
use std::time::Instant;

/// Scores per block of matrix rows held in memory.
const MATRIX_BLOCK_CELLS: usize = 1 << 20;
/// Spectra per block in the block-pair reduction.
const BLOCK_SPECTRA: usize = 256;
/// Candidate edges retained per spectrum, at least; the web app retains as many.
const MIN_CANDIDATES: usize = 50;

pub fn run(config: &RunConfig) -> Result<(), String> {
    let start = Instant::now();
    let base = config.output_base();
    check_output_path(&base)?;

    let dataset = load(config)?;
    for warning in &dataset.warnings {
        println!("||    Warning: {warning}");
    }
    if dataset.ms1.is_empty() && dataset.ms2.is_empty() {
        return Err(format!("{} contains no MS1 or MS2 spectra", config.input.display()));
    }

    let text = config.to_toml()?;
    write_file(&suffixed(&base, "_config.toml"), |w| w.write_all(text.as_bytes()))?;

    for level in [1, 2] {
        run_level(config, &dataset, level)?;
    }
    println!("||    Done in {:.2?}", start.elapsed());
    Ok(())
}

/// The run or blank at a path: a file, a vendor's folder, or a SCIEX pair.
enum Source {
    File(BufReader<File>),
    Folder(Folder),
}

impl RunSource for Source {
    fn read_into(
        self,
        partial: bool,
        sink: &mut dyn FnMut(RawSpectrum) -> pass_core::Result<()>,
    ) -> pass_core::Result<RunInfo> {
        match self {
            Source::File(file) => file.read_into(partial, sink),
            Source::Folder(folder) => folder.read_into(partial, sink),
        }
    }
}

fn folder(path: &Path) -> io::Result<Folder> {
    let mut files = Vec::new();
    let mut pending = vec![path.to_path_buf()];
    while let Some(directory) = pending.pop() {
        for entry in std::fs::read_dir(&directory)? {
            let entry = entry?.path();
            if entry.is_dir() {
                pending.push(entry);
            } else if let Ok(inside) = entry.strip_prefix(path) {
                let parts: Vec<_> = inside.components().map(|c| c.as_os_str().to_string_lossy()).collect();
                let source: Arc<dyn ByteSource> = Arc::new(LocalFile::open(&entry)?);
                files.push((parts.join("/"), source));
            }
        }
    }
    let name = path.file_name().unwrap_or(path.as_os_str());
    Ok(Folder {
        name: name.to_string_lossy().into_owned(),
        files,
    })
}

/// A `.wiff` or `.wiff.scan` path with its partner beside it, if there is one;
/// reading says which is missing. `None` for any other path.
fn sciex(path: &Path) -> Option<io::Result<Folder>> {
    let name = path.file_name()?.to_string_lossy().into_owned();
    let lower = name.to_ascii_lowercase();
    let wiff = if lower.ends_with(".wiff") {
        path.to_path_buf()
    } else if lower.ends_with(".wiff.scan") {
        path.with_extension("")
    } else {
        return None;
    };
    let mut scan = wiff.clone().into_os_string();
    scan.push(".scan");
    let present = [wiff, scan.into()].into_iter().filter(|p| p == path || p.is_file());
    let files = present
        .map(|p| {
            let part = p.file_name().unwrap_or(p.as_os_str()).to_string_lossy().into_owned();
            let source: Arc<dyn ByteSource> = Arc::new(LocalFile::open(&p)?);
            Ok((part, source))
        })
        .collect::<io::Result<Vec<_>>>();
    Some(files.map(|files| Folder { name, files }))
}

fn load(config: &RunConfig) -> Result<Dataset, String> {
    let open = |path: &Path| {
        let source = if path.is_dir() {
            folder(path).map(Source::Folder)
        } else if let Some(pair) = sciex(path) {
            pair.map(Source::Folder)
        } else if path.extension().is_some_and(|e| e.eq_ignore_ascii_case("wiff2")) {
            return Err(format!(
                "cannot open {}: SCIEX .wiff2 files are encrypted; give the .wiff of the run, or convert it with msconvert",
                path.display()
            ));
        } else {
            File::open(path).map(|file| Source::File(BufReader::new(file)))
        };
        source.map_err(|e| format!("cannot open {}: {e}", path.display()))
    };
    let input = open(&config.input)?;
    let blank = config.blank.as_deref().map(open).transpose()?;
    println!("||    Reading {}", config.input.display());
    preprocess::load(input, blank, &config.params).map_err(|e| {
        let e = e.to_string();
        let hint = if e.ends_with("can still be read") {
            "\nTo read them, set read_partial = true under [params] in the config."
        } else {
            ""
        };
        match &config.blank {
            Some(blank) => format!(
                "reading {} with blank {}: {e}{hint}",
                config.input.display(),
                blank.display()
            ),
            None => format!("reading {}: {e}{hint}", config.input.display()),
        }
    })
}

fn write_file(path: &Path, write: impl FnOnce(&mut BufWriter<File>) -> io::Result<()>) -> Result<(), String> {
    File::create(path)
        .map(BufWriter::new)
        .and_then(|mut w| {
            write(&mut w)?;
            w.flush()
        })
        .map_err(|e| format!("cannot write {}: {e}", path.display()))?;
    println!("||    Wrote {}", path.display());
    Ok(())
}

fn run_level(config: &RunConfig, dataset: &Dataset, level: u8) -> Result<(), String> {
    let set = dataset.level(level);
    if set.is_empty() {
        println!("||    No MS{level} spectra in the input; skipping MS{level}.");
        return Ok(());
    }
    let summary = dataset.summary(level);
    println!(
        "||    MS{level}: {} spectra, {} of {} peaks kept",
        set.len(),
        summary.peaks_kept,
        summary.peaks_in
    );
    if summary.centroided_profile > 0 {
        println!(
            "||    MS{level}: {} profile spectra centroided",
            summary.centroided_profile
        );
    }
    if config.blank.is_some() && level == 1 {
        println!(
            "||    MS1: {} peaks removed by blank subtraction",
            summary.blank_peaks_removed
        );
    }
    if summary.background_peaks_removed > 0 {
        println!(
            "||    MS{level}: {} background peaks removed",
            summary.background_peaks_removed
        );
    }
    if config.network && summary.sparse_spectra > 0 {
        println!(
            "||    MS{level}: {} spectra have fewer than {} peaks and cannot join the network",
            summary.sparse_spectra, config.params.network.min_matched
        );
    }

    let base = config.output_base();
    write_file(&suffixed(&base, &format!("_ms{level}_spectra.csv")), |w| {
        export::spectra_csv(w, set)
    })?;

    let params = config.params.level(level);
    let format = config.matrix_format();
    for &metric in config.metrics(level) {
        println!("||    Scoring MS{level} {}", metric.name());
        let name = format!("_ms{level}_{}.{}", metric.name(), extension_of(format));
        write_file(&suffixed(&base, &name), |w| {
            write_matrix(w, format, set, metric, params)
        })?;
        if config.network || config.heatmap.is_some() {
            write_views(config, set, level, metric)?;
        }
    }
    Ok(())
}

fn write_matrix<W: Write>(
    w: &mut W,
    format: MatrixFormat,
    set: &SpectrumSet,
    metric: Metric,
    params: &LevelParams,
) -> io::Result<()> {
    let n = set.len();
    let labels = export::labels(set);
    let columns = weigh(set, metric, params);
    let scorer = Scorer {
        metric,
        tolerance: params.tolerance,
    };
    let rows = (MATRIX_BLOCK_CELLS / n).clamp(1, BLOCK_SPECTRA);
    let blocks = tile::blocks(set, rows);

    export::matrix_begin(w, format, &labels)?;
    // Scored in parallel, written in order; only one batch is in memory.
    for batch in blocks.chunks(2 * rayon::current_num_threads()) {
        let tiles: Vec<Tile> = batch
            .par_iter()
            .map(|block| tile::score_tile(&scorer, &weigh(&set.slice(block.clone()), metric, params), &columns))
            .collect();
        for (block, scores) in batch.iter().zip(&tiles) {
            export::matrix_rows(w, format, &labels, block.start, &scores.values)?;
        }
    }
    export::matrix_end(w, format)
}

fn analyse(set: &SpectrumSet, metric: Metric, params: &LevelParams, options: ReduceOptions) -> Analysis {
    let scorer = Scorer {
        metric,
        tolerance: params.tolerance,
    };
    let blocks = tile::blocks(set, BLOCK_SPECTRA);
    let weighted: Vec<Weighted> = blocks
        .par_iter()
        .map(|block| weigh(&set.slice(block.clone()), metric, params))
        .collect();
    let non_empty: Vec<bool> = (0..set.len()).map(|i| !set.range(i).is_empty()).collect();
    let mut accumulator = Accumulator::new(options, &non_empty);
    for batch in tile::block_pairs(blocks.len()).chunks(4 * rayon::current_num_threads()) {
        let results: Vec<_> = batch
            .par_iter()
            .map(|&(a, b)| {
                tile::score_block(
                    &scorer,
                    &weighted[a],
                    blocks[a].start,
                    &weighted[b],
                    blocks[b].start,
                    &options,
                )
            })
            .collect();
        for result in &results {
            accumulator.add(result);
        }
    }
    accumulator.finish()
}

/// `set` with the hidden spectra emptied, so that they score 0 against everything.
fn without_peaks(set: &SpectrumSet, hidden: &[bool]) -> SpectrumSet {
    let mut out = SpectrumSet::default();
    for (i, &hide) in hidden.iter().enumerate() {
        let (mz, intensity) = if hide { (&[][..], &[][..]) } else { set.peaks(i) };
        out.push(set.meta[i], mz, intensity);
    }
    out
}

/// Network files and heatmap of one level and metric.
fn write_views(config: &RunConfig, set: &SpectrumSet, level: u8, metric: Metric) -> Result<(), String> {
    let n = set.len();
    let params = config.params.level(level);
    let network = &config.params.network;
    let options = ReduceOptions {
        n,
        overview_px: if config.heatmap.is_some() { n.min(PLOT_PX) } else { 1 },
        edge_floor: network.min_score,
        edge_top_k: (network.top_k as usize).max(MIN_CANDIDATES),
        edge_min_matched: network.min_matched,
        degree_min_score: network.min_score,
        min_matched: 0,
    };
    let mut analysis = analyse(set, metric, params, options);

    let mut hidden = vec![false; n];
    if let Some(fraction) = config.mask_promiscuous {
        if n > 1 {
            for (hide, &degree) in hidden.iter_mut().zip(&analysis.degree) {
                *hide = degree as f32 / (n - 1) as f32 >= fraction;
            }
        }
    }
    let hidden_count = hidden.iter().filter(|&&h| h).count();
    if hidden_count > 0 {
        println!("||    Hiding {hidden_count} promiscuous spectra from the heatmap and network");
        analysis = analyse(&without_peaks(set, &hidden), metric, params, options);
        analysis
            .candidates
            .retain(|e| !hidden[e.a as usize] && !hidden[e.b as usize]);
    }

    let stem = format!("_ms{level}_{}", metric.name());
    if config.network {
        let edges = graph::network(&analysis.candidates, n, network);
        let base = config.output_base();
        write_file(&suffixed(&base, &format!("{stem}_edges.csv")), |w| {
            export::edges_csv(w, set, &edges)
        })?;
        write_file(&suffixed(&base, &format!("{stem}.graphml")), |w| {
            export::graphml(w, set, &edges)
        })?;
    }

    if let Some(Heatmap {
        path: Some(image),
        format,
        colormap,
        trace,
        smoothing,
    }) = &config.heatmap
    {
        let format = format.unwrap_or(ImageFormat::Png);
        let lut = color::lut(colormap).ok_or_else(|| format!("unknown colormap '{colormap}'"))?;
        let figure = Figure {
            title: format!("MS{level} {} similarity, {n} spectra", metric.name()),
            subtitle: (hidden_count > 0).then(|| format!("Grey: {hidden_count} promiscuous spectra hidden")),
            meta: &set.meta,
            overview: &analysis.overview,
            side: analysis.overview_px,
            hidden: &hidden,
            lut: &lut,
            trace: *trace,
            smoothing: *smoothing,
        };
        let path = suffixed(image, &format!("{stem}.{}", format.extension()));
        heatmap::save(&path, format, &figure)?;
        println!("||    Wrote {}", path.display());
    }
    Ok(())
}
