//! Repeat merging, the matched-peak filter, pair lists, precursor purity,
//! spectrum queries, library evidence and library metadata.

use pass_core::graph::{top_pairs, Edge, PairFilter};
use pass_core::library::{evidence, search, Library, LibraryFormat, LibraryReader, SearchParams};
use pass_core::preprocess::{load_with_raw, Preparer};
use pass_core::raw::{RawStore, SpectrumQuery};
use pass_core::repeats::{merge_repeats, Repeats};
use pass_core::similarity::{weigh, Scorer};
use pass_core::tile::{score_block, Accumulator, ReduceOptions};
use pass_core::{LevelParams, Metric, Params, RawSpectrum, SpectrumMeta, SpectrumSet, Tolerance};
use std::{fs::File, path::PathBuf};

fn meta(precursor_mz: f32, charge: u8, rt_s: f32, tic: f32) -> SpectrumMeta {
    SpectrumMeta {
        precursor_mz,
        charge,
        rt_s,
        tic,
        polarity: 1,
        ..Default::default()
    }
}

fn set(spectra: &[(SpectrumMeta, &[f32])]) -> SpectrumSet {
    let mut set = SpectrumSet::default();
    for &(meta, mz) in spectra {
        set.push(meta, mz, &vec![1.0; mz.len()]);
    }
    set
}

#[test]
fn repeats_are_grouped_under_the_most_intense_scan() {
    let peaks: &[f32] = &[100.0, 200.0, 300.0];
    let spectra = set(&[
        (meta(500.0, 2, 60.0, 10.0), peaks),
        (meta(500.0, 2, 70.0, 30.0), peaks),
        // More than 30 s from the representative.
        (meta(500.0, 2, 101.0, 5.0), peaks),
        // Another charge, another precursor, other fragments, no precursor.
        (meta(500.0, 3, 70.0, 5.0), peaks),
        (meta(501.0, 2, 70.0, 5.0), peaks),
        (meta(500.0, 2, 70.0, 5.0), &[150.0, 250.0, 300.0]),
        (meta(0.0, 2, 70.0, 5.0), peaks),
        // Within 10 ppm of the representative.
        (meta(500.004, 2, 80.0, 5.0), peaks),
    ]);
    let repeats = merge_repeats(&spectra, &LevelParams::ms2(), Tolerance::default(), 0.5);
    assert_eq!(
        repeats,
        Repeats {
            representatives: vec![1, 2, 3, 4, 5, 6],
            offsets: vec![0, 3, 4, 5, 6, 7, 8],
            members: vec![0, 1, 7, 2, 3, 4, 5, 6],
        }
    );
    let empty = merge_repeats(&SpectrumSet::default(), &LevelParams::ms2(), Tolerance::default(), 0.5);
    assert_eq!(empty.offsets, [0]);
    assert!(empty.representatives.is_empty() && empty.members.is_empty());
}

#[test]
fn pairs_with_too_few_matched_peaks_count_as_zero() {
    let spectra = set(&[
        (meta(0.0, 1, 0.0, 1.0), &[100.0, 200.0, 300.0]),
        (meta(0.0, 1, 0.0, 1.0), &[100.0, 200.0, 300.0]),
        (meta(0.0, 1, 0.0, 1.0), &[100.0, 400.0, 500.0]),
    ]);
    let metric: Metric = "cosine".parse().unwrap();
    let level = LevelParams::ms2();
    let weighted = weigh(&spectra, metric, &level);
    let scorer = Scorer {
        metric,
        tolerance: level.tolerance,
    };
    let options = ReduceOptions {
        n: 3,
        overview_px: 3,
        edge_floor: 0.0,
        edge_top_k: 5,
        edge_min_matched: 1,
        degree_min_score: 0.0,
        min_matched: 2,
    };
    let mut accumulator = Accumulator::new(options, &[true; 3]);
    accumulator.add(&score_block(&scorer, &weighted, 0, &weighted, 0, &options));
    let analysis = accumulator.finish();
    assert!((analysis.overview[1] - 1.0).abs() < 1e-6);
    assert_eq!([analysis.overview[2], analysis.overview[5]], [0.0, 0.0]);
    assert_eq!(analysis.histogram[0], 2);
    assert_eq!(analysis.histogram.iter().sum::<u64>(), 3);
    assert_eq!(analysis.degree, [1, 1, 0]);
    let candidates: Vec<(u32, u32)> = analysis.candidates.iter().map(|e| (e.a, e.b)).collect();
    assert_eq!(candidates, [(0, 1)]);
}

#[test]
fn top_pairs_filters_and_ranks_candidates() {
    let meta = [
        meta(500.0, 1, 0.0, 1.0),
        meta(500.0, 1, 30.0, 1.0),
        meta(516.0, 1, 600.0, 1.0),
        meta(0.0, 1, 900.0, 1.0),
    ];
    let edge = |a, b, score, matched| Edge { a, b, score, matched };
    let candidates = [
        edge(0, 1, 0.99, 10),
        edge(0, 2, 0.8, 6),
        edge(1, 2, 0.9, 3),
        edge(2, 3, 0.8, 8),
    ];
    let listed = |filter: PairFilter, limit| -> Vec<(u32, u32)> {
        top_pairs(&candidates, &meta, &filter, limit)
            .iter()
            .map(|e| (e.a, e.b))
            .collect()
    };
    let all = PairFilter::default();
    assert_eq!(listed(all, 10), [(0, 1), (1, 2), (0, 2), (2, 3)]);
    assert_eq!(listed(all, 2), [(0, 1), (1, 2)]);
    let filter = PairFilter { min_score: 0.85, ..all };
    assert_eq!(listed(filter, 10), [(0, 1), (1, 2)]);
    let filter = PairFilter { min_matched: 6, ..all };
    assert_eq!(listed(filter, 10), [(0, 1), (0, 2), (2, 3)]);
    let filter = PairFilter {
        min_rt_delta: 1.0,
        ..all
    };
    assert_eq!(listed(filter, 10), [(1, 2), (0, 2), (2, 3)]);
    // An unknown precursor has no m/z difference.
    let filter = PairFilter {
        min_mz_delta: 1.0,
        ..all
    };
    assert_eq!(listed(filter, 10), [(1, 2), (0, 2)]);
}

fn spectrum(ms_level: u8, precursor_mz: f32, peaks: &[(f64, f32)]) -> RawSpectrum {
    RawSpectrum {
        ms_level,
        precursor_mz,
        mz: peaks.iter().map(|p| p.0).collect(),
        intensity: peaks.iter().map(|p| p.1).collect(),
        ..Default::default()
    }
}

#[test]
fn purity_is_the_precursor_share_of_the_isolation_window() {
    let ms1 = spectrum(1, 0.0, &[(499.0, 5.0), (500.0, 30.0), (500.5, 10.0), (502.0, 100.0)]);
    let ms2 = |precursor, isolation| RawSpectrum {
        isolation,
        ..spectrum(2, precursor, &[(100.0, 1.0)])
    };
    let window = Some([499.5, 501.0]);
    let mut raw = RawStore::default();
    // Before any MS1 spectrum.
    raw.push(&ms2(500.0, window)).unwrap();
    raw.push(&ms1).unwrap();
    raw.push(&ms2(500.0, window)).unwrap();
    raw.push(&ms2(500.0, None)).unwrap();
    // Nothing at the precursor, then a precursor outside its window.
    raw.push(&ms2(500.2, window)).unwrap();
    raw.push(&ms2(502.0, window)).unwrap();
    raw.push(&ms2(0.0, window)).unwrap();

    let purity = |i| raw.purity(i, Tolerance::default());
    assert_eq!(purity(2), 0.75);
    for i in [0, 3, 4, 5, 6] {
        assert!(purity(i).is_nan(), "spectrum {i}");
    }
}

fn load_reference(name: &str) -> RawStore {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/data")
        .join(name);
    let (_, raw) = load_with_raw(File::open(path).unwrap(), None::<&[u8]>, &Params::default()).unwrap();
    raw
}

#[test]
fn reference_files_report_ion_traps_and_purity() {
    // Every MS2 filter string of BSA1 says ITMS, although its only instrument
    // configuration lists an Orbitrap. small.mzML names neither, and writes the
    // limits of its isolation windows where the offsets belong.
    for (name, low_resolution) in [
        ("BSA1.mzML", true),
        ("small.mzML", false),
        ("PrecursorPurity_input.mzML", false),
    ] {
        let raw = load_reference(name);
        assert_eq!(raw.summary().low_resolution_ms2, low_resolution, "{name}");
        let known: Vec<f32> = raw
            .indices_with_peaks(2)
            .iter()
            .map(|&i| raw.purity(i as usize, Tolerance::default()))
            .filter(|p| !p.is_nan())
            .collect();
        assert!(!known.is_empty(), "{name}");
        assert!(known.iter().all(|&p| p > 0.0 && p <= 1.0), "{name}");
    }
}

#[test]
fn spectra_are_found_by_fragments_losses_and_precursor() {
    let mut raw = RawStore::default();
    raw.push(&spectrum(1, 0.0, &[(184.073, 9.0)])).unwrap();
    raw.push(&spectrum(2, 300.0, &[(100.0, 100.0), (124.0, 5.0), (184.073, 50.0)]))
        .unwrap();
    raw.push(&spectrum(2, 0.0, &[(124.0, 100.0), (184.074, 100.0)]))
        .unwrap();
    raw.push(&spectrum(2, 300.0, &[])).unwrap();

    let query = SpectrumQuery {
        da: 0.005,
        ..Default::default()
    };
    let find = |query: SpectrumQuery| raw.find_spectra(&query).unwrap();
    assert_eq!(
        find(SpectrumQuery {
            fragments: &[184.073],
            ..query
        }),
        [1, 2]
    );
    assert_eq!(
        find(SpectrumQuery {
            fragments: &[184.073, 100.0],
            ..query
        }),
        [1]
    );
    // 300 - 176 = 124, at 5 % of the base peak.
    let loss = SpectrumQuery {
        losses: &[176.0],
        ..query
    };
    assert_eq!(find(loss), [1]);
    assert_eq!(
        find(SpectrumQuery {
            min_relative: 0.1,
            ..loss
        }),
        [0u32; 0]
    );
    let precursor = SpectrumQuery {
        precursor_mz: Some(300.0),
        ..query
    };
    assert_eq!(find(precursor), [1]);
    assert_eq!(
        find(SpectrumQuery {
            precursor_mz: Some(301.0),
            ..query
        }),
        [0u32; 0]
    );
    assert!(raw
        .find_spectra(&SpectrumQuery {
            fragments: &[-1.0],
            ..query
        })
        .is_err());
}

fn library(format: LibraryFormat, text: &str) -> Library {
    let mut reader = LibraryReader::new(format, &Params::default());
    reader.feed(text.as_bytes()).unwrap();
    reader.finish().unwrap()
}

#[test]
fn reverse_score_ignores_query_peaks_outside_the_library_entry() {
    let entries = library(
        LibraryFormat::Msp,
        "Name: x\nPrecursorMZ: 400\nCharge: 1\nNum Peaks: 2\n100 100\n200 100\n",
    );
    let mut preparer = Preparer::new(&Params::default());
    preparer.push(RawSpectrum {
        charge: 1,
        ..spectrum(2, 400.0, &[(100.0, 100.0), (200.0, 100.0), (300.0, 200.0)])
    });
    let queries = preparer.finish(None).ms2;
    let metric: Metric = "cosine".parse().unwrap();
    let level = LevelParams::ms2();
    let params = SearchParams {
        precursor_da: 0.01,
        precursor_ppm: 10.0,
        min_score: 0.0,
        min_matched: 1,
        top_k: 5,
    };
    let hits = search(&queries, &entries, metric, &level, &params).unwrap();
    assert_eq!(hits.len(), 1);
    let evidence = evidence(&queries, &entries, &hits, metric, &level);
    assert!(hits[0].score < 0.9);
    assert!((evidence[0].reverse - 1.0).abs() < 1e-6);
    assert_eq!(evidence[0].explained, 0.5);
}

#[test]
fn accessions_and_licenses_are_read_from_msp_and_mgf() {
    let msp = library(
        LibraryFormat::Msp,
        "Name: a\nDB#: MSBNK-1\nLicense: CC BY\nPrecursorMZ: 100\nNum Peaks: 1\n50 1\n\n\
         Name: b\nComments: \"accession=MoNA-2\" \"license=CC BY-SA\"\nPrecursorMZ: 200\nNum Peaks: 1\n50 1\n\n\
         Name: c\nSpectrumID: CCMS-3\nPrecursorMZ: 300\nNum Peaks: 1\n50 1\n\n\
         Name: d\nAccession: ACC-4\nPrecursorMZ: 400\nNum Peaks: 1\n50 1\n",
    );
    let fields = |library: &Library| -> Vec<(String, String)> {
        library
            .compounds
            .iter()
            .map(|c| (c.accession.clone(), c.license.clone()))
            .collect()
    };
    let owned = |pairs: &[(&str, &str)]| -> Vec<(String, String)> {
        pairs.iter().map(|&(a, l)| (a.to_owned(), l.to_owned())).collect()
    };
    assert_eq!(
        fields(&msp),
        owned(&[
            ("MSBNK-1", "CC BY"),
            ("MoNA-2", "CC BY-SA"),
            ("CCMS-3", ""),
            ("ACC-4", "")
        ])
    );
    let mgf = library(
        LibraryFormat::Mgf,
        "BEGIN IONS\nPEPMASS=100\nSPECTRUMID=CCMSLIB1\nLICENSE=CC0\n50 1\nEND IONS\n",
    );
    assert_eq!(fields(&mgf), owned(&[("CCMSLIB1", "CC0")]));
}
