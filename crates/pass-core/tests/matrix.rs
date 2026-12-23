use pass_core::color::{lut, rasterize, COLORMAPS};
use pass_core::export::{edges_csv, graphml, labels, matrix_begin, matrix_end, matrix_rows, spectra_csv, MatrixFormat};
use pass_core::graph::{cluster_order, components, layout, network, Edge};
use pass_core::similarity::{weigh, Scorer};
use pass_core::tile::{
    block_pairs, blocks, pixel_of, score_block, score_tile, Accumulator, Analysis, BlockResult, ReduceOptions,
};
use pass_core::{LevelParams, Metric, NetworkParams, SpectrumMeta, SpectrumSet};

const N: usize = 41;

/// Spectra drawn from a small m/z pool, so that many pairs share peaks. Includes
/// an empty spectrum and exact duplicates (tied scores).
fn spectra() -> SpectrumSet {
    let mut state = 0x2545_f491_u64;
    let mut random = move |below: u64| {
        state = state.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
        (state >> 33) % below
    };
    let mut set = SpectrumSet::default();
    for i in 0..N {
        let mut mz = Vec::new();
        let mut intensity = Vec::new();
        if i % 5 == 4 {
            let (m, v) = set.peaks(i - 1);
            (mz, intensity) = (m.to_vec(), v.to_vec());
        } else if i != 7 {
            for slot in 0..14 {
                if random(3) > 0 {
                    mz.push(100.0 + slot as f32 * 7.0);
                    intensity.push(1.0 + random(100) as f32);
                }
            }
        }
        let meta = SpectrumMeta {
            scan: i as u32 + 1,
            precursor_mz: 300.0 + (i % 4) as f32 * 7.0,
            ..Default::default()
        };
        set.push(meta, &mz, &intensity);
    }
    set
}

fn scorer(metric: &str) -> (Scorer, Metric, LevelParams) {
    let metric: Metric = metric.parse().unwrap();
    let level = LevelParams::ms2();
    (
        Scorer {
            metric,
            tolerance: level.tolerance,
        },
        metric,
        level,
    )
}

fn options() -> ReduceOptions {
    ReduceOptions {
        n: N,
        overview_px: 9,
        edge_floor: 0.3,
        edge_top_k: 4,
        edge_min_matched: 6,
        degree_min_score: 0.6,
        min_matched: 0,
    }
}

fn results(set: &SpectrumSet, metric: &str, block: usize) -> Vec<BlockResult> {
    let (scorer, metric, level) = scorer(metric);
    let ranges = blocks(set, block);
    let weighted: Vec<_> = ranges
        .iter()
        .map(|r| weigh(&set.slice(r.clone()), metric, &level))
        .collect();
    block_pairs(ranges.len())
        .into_iter()
        .map(|(i, j)| {
            score_block(
                &scorer,
                &weighted[i],
                ranges[i].start,
                &weighted[j],
                ranges[j].start,
                &options(),
            )
        })
        .collect()
}

fn accumulate<'a>(set: &SpectrumSet, results: impl Iterator<Item = &'a BlockResult>) -> Analysis {
    let non_empty: Vec<bool> = (0..set.len()).map(|i| !set.range(i).is_empty()).collect();
    let mut accumulator = Accumulator::new(options(), &non_empty);
    for result in results {
        // Every result goes through the worker encoding.
        let decoded = BlockResult::from_bytes(&result.to_bytes()).expect("round trip");
        assert_eq!(&decoded, result);
        accumulator.add(&decoded);
    }
    accumulator.finish()
}

/// The same reduction computed from the full matrix.
fn brute_force(set: &SpectrumSet, metric: &str) -> Analysis {
    let (scorer, metric, level) = scorer(metric);
    let all = weigh(set, metric, &level);
    let tile = score_tile(&scorer, &all, &all);
    assert_eq!((tile.rows, tile.cols), (N, N));
    let o = options();
    let px = o.overview_px;
    let mut overview = vec![0.0f32; px * px];
    let mut degree = vec![0u32; N];
    let mut histogram = vec![0u64; 50];
    for i in 0..N {
        for j in 0..N {
            let value = if i == j {
                if set.range(i).is_empty() {
                    0.0
                } else {
                    1.0
                }
            } else {
                tile.values[i.min(j) * N + i.max(j)]
            };
            let cell = &mut overview[pixel_of(i, N, px) * px + pixel_of(j, N, px)];
            *cell = cell.max(value);
            if i != j && value >= o.degree_min_score {
                degree[i] += 1;
            }
            if i < j {
                histogram[((value * 50.0) as usize).min(49)] += 1;
            }
        }
    }
    let mut candidates = Vec::new();
    for i in 0..N {
        for min_matched in [0, o.edge_min_matched] {
            let mut partners: Vec<Edge> = (0..N)
                .filter(|&j| j != i)
                .map(|j| {
                    let (a, b) = (i.min(j), i.max(j));
                    Edge {
                        a: a as u32,
                        b: b as u32,
                        score: tile.values[a * N + b],
                        matched: tile.matched[a * N + b],
                    }
                })
                .filter(|e| e.score >= o.edge_floor && u32::from(e.matched) >= min_matched)
                .collect();
            // For one spectrum, (a, b) order is partner order.
            partners.sort_by(|x, y| y.score.total_cmp(&x.score).then((x.a, x.b).cmp(&(y.a, y.b))));
            candidates.extend(partners.into_iter().take(o.edge_top_k));
        }
    }
    candidates.sort_by_key(|e| (e.a, e.b));
    candidates.dedup_by_key(|e| (e.a, e.b));
    Analysis {
        n: N,
        overview_px: px,
        overview,
        candidates,
        degree,
        histogram,
    }
}

#[test]
fn reduction_matches_the_full_matrix_for_any_block_size_and_order() {
    let set = spectra();
    for metric in ["cosine", "modified-entropy"] {
        let expected = brute_force(&set, metric);
        assert!(!expected.candidates.is_empty());
        for block in [1, 3, 8, 40, N, 1000] {
            let results = results(&set, metric, block);
            // Forward, reversed, and a stride permutation.
            let forward = accumulate(&set, results.iter());
            let reversed = accumulate(&set, results.iter().rev());
            let strided = accumulate(&set, (0..7).flat_map(|s| results.iter().skip(s).step_by(7)));
            for got in [forward, reversed, strided] {
                assert_eq!(got.overview, expected.overview, "{metric} block {block}");
                assert_eq!(got.degree, expected.degree, "{metric} block {block}");
                assert_eq!(got.histogram, expected.histogram, "{metric} block {block}");
                assert_eq!(got.candidates, expected.candidates, "{metric} block {block}");
            }
        }
    }
}

/// Every spectrum has one dominant peak. Even ones add a single weak peak, so
/// they score high against everything while sharing only one or two peaks. Odd
/// ones add 2 to 14 pooled peaks and a large peak of their own, which lowers
/// their scores: these weaker partners are the only ones sharing enough peaks.
fn crowded_spectra() -> SpectrumSet {
    let mut set = SpectrumSet::default();
    for i in 0..60 {
        let mut mz = vec![100.0];
        let mut intensity = vec![10_000.0];
        if i % 2 == 0 {
            mz.push(200.0 + (i % 6) as f32 * 7.0);
            intensity.push(1.0);
        } else {
            for slot in 0..2 + i / 2 % 13 {
                mz.push(200.0 + slot as f32 * 7.0);
                intensity.push(50.0 + ((i * 7 + slot * 11) % 50) as f32);
            }
            mz.push(1000.0 + i as f32 * 7.0);
            intensity.push(3000.0 + (i % 5) as f32 * 500.0);
        }
        set.push(SpectrumMeta::default(), &mz, &intensity);
    }
    set
}

#[test]
fn network_from_candidates_equals_network_from_all_pairs() {
    let set = crowded_spectra();
    let n = set.len();
    let (scorer, metric, level) = scorer("cosine");
    let all = weigh(&set, metric, &level);
    let tile = score_tile(&scorer, &all, &all);
    let pairs: Vec<Edge> = (0..n)
        .flat_map(|a| (a + 1..n).map(move |b| (a, b)))
        .map(|(a, b)| edge(a as u32, b as u32, tile.values[a * n + b], tile.matched[a * n + b]))
        .collect();
    let ranges = blocks(&set, 8);
    let weighted: Vec<_> = ranges
        .iter()
        .map(|r| weigh(&set.slice(r.clone()), metric, &level))
        .collect();
    let non_empty = vec![true; n];

    for min_matched in [3, 10] {
        let params = NetworkParams {
            min_score: 0.5,
            min_matched,
            top_k: 5,
            max_component: 0,
        };
        // As few candidates as the thresholds allow.
        let options = ReduceOptions {
            n,
            overview_px: 0,
            edge_floor: params.min_score,
            edge_top_k: params.top_k as usize,
            edge_min_matched: min_matched,
            degree_min_score: params.min_score,
            min_matched: 0,
        };
        let mut accumulator = Accumulator::new(options, &non_empty);
        for (i, j) in block_pairs(ranges.len()) {
            accumulator.add(&score_block(
                &scorer,
                &weighted[i],
                ranges[i].start,
                &weighted[j],
                ranges[j].start,
                &options,
            ));
        }
        let candidates = accumulator.finish().candidates;
        assert!(candidates.len() < pairs.len());

        let expected = network(&pairs, n, &params);
        assert!(!expected.is_empty(), "min_matched {min_matched}");
        assert_eq!(network(&candidates, n, &params), expected, "min_matched {min_matched}");
    }
}

#[test]
fn malformed_block_results_are_rejected() {
    let bytes = results(&spectra(), "cosine", 8)[1].to_bytes();
    for length in [0, 3, 39, bytes.len() - 1] {
        assert!(BlockResult::from_bytes(&bytes[..length]).is_none());
    }
    let mut longer = bytes.clone();
    longer.push(0);
    assert!(BlockResult::from_bytes(&longer).is_none());
    // An enormous declared length must be rejected without allocating it.
    for word in [3, 7, 9] {
        let mut huge = bytes.clone();
        huge[word * 4..word * 4 + 4].copy_from_slice(&u32::MAX.to_le_bytes());
        assert!(BlockResult::from_bytes(&huge).is_none());
    }
}

fn edge(a: u32, b: u32, score: f32, matched: u16) -> Edge {
    Edge { a, b, score, matched }
}

fn pairs(edges: &[Edge]) -> Vec<(u32, u32)> {
    edges.iter().map(|e| (e.a, e.b)).collect()
}

#[test]
fn network_applies_score_match_and_mutual_top_k_filters() {
    let params = NetworkParams {
        min_score: 0.7,
        min_matched: 6,
        top_k: 1,
        max_component: 0,
    };
    let candidates = [
        edge(0, 1, 0.9, 8),
        edge(0, 2, 0.8, 8),  // 2 is not in 0's top 1
        edge(2, 3, 0.75, 8), // 2's best is 0, so this is not mutual either
        edge(4, 5, 0.69, 8), // below min_score
        edge(6, 7, 0.99, 5), // too few matches
        edge(8, 9, 0.8, 6),
        edge(8, 10, 0.8, 6), // tie with 8-9: the lower partner wins
    ];
    assert_eq!(pairs(&network(&candidates, 11, &params)), [(0, 1), (8, 9)]);
}

#[test]
fn component_cap_keeps_the_strongest_edges() {
    let mut params = NetworkParams {
        min_score: 0.5,
        min_matched: 1,
        top_k: 10,
        max_component: 3,
    };
    let candidates = [
        edge(0, 1, 0.95, 9),
        edge(2, 3, 0.9, 9),
        edge(1, 2, 0.85, 9), // would join 2 + 2 nodes
        edge(3, 4, 0.8, 9),
        edge(2, 4, 0.7, 9), // closes a triangle inside an allowed component
    ];
    let capped = network(&candidates, 5, &params);
    assert_eq!(pairs(&capped), [(0, 1), (2, 3), (2, 4), (3, 4)]);
    assert_eq!(components(5, &capped), [vec![2, 3, 4], vec![0, 1]]);
    params.max_component = 0;
    assert_eq!(network(&candidates, 5, &params).len(), 5);
}

#[test]
fn layout_is_deterministic_and_inside_the_unit_square() {
    // A 500-node chain (tree approximation), a triangle, a pair and isolated nodes.
    let mut edges: Vec<Edge> = (0..499).map(|i| edge(i, i + 1, 0.9, 9)).collect();
    edges.extend([
        edge(500, 501, 0.8, 9),
        edge(501, 502, 0.8, 9),
        edge(500, 502, 0.8, 9),
        edge(504, 505, 0.7, 9),
    ]);
    let first = layout(510, &edges);
    let second = layout(510, &edges);
    assert_eq!(first.nodes, (0..503).chain([504, 505]).collect::<Vec<u32>>());
    assert_eq!((&first.x, &first.y), (&second.x, &second.y));
    assert!(first.x.iter().chain(&first.y).all(|v| (0.0..=1.0).contains(v)));
    assert!((first.x[504], first.y[504]) != (first.x[503], first.y[503]));
    assert!(layout(3, &[]).nodes.is_empty());
}

#[test]
fn clustering_places_similar_spectra_next_to_each_other() {
    // Pairs 01 02 03 12 13 23: 0 resembles 2, and 1 resembles 3.
    let order = cluster_order(4, &[0.1, 0.9, 0.1, 0.1, 0.8, 0.1]);
    let position = |v: u32| order.iter().position(|&o| o == v).unwrap() as i32;
    assert_eq!((position(0) - position(2)).abs(), 1);
    assert_eq!((position(1) - position(3)).abs(), 1);
    assert_eq!(cluster_order(0, &[]), Vec::<u32>::new());
    assert_eq!(cluster_order(1, &[]), [0]);
}

#[test]
fn colormaps_and_rasterisation() {
    for name in COLORMAPS {
        assert_eq!(lut(name).unwrap().len(), 256, "{name}");
    }
    assert_eq!(lut("jet"), lut("turbo"));
    assert_eq!(lut("classic"), lut("blues"));
    assert!(lut("nope").is_none());
    let map = lut("blackyellow").unwrap();
    assert_eq!(
        rasterize(&[0.0, 1.0, f32::NAN], &map),
        [0, 0, 0, 255, 255, 235, 59, 255, 0, 0, 0, 255]
    );
}

fn tiny() -> SpectrumSet {
    let mut set = SpectrumSet::default();
    for (scan, precursor_mz) in [(5, 200.5), (5, 0.0), (9, 301.25)] {
        let meta = SpectrumMeta {
            scan,
            rt_s: 90.0,
            precursor_mz,
            charge: 1,
            tic: 30.0,
            bpi: 20.0,
            raw_peaks: 4,
            polarity: 0,
        };
        set.push(meta, &[100.0, 150.0], &[10.0, 20.0]);
    }
    set
}

fn text(write: impl FnOnce(&mut Vec<u8>) -> std::io::Result<()>) -> String {
    let mut out = Vec::new();
    write(&mut out).unwrap();
    String::from_utf8(out).unwrap()
}

#[test]
fn matrix_export_text() {
    let labels = labels(&tiny());
    assert_eq!(labels, ["5", "5.2", "9"]);
    let values = [1.0, 0.5, 0.00004, 0.5, 1.0, 0.99996, 0.00004, 0.99996, 1.0];
    let export = |format| {
        text(|w| {
            matrix_begin(w, format, &labels)?;
            matrix_rows(w, format, &labels, 0, &values[..3])?;
            matrix_rows(w, format, &labels, 1, &values[3..])?;
            matrix_end(w, format)
        })
    };
    let csv = ",5,5.2,9\n5,1.0000,0.5000,0.0000\n5.2,0.5000,1.0000,1.0000\n9,0.0000,1.0000,1.0000\n";
    assert_eq!(export(MatrixFormat::Csv), csv);
    assert_eq!(export(MatrixFormat::Tsv), csv.replace(',', "\t"));
    assert_eq!(
        export(MatrixFormat::Json),
        "{\"scans\":[\"5\",\"5.2\",\"9\"],\"matrix\":[[1.0000,0.5000,0.0000],[0.5000,1.0000,1.0000],[0.0000,1.0000,1.0000]]}\n"
    );
    assert!(matrix_rows(&mut Vec::new(), MatrixFormat::Csv, &labels, 0, &values[..2]).is_err());
}

#[test]
fn spectra_and_network_export_text() {
    let set = tiny();
    let edges = [edge(0, 2, 0.875, 7)];
    assert_eq!(
        text(|w| spectra_csv(w, &set)).lines().take(2).collect::<Vec<_>>(),
        [
            "label,scan,rt_min,precursor_mz,charge,tic,bpi,peaks_raw,peaks_kept",
            "5,5,1.5000,200.5000,1,30,20,4,2"
        ]
    );
    assert_eq!(
        text(|w| edges_csv(w, &set, &edges)),
        "scan_a,scan_b,score,matched,precursor_mz_a,precursor_mz_b\n5,9,0.8750,7,200.5000,301.2500\n"
    );
    let xml = text(|w| graphml(w, &set, &edges));
    assert!(xml.contains("<node id=\"n0\"><data key=\"scan\">5</data>"));
    assert!(!xml.contains("<node id=\"n1\""));
    assert!(xml.contains(
        "<edge source=\"n0\" target=\"n2\"><data key=\"score\">0.8750</data><data key=\"matched\">7</data></edge>"
    ));
    assert!(xml.ends_with("</graph>\n</graphml>\n"));
    assert!(edges_csv(&mut Vec::new(), &set, &[edge(0, 3, 1.0, 1)]).is_err());
}
