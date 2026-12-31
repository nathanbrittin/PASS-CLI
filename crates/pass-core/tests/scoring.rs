//! Preprocessing and similarity, checked against hand-computed values.

use pass_core::preprocess::{Dataset, Preparer};
use pass_core::similarity::{weigh, PeakMatch, Score, Scorer, Scratch, Weighted};
use pass_core::tile::score_tile;
use pass_core::{LevelParams, Metric, Params, PrecursorRemoval, RawSpectrum, SpectrumMeta, SpectrumSet, Tolerance};

fn set(spectra: &[(f32, &[(f32, f32)])]) -> SpectrumSet {
    let mut out = SpectrumSet::default();
    for &(precursor_mz, peaks) in spectra {
        let mz: Vec<f32> = peaks.iter().map(|p| p.0).collect();
        let intensity: Vec<f32> = peaks.iter().map(|p| p.1).collect();
        out.push(
            SpectrumMeta {
                precursor_mz,
                ..Default::default()
            },
            &mz,
            &intensity,
        );
    }
    out
}

fn scorer(name: &str) -> Scorer {
    Scorer {
        metric: name.parse().unwrap(),
        tolerance: Tolerance::default(),
    }
}

fn weighted(set: &SpectrumSet, metric: Metric) -> Weighted {
    weigh(set, metric, &LevelParams::ms2())
}

fn score(name: &str, set: &SpectrumSet, i: usize, j: usize) -> Score {
    let scorer = scorer(name);
    let w = weighted(set, scorer.metric);
    scorer.score(&w, i, &w, j, &mut Scratch::default())
}

fn close(actual: f32, expected: f64) {
    assert!(
        (f64::from(actual) - expected).abs() < 1e-6,
        "got {actual}, expected {expected}"
    );
}

/// Entropy weights of a two-peak spectrum with intensities in ratio `major : minor`.
fn entropy_weights(major: f64, minor: f64) -> (f64, f64) {
    let p = major / (major + minor);
    let q = 1.0 - p;
    let exponent = 0.25 - 0.25 * (p * p.ln() + q * q.ln());
    let (x, y) = (p.powf(exponent), q.powf(exponent));
    (x / (x + y), y / (x + y))
}

#[test]
fn plain_metrics_match_hand_computed_values() {
    let s = set(&[
        (0.0, &[(100.0, 100.0), (200.0, 25.0)]),
        (0.0, &[(100.0, 25.0), (200.0, 100.0)]),
    ]);
    // sqrt intensities (10, 5) and (5, 10): 100 / 125.
    close(score("cosine", &s, 0, 1).value, 0.8);
    // mz^2 sqrt(I): (1, 2) e5 and (0.5, 4) e5.
    close(score("weighted-cosine", &s, 0, 1).value, 8.5 / 81.25f64.sqrt());
    // (0.8, 0.2) against (0.2, 0.8).
    close(score("bray-curtis", &s, 0, 1).value, 0.4);
    // Mirrored weights (x, y): each pair sums to 1, leaving the binary entropy.
    let (x, y) = entropy_weights(100.0, 25.0);
    let entropy = score("entropy", &s, 0, 1);
    close(entropy.value, -x * x.log2() - y * y.log2());
    assert!((entropy.value - 0.9528).abs() < 1e-3);
    assert_eq!(entropy.matched, 2);
}

#[test]
fn modified_metrics_combine_direct_and_shifted_matches() {
    // d = -14: 100 matches directly, 200 matches 214 through the shift.
    let s = set(&[
        (300.0, &[(100.0, 100.0), (200.0, 100.0)]),
        (314.0, &[(100.0, 100.0), (214.0, 100.0)]),
    ]);
    for name in ["cosine", "entropy", "bray-curtis"] {
        close(score(name, &s, 0, 1).value, 0.5);
        let modified = score(&format!("modified-{name}"), &s, 0, 1);
        close(modified.value, 1.0);
        assert_eq!(modified.matched, 2);
    }
    let r: f64 = 2.14 * 2.14;
    let norm = (17.0 * (1.0 + r * r)).sqrt();
    close(score("weighted-cosine", &s, 0, 1).value, 1.0 / norm);
    close(
        score("modified-weighted-cosine", &s, 0, 1).value,
        (1.0 + 4.0 * r) / norm,
    );

    let scorer = scorer("modified-cosine");
    let w = weighted(&s, scorer.metric);
    let (_, pairs) = scorer.matches(&w, 0, &w, 1, &mut Scratch::default());
    assert_eq!(
        pairs,
        [
            PeakMatch {
                a: 0,
                b: 0,
                shifted: false
            },
            PeakMatch {
                a: 1,
                b: 1,
                shifted: true
            }
        ]
    );
}

#[test]
fn contested_peak_is_greedy_except_for_entropy() {
    // The single peak of the first spectrum can match 100 directly or 86 shifted.
    let s = set(&[(300.0, &[(100.0, 100.0)]), (286.0, &[(86.0, 25.0), (100.0, 1.0)])]);
    let cosine = score("modified-cosine", &s, 0, 1);
    close(cosine.value, 5.0 / 26f64.sqrt());
    assert_eq!(cosine.matched, 1);

    // Entropy takes the direct match even though the shifted one is larger.
    let (_, b) = entropy_weights(25.0, 1.0);
    let direct = 0.5 * ((1.0 + b) * (1.0 + b).log2() - b * b.log2());
    let entropy = score("modified-entropy", &s, 0, 1);
    close(entropy.value, direct);
    assert_eq!(entropy.matched, 1);

    let scorer = scorer("modified-cosine");
    let w = weighted(&s, scorer.metric);
    let mut scratch = Scratch::default();
    assert_eq!(
        scorer.matches(&w, 0, &w, 1, &mut scratch).1,
        [PeakMatch {
            a: 0,
            b: 0,
            shifted: true
        }]
    );
    assert_eq!(
        scorer.matches(&w, 1, &w, 0, &mut scratch).1,
        [PeakMatch {
            a: 0,
            b: 0,
            shifted: true
        }]
    );
}

#[test]
fn unknown_or_equal_precursors_disable_the_shift() {
    let s = set(&[
        (0.0, &[(200.0, 1.0)]),
        (314.0, &[(214.0, 1.0)]),
        (314.005, &[(214.0, 1.0)]),
    ]);
    assert_eq!(score("modified-cosine", &s, 0, 1), Score::default());
    assert_eq!(score("modified-cosine", &s, 1, 2).matched, 1);
}

#[test]
fn ppm_tolerance_scales_with_mz() {
    let tolerance = Tolerance { da: 0.001, ppm: 10.0 };
    let s = set(&[
        (0.0, &[(100.0, 1.0), (1000.0, 1.0)]),
        (0.0, &[(100.008, 1.0), (1000.008, 1.0)]),
    ]);
    let scorer = Scorer {
        metric: "cosine".parse().unwrap(),
        tolerance,
    };
    let w = weighted(&s, scorer.metric);
    let result = scorer.score(&w, 0, &w, 1, &mut Scratch::default());
    assert_eq!(result.matched, 1);
    close(result.value, 0.5);
}

#[test]
fn scores_are_symmetric_bounded_and_one_for_identical_spectra() {
    // Deterministic pseudo-random spectra, deliberately denser than the
    // tolerance so that one-to-one matching is exercised.
    let mut state = 12345u32;
    let mut next = move |n: u32| {
        state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
        (state >> 8) % n
    };
    let mut s = SpectrumSet::default();
    for k in 0..30 {
        let mut mz: Vec<f32> = (0..1 + next(40)).map(|_| 100.0 + next(3000) as f32 * 0.004).collect();
        mz.sort_by(f32::total_cmp);
        let intensity: Vec<f32> = mz.iter().map(|_| 1.0 + next(4) as f32).collect();
        let precursor_mz = if k % 7 == 0 { 0.0 } else { 300.0 + next(5) as f32 * 0.4 };
        s.push(
            SpectrumMeta {
                precursor_mz,
                ..Default::default()
            },
            &mz,
            &intensity,
        );
    }
    s.push(SpectrumMeta::default(), &[], &[]);
    let empty = s.len() - 1;

    let mut scratch = Scratch::default();
    for name in Metric::NAMES {
        let scorer = scorer(name);
        let w = weighted(&s, scorer.metric);
        for i in 0..s.len() {
            for j in 0..s.len() {
                let (forward, pairs) = scorer.matches(&w, i, &w, j, &mut scratch);
                assert_eq!(forward, scorer.score(&w, j, &w, i, &mut scratch), "{name} {i} {j}");
                assert!((0.0..=1.0).contains(&forward.value));
                let mut a: Vec<u32> = pairs.iter().map(|m| m.a).collect();
                let mut b: Vec<u32> = pairs.iter().map(|m| m.b).collect();
                a.sort_unstable();
                b.sort_unstable();
                a.dedup();
                b.dedup();
                assert_eq!((a.len(), b.len()), (pairs.len(), pairs.len()), "{name} {i} {j}");
                if i == empty || j == empty {
                    assert_eq!(forward, Score::default());
                } else if i == j {
                    close(forward.value, 1.0);
                }
            }
        }
    }
}

fn raw(ms_level: u8, peaks: &[(f64, f32)]) -> RawSpectrum {
    RawSpectrum {
        ms_level,
        mz: peaks.iter().map(|p| p.0).collect(),
        intensity: peaks.iter().map(|p| p.1).collect(),
        ..Default::default()
    }
}

/// No thresholds, so each test enables only the step it checks.
fn unfiltered() -> Params {
    let mut params = Params::default();
    for level in [&mut params.ms1, &mut params.ms2] {
        level.min_relative = 0.0;
        level.top_n = None;
        level.precursor_removal = PrecursorRemoval::Off;
    }
    params
}

fn prepare(params: &Params, spectra: impl IntoIterator<Item = RawSpectrum>) -> Dataset {
    let mut preparer = Preparer::new(params);
    spectra.into_iter().for_each(|s| preparer.push(s));
    preparer.finish(None)
}

fn assert_peaks(set: &SpectrumSet, i: usize, expected: &[(f64, f32)]) {
    let (mz, intensity) = set.peaks(i);
    assert_eq!(mz.len(), expected.len(), "{mz:?} {intensity:?}");
    for ((&m, &h), &(em, eh)) in mz.iter().zip(intensity).zip(expected) {
        assert!((f64::from(m) - em).abs() < 1e-4, "m/z {m}, expected {em}");
        assert_eq!(h, eh);
    }
}

#[test]
fn profile_spectra_are_centroided() {
    let mut spectrum = raw(
        1,
        &[
            (99.99, 20.0),
            (100.00, 100.0),
            (100.01, 60.0),
            (100.02, 10.0),
            (100.03, 0.0),
            (200.00, 25.0),
            (200.01, 50.0),
            (200.02, 50.0),
            (200.03, 25.0),
        ],
    );
    spectrum.profile = true;
    let data = prepare(&unfiltered(), [spectrum.clone()]);
    // Points at or above half height: (100.00, 100.01); and all four of the flat top.
    assert_peaks(
        &data.ms1,
        0,
        &[((100.0 * 100.0 + 100.01 * 60.0) / 160.0, 100.0), (200.015, 50.0)],
    );
    assert_eq!(data.ms1_summary.centroided_profile, 1);
    assert_eq!(data.ms1_summary.peaks_in, 9);
    assert_eq!(data.ms1_summary.peaks_kept, 2);

    let params = Params {
        centroid_profile: false,
        ..unfiltered()
    };
    assert_eq!(prepare(&params, [spectrum]).ms1_summary.centroided_profile, 0);
}

#[test]
fn close_peaks_are_merged_until_the_spacing_invariant_holds() {
    let data = prepare(
        &unfiltered(),
        [raw(
            2,
            &[
                (100.0, 10.0),
                (100.015, 30.0),
                (100.5, 5.0),
                (101.0, 0.0),
                (102.0, f32::NAN),
            ],
        )],
    );
    assert_peaks(&data.ms2, 0, &[(100.01125, 40.0), (100.5, 5.0)]);

    let dense: Vec<(f64, f32)> = (0..200)
        .map(|k| (500.0 + f64::from(k) * 0.007, 1.0 + (k * 37 % 11) as f32))
        .collect();
    let total: f32 = dense.iter().map(|p| p.1).sum();
    let data = prepare(&unfiltered(), [raw(2, &dense)]);
    let (mz, intensity) = data.ms2.peaks(0);
    let tolerance = unfiltered().ms2.tolerance;
    assert!(mz.windows(2).all(|w| w[1] - w[0] > 2.0 * tolerance.at(w[1])), "{mz:?}");
    assert_eq!(intensity.iter().sum::<f32>(), total);
}

#[test]
fn precursor_peaks_are_removed_by_charge() {
    let peaks = [(100.0, 1.0), (498.0, 1.0), (498.5, 1.0), (500.0, 1.0), (520.0, 1.0)];
    let mut params = unfiltered();
    params.ms2.precursor_removal = PrecursorRemoval::Auto;
    let spectrum = |precursor_mz, charge| RawSpectrum {
        precursor_mz,
        charge,
        ..raw(2, &peaks)
    };
    let data = prepare(
        &params,
        [
            spectrum(500.0, 1),
            spectrum(500.0, 0),
            spectrum(500.0, 2),
            spectrum(0.0, 1),
        ],
    );
    for i in [0, 1] {
        assert_peaks(&data.ms2, i, &[(100.0, 1.0), (498.0, 1.0)]);
    }
    assert_peaks(&data.ms2, 2, &[(100.0, 1.0), (498.0, 1.0), (520.0, 1.0)]);
    assert_eq!(data.ms2.peaks(3).0.len(), 5);
    assert!(data
        .warnings
        .iter()
        .any(|w| w.starts_with("MS2 spectra without a precursor m/z: 1.")));

    params.ms2.precursor_removal = PrecursorRemoval::Window;
    let data = prepare(&params, [spectrum(500.0, 1)]);
    assert_peaks(&data.ms2, 0, &[(100.0, 1.0), (498.0, 1.0), (520.0, 1.0)]);
}

#[test]
fn intensity_filters_and_top_n() {
    let peaks = [
        (100.0, 2.0),
        (150.0, 0.0),
        (200.0, 5.0),
        (300.0, 6.0),
        (400.0, 40.0),
        (500.0, 1000.0),
    ];
    let mut params = unfiltered();
    params.ms2.noise_factor = Some(3.0);
    // Lowest non-zero raw intensity is 2, so the floor is 6.
    assert_peaks(
        &prepare(&params, [raw(2, &peaks)]).ms2,
        0,
        &[(300.0, 6.0), (400.0, 40.0), (500.0, 1000.0)],
    );

    params.ms2.noise_factor = None;
    params.ms2.min_intensity = 5.0;
    assert_eq!(
        prepare(&params, [raw(2, &peaks)]).ms2.peaks(0).0,
        [200.0, 300.0, 400.0, 500.0]
    );

    // The base peak is the largest one left after precursor removal (40).
    params.ms2.min_intensity = 0.0;
    params.ms2.min_relative = 0.14;
    params.ms2.precursor_removal = PrecursorRemoval::Window;
    let data = prepare(
        &params,
        [RawSpectrum {
            precursor_mz: 500.0,
            ..raw(2, &peaks)
        }],
    );
    assert_peaks(&data.ms2, 0, &[(300.0, 6.0), (400.0, 40.0)]);

    params = unfiltered();
    params.ms2.top_n = Some(2);
    let data = prepare(&params, [raw(2, &peaks), raw(2, &[(100.0, 0.0)])]);
    assert_peaks(&data.ms2, 0, &[(400.0, 40.0), (500.0, 1000.0)]);
    assert_eq!(data.ms2.len(), 2, "emptied spectra are kept");
    assert_eq!(data.ms2_summary.sparse_spectra, 2);
}

#[test]
fn blank_peaks_are_subtracted_from_ms1() {
    let params = unfiltered();
    let mut blank = Preparer::for_blank(&params);
    blank.push(raw(1, &[(100.0, 10.0), (200.005, 30.0), (900.0, 1.0)]));
    blank.push(raw(1, &[(100.004, 50.0)]));
    let blank = blank.finish(None);

    let peaks = [(100.0, 100.0), (200.0, 100.0), (300.0, 100.0)];
    let mut sample = Preparer::new(&params);
    sample.push(raw(1, &peaks));
    sample.push(raw(2, &peaks));
    let data = sample.finish(Some(&blank));
    // 3 x 50 > 100 removes m/z 100; 3 x 30 <= 100 keeps m/z 200.
    assert_peaks(&data.ms1, 0, &[(200.0, 100.0), (300.0, 100.0)]);
    assert_eq!(data.ms1_summary.blank_peaks_removed, 1);
    assert_eq!(data.ms2.peaks(0).0.len(), 3);
}

#[test]
fn blank_keeps_the_weak_peaks_that_the_run_filters_would_drop() {
    let mut params = unfiltered();
    params.ms1.min_relative = 0.5;
    params.ms1.min_intensity = 50.0;
    params.ms1.noise_factor = Some(10.0);
    params.ms1.top_n = Some(2);
    let mut blank = Preparer::for_blank(&params);
    // m/z 100 is below every floor and outside the two most intense peaks.
    blank.push(raw(1, &[(100.0, 40.0), (500.0, 1000.0), (700.0, 900.0)]));
    blank.push(raw(2, &[(100.0, 40.0)]));
    let blank = blank.finish(None);
    assert_eq!(blank.ms2.len(), 0);

    let mut sample = Preparer::new(&params);
    // The weak last peak sets the scan's noise floor (10 x 1) and is then cut by the intensity floor.
    sample.push(raw(1, &[(100.0, 100.0), (300.0, 100.0), (900.0, 1.0)]));
    let data = sample.finish(Some(&blank));
    assert_peaks(&data.ms1, 0, &[(300.0, 100.0)]);
    assert_eq!(data.ms1_summary.blank_peaks_removed, 1);
}

#[test]
fn background_ions_are_removed_from_long_runs_only() {
    let mut params = unfiltered();
    params.ms1.background_fraction = Some(0.3);
    let run = |n: u32| {
        (0..n).map(|k| {
            let own = 300.0 + f64::from(k);
            // m/z 100 is in every spectrum, 200 in two of them, 250 in three.
            let mut peaks = vec![(100.0 + f64::from(k % 2) * 0.005, 5.0)];
            if k < 2 {
                peaks.push((200.0, 5.0));
            }
            if k < 3 {
                peaks.push((250.0, 5.0));
            }
            peaks.push((own, 5.0));
            raw(1, &peaks)
        })
    };
    let data = prepare(&params, run(10));
    assert_peaks(&data.ms1, 0, &[(200.0, 5.0), (300.0, 5.0)]);
    assert_peaks(&data.ms1, 9, &[(309.0, 5.0)]);
    assert_eq!(data.ms1_summary.background_peaks_removed, 13);

    let data = prepare(&params, run(9));
    assert_eq!(data.ms1_summary.background_peaks_removed, 0);
    assert!(data
        .warnings
        .iter()
        .any(|w| w.starts_with("Background removal was skipped")));
}

#[test]
fn identical_spectra_score_one_with_default_filters() {
    let params = Params::default();
    let spectrum = RawSpectrum {
        precursor_mz: 600.0,
        charge: 2,
        ..raw(
            2,
            &[
                (85.02, 3.0),
                (129.102, 850.0),
                (129.11, 40.0),
                (445.12, 1e6),
                (599.9, 2e6),
                (700.3, 5e4),
            ],
        )
    };
    let data = prepare(&params, [spectrum.clone(), spectrum]);
    assert!(!data.ms2.peaks(0).0.is_empty());
    for name in Metric::NAMES {
        let scorer = Scorer {
            metric: name.parse().unwrap(),
            tolerance: params.ms2.tolerance,
        };
        let w = weigh(&data.ms2, scorer.metric, &params.ms2);
        close(scorer.score(&w, 0, &w, 1, &mut Scratch::default()).value, 1.0);
    }
}

/// Whole blocks are scored through an index of peaks; every pair must come out
/// as it does on its own, to the bit.
#[test]
fn a_block_scores_exactly_as_its_pairs_do() {
    // Spectra that collide often: peaks on a coarse grid with jitter below and
    // above the tolerance, neutral losses in common, some precursors unknown.
    let mut state = 0x9e37_79b9_7f4a_7c15u64;
    let mut random = move |n: u32| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state % u64::from(n)) as u32
    };
    let mut set = SpectrumSet::default();
    for i in 0..90 {
        let precursor = if i % 11 == 0 {
            0.0
        } else {
            300.0 + random(12) as f32 * 7.0 + random(3) as f32 * 0.004
        };
        let mut mz: Vec<f32> = (0..random(40))
            .map(|_| 100.0 + random(60) as f32 * 7.0 + random(9) as f32 * 0.004)
            .collect();
        mz.sort_by(f32::total_cmp);
        let intensity: Vec<f32> = mz.iter().map(|_| 1.0 + random(5) as f32).collect();
        set.push(
            SpectrumMeta {
                precursor_mz: precursor,
                polarity: [1, 1, 1, 0, -1][random(5) as usize],
                ..Default::default()
            },
            &mz,
            &intensity,
        );
    }
    let (rows, columns) = (set.slice(0..40), set.slice(30..90));
    for tolerance in [Tolerance { da: 0.01, ppm: 10.0 }, Tolerance { da: 0.0, ppm: 40.0 }] {
        for metric in [
            "cosine",
            "weighted-cosine",
            "entropy",
            "bray-curtis",
            "modified-cosine",
            "modified-weighted-cosine",
            "modified-entropy",
            "modified-bray-curtis",
        ] {
            let scorer = Scorer {
                metric: metric.parse().unwrap(),
                tolerance,
            };
            let (a, b) = (weighted(&rows, scorer.metric), weighted(&columns, scorer.metric));
            let tile = score_tile(&scorer, &a, &b);
            let mut scratch = Scratch::default();
            let mut alike = 0;
            for i in 0..a.len() {
                for j in 0..b.len() {
                    let alone = scorer.score(&a, i, &b, j, &mut scratch);
                    let at = i * b.len() + j;
                    assert_eq!(
                        (tile.values[at].to_bits(), u32::from(tile.matched[at])),
                        (alone.value.to_bits(), alone.matched),
                        "{metric}, ppm {}, pair {i} {j}",
                        tolerance.ppm
                    );
                    alike += u32::from(alone.matched > 1);
                }
            }
            assert!(alike > 100, "{metric}: the spectra hardly ever match");
        }
    }
}
