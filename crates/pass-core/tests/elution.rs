use pass_core::elution::{averages, spans};
use pass_core::features::find;
use pass_core::preprocess::Preparer;
use pass_core::raw::RawStore;
use pass_core::{Params, PrecursorRemoval, RawSpectrum, SpectrumSet, Tolerance};

fn ms1(minutes: f32, height: f32) -> RawSpectrum {
    RawSpectrum {
        ms_level: 1,
        rt_s: minutes * 60.0,
        mz: vec![500.0],
        intensity: vec![height],
        ..Default::default()
    }
}

fn ms2(minutes: f32, precursor_mz: f32, peaks: &[(f64, f32)]) -> RawSpectrum {
    RawSpectrum {
        ms_level: 2,
        rt_s: minutes * 60.0,
        precursor_mz,
        charge: 1,
        tic: peaks.iter().map(|p| p.1).sum(),
        mz: peaks.iter().map(|p| p.0).collect(),
        intensity: peaks.iter().map(|p| p.1).collect(),
        ..Default::default()
    }
}

fn read(spectra: &[RawSpectrum]) -> (RawStore, SpectrumSet, Vec<u32>) {
    let mut params = Params::default();
    params.ms2.precursor_removal = PrecursorRemoval::Off;
    params.ms2.min_relative = 0.0;
    let mut raw = RawStore::default();
    let mut preparer = Preparer::new(&params);
    for spectrum in spectra {
        raw.push(spectrum).unwrap();
        if !spectrum.mz.is_empty() {
            preparer.push(spectrum.clone());
        }
    }
    let ids = raw.indices_with_peaks(2);
    (raw, preparer.finish(None).ms2, ids)
}

#[test]
fn an_ion_spans_its_peak_and_not_that_of_the_next_feature() {
    let heights = [
        (1.0, 1.0),
        (1.1, 20.0),
        (1.2, 100.0),
        // Two scans that miss the ion do not end the peak, three do.
        (1.3, 0.0),
        (1.4, 0.0),
        (1.5, 30.0),
        (1.6, 0.0),
        (1.7, 0.0),
        (1.8, 0.0),
        (1.9, 50.0),
    ];
    let mut spectra: Vec<RawSpectrum> = heights.iter().map(|&(rt, height)| ms1(rt, height)).collect();
    spectra.push(ms2(1.2, 500.0, &[(100.0, 1.0)]));
    // An ion that no MS1 spectrum shows spans its MS2 scans.
    spectra.push(ms2(2.0, 700.0, &[(100.0, 1.0)]));
    spectra.push(ms2(2.5, 700.0, &[(100.0, 1.0)]));
    let (raw, _, _) = read(&spectra);
    let features = find(&raw, Tolerance::default(), 1.0).unwrap();
    let found = spans(&raw, &features, Tolerance::default());
    assert_eq!((found[0].from, found[0].to), (1.1, 1.5));
    assert!((found[0].width - 0.4).abs() < 1e-5);
    assert_eq!((found[1].from, found[1].to), (2.0, 2.5));

    // A constant ion fragmented at both ends: two features that share its time without overlapping.
    let mut spectra: Vec<RawSpectrum> = (0..=30).map(|k| ms1(k as f32 / 10.0, 100.0 + (k % 7) as f32)).collect();
    spectra.push(ms2(0.1, 500.0, &[(100.0, 1.0)]));
    spectra.push(ms2(2.9, 500.0, &[(100.0, 1.0)]));
    let (raw, _, _) = read(&spectra);
    let features = find(&raw, Tolerance::default(), 1.0).unwrap();
    let found = spans(&raw, &features, Tolerance::default());
    assert_eq!(found.len(), 2);
    assert!(found[0].to <= found[1].from, "{found:?}");
    assert!(found.iter().all(|span| (span.width - 3.0).abs() < 1e-5), "{found:?}");
}

#[test]
fn averages_keep_what_most_scans_of_an_ion_share() {
    let (raw, set, ids) = read(&[
        ms1(1.0, 50.0),
        ms2(1.0, 500.0, &[(100.0, 100.0), (200.0, 50.0), (250.0, 30.0)]),
        // Ten times as intense, slightly shifted, and with other noise.
        ms2(1.1, 500.0, &[(100.002, 1000.0), (200.0, 250.0), (333.0, 90.0)]),
        ms2(1.2, 500.0, &[(100.0, 10.0), (200.0, 5.0), (410.0, 3.0)]),
        // Without peaks: not a spectrum to average.
        ms2(1.3, 500.0, &[]),
        ms2(3.5, 600.0, &[(120.0, 7.0), (130.0, 3.0)]),
    ]);
    let features = find(&raw, Tolerance::default(), 1.0).unwrap();
    let averaged = averages(&set, &ids, &features, Tolerance::default());
    assert_eq!(averaged.len(), 2);

    let (mz, intensity) = averaged.peaks(0);
    assert_eq!(mz.len(), 2, "{mz:?}");
    assert!((mz[0] - 100.0007).abs() < 1e-3 && mz[1] == 200.0);
    assert!((intensity[0] - 1.0).abs() < 1e-6);
    assert!((intensity[1] - (0.5 + 0.25 + 0.5) / 3.0).abs() < 1e-6);
    assert_eq!(averaged.meta[0].precursor_mz, 500.0);
    assert_eq!(averaged.meta[0].rt_s, 60.0);

    // A single scan stays as it is.
    assert_eq!(averaged.peaks(1), (&[120.0f32, 130.0][..], &[7.0f32, 3.0][..]));
}
