//! The width a high-resolution profile run falls back to: the three routes (index, conversion of an mzML, reader) give the same, and a run whose width is
//! measured, or of unit resolution, keeps its estimate.

use super::tests::Rng;
use super::tests_index::index_of;
use super::*;
use crate::error::{Error, Result};
use crate::mzml::{self, Chromatogram, Item, Spectrum};
use crate::mzmlwrite::{Header, MzmlWriter, Options};
use crate::readers::{ChromatogramEntry, Field, Format, Reader, Sample, ScanEntry};

/// The header of a time-of-flight instrument.
pub(super) fn tof() -> Header {
    Header {
        components: vec![(
            "analyzer".into(),
            "MS:1000084".into(),
            "time-of-flight".into(),
        )],
        ..Header::default()
    }
}

/// A run as mzML: `peaks` ions of height 1e4 and FWHM 10 mDa in the first `with` of 20 scans, `ppf` points per FWHM.
fn run(head: &Header, peaks: usize, with: usize, ppf: f64) -> Vec<u8> {
    let mut out = Vec::new();
    let mut w = MzmlWriter::indicizzato(&mut out, head, Options::default()).unwrap();
    w.open_spectra(20).unwrap();
    let (mut rng, step) = (Rng(4), 0.01 / ppf);
    for k in 0..20 {
        let (mut mz, mut y) = (Vec::new(), Vec::new());
        for j in 0..peaks {
            let (c, shift) = (200.05 + 11.013 * j as f64, rng.next());
            for i in 0..(12.0 * ppf) as usize {
                let m = c + (i as f64 + shift) * step - 0.06;
                let h = if k < with { 1e4 } else { 0.0 };
                let g = h * (-4.0 * std::f64::consts::LN_2 * ((m - c) / 0.01).powi(2)).exp();
                mz.push(m);
                y.push(g + 5.0 + 2.0 * rng.next());
            }
        }
        let s = Spectrum {
            index: k,
            id: format!("scan={}", k + 1),
            level: 1,
            polarity: 1,
            rt: 0.1 * k as f64,
            profile: true,
            mz,
            intensity: y.iter().map(|&v| v as f32).collect(),
            ..Spectrum::default()
        };
        w.spectrum(&s).unwrap();
    }
    w.close_spectra().unwrap();
    w.finish().unwrap();
    out
}

/// The scans of an mzML as a reader of vendor files gives them.
struct Scans {
    samples: Vec<Sample>,
    entries: Vec<ScanEntry>,
    scans: Vec<Spectrum>,
}

impl Scans {
    fn of(bytes: &[u8]) -> Scans {
        let mut scans = Vec::new();
        mzml::parse(bytes, |item| {
            if let Item::Spectrum(s) = item {
                scans.push(s);
            }
        })
        .unwrap();
        let entry = |s: &Spectrum| ScanEntry {
            id: s.id.clone(),
            rt: s.rt,
            livello: s.level,
            polarita: s.polarity,
            tic: 0.0,
            base_peak: None,
            filtro: String::new(),
            precursore: None,
            position: None,
        };
        Scans {
            samples: vec![Sample {
                id: 0,
                name: "run".into(),
                scansioni: scans.len(),
                size: None,
            }],
            entries: scans.iter().map(entry).collect(),
            scans,
        }
    }
}

impl Reader for Scans {
    fn format(&self) -> Format {
        Format::Altro("test")
    }
    fn samples(&self) -> &[Sample] {
        &self.samples
    }
    fn index(&mut self, _c: usize) -> Result<&[ScanEntry]> {
        Ok(&self.entries)
    }
    fn scan(&mut self, _c: usize, k: usize) -> Result<Spectrum> {
        Ok(self.scans[k].clone())
    }
    fn table_header(&mut self, _c: usize) -> Result<Option<Header>> {
        Ok(Some(tof()))
    }
    fn scan_header(&mut self, _c: usize, _k: usize) -> Result<Vec<Field>> {
        Ok(Vec::new())
    }
    fn chromatograms(&mut self, _c: usize) -> Result<Vec<ChromatogramEntry>> {
        Ok(Vec::new())
    }
    fn chromatogram(&mut self, _c: usize, _id: &str) -> Result<Chromatogram> {
        Err(Error::new("err.test"))
    }
    fn method(&mut self, _c: usize) -> Result<String> {
        Ok(String::new())
    }
}

/// The estimates of the three routes: the index, the conversion of the mzML and its reader.
fn routes(mzml: &[u8]) -> [Estimate; 3] {
    let index = centroid_index(&mut index_of(mzml), Over::default());
    let mut out = Vec::new();
    let converted = mzml_to_centroids_with(
        || Ok(mzml),
        &mut out,
        "run.mzML",
        Over::default(),
        &mut |_, _| {},
    );
    let mut reader = Scans::of(mzml);
    let read = crate::readers_centroids::stima(&mut reader, 0);
    [
        index.unwrap().unwrap().estimate,
        converted.unwrap().unwrap(),
        read.unwrap(),
    ]
}

#[test]
fn every_route_falls_back_to_the_width_of_a_high_resolution_file() {
    for (e, route) in routes(&run(&tof(), 3, 2, 8.0))
        .iter()
        .zip(["index", "mzML", "reader"])
    {
        assert_eq!((e.peaks, e.params.w), (0, HR_FALLBACK_FWHM), "{route}");
    }
}

#[test]
fn a_run_whose_width_is_measured_keeps_its_estimate_bit_for_bit() {
    for ppf in [4.0, 8.0, 15.0] {
        let mzml = run(&tof(), 40, 20, ppf);
        let mut scans = Vec::new();
        for s in Scans::of(&mzml).scans {
            let y: Vec<f64> = (0..s.mz.len()).map(|i| s.intensity_f64(i)).collect();
            scans.push((s.mz, y));
        }
        let refs: Vec<(&[f64], &[f64])> = scans
            .iter()
            .map(|(a, b)| (a.as_slice(), b.as_slice()))
            .collect();
        let before = estimate(&refs, 0.7);
        assert!(before.peaks >= 8, "{ppf}: {before:?}");
        let never = || -> Result<bool> { panic!("the resolution is asked of a measured run") };
        let after = estimate_run(&refs, never).unwrap();
        assert_eq!(format!("{before:?}"), format!("{after:?}"));
        for e in &routes(&mzml)[1..] {
            assert_eq!(format!("{:?}", e.params), format!("{:?}", before.params));
        }
    }
}

#[test]
fn a_unit_resolution_run_keeps_its_fallback() {
    let quad = Header {
        components: vec![("analyzer".into(), "MS:1000081".into(), "quadrupole".into())],
        ..Header::default()
    };
    let mut out = Vec::new();
    let mzml = run(&quad, 3, 2, 8.0);
    let e = mzml_to_centroids_with(
        || Ok(mzml.as_slice()),
        &mut out,
        "run.mzML",
        Over::default(),
        &mut |_, _| {},
    );
    let e = e.unwrap().unwrap();
    assert_eq!((e.peaks, e.params.w), (0, 0.7));
}
