//! An LC/MSD run with more than one signal (`lcmsd.rs`) as a `Reader`: each signal is a sample of the folder, read like a run of its own.

use super::*;
use crate::agilent::{datams, lcmsd};

pub(super) struct Signals {
    each: Vec<AgilentReader>,
    samples: Vec<Sample>,
}

/// The files of the signals among the small files of the folder. None when it has a `data.ms`: that one is the run.
pub(super) fn found<'a>(small: &'a [(&'static str, Vec<u8>)]) -> Vec<(&'static str, &'a [u8])> {
    let get = |n: &str| small.iter().find(|(k, _)| *k == n);
    if get(DATA_MS).is_some() {
        return Vec::new();
    }
    let all = MSD.iter().filter_map(|n| get(n));
    all.map(|(n, b)| (*n, b.as_slice())).collect()
}

/// The reader of the files `found` (name and bytes) of one folder. A file that does not read is named in the first one that does, which counts its scans as lost.
pub(super) fn open(
    name: &str,
    files: &Files,
    found: &[(&'static str, &[u8])],
    ready: impl Fn(AgilentD) -> AgilentD,
) -> Result<Box<dyn Reader>> {
    let (mut runs, mut failed) = (Vec::new(), Vec::new());
    for &(file, bytes) in found {
        let own = Files {
            data_ms: Some(bytes),
            data_name: file,
            ..*files
        };
        match AgilentD::open(name, &own) {
            Ok(d) => runs.push((file, d)),
            Err(e) => failed.push((file, bytes, e)),
        }
    }
    match runs.first_mut() {
        Some((_, d)) => {
            for (file, bytes, e) in &failed {
                d.notes
                    .push(format!("{file}: could not be read ({})", e.key));
                d.damaged = d.damaged.saturating_add(datams::declared_lost(bytes));
            }
        }
        None => {
            return Err(failed.into_iter().next().map_or_else(
                || Error::new("err.file.notAgilentD").with("name", name),
                |f| f.2,
            ))
        }
    }
    let acq = files.others.iter().find(|o| o.0 == lcmsd::ACQ).map(|o| o.1);
    let (mut each, mut samples) = (Vec::new(), Vec::new());
    for (file, d) in runs {
        let n = lcmsd::number(file).unwrap_or(1);
        let s = lcmsd::signal(acq, n);
        let sign = ["+", "-", ""][s.polarity.clamp(0, 2) as usize];
        let base = d.name.get(..d.name.len().saturating_sub(2));
        let mut label = format!("{} signal {n}", base.unwrap_or(&d.name));
        if !(s.source.is_empty() && sign.is_empty()) {
            label += &format!(" {}{sign}", s.source);
        }
        let r = AgilentReader::new(ready(d), None, 0, 0, None, None);
        samples.push(Sample {
            id: n as u32,
            name: label,
            scansioni: r.scans.len(),
            size: Some(found.iter().find(|f| f.0 == file).map_or(0, |f| f.1.len()) as u64),
        });
        each.push(r);
    }
    Ok(Box::new(Signals { each, samples }))
}

impl Signals {
    fn at(&mut self, c: usize) -> Result<&mut AgilentReader> {
        self.each
            .get_mut(c)
            .ok_or_else(|| Error::new("error.badIndex").with("c", c))
    }
}

impl Reader for Signals {
    fn format(&self) -> Format {
        Format::AgilentD
    }

    fn not_carried(&self) -> &'static [(&'static str, &'static str)] {
        crate::conv::AGILENT_EXT
    }

    fn samples(&self) -> &[Sample] {
        &self.samples
    }

    fn index(&mut self, c: usize) -> Result<&[ScanEntry]> {
        self.at(c)?.index(0)
    }

    fn scan(&mut self, c: usize, k: usize) -> Result<Spectrum> {
        self.at(c)?.scan(0, k)
    }

    fn scan_header(&mut self, c: usize, k: usize) -> Result<Vec<Field>> {
        self.at(c)?.scan_header(0, k)
    }

    fn missing(&mut self, c: usize) -> usize {
        self.at(c).map_or(0, |r| r.missing(0))
    }

    fn losses(&mut self, c: usize) -> Result<crate::readers::Losses> {
        self.at(c)?.losses(0)
    }

    fn chromatograms(&mut self, c: usize) -> Result<Vec<ChromatogramEntry>> {
        self.at(c)?.chromatograms(0)
    }

    fn chromatogram(&mut self, c: usize, id: &str) -> Result<Chromatogram> {
        self.at(c)?.chromatogram(0, id)
    }

    #[cfg(any(not(target_family = "wasm"), feature = "uv-out", feature = "mappa-dad"))]
    fn dad_data(&mut self, c: usize) -> Result<Option<crate::wiff::dad::DadData>> {
        self.at(c)?.dad_data(0)
    }

    fn method(&mut self, c: usize) -> Result<String> {
        self.at(c)?.method(0)
    }

    fn mzml_header(&mut self, c: usize) -> Result<Option<Header>> {
        self.at(c)?.mzml_header(0)
    }

    fn extra_mzml(&self, s: &Spectrum) -> SpectrumExtra {
        self.each[0].extra_mzml(s)
    }

    fn scan_extra(&mut self, c: usize, k: usize, s: &Spectrum) -> SpectrumExtra {
        match self.at(c) {
            Ok(r) => r.scan_extra(0, k, s),
            Err(_) => SpectrumExtra::default(),
        }
    }

    fn row_extra(&mut self, c: usize, k: usize, s: &Spectrum) -> SpectrumExtra {
        self.scan_extra(c, k, s)
    }
}
