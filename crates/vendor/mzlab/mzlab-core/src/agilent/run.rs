//! A run as the `Run` that the rest of the program reads: one centroid spectrum per scan (empty ones left out) and the TIC from the index.

use std::collections::BTreeMap;

use super::scan::ScanRec;
use super::{AgilentD, SCAN_FULL, SCAN_SIM};
use crate::error::Result;
use crate::idxread::ReadAt;
use crate::method::{self, Source, SrcFile};
use crate::mzml::{ChromKind, Chromatogram, Run, Spectrum};
use crate::mzmlwrite::{CvPar, Header, Precursore, SpectrumExtra};
use crate::readers::sim::sim_ions;

/// The highest charge a record may state: a larger number is not a charge.
const MAX_CHARGE: i32 = 200;
const LOSS_SPECTRUM: (&str, &str) = ("MS:1000326", "constant neutral loss spectrum");

impl AgilentD {
    /// Spectra and the TIC.
    pub fn run<R: ReadAt>(&self, peak: &mut R) -> Result<Run> {
        let mut run = Run::default();
        run.chromatograms = self.visit(peak, &mut |s| {
            run.spectra.push(s);
            Ok(())
        })?;
        Ok(run)
    }

    pub(crate) fn filter_of(&self, scan_type: i32, mz: &[f64]) -> String {
        let source = if self.is_gc() { "EI " } else { "" };
        match scan_type {
            SCAN_FULL => format!("{source}Scan"),
            SCAN_SIM => format!("{source}SIM {}", sim_ions(mz)),
            super::lcms::SCAN_MRM => format!("{source}MRM"),
            super::lcms::SCAN_PRODUCT => format!("{source}Product ion"),
            super::lcms::SCAN_LOSS => format!("{source}Neutral loss"),
            n => format!("{source}type {n}"),
        }
    }

    /// The points of a scan: from `data.ms` when the run comes from it, else read from `MSPeak.bin`.
    pub(crate) fn points_of<R: ReadAt>(
        &self,
        peak: &mut R,
        r: &ScanRec,
    ) -> Result<(Vec<f64>, Vec<f64>)> {
        if r.points == 0 {
            return Ok((Vec::new(), Vec::new()));
        }
        match &self.inline {
            Some(v) => {
                let (x, y) = v.get(r.id as usize - 1).cloned().unwrap_or_default();
                self.check_points(r, &x, &y)?;
                Ok((x, y))
            }
            None => self.read_points_ext(peak, r),
        }
    }

    /// The points come from the data file of `AcqData` (else from `data.ms`).
    pub(crate) fn of_data_file(&self) -> bool {
        self.inline.is_none() || self.icp_quads > 0
    }

    /// The spectrum number `n` (of the listed scans) from its record and its points.
    pub(crate) fn spectrum_of(
        &self,
        n: usize,
        r: &ScanRec,
        mz: Vec<f64>,
        it: Vec<f64>,
    ) -> Spectrum {
        let level = r.level.clamp(1, 255) as u8;
        let filter = self.filter_of(r.scan_type, &mz);
        let exact = it.iter().all(|&v| v as f32 as f64 == v);
        let profile = Self::is_profile(r);
        Spectrum {
            index: n,
            id: format!("scan={}", r.id),
            level,
            rt: r.time_min,
            polarity: self.polarity_of(r),
            profile,
            filter,
            precursor: self.target_of(r),
            mz,
            intensity: it.iter().map(|&v| v as f32).collect(),
            wide: (!exact).then_some(it),
        }
    }

    /// Gives the spectra one at a time to `on` (centroid; a scan without points is an empty spectrum) and returns the TIC, the BPC and one SIC per SIM ion.
    pub fn visit<R: ReadAt>(
        &self,
        peak: &mut R,
        on: &mut dyn FnMut(Spectrum) -> Result<()>,
    ) -> Result<Vec<Chromatogram>> {
        let mut sic: BTreeMap<i64, (Vec<f64>, Vec<f64>)> = BTreeMap::new();
        let quad_sim = self.quad_sim();
        for (n, r) in self.records.iter().filter(|r| self.listed(r)).enumerate() {
            let (mz, it) = self.points_of(peak, r)?;
            if r.scan_type == SCAN_SIM && !quad_sim {
                add_sic(&mut sic, r.time_min, &mz, &it);
            }
            on(self.spectrum_of(n, r, mz, it))?;
        }
        let mut out = self.survey_chromatograms();
        for (key, (time, intensity)) in sic {
            out.push(sic_chromatogram(out.len(), key, time, intensity));
        }
        out.extend(self.srm_chromatograms(peak, out.len())?.0);
        for k in 0..self.traces.len() {
            out.extend(self.module_trace(k, out.len()));
        }
        Ok(out)
    }

    /// The trace `k` of the LC modules, with its place among the chromatograms.
    #[inline(never)]
    pub(crate) fn module_trace(&self, k: usize, index: usize) -> Option<Chromatogram> {
        let mut t = self.traces.get(k)?.clone();
        t.index = index;
        Some(t)
    }

    /// The TIC and the BPC of the survey scans, from the records alone.
    pub(crate) fn survey_chromatograms(&self) -> Vec<Chromatogram> {
        if self.records.is_empty() {
            return Vec::new(); // a run of detectors alone
        }
        let survey: Vec<_> = self.records.iter().filter(|r| r.level <= 1).collect();
        // a run of MRM visits has no survey scan: its TIC and BPC have a point per visit
        let survey: Vec<_> = if survey.is_empty() {
            self.records.iter().collect()
        } else {
            survey
        };
        let chrom = |index: usize, id: &str, kind, f: fn(&ScanRec) -> f64| Chromatogram {
            index,
            id: id.into(),
            kind,
            q1: None,
            q3: None,
            unit: self.unit.into(),
            time: survey.iter().map(|r| r.time_min).collect(),
            intensity: survey.iter().map(|r| f(r)).collect(),
        };
        vec![
            chrom(0, "TIC", ChromKind::Tic, |r| r.tic),
            chrom(1, "BPC", ChromKind::Bpc, |r| r.base_value),
        ]
    }

    pub fn spectrum_count(&self) -> usize {
        self.records.iter().filter(|r| self.listed(r)).count()
    }

    /// The scan is listed as a spectrum: it has points (and, in an LC/MS run, is not an MRM visit).
    pub(crate) fn listed(&self, r: &ScanRec) -> bool {
        self.has_spectrum(r)
    }

    /// The `method/1` document for the files read (name, SHA-1).
    fn document(&self, sources: &[(String, String)]) -> String {
        self.method(&Source {
            format: "agilent-d",
            files: sources
                .iter()
                .map(|(name, sha1)| SrcFile {
                    name: name.clone(),
                    sha1: Some(sha1.clone()).filter(|h| !h.is_empty()),
                    bytes: 0,
                })
                .collect(),
            sample: None,
        })
    }

    /// The source of an LC run when every scan names the same one; a mixed (1) or unknown mode names none.
    fn lc_source(&self) -> Option<(&'static str, &'static str)> {
        let first = self.records.first()?.ion_mode;
        if self.records.iter().any(|r| r.ion_mode != first) {
            return None;
        }
        match first {
            32 => Some(("MS:1000070", "atmospheric pressure chemical ionization")),
            64 => Some(("MS:1000073", "electrospray ionization")),
            _ => None,
        }
    }

    /// What the file holds (`fileContent`): the kinds of spectra and the two chromatograms.
    fn content(&self) -> Vec<(String, String)> {
        if self.records.is_empty() {
            return Vec::new(); // what its traces and UV spectra are is written with them
        }
        let mut content = vec![
            ("MS:1000127".into(), "centroid spectrum".into()),
            ("MS:1000235".into(), "total ion current chromatogram".into()),
            ("MS:1000628".into(), "basepeak chromatogram".into()),
        ];
        if self.records.iter().any(Self::is_profile) {
            content[0] = ("MS:1000128".into(), "profile spectrum".into());
        }
        let loss = |r: &ScanRec| r.scan_type == super::lcms::SCAN_LOSS;
        if self.records.iter().any(loss) {
            content.push((LOSS_SPECTRUM.0.into(), LOSS_SPECTRUM.1.into()));
            if self.records.iter().any(|r| r.level > 1 && !loss(r)) {
                content.push(("MS:1000580".into(), "MSn spectrum".into()));
            }
        }
        content
    }

    /// The source, analyzers and detector of the `instrumentConfiguration`.
    fn components(&self) -> Vec<(String, String, String)> {
        let low = self
            .device
            .as_ref()
            .map(|d| d.name.to_ascii_lowercase())
            .unwrap_or_default();
        let mut components = Vec::new();
        let mut add = |kind: &str, acc: &str, n: &str| {
            components.push((kind.to_string(), acc.to_string(), n.to_string()))
        };
        if self.is_gc() {
            add("source", "MS:1000389", "electron ionization");
        } else if let Some((acc, n)) = self.lc_source() {
            add("source", acc, n);
        }
        // `TOF`, `QTOF`, and `QuadrupoleTimeOfFlight` of a GC Q-TOF
        let tof = low.contains("tof") || low.contains("timeofflight");
        if tof {
            add("analyzer", "MS:1000084", "time-of-flight");
        } else if self.icp_quads == 0 && (low.contains("quad") || low.contains("qqq")) {
            add("analyzer", "MS:1000081", "quadrupole");
        }
        if self.icp_quads > 0 {
            add("source", "MS:1000059", "inductively coupled plasma");
            for _ in 0..self.icp_quads {
                add("analyzer", "MS:1000081", "quadrupole");
            }
            add("detector", "MS:1000253", "electron multiplier");
        }
        if self.is_gc() && low.contains("quad") && !tof {
            add("detector", "MS:1000253", "electron multiplier");
        }
        components
    }

    pub(crate) fn header(&self, peak_sha1: &str, profile_sha1: &str) -> Header {
        let base = self
            .name
            .strip_suffix(".D")
            .or_else(|| self.name.strip_suffix(".d"))
            .unwrap_or(&self.name);
        let dev = self.device.as_ref();
        let name = dev.map_or("Agilent instrument model".to_string(), |d| {
            format!("Agilent {} {}", d.model, d.name).trim().to_string()
        });
        let mut sources: Vec<(String, String)> = self.file_sha1.clone();
        if self.of_data_file() {
            // an OpenLab run has the files of its scans beside it, under its own name
            let own = |f: &str| match &self.beside {
                Some(run) => f.replacen("AcqData/", &format!("{run}."), 1),
                None => f.to_string(),
            };
            let at = 1.min(sources.len());
            if self.two_files {
                let profile = super::reader::PROFILE;
                sources.insert(at, (own(profile), profile_sha1.into()));
            }
            sources.insert(at, (own(self.data_file), peak_sha1.into()));
        }
        let document = self.document(&sources);
        Header {
            run: base.to_string(),
            sources: sources.iter().map(|s| s.0.clone()).collect(),
            source_sha1: sources.iter().map(|s| s.1.clone()).collect(),
            source_cv: vec![
                ("MS:1001509".into(), "Agilent MassHunter format".into()),
                (
                    "MS:1001508".into(),
                    "Agilent MassHunter nativeID format".into(),
                ),
            ],
            acquired: self.acquired(),
            content: self.content(),
            extra_software: self.acquisition_software().into_iter().collect(),
            serial: dev.map(|d| d.serial.clone()).filter(|s| !s.is_empty()),
            sample: self
                .sample_name()
                .map(|n| ("sample1".to_string(), n.to_string())),
            run_params: self
                .sample_type()
                .map(|t| ("sample type".to_string(), t.to_string()))
                .into_iter()
                .chain((!document.is_empty()).then(|| (method::USERPARAM.to_string(), document)))
                .collect(),
            instrument: Some(("MS:1000490".into(), name)),
            components: self.components(),
            software: ("mzLab".into(), env!("CARGO_PKG_VERSION").into()),
            centroided: false,
            ..Header::default()
        }
    }
}

/// The SIC of the ion `key` (m/z × 100, rounded).
pub(crate) fn sic_chromatogram(
    index: usize,
    key: i64,
    time: Vec<f64>,
    intensity: Vec<f64>,
) -> Chromatogram {
    Chromatogram {
        index,
        id: format!("SIC {:.2}", key as f64 / 100.0),
        kind: ChromKind::Sic,
        q1: None,
        q3: None,
        unit: "number of detector counts".into(),
        time,
        intensity,
    }
}

/// Adds the points of a SIM scan to the trace of each ion (ions told apart at 0.01 m/z); two points of one ion in a scan are summed.
pub(crate) fn add_sic(
    sic: &mut BTreeMap<i64, (Vec<f64>, Vec<f64>)>,
    time: f64,
    mz: &[f64],
    it: &[f64],
) {
    for (m, &v) in mz.iter().zip(it) {
        let (t, y) = sic.entry((m * 100.0).round() as i64).or_default();
        match t.last() {
            Some(&last) if last == time => *y.last_mut().unwrap() += v,
            _ => {
                t.push(time);
                y.push(v);
            }
        }
    }
}

/// SHA-1 (hex) of the first `len` bytes of a reader (`metodo::sha1_hex`).
pub(crate) fn sha1_of<R: ReadAt>(r: &mut R, len: u64) -> Result<String> {
    crate::method::sha1_hex(r, len)
}

impl AgilentD {
    /// What the record of a spectrum says beyond its points: SIM mark, scan window, energies and, for a fragmentation spectrum, how its ion was
    /// selected. The cell of a QqQ and of a Q-TOF is beam-type.
    pub(crate) fn extra_of(&self, s: &Spectrum) -> SpectrumExtra {
        let sim = s.filter.contains("SIM");
        let r = super::scan::record_of(&self.records, &s.id);
        let loss = r.is_some_and(|r| r.scan_type == super::lcms::SCAN_LOSS);
        SpectrumExtra {
            sim,
            observed: true,
            window: self.window_of(s, r, sim),
            params: self.energies_of(s),
            ce: self.ce_of(s),
            beam: s.precursor.is_some(),
            // the ion of a neutral-loss scan is its loss: nothing was isolated there
            no_window: loss,
            precursors: r
                .and_then(|r| {
                    self.all_ions_record(s, r)
                        .or_else(|| self.precursor_record(s, r))
                })
                .into_iter()
                .collect(),
            // the type msconvert leaves unsaid: without it the scan reads as a fragmentation of the loss
            cv_params: loss
                .then(|| CvPar::new(LOSS_SPECTRUM.0, LOSS_SPECTRUM.1, ""))
                .into_iter()
                .collect(),
            ..SpectrumExtra::default()
        }
    }

    /// The scan window: the range of the method for a GC scan run, the lowest and highest ion for SIM, else the measured mass range of the record. A
    /// QqQ record of 2006 has no such field: its profile runs over the whole range. A Q-TOF record has none either: the range is in its method.
    fn window_of(&self, s: &Spectrum, r: Option<&ScanRec>, sim: bool) -> Option<(f64, f64)> {
        if sim {
            return s.mz.first().copied().zip(s.mz.last().copied());
        }
        let method = self.method.as_ref();
        if let Some(w) = method.and_then(|m| m.low_mass.zip(m.high_mass)) {
            return Some(w);
        }
        let r = r?;
        let range = |lo: &str, hi: &str| {
            self.extra_of_record(r, lo)
                .zip(self.extra_of_record(r, hi))
                .filter(|&(a, b)| a > 0.0 && b > a && b.is_finite())
        };
        range("MeasuredMassRangeMin", "MeasuredMassRangeMax")
            .or_else(|| range("MinX", "MaxX").filter(|_| Self::is_linear_profile(r)))
            .or_else(|| self.method_window(s))
    }

    /// The mass range the Q-TOF method gives to the scans of this level, when it gives one only (its segments may differ) and the points are in it.
    fn method_window(&self, s: &Spectrum) -> Option<(f64, f64)> {
        let m = self.lcm.as_ref()?;
        let ends = |end: &str| {
            let named = |n: &str| match n
                .strip_suffix(" Range (m/z)")
                .and_then(|n| n.strip_suffix(end))
            {
                Some("" | "MS ") => s.level == 1,
                Some("MS/MS ") => s.level > 1,
                _ => false,
            };
            let mut all =
                m.ms.iter()
                    .filter(|p| named(&p.name))
                    .map(|p| p.value.as_deref().and_then(super::lcdoc::whole));
            let first = all.next()??;
            all.all(|v| v == Some(first)).then_some(first)
        };
        let (lo, hi) = (ends("Min")?, ends("Max")?);
        // the calibration moves the ends of a profile by a few hundredths
        let inside = s.mz.first().is_none_or(|&x| x >= lo - 1.0)
            && s.mz.last().is_none_or(|&x| x <= hi + 1.0);
        (lo > 0.0 && hi > lo && inside).then_some((lo, hi))
    }

    /// The precursor of a data-dependent spectrum, when its record names the charge of the ion or the scan it was chosen from; `None`: the plain
    /// precursor says it all.
    fn precursor_record(&self, s: &Spectrum, r: &ScanRec) -> Option<Precursore> {
        let mz = s.precursor?;
        let whole = |name: &str| self.extra_of_record(r, name).map(|v| v as i32);
        let charge = whole("ChargeState").filter(|z| (1..=MAX_CHARGE).contains(z));
        // the field is also filled where no scan was chosen from another: it counts only when it names an earlier spectrum of a lower level
        let parent = whole("DDScanID")
            .filter(|&id| id < r.id)
            .map(|id| format!("scan={id}"))
            .filter(|id| {
                super::scan::record_of(&self.records, id)
                    .is_some_and(|p| p.level >= 1 && p.level < r.level && self.listed(p))
            });
        if charge.is_none() && parent.is_none() {
            return None;
        }
        Some(Precursore {
            selected_mz: Some(mz),
            iso_target: Some(mz),
            charge,
            activation: vec![(
                "MS:1000422".into(),
                "beam-type collision-induced dissociation".into(),
            )],
            energy: self.ce_of(s).map(|ce| ("MS:1000045".into(), ce)),
            spectrum_ref: parent,
            ..Precursore::default()
        })
    }

    /// The collision energy of the record of a fragmentation spectrum (one with a precursor), when the layout has the field: written on every such
    /// spectrum. A negative-mode record keeps it with the sign of the voltage, the term is the energy.
    pub(crate) fn ce_of(&self, s: &Spectrum) -> Option<f64> {
        s.precursor?;
        super::scan::record_of(&self.records, &s.id)
            .filter(|r| !self.energy_varies(r))?
            .collision_energy
            .map(f64::abs)
    }
}

impl AgilentD {
    /// The acquisition program as `Contents.xml` names it: ("MS:1000678", "MassHunter Data Acquisition", version), for MassHunter.
    pub(crate) fn acquisition_software(&self) -> Option<(String, String, String)> {
        let text = &self.contents.as_ref()?.software;
        let version = text
            .split_whitespace()
            .find(|w| w.chars().next().is_some_and(|c| c.is_ascii_digit()) && w.contains('.'))?;
        text.contains("MassHunter").then(|| {
            (
                "MS:1000678".to_string(),
                "MassHunter Data Acquisition".to_string(),
                version.to_string(),
            )
        })
    }
}
