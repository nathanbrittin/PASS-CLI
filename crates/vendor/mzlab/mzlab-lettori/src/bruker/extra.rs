//! What a spectrum of a timsTOF run says in the mzML beyond its added points: scan range, isolation, precursor, mobility, and the points of the frame
//! before the sum over the ramp.
use super::super::mobility::{points, TimsCal};
use super::super::spectra::Desc;
use super::BrukerReader;
use mzlab_core::method::SrcFile;
use mzlab_core::mzml::Spectrum;
use mzlab_core::mzmlwrite::{Frame, Precursore, SpectrumExtra};

impl BrukerReader {
    /// What the header of spectrum `s` says beyond its points.
    pub(super) fn header_extra(&self, s: &Spectrum) -> SpectrumExtra {
        let num = |k: &str| self.data.meta.get(k).and_then(|v| v.parse::<f64>().ok());
        let mut params = Vec::new();
        let mut precursors = Vec::new();
        let mut scan_params = Vec::new();
        if let Some(d) = self.desc.get(s.index) {
            params.extend(self.data.pixel_of(d.frame));
            if !self.tsf {
                let r: Vec<String> = d.scan.iter().map(|x| format!("{}-{}", x.0, x.1)).collect();
                params.push(("mzLab mobility scans".to_string(), r.join(",")));
                // a spectrum cut from a frame has a place on the ramp, a whole frame has none
                if d.iso.is_some_and(|w| w.scan != (0, 0)) {
                    let peak = d.precursor.and_then(|p| self.data.precursori.get(&p)?.scan);
                    scan_params.extend(self.law(d).and_then(|c| c.of_cut(&d.scan, peak)));
                }
            }
            if let Some(w) = d.iso {
                params.push((
                    "mzLab isolation width (m/z)".to_string(),
                    w.width.to_string(),
                ));
                params.push(("mzLab collision energy (eV)".to_string(), w.ce.to_string()));
                // the window the instrument isolated (its centre is `IsolationMz`, not the selected ion) and the energy it applied; the dissociation method is not said in the file
                let meta = w.width / 2.0;
                let charge = d
                    .load
                    .filter(|&z| z != 0)
                    .and_then(|z| i32::try_from(z).ok());
                precursors.extend(s.precursor.map(|mz| Precursore {
                    selected_mz: Some(mz),
                    charge,
                    iso_target: Some(w.mz),
                    iso_lower: Some(meta),
                    iso_upper: Some(meta),
                    energy: (w.ce > 0.0).then(|| ("MS:1000045".to_string(), w.ce)),
                    ..Precursore::default()
                }));
            }
        }
        SpectrumExtra {
            sim: false,
            observed: false,
            window: num("MzAcqRangeLower").zip(num("MzAcqRangeUpper")),
            params,
            precursors,
            scan_params,
            ..SpectrumExtra::default()
        }
    }

    /// `header_extra` with the points of the frame and the mobility of each one.
    pub(super) fn whole_extra(&mut self, s: &Spectrum) -> SpectrumExtra {
        let mut e = self.header_extra(s);
        e.frame = self.unadded(s.index);
        e
    }

    /// The points of spectrum `k` before the sum. `None` without a law of 1/K0 for its frame, for TSF data and for a frame that does not decode.
    fn unadded(&mut self, k: usize) -> Option<Frame> {
        let d = self.desc.get(k)?.clone();
        let f = self.data.frames[d.frame].clone();
        let cal = self.data.cal.get(&f.cal)?.clone();
        let law = self.law(&d)?.clone();
        let p = self.peaks(d.frame).ok()?;
        let ramp = law.ramp(p.start.len().saturating_sub(1))?;
        let factor = cal.factor(f.t1, f.t2);
        Some(points(p, &d.scan, &ramp, |t| cal.mz(f64::from(t), factor)))
    }

    /// The law of 1/K0 of the frame of `d`.
    fn law(&self, d: &Desc) -> Option<&TimsCal> {
        let id = self.data.frames[d.frame].tims;
        self.data.ramps.get(&id).filter(|_| !self.tsf)
    }

    /// 1/K0 at the last and at the first scan of `d`, the lower value first.
    pub(super) fn k0_range(&self, d: &Desc) -> Option<(f64, f64)> {
        let law = self.law(d)?;
        let a = law.k0(f64::from(d.scan.iter().map(|s| s.0).min()?))?;
        let b = law.k0(f64::from(d.scan.iter().map(|s| s.1).max()?) - 1.0)?;
        Some((a.min(b), a.max(b)))
    }

    /// The files of the run, the SHA-1 of the database computed once.
    pub(super) fn file(&mut self) -> (Vec<SrcFile>, Vec<(String, Option<String>)>) {
        if self.sha1.is_none() {
            self.sha1 = Some(self.db.sha1());
        }
        let sha = self.sha1.clone().flatten();
        let beside: Vec<_> = self
            .recal
            .file()
            .into_iter()
            .chain(self.lc.files())
            .collect();
        let hash = beside.iter().map(|f| (f.name.clone(), f.sha1.clone()));
        let hashes = vec![
            (self.name.clone(), sha.clone()),
            (self.bin_name.clone(), None),
        ];
        let hashes = hashes.into_iter().chain(hash).collect();
        let mut files = vec![
            SrcFile {
                name: self.name.clone(),
                sha1: sha,
                bytes: self.dim_db,
            },
            SrcFile {
                name: self.bin_name.clone(),
                sha1: None,
                bytes: self.dim_bin,
            },
        ];
        files.extend(beside);
        (files, hashes)
    }
}
