//! mz5 → mzML text, second half: the lists of the header (samples, software, instruments, processing) and the run with its spectra and chromatograms.
//! The arrays are not read here: each `<binaryDataArray>` only names its dataset and its slice (MS:1002841/2/3) and `mzmlb::Fill` reads them one at a time.
use std::fmt::Write;

use mzlab_core::error::Result;
use mzlab_core::readers::Limits;

use super::mz5::{esc, Tables};
use super::value::Val;
use super::File;

/// ` name="id"` for the row of `rows` that `r` (a `refID` record) points to; nothing when it points nowhere.
fn attr(rows: &[Val], name: &str, r: Option<&Val>) -> String {
    r.and_then(|r| Tables::id_of(rows, r))
        .map_or(String::new(), |id| format!(" {name}=\"{}\"", esc(&id)))
}

impl Tables {
    fn list(&self, o: &mut String, tag: &str, rows: &[Val], each: impl Fn(&Val) -> String) {
        if rows.is_empty() {
            return;
        }
        let _ = write!(o, "<{tag}List count=\"{}\">", rows.len());
        rows.iter().for_each(|r| o.push_str(&each(r)));
        let _ = write!(o, "</{tag}List>");
    }

    /// `sampleList`, `softwareList`, `instrumentConfigurationList`, `dataProcessingList`.
    pub(super) fn header_lists(&self, file: &mut File, o: &mut String) -> Result<()> {
        let samples = Self::rows(file, "Samples")?;
        self.list(o, "sample", &samples, |s| {
            format!(
                "<sample id=\"{}\" name=\"{}\">{}</sample>",
                esc(s.text("id")),
                esc(s.text("name")),
                self.p(s.get("params"))
            )
        });
        let soft = Self::rows(file, "Software")?;
        self.list(o, "software", &soft, |s| {
            format!(
                "<software id=\"{}\" version=\"{}\">{}</software>",
                esc(s.text("id")),
                esc(s.text("version")),
                self.p(s.get("params"))
            )
        });
        let settings = Self::rows(file, "ScanSetting")?;
        let files = Self::rows(file, "SourceFiles")?;
        self.list(o, "scanSettings", &settings, |s| {
            let mut x = format!("<scanSettings id=\"{}\">", esc(s.text("id")));
            let refs: Vec<String> = s.get("refSourceFiles").map_or(Vec::new(), |l| {
                l.list()
                    .iter()
                    .filter_map(|r| Self::id_of(&files, r))
                    .collect()
            });
            if !refs.is_empty() {
                let _ = write!(x, "<sourceFileRefList count=\"{}\">", refs.len());
                refs.iter().for_each(|r| {
                    let _ = write!(x, "<sourceFileRef ref=\"{}\"/>", esc(r));
                });
                x.push_str("</sourceFileRefList>");
            }
            x.push_str(&self.p(s.get("params")));
            x.push_str("</scanSettings>");
            x
        });
        let ins = Self::rows(file, "InstrumentConfiguration")?;
        self.list(o, "instrumentConfiguration", &ins, |c| {
            self.instrument(c, &settings, &soft)
        });
        let dps = Self::rows(file, "DataProcessing")?;
        self.list(o, "dataProcessing", &dps, |d| {
            let mut x = format!("<dataProcessing id=\"{}\">", esc(d.text("id")));
            for m in d.get("method").map_or(&[][..], |m| m.list()) {
                let _ = write!(
                    x,
                    "<processingMethod order=\"{}\"{}>{}</processingMethod>",
                    m.num("order"),
                    attr(&soft, "softwareRef", m.get("refSoftware")),
                    self.p(m.get("params"))
                );
            }
            x.push_str("</dataProcessing>");
            x
        });
        Ok(())
    }

    /// One `instrumentConfiguration`: parameters, components (sources, analyzers, detectors) and the software.
    fn instrument(&self, c: &Val, settings: &[Val], soft: &[Val]) -> String {
        let mut x = format!("<instrumentConfiguration id=\"{}\"", esc(c.text("id")));
        x.push_str(&attr(settings, "scanSettingsRef", c.get("refScanSetting")));
        x.push('>');
        x.push_str(&self.p(c.get("params")));
        let parts: Vec<(&str, &Val)> = [
            ("sources", "source"),
            ("analyzers", "analyzer"),
            ("detectors", "detector"),
        ]
        .into_iter()
        .flat_map(|(k, tag)| {
            c.get("components")
                .and_then(|c| c.get(k))
                .map(|l| l.list().iter().map(move |r| (tag, r)).collect::<Vec<_>>())
                .unwrap_or_default()
        })
        .collect();
        if !parts.is_empty() {
            let _ = write!(x, "<componentList count=\"{}\">", parts.len());
            for (tag, r) in parts {
                let _ = write!(
                    x,
                    "<{tag} order=\"{}\">{}</{tag}>",
                    r.num("order"),
                    self.p(r.get("paramList"))
                );
            }
            x.push_str("</componentList>");
        }
        let sw = attr(soft, "ref", c.get("refSoftware"));
        if !sw.is_empty() {
            let _ = write!(x, "<softwareRef{sw}/>");
        }
        x.push_str("</instrumentConfiguration>");
        x
    }

    fn p(&self, v: Option<&Val>) -> String {
        v.map_or(String::new(), |p| self.params(p))
    }

    /// One external array: dataset `set`, elements `first..first+count`, then the terms of `p` (its kind and unit).
    fn array(&self, set: &str, first: u64, count: u64, p: Option<&Val>, dp: &str) -> String {
        format!(
            "<binaryDataArray encodedLength=\"0\"{dp}><cvParam cvRef=\"MS\" accession=\"MS:1002841\" name=\"external HDF5 dataset\" value=\"{set}\"/><cvParam cvRef=\"MS\" accession=\"MS:1002842\" name=\"external offset\" value=\"{first}\"/><cvParam cvRef=\"MS\" accession=\"MS:1002843\" name=\"external array length\" value=\"{count}\"/>{}<binary/></binaryDataArray>",
            self.p(p)
        )
    }

    fn precursor(&self, r: &Val, spectra: &[Val]) -> String {
        let mut x = String::from("<precursor");
        if !r.text("externalSpectrumId").is_empty() {
            let _ = write!(
                x,
                " externalSpectrumID=\"{}\"",
                esc(r.text("externalSpectrumId"))
            );
        }
        x.push_str(&attr(spectra, "spectrumRef", r.get("refSpectrum")));
        x.push('>');
        let window = self.p(r.get("isolationWindow"));
        if !window.is_empty() {
            let _ = write!(x, "<isolationWindow>{window}</isolationWindow>");
        }
        let ions = r.get("selectedIonList").map_or(&[][..], |l| l.list());
        if !ions.is_empty() {
            let _ = write!(x, "<selectedIonList count=\"{}\">", ions.len());
            ions.iter().for_each(|i| {
                let _ = write!(x, "<selectedIon>{}</selectedIon>", self.params(i));
            });
            x.push_str("</selectedIonList>");
        }
        let a = self.p(r.get("activation"));
        let _ = write!(x, "<activation>{a}</activation></precursor>");
        x
    }

    /// `<run>` with its spectra and chromatograms.
    pub(super) fn run(&self, file: &mut File, o: &mut String, limits: &Limits) -> Result<()> {
        let runs = Self::rows(file, "Run")?;
        let (ins, files, samples, dps) = (
            Self::rows(file, "InstrumentConfiguration")?,
            Self::rows(file, "SourceFiles")?,
            Self::rows(file, "Samples")?,
            Self::rows(file, "DataProcessing")?,
        );
        let r = runs.first();
        let at = |k: &str| r.and_then(|r| r.get(k));
        let _ = write!(
            o,
            "<run id=\"{}\"{}{}{}",
            esc(r.map_or("", |r| r.text("id"))),
            attr(
                &ins,
                "defaultInstrumentConfigurationRef",
                at("refDefaultInstrument")
            ),
            attr(&samples, "sampleRef", at("refSample")),
            match r.map_or("", |r| r.text("startTimeStamp")) {
                "" => String::new(),
                t => format!(" startTimeStamp=\"{}\"", esc(t)),
            }
        );
        o.push_str(&attr(&files, "defaultSourceFileRef", at("refSourceFile")));
        o.push('>');
        let meta = Self::rows(file, "SpectrumMetaData")?;
        let ends: Vec<u64> = Self::rows(file, "SpectrumIndex")?
            .iter()
            .map(Val::u)
            .collect();
        let data = Self::rows(file, "SpectrumListBinaryData")?;
        if !meta.is_empty() {
            let _ = write!(
                o,
                "<spectrumList count=\"{}\"{}>",
                meta.len(),
                attr(&dps, "defaultDataProcessingRef", at("refSpectrumDP"))
            );
            let mut start = 0u64;
            for (i, m) in meta.iter().enumerate() {
                let end = ends.get(i).copied().unwrap_or(start).max(start);
                let count = end - start;
                if i >= limits.entries {
                    return Err(limits.fits(u64::MAX).unwrap_err());
                }
                let _ = write!(
                    o,
                    "<spectrum index=\"{i}\" id=\"{}\" defaultArrayLength=\"{count}\"",
                    esc(m.text("id"))
                );
                if !m.text("spotID").is_empty() {
                    let _ = write!(o, " spotID=\"{}\"", esc(m.text("spotID")));
                }
                o.push_str(&attr(&files, "sourceFileRef", m.get("refSourceFile")));
                o.push_str(&attr(&dps, "dataProcessingRef", m.get("refDataProcessing")));
                o.push('>');
                o.push_str(&self.p(m.get("params")));
                self.scan_list(o, m, &ins, &files, &meta);
                self.spectrum_tail(o, m, &meta, data.get(i), start, count);
                o.push_str("</spectrum>");
                start = end;
            }
            o.push_str("</spectrumList>");
        }
        self.chromatograms(file, o, &dps, at("refChromatogramDP"))?;
        o.push_str("</run>");
        Ok(())
    }

    fn scan_list(&self, o: &mut String, m: &Val, ins: &[Val], files: &[Val], meta: &[Val]) {
        let Some(sl) = m.get("scanList") else { return };
        let scans = sl.get("scanList").map_or(&[][..], |l| l.list());
        if scans.is_empty() && self.p(sl.get("params")).is_empty() {
            return;
        }
        let _ = write!(
            o,
            "<scanList count=\"{}\">{}",
            scans.len(),
            self.p(sl.get("params"))
        );
        for s in scans {
            let _ = write!(
                o,
                "<scan{}{}",
                attr(
                    ins,
                    "instrumentConfigurationRef",
                    s.get("refInstrumentConfiguration")
                ),
                attr(files, "sourceFileRef", s.get("refSourceFile"))
            );
            o.push_str(&attr(meta, "spectrumRef", s.get("refSpectrum")));
            if !s.text("externalSpectrumID").is_empty() {
                let _ = write!(
                    o,
                    " externalSpectrumID=\"{}\"",
                    esc(s.text("externalSpectrumID"))
                );
            }
            o.push('>');
            o.push_str(&self.p(s.get("params")));
            let w = s.get("scanWindowList").map_or(&[][..], |l| l.list());
            if !w.is_empty() {
                let _ = write!(o, "<scanWindowList count=\"{}\">", w.len());
                w.iter().for_each(|x| {
                    let _ = write!(o, "<scanWindow>{}</scanWindow>", self.params(x));
                });
                o.push_str("</scanWindowList>");
            }
            o.push_str("</scan>");
        }
        o.push_str("</scanList>");
    }

    fn spectrum_tail(
        &self,
        o: &mut String,
        m: &Val,
        meta: &[Val],
        d: Option<&Val>,
        first: u64,
        count: u64,
    ) {
        let pre = m.get("precursors").map_or(&[][..], |l| l.list());
        if !pre.is_empty() {
            let _ = write!(o, "<precursorList count=\"{}\">", pre.len());
            pre.iter()
                .for_each(|p| o.push_str(&self.precursor(p, meta)));
            o.push_str("</precursorList>");
        }
        let prod = m.get("products").map_or(&[][..], |l| l.list());
        if !prod.is_empty() {
            let _ = write!(o, "<productList count=\"{}\">", prod.len());
            for p in prod {
                let w = self.p(p.get("isolationWindow").or(Some(p)));
                let _ = write!(
                    o,
                    "<product><isolationWindow>{w}</isolationWindow></product>"
                );
            }
            o.push_str("</productList>");
        }
        let get = |k: &str| d.and_then(|d| d.get(k));
        o.push_str("<binaryDataArrayList count=\"2\">");
        o.push_str(&self.array("SpectrumMZ", first, count, get("xParams"), ""));
        o.push_str(&self.array("SpectrumIntensity", first, count, get("yParams"), ""));
        o.push_str("</binaryDataArrayList>");
    }

    fn chromatograms(
        &self,
        file: &mut File,
        o: &mut String,
        dps: &[Val],
        default: Option<&Val>,
    ) -> Result<()> {
        let list = Self::rows(file, "ChromatogramList")?;
        if list.is_empty() {
            return Ok(());
        }
        let ends: Vec<u64> = Self::rows(file, "ChromatogramIndex")?
            .iter()
            .map(Val::u)
            .collect();
        let data = Self::rows(file, "ChromatogramListBinaryData")?;
        let time = if file.dataset("ChomatogramTime")?.is_some() {
            "ChomatogramTime"
        } else {
            "ChromatogramTime"
        };
        let _ = write!(
            o,
            "<chromatogramList count=\"{}\"{}>",
            list.len(),
            attr(dps, "defaultDataProcessingRef", default)
        );
        let mut start = 0u64;
        for (i, c) in list.iter().enumerate() {
            let end = ends.get(i).copied().unwrap_or(start).max(start);
            let count = end - start;
            let _ = write!(
                o,
                "<chromatogram index=\"{i}\" id=\"{}\" defaultArrayLength=\"{count}\"{}>",
                esc(c.text("id")),
                attr(dps, "dataProcessingRef", c.get("refDataProcessing"))
            );
            o.push_str(&self.p(c.get("params")));
            if let Some(p) = c.get("precursor") {
                let (a, w) = (
                    self.p(p.get("isolationWindow")),
                    self.p(p.get("activation")),
                );
                if !a.is_empty() || !w.is_empty() {
                    let _ = write!(o, "<precursor><isolationWindow>{a}</isolationWindow><activation>{w}</activation></precursor>");
                }
            }
            let w = self.p(c.get("productIsolationWindow"));
            if !w.is_empty() {
                let _ = write!(
                    o,
                    "<product><isolationWindow>{w}</isolationWindow></product>"
                );
            }
            let d = data.get(i);
            let get = |k: &str| d.and_then(|d| d.get(k));
            o.push_str("<binaryDataArrayList count=\"2\">");
            o.push_str(&self.array(time, start, count, get("xParams"), ""));
            o.push_str(&self.array("ChromatogramIntensity", start, count, get("yParams"), ""));
            o.push_str("</binaryDataArrayList></chromatogram>");
            start = end;
        }
        o.push_str("</chromatogramList>");
        Ok(())
    }
}
