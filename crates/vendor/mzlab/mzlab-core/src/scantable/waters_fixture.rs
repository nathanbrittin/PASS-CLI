// An mzML as msconvert writes a Waters file, with invented peaks (shared by the tests of the scan table and of `flow auto`).

/// What the file holds. `step`: distance between centroids of one cluster (0.013 = high resolution, 0.4 = unit resolution).
#[derive(Clone, Copy)]
pub struct Waters {
    /// Survey scans.
    pub surveys: usize,
    /// One scan of function 2 every this many survey scans (0 = none), over the whole range.
    pub every: usize,
    pub step: f64,
    /// Collision energy of function 2 (eV); none when it is not written.
    pub energy: Option<f64>,
    /// The tallest peak of function 2 is the same ion in every scan (a reference compound); else it changes with the sample.
    pub reference: bool,
    /// Declares a time-of-flight analyzer.
    pub declared: bool,
}

fn base64(bytes: &[u8]) -> String {
    const A: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut out = String::new();
    for c in bytes.chunks(3) {
        let n = c.iter().fold(0u32, |n, b| n << 8 | u32::from(*b)) << (8 * (3 - c.len()));
        for k in 0..4 {
            out.push(if k > c.len() {
                '='
            } else {
                A[(n >> (18 - 6 * k) & 63) as usize] as char
            });
        }
    }
    out
}

fn array(values: &[f64], accession: &str, name: &str) -> String {
    let text = base64(
        &values
            .iter()
            .flat_map(|v| v.to_le_bytes())
            .collect::<Vec<u8>>(),
    );
    format!("<binaryDataArray encodedLength=\"{}\"><cvParam cvRef=\"MS\" accession=\"MS:1000523\" name=\"64-bit float\" value=\"\"/><cvParam cvRef=\"MS\" accession=\"MS:1000576\" name=\"no compression\" value=\"\"/><cvParam cvRef=\"MS\" accession=\"{accession}\" name=\"{name}\" value=\"\"/><binary>{text}</binary></binaryDataArray>", text.len())
}

impl Waters {
    fn spectrum(&self, index: usize, function: u8, scan: usize, minutes: f64) -> String {
        // clusters of three centroids, 7 apart, that drift a little from scan to scan
        let mz: Vec<f64> = (0..60)
            .flat_map(|c| (0..3).map(move |k| (c, k)))
            .map(|(c, k)| {
                100.0 + 7.013 * f64::from(c) + self.step * f64::from(k) + 1e-4 * (scan % 5) as f64
            })
            .collect();
        let y: Vec<f64> = (0..mz.len())
            .map(|i| {
                let top = if function > 1 && !self.reference {
                    7 * scan % 60
                } else {
                    40
                };
                1000.0 + (i * 37 % 500) as f64 + if i == 3 * top { 9000.0 } else { 0.0 }
            })
            .collect();
        let (level, extra) = if function != 2 {
            (1, String::new())
        } else {
            let energy = self.energy.map_or(String::new(), |e| format!("<cvParam cvRef=\"MS\" accession=\"MS:1000045\" name=\"collision energy\" value=\"{e}\"/>"));
            (2, format!("<precursorList count=\"1\"><precursor><isolationWindow><cvParam cvRef=\"MS\" accession=\"MS:1000827\" name=\"isolation window target m/z\" value=\"400\"/><cvParam cvRef=\"MS\" accession=\"MS:1000828\" name=\"isolation window lower offset\" value=\"350\"/><cvParam cvRef=\"MS\" accession=\"MS:1000829\" name=\"isolation window upper offset\" value=\"350\"/></isolationWindow><activation>{energy}</activation></precursor></precursorList>"))
        };
        format!("<spectrum index=\"{index}\" id=\"function={function} process=0 scan={scan}\" defaultArrayLength=\"{n}\"><cvParam cvRef=\"MS\" accession=\"MS:1000511\" name=\"ms level\" value=\"{level}\"/><cvParam cvRef=\"MS\" accession=\"MS:1000130\" name=\"positive scan\" value=\"\"/><cvParam cvRef=\"MS\" accession=\"MS:1000127\" name=\"centroid spectrum\" value=\"\"/><cvParam cvRef=\"MS\" accession=\"MS:1000285\" name=\"total ion current\" value=\"100000\"/><scanList count=\"1\"><scan><cvParam cvRef=\"MS\" accession=\"MS:1000016\" name=\"scan start time\" value=\"{minutes}\" unitCvRef=\"UO\" unitAccession=\"UO:0000031\" unitName=\"minute\"/><scanWindowList count=\"1\"><scanWindow><cvParam cvRef=\"MS\" accession=\"MS:1000501\" name=\"scan window lower limit\" value=\"50\"/><cvParam cvRef=\"MS\" accession=\"MS:1000500\" name=\"scan window upper limit\" value=\"750\"/></scanWindow></scanWindowList></scan></scanList>{extra}<binaryDataArrayList count=\"2\">{}{}</binaryDataArrayList></spectrum>\n",
            array(&mz, "MS:1000514", "m/z array"), array(&y, "MS:1000515", "intensity array"), n = mz.len())
    }

    /// Six functions as msconvert writes them: function 2 as MS2, the others as MS1. Functions 1 to 5 take turns; function 6 runs once every `every` turns.
    pub fn six_functions(&self) -> Vec<u8> {
        let mut spectra: Vec<String> = Vec::new();
        for i in 0..self.surveys {
            for f in 1..=5u8 {
                let minutes = 0.01 * i as f64 + 0.001 * f64::from(f);
                spectra.push(self.spectrum(spectra.len(), f, i + 1, minutes));
            }
            if i % self.every == 0 {
                let (index, minutes) = (spectra.len(), 0.01 * i as f64 + 0.008);
                spectra.push(self.spectrum(index, 6, i / self.every + 1, minutes));
            }
        }
        self.file(&spectra)
    }

    /// The file: all the scans of function 1, then the ones of function 2, as msconvert orders them by function.
    pub fn mzml(&self) -> Vec<u8> {
        let mut spectra: Vec<String> = (0..self.surveys)
            .map(|i| self.spectrum(i, 1, i + 1, 0.01 * i as f64))
            .collect();
        if self.every > 0 {
            for (k, i) in (0..self.surveys).step_by(self.every).enumerate() {
                let index = spectra.len();
                spectra.push(self.spectrum(index, 2, k + 1, 0.01 * i as f64 + 0.005));
            }
        }
        self.file(&spectra)
    }

    fn file(&self, spectra: &[String]) -> Vec<u8> {
        let analyzer = if self.declared {
            "<componentList count=\"1\"><analyzer order=\"1\"><cvParam cvRef=\"MS\" accession=\"MS:1000084\" name=\"time-of-flight\" value=\"\"/></analyzer></componentList>"
        } else {
            ""
        };
        format!("<?xml version=\"1.0\" encoding=\"utf-8\"?>\n<mzML xmlns=\"http://psi.hupo.org/ms/mzml\" version=\"1.1.0\"><instrumentConfigurationList count=\"1\"><instrumentConfiguration id=\"IC1\"><cvParam cvRef=\"MS\" accession=\"MS:1000126\" name=\"Waters instrument model\" value=\"\"/>{analyzer}</instrumentConfiguration></instrumentConfigurationList><run id=\"r\" defaultInstrumentConfigurationRef=\"IC1\"><spectrumList count=\"{}\">\n{}</spectrumList></run></mzML>\n", spectra.len(), spectra.concat()).into_bytes()
    }
}
