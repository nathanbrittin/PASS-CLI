//! The optical (DAD / PDA) matrix as mzML spectra: one `MS:1000804` spectrum per instant with a wavelength array in nm, the layout ProteoWizard writes
//! and `mzml_dad` reads. Used by `readers_mzml::Conversione` when `Opzioni::dad` is on.

use std::fmt::Write as _;
use std::io::Write;

use super::encoding::Data;
use super::MzmlWriter;
use crate::error::Result;

impl<W: Write> MzmlWriter<W> {
    /// Appends the optical spectrum number `i` at `time_min` minutes: `wl` in nm and `ab` in mAU (32-bit, as the detector stores them); the wavelengths are 32-bit too when that loses nothing.
    // inlined in the conversion it costs the readers modules more bytes, and they are at their size limit
    #[inline(never)]
    pub fn uv_spectrum(&mut self, i: usize, time_min: f64, wl: &[f64], ab: &[f32]) -> Result<()> {
        let id = format!("uv={i}");
        let mut s = std::mem::take(&mut self.text);
        s.clear();
        // one format of fixed terms, not a call per term: the readers modules that carry this are at their size limit. A sampled absorbance curve is a profile, never a peak list
        let _ = writeln!(
            s,
            "<spectrum index=\"{}\" id=\"{id}\" defaultArrayLength=\"{}\"><cvParam cvRef=\"MS\" accession=\"MS:1000804\" name=\"electromagnetic radiation spectrum\" value=\"\"/><cvParam cvRef=\"MS\" accession=\"MS:1000128\" name=\"profile spectrum\" value=\"\"/><cvParam cvRef=\"MS\" accession=\"MS:1000016\" name=\"scan start time\" value=\"{time_min}\" unitCvRef=\"UO\" unitAccession=\"UO:0000031\" unitName=\"minute\"/><userParam name=\"intensity unit\" value=\"mAU\"/><binaryDataArrayList count=\"2\">",
            self.spectra,
            wl.len()
        );
        // 32-bit wavelengths when they are exact as such (whole nm, half nm...): half the bytes on every one of the thousands of spectra
        let narrow: Vec<f32> = wl.iter().map(|&w| w as f32).collect();
        let exact = narrow.iter().zip(wl).all(|(&n, &w)| f64::from(n) == w);
        let nm = if exact {
            Data::F32(&narrow)
        } else {
            Data::F64(wl)
        };
        let res = self
            .enc
            .array(&mut s, "wavelength", "nm", nm)
            .and_then(|()| self.enc.array(&mut s, "intensity", "au", Data::F32(ab)));
        s += "</binaryDataArrayList></spectrum>\n";
        self.spectra += 1;
        self.mark(true, &id);
        let w = self.put(s.as_bytes());
        self.text = s;
        res.and(w)
    }
}
