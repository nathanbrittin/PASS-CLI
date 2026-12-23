//! The unprocessed spectra of a [`Session`]: scan table, single spectra,
//! extracted ion chromatograms and the run summary. Indices are positions among
//! the MS1 and MS2 spectra in acquisition order.

use crate::{error, Session};
use pass_core::raw;
use wasm_bindgen::prelude::*;

impl Session {
    fn scan_index(&self, index: u32) -> Result<usize, JsError> {
        let index = index as usize;
        if index < self.raw.len() {
            Ok(index)
        } else {
            Err(error("spectrum index out of range"))
        }
    }
}

#[wasm_bindgen]
impl Session {
    /// JSON of [`raw::RunSummary`].
    #[wasm_bindgen(js_name = runJson)]
    pub fn run_json(&self) -> Result<String, JsError> {
        serde_json::to_string(&self.raw.summary()).map_err(error)
    }

    #[wasm_bindgen(js_name = scanLevel)]
    pub fn scan_level(&self) -> Vec<u8> {
        self.raw.scans().level.clone()
    }

    /// Minutes.
    #[wasm_bindgen(js_name = scanRt)]
    pub fn scan_rt(&self) -> Vec<f32> {
        self.raw.scans().rt.clone()
    }

    #[wasm_bindgen(js_name = scanPrecursorMz)]
    pub fn scan_precursor_mz(&self) -> Vec<f32> {
        self.raw.scans().precursor_mz.clone()
    }

    #[wasm_bindgen(js_name = scanCharge)]
    pub fn scan_charge(&self) -> Vec<u8> {
        self.raw.scans().charge.clone()
    }

    #[wasm_bindgen(js_name = scanPolarity)]
    pub fn scan_polarity(&self) -> Vec<i8> {
        self.raw.scans().polarity.clone()
    }

    #[wasm_bindgen(js_name = scanNumber)]
    pub fn scan_number(&self) -> Vec<u32> {
        self.raw.scans().scan.clone()
    }

    #[wasm_bindgen(js_name = scanTic)]
    pub fn scan_tic(&self) -> Vec<f32> {
        self.raw.scans().tic.clone()
    }

    #[wasm_bindgen(js_name = scanBpi)]
    pub fn scan_bpi(&self) -> Vec<f32> {
        self.raw.scans().bpi.clone()
    }

    #[wasm_bindgen(js_name = scanBpmz)]
    pub fn scan_bpmz(&self) -> Vec<f32> {
        self.raw.scans().bpmz.clone()
    }

    #[wasm_bindgen(js_name = scanPeaks)]
    pub fn scan_peaks(&self) -> Vec<u32> {
        self.raw.scans().peaks.clone()
    }

    #[wasm_bindgen(js_name = scanParent)]
    pub fn scan_parent(&self) -> Vec<i32> {
        self.raw.scans().parent.clone()
    }

    #[wasm_bindgen(js_name = rawMz)]
    pub fn raw_mz(&self, index: u32) -> Result<Vec<f32>, JsError> {
        Ok(self.raw.peaks(self.scan_index(index)?).0.to_vec())
    }

    #[wasm_bindgen(js_name = rawIntensity)]
    pub fn raw_intensity(&self, index: u32) -> Result<Vec<f32>, JsError> {
        Ok(self.raw.peaks(self.scan_index(index)?).1.to_vec())
    }

    #[wasm_bindgen(js_name = rawProfile)]
    pub fn raw_profile(&self, index: u32) -> Result<bool, JsError> {
        Ok(self.raw.profile(self.scan_index(index)?))
    }

    /// See [`raw::RawStore::xic`].
    pub fn xic(&self, mz: f64, da: f64, ppm: f64, polarity: i8) -> Result<Xic, JsError> {
        Ok(Xic {
            xic: self.raw.xic(mz, da, ppm, polarity).map_err(error)?,
        })
    }
}

#[wasm_bindgen]
pub struct Xic {
    xic: raw::Xic,
}

#[wasm_bindgen]
impl Xic {
    pub fn index(&self) -> Vec<u32> {
        self.xic.index.clone()
    }

    pub fn rt(&self) -> Vec<f32> {
        self.xic.rt.clone()
    }

    pub fn intensity(&self) -> Vec<f32> {
        self.xic.intensity.clone()
    }
}
