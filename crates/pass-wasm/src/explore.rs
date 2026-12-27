//! The unprocessed spectra of a [`Session`]: scan table, single spectra,
//! extracted ion chromatograms, features, their averaged spectra and the run
//! summary. Indices are positions among the MS1 and MS2 spectra in acquisition
//! order.

use crate::{error, parse_metric, Session, View};
use pass_core::{elution, export, features, raw};
use std::rc::Rc;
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

    /// See [`raw::RawStore::find_spectra`].
    #[wasm_bindgen(js_name = findSpectra)]
    pub fn find_spectra(
        &self,
        fragments: &[f64],
        losses: &[f64],
        precursor_mz: Option<f64>,
        da: f64,
        ppm: f64,
        min_relative: f64,
    ) -> Result<Vec<u32>, JsError> {
        let query = raw::SpectrumQuery {
            fragments,
            losses,
            precursor_mz,
            da,
            ppm,
            min_relative,
        };
        self.raw.find_spectra(&query).map_err(error)
    }

    /// See [`features::find`]; precursors are compared with the MS1 tolerance
    /// and `rt_window` is in minutes.
    pub fn features(&self, rt_window: f32) -> Result<Features, JsError> {
        Ok(Features {
            features: features::find(&self.raw, self.params.ms1.tolerance, rt_window).map_err(error)?,
        })
    }

    /// See [`elution`]: when the ions of `features` elute, and their averaged
    /// MS2 spectra as a view to score with `metric`.
    pub fn elution(&self, features: &Features, metric: &str) -> Result<Elution, JsError> {
        let level = self.params.level(2).clone();
        let averaged = elution::averages(&self.at(2).set, &self.ms2_ids, &features.features, level.tolerance);
        let set = Rc::new(averaged);
        Ok(Elution {
            spans: elution::spans(&self.raw, &features.features, self.params.ms1.tolerance),
            view: View {
                original: Rc::clone(&set),
                permutation: (0..set.len() as u32).collect(),
                labels: export::labels(&set),
                ordered: set,
                metric: parse_metric(metric)?,
                level,
                degree_min_score: self.params.network.min_score,
            },
        })
    }
}

#[wasm_bindgen]
pub struct Elution {
    spans: Vec<elution::Span>,
    view: View,
}

#[wasm_bindgen]
impl Elution {
    /// Flat `[from, to, width, from, to, width, ...]` in minutes.
    pub fn spans(&self) -> Vec<f32> {
        self.spans.iter().flat_map(|s| [s.from, s.to, s.width]).collect()
    }

    /// The averaged spectra, in the order of the features.
    #[wasm_bindgen(js_name = intoView)]
    pub fn into_view(self) -> View {
        self.view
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

/// See [`features::Feature`]; one entry per feature in every column.
#[wasm_bindgen]
pub struct Features {
    features: Vec<features::Feature>,
}

impl Features {
    fn column<T>(&self, field: impl Fn(&features::Feature) -> T) -> Vec<T> {
        self.features.iter().map(field).collect()
    }
}

#[wasm_bindgen]
impl Features {
    #[wasm_bindgen(js_name = precursorMz)]
    pub fn precursor_mz(&self) -> Vec<f32> {
        self.column(|f| f.precursor_mz)
    }

    pub fn charge(&self) -> Vec<u8> {
        self.column(|f| f.charge)
    }

    pub fn polarity(&self) -> Vec<i8> {
        self.column(|f| f.polarity)
    }

    /// Minutes.
    #[wasm_bindgen(js_name = rtApex)]
    pub fn rt_apex(&self) -> Vec<f32> {
        self.column(|f| f.rt_apex)
    }

    #[wasm_bindgen(js_name = apexIntensity)]
    pub fn apex_intensity(&self) -> Vec<f32> {
        self.column(|f| f.apex_intensity)
    }

    /// NaN without a blank value.
    #[wasm_bindgen(js_name = blankIntensity)]
    pub fn blank_intensity(&self) -> Vec<f32> {
        self.column(|f| f.blank_intensity.unwrap_or(f32::NAN))
    }

    /// NaN without a fold change, infinite for an ion absent from the blank.
    #[wasm_bindgen(js_name = foldChange)]
    pub fn fold_change(&self) -> Vec<f32> {
        self.column(|f| f.fold_change().unwrap_or(f32::NAN))
    }

    /// The MS2 scans of feature `k` are `scans()[offsets()[k]..offsets()[k + 1]]`.
    pub fn offsets(&self) -> Vec<u32> {
        let ends = self.features.iter().scan(0, |end, f| {
            *end += f.scans.len() as u32;
            Some(*end)
        });
        std::iter::once(0).chain(ends).collect()
    }

    pub fn scans(&self) -> Vec<u32> {
        self.features.iter().flat_map(|f| f.scans.iter().copied()).collect()
    }

    #[wasm_bindgen(js_name = bestScan)]
    pub fn best_scan(&self) -> Vec<u32> {
        self.column(|f| f.best_scan)
    }
}
