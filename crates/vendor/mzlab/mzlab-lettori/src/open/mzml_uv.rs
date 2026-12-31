//! The optical (DAD / PDA) spectra of the files the mzML reader of this module takes: numpress and zstd mzML, mzMLb, mzPeak, as the matrix the engine's `mzml_dad` makes
//! of a plain mzML. Each spectrum goes the way of a scan (`NumpressReader::element`), its wavelengths in the place of the m/z: the parser is in the module already.

use mzlab_core::error::Result;
use mzlab_core::mzmlhead::Chrom;
use mzlab_core::wiff::dad::DadData;

use super::mzml_numpress::NumpressReader;

/// The terms that keep an optical spectrum out of the parser, and what they are for this read (the same length: they change in place).
const AS_SCAN: [(&[u8; 10], &[u8; 10]); 4] = [
    (b"MS:1000804", b"MS:1000294"),
    (b"MS:1000805", b"MS:1000294"),
    (b"MS:1000806", b"MS:1000294"),
    (b"MS:1000617", b"MS:1000514"),
];
/// The id of the total trace of the optical spectra, as a file gives it.
const UV_TOTAL: &str = "TWC";
const START_TIME: &[u8; 10] = b"MS:1000016";

/// Gives the optical spectrum `xml` the terms of a scan; whether it says its time.
fn as_scan(xml: &mut [u8]) -> bool {
    let mut timed = false;
    for i in 10..xml.len() {
        let term = &mut xml[i - 10..i];
        timed |= term == START_TIME;
        if let Some((_, to)) = AS_SCAN.iter().find(|(from, _)| term == *from) {
            term.copy_from_slice(*to);
        }
    }
    timed
}

impl NumpressReader {
    /// The optical matrix of the file, on the wavelengths of its first spectrum: one on another grid cannot join it. A spectrum without a time or whose arrays
    /// cannot be read is left out, as `mzml_dad` leaves it.
    pub(super) fn uv_matrix(&mut self) -> Result<Option<DadData>> {
        let Some(d) = self.uv_rows()? else {
            return Ok(None);
        };
        // the writer of an mzML does not ask for the trace: a module of the page leaves it out
        #[cfg(not(target_family = "wasm"))]
        let d = DadData {
            twc_mau: self.total_trace(d.time_min.len()),
            ..d
        };
        Ok(Some(d))
    }

    /// The row of the total trace for a file whose chromatograms `list` have none; its bytes are the first spectrum, for the unit.
    pub(super) fn uv_row(&self, list: &[Chrom]) -> Option<Chrom> {
        let &(start, end) = self.optical.first()?;
        list.iter().all(|t| t.kind != "pda").then(|| Chrom {
            index: list.len(),
            id: UV_TOTAL.into(),
            start,
            end,
            kind: "pda".into(),
            ..Default::default()
        })
    }

    /// Whether `t` is the row of `uv_row`.
    pub(super) fn sums_spectra(&self, t: &Chrom) -> bool {
        self.optical.first().is_some_and(|o| o.0 == t.start)
    }

    /// The points of `uv_row`: the sum of each spectrum over its wavelengths.
    pub(super) fn uv_total(&mut self) -> Result<(Vec<f64>, Vec<f64>)> {
        Ok(self.uv_rows()?.map_or_else(Default::default, |d| {
            let sums = d.row_sums();
            (d.time_min, sums)
        }))
    }

    fn uv_rows(&mut self) -> Result<Option<DadData>> {
        let (mut time_min, mut matrix_mau) = (Vec::new(), Vec::new());
        let mut nm: Vec<f64> = Vec::new();
        for i in 0..self.optical.len() {
            let (a, b) = self.optical[i];
            let mut xml = self.element(a, b)?;
            let timed = as_scan(&mut xml);
            let Some(s) = self.parsed(&xml)?.0.filter(|s| timed && !s.mz.is_empty()) else {
                continue;
            };
            if nm.is_empty() {
                nm = s.mz;
            } else if s.mz != nm {
                continue;
            }
            time_min.push(s.rt);
            matrix_mau.extend_from_slice(&s.intensity);
        }
        let (Some(&start), Some(&stop), Some(&end)) = (nm.first(), nm.last(), time_min.last())
        else {
            return Ok(None);
        };
        Ok(Some(DadData {
            twc_mau: Vec::new(),
            duration_min: end,
            time_min,
            wl_step_nm: if nm.len() > 1 {
                (stop - start) / (nm.len() - 1) as f64
            } else {
                1.0
            },
            wavelengths_nm: nm,
            wl_start_nm: start,
            wl_stop_nm: stop,
            matrix_mau,
        }))
    }

    /// The total wavelength trace of the file when it has one point per row, else none.
    #[cfg(not(target_family = "wasm"))]
    fn total_trace(&mut self, rows: usize) -> Vec<f64> {
        let own = self.optical.first().map_or(0, |o| o.0);
        let listed = self.chromatograms_of_the_file().unwrap_or_default();
        // the row of `uv_row` is made of these spectra
        if listed.iter().any(|t| t.start == own) {
            return Vec::new();
        }
        self.trace(UV_TOTAL)
            .ok()
            .filter(|c| c.intensity.len() == rows)
            .map_or_else(Vec::new, |c| c.intensity)
    }
}
