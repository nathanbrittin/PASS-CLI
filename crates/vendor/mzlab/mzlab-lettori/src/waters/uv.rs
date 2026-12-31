//! The UV spectra of a diode-array function: a record of 6 bytes per wavelength, the absorbance (`i16`) then the word of the 6-byte mass record, whose low nibble is
//! here a power of 4 of the absorbance and whose number is the wavelength in nm. The sum of a scan is the TIC of its index row and the band of a channel of
//! `_CHROMS.INF` gives that trace, both in millionths of AU. The matrix is given in mAU, as the other readers of a detector give it.

use super::dat::{mz_a, power};
use super::folder::{damage, u16_at};
use super::idx;
use super::load::Fun;
use super::reader::WatersReader;
use mzlab_core::error::Result;
use mzlab_core::mzml::{ChromKind, Chromatogram};
use mzlab_core::wiff::dad::DadData;

/// Bytes of a record.
pub(super) const WIDTH: u64 = 6;
/// Bytes read at a time.
const BLOCK: u64 = 1 << 22;
/// mAU of one count.
const MAU: f64 = 1e-3;
/// How far (nm) the wavelengths of a scan may lie from those of the first one.
const DRIFT: f64 = 0.01;

/// Wavelength and absorbance (mAU) of a record.
fn point(r: &[u8]) -> Result<(f64, f32)> {
    let nm = mz_a(r)?;
    let counts = f64::from(u16_at(r, 0) as i16) * f64::from(1u32 << (2 * power(r)));
    Ok((nm, (counts * MAU) as f32))
}

/// The absorbances of one scan on the wavelengths `axis` (set by the first scan); a scan on others is damaged.
fn row(b: &[u8], axis: &mut Vec<f64>, out: &mut Vec<f32>) -> Result<()> {
    let first = axis.is_empty();
    let start = out.len();
    let read = b
        .chunks_exact(WIDTH as usize)
        .enumerate()
        .try_for_each(|(j, r)| {
            let (nm, y) = point(r)?;
            if first {
                axis.push(nm);
            } else if axis.get(j).is_none_or(|x| (x - nm).abs() > DRIFT) {
                return Err(damage("wavelength of the UV record"));
            }
            out.push(y);
            Ok(())
        });
    let rising = axis.windows(2).all(|w| w[0] < w[1]);
    if read.is_ok() && rising && out.len() - start == axis.len() {
        return Ok(());
    }
    out.truncate(start);
    if first {
        axis.clear();
    }
    Err(read.err().unwrap_or_else(|| damage("UV scan")))
}

/// The function of the diode array the reader decodes: the first with scans.
pub(super) fn detector(funs: &[Fun]) -> Option<usize> {
    funs.iter().position(|f| {
        f.f.optical() && f.dat.is_some() && f.decoded() && f.righe.iter().any(|r| r.count > 0)
    })
}

/// The total trace of the detector, from the index alone.
pub(super) fn total(f: &Fun) -> Chromatogram {
    let rows = || f.righe.iter().filter(|r| r.count > 0 && r.rt.is_finite());
    Chromatogram {
        index: 0,
        id: "DAD TWC".into(),
        kind: ChromKind::Pda,
        q1: None,
        q3: None,
        unit: "mAU".into(),
        time: rows().map(|r| f64::from(r.rt)).collect(),
        intensity: rows().map(|r| f64::from(r.tic) * MAU).collect(),
    }
}

impl WatersReader {
    /// The matrix of the diode array, read once; its damaged scans are left out, counted and named as those of the spectra are (`ready`).
    pub(super) fn optical(&mut self) -> Result<Option<&DadData>> {
        if self.uv.is_none() {
            let m = self.optical_matrix()?;
            self.uv = Some(m);
        }
        Ok(self.uv.as_ref().and_then(Option::as_ref))
    }

    fn optical_matrix(&mut self) -> Result<Option<DadData>> {
        let Some((i, dat)) = detector(&self.funs).and_then(|i| Some((i, self.funs[i].dat?))) else {
            return Ok(None);
        };
        let f = &self.funs[i];
        let points: u64 = f.righe.iter().map(|r| u64::from(r.count)).sum();
        self.c.limits.fits(points.saturating_mul(4))?;
        let (mut time_min, mut twc_mau) = (Vec::new(), Vec::new());
        let (mut axis, mut matrix_mau) = (Vec::new(), Vec::new());
        let (mut bad, mut block, mut from) = (0, Vec::new(), 0);
        for k in 0..self.funs[i].righe.len() {
            let f = &self.funs[i];
            let r = f.righe[k];
            if r.count == 0 {
                continue;
            }
            let (at, len) = idx::extension(&f.righe, k, WIDTH, f.dat_len)?;
            // the scans are small and follow each other: they are read many at a time
            if at < from || at + len > from + block.len() as u64 {
                let size = len.max(BLOCK).min(f.dat_len - at);
                (block, from) = (self.c.read_from(dat, at, size)?, at);
            }
            let p = (at - from) as usize;
            let b = &block[p..p + len as usize];
            if r.rt.is_finite() && row(b, &mut axis, &mut matrix_mau).is_ok() {
                time_min.push(f64::from(r.rt));
                twc_mau.push(f64::from(r.tic) * MAU);
            } else {
                bad += 1;
            }
        }
        if bad > 0 {
            let n = self.funs[i].f.indice;
            self.bad += bad;
            let a = format!(
                "{}: function {n}: {bad} damaged UV scans left out",
                self.c.name
            );
            self.warnings.push(("meta.notDecoded".into(), a));
        }
        let (Some(&start), Some(&stop), Some(&duration)) =
            (axis.first(), axis.last(), time_min.last())
        else {
            return Ok(None);
        };
        Ok(Some(DadData {
            wl_start_nm: start,
            wl_stop_nm: stop,
            wl_step_nm: (stop - start) / (axis.len().max(2) - 1) as f64,
            duration_min: duration,
            time_min,
            twc_mau,
            wavelengths_nm: axis,
            matrix_mau,
        }))
    }
}
