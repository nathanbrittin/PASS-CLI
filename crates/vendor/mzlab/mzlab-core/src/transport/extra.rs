//! The extras of a scan (`mzmlwrite::SpectrumExtra`) between a readers module and the engine: one byte array per scan, little-endian, so that the
//! engine writes the header a linked reader would write (precursors, activation, isolation window, the maker's totals, the cvParams and userParams).
//!
//! `u8 flags (1 sim, 2 observed, 4 no window, 8 beam-type CID, 16 points with mobility, 32 that mobility is a drift time)`, then every optional number as `u8 present, f64`, a pair as two of them, a text as `u32 bytes` and
//! its UTF-8, a list as `u32 count` and its items: window, ce, iso_half, tic, declustering, combination, end time, params (name, value), base peak, precursors (each with its MS level last), scan
//! cvParams, spectrum cvParams. A build without `precursori` writes the last four empty and does not read them. The extra arrays follow (`u32 count`, each: index as a count, accession, name, values as a count and `f64`s).
//! One byte follows the extra arrays: the instrument configuration of the scan (0 when absent); then the fill time of the trap (ms), the number of the experiment and the charge of the plain precursor, optional numbers.
//! Last, with flag 16 (builds with `mobility`), the points before the sum over the mobility (`Frame`): `u32 count`, the m/z as `f64`s, the intensities
//! and the mobilities; since version 8 which mobility array it is (`Frame::array`, a `u8`) comes before them, and each of the two begins with its width in bytes (4 or 8).
use super::guasto;
use crate::error::Result;
use crate::mzmlwrite::{combination_name, SpectrumExtra};
#[cfg(feature = "mobility")]
use crate::mzmlwrite::{Column, Frame};
#[cfg(feature = "precursori")]
use crate::mzmlwrite::{CvPar, Precursore};

const SIM: u8 = 1;
const OBSERVED: u8 = 2;
const NO_WINDOW: u8 = 4;
const BEAM: u8 = 8;
#[cfg(feature = "mobility")]
const FRAME: u8 = 16;
/// The file states no retention time: without it the index of the site would show an axis of zeros.
const UNTIMED: u8 = 32;

#[derive(Default)]
struct Out(Vec<u8>);

impl Out {
    fn count(&mut self, n: usize) {
        self.0
            .extend_from_slice(&u32::try_from(n).unwrap_or(u32::MAX).to_le_bytes());
    }
    fn number(&mut self, v: Option<f64>) {
        self.0.push(u8::from(v.is_some()));
        self.0.extend_from_slice(&v.unwrap_or(0.0).to_le_bytes());
    }
    fn pair(&mut self, v: Option<(f64, f64)>) {
        self.number(v.map(|p| p.0));
        self.number(v.map(|p| p.1));
    }
    fn text(&mut self, t: &str) {
        self.count(t.len());
        self.0.extend_from_slice(t.as_bytes());
    }
    fn texts(&mut self, v: &[(String, String)]) {
        self.count(v.len());
        for (a, b) in v {
            self.text(a);
            self.text(b);
        }
    }
    fn arrays(&mut self, v: &[crate::mzml::Extra]) {
        self.count(v.len());
        for a in v {
            self.count(a.index);
            self.text(&a.cv);
            self.text(&a.name);
            self.count(a.values.len());
            for x in &a.values {
                self.0.extend_from_slice(&x.to_le_bytes());
            }
        }
    }
    #[cfg(feature = "precursori")]
    fn terms(&mut self, v: &[CvPar]) {
        self.count(v.len());
        for p in v {
            self.text(&p.accession);
            self.text(&p.name);
            self.text(&p.value);
            self.texts(p.unit.as_slice());
        }
    }
    #[cfg(feature = "precursori")]
    fn precursors(&mut self, v: &[Precursore]) {
        self.count(v.len());
        for p in v {
            self.number(p.selected_mz);
            self.number(p.charge.map(f64::from));
            self.number(p.intensity);
            self.number(p.iso_target);
            self.number(p.iso_lower);
            self.number(p.iso_upper);
            self.texts(&p.activation);
            self.texts(
                p.energy
                    .as_ref()
                    .map(|e| (e.0.clone(), String::new()))
                    .as_slice(),
            );
            self.number(p.energy.as_ref().map(|e| e.1));
            self.texts(
                p.spectrum_ref
                    .as_ref()
                    .map(|r| (r.clone(), String::new()))
                    .as_slice(),
            );
            self.number(p.ms_level.map(f64::from));
        }
    }
    #[cfg(feature = "mobility")]
    fn frame(&mut self, f: &Frame) {
        let n = f.mz.len();
        self.0.reserve(5 + 16 * n);
        self.count(n);
        for x in &f.mz {
            self.0.extend_from_slice(&x.to_le_bytes());
        }
        self.0.push(f.array);
        for c in [&f.intensity, &f.mobility] {
            match c {
                Column::F32(v) => {
                    self.0.push(4);
                    self.0.extend(v.iter().flat_map(|x| x.to_le_bytes()));
                }
                Column::F64(v) => {
                    self.0.push(8);
                    self.0.extend(v.iter().flat_map(|x| x.to_le_bytes()));
                }
            }
        }
    }
}

/// The points of a scan with their mobility as the last part of `encode_extra` writes them, after `first`.
#[cfg(feature = "mobility")]
pub(crate) fn encode_frame(first: u8, f: &Frame) -> Vec<u8> {
    let mut o = Out(vec![first]);
    o.frame(f);
    o.0
}

/// The extras of a scan as a block of bytes.
pub fn encode_extra(e: &SpectrumExtra) -> Vec<u8> {
    let mut o = Out::default();
    o.0.push(
        u8::from(e.sim) * SIM
            + u8::from(e.observed) * OBSERVED
            + u8::from(e.no_window) * NO_WINDOW
            + u8::from(e.beam) * BEAM
            + u8::from(e.untimed) * UNTIMED,
    );
    o.pair(e.window);
    o.number(e.ce);
    o.number(e.iso_half);
    o.number(e.tic);
    o.number(e.declustering);
    o.number(e.combination.map(f64::from));
    o.number(e.rt_end);
    o.number(e.product);
    o.number(e.product_half);
    o.texts(&e.params);
    o.pair(e.base_peak);
    #[cfg(feature = "precursori")]
    {
        o.precursors(&e.precursors);
        o.terms(&e.scan_params);
        o.terms(&e.cv_params);
    }
    #[cfg(not(feature = "precursori"))]
    for _ in 0..3 {
        o.count(0);
    }
    o.arrays(&e.arrays);
    // the instrument configuration of the scan, after everything else
    o.0.push(e.ic);
    o.number(e.fill_ms);
    o.number(e.preset.map(f64::from));
    o.number(e.charge.map(f64::from));
    #[cfg(feature = "mobility")]
    if let Some(f) = &e.frame {
        // the flags are the first byte of the block
        o.0[0] |= FRAME;
        o.frame(f);
    }
    o.0
}

struct In<'a>(&'a [u8]);

impl In<'_> {
    fn take(&mut self, n: usize) -> Result<&[u8]> {
        if self.0.len() < n {
            return Err(guasto("extra"));
        }
        let (a, b) = self.0.split_at(n);
        self.0 = b;
        Ok(a)
    }
    fn count(&mut self) -> Result<usize> {
        let mut w = [0u8; 4];
        w.copy_from_slice(self.take(4)?);
        let n = u32::from_le_bytes(w) as usize;
        // an item is at least one byte: a count past the block is a broken answer, not an allocation
        if n > self.0.len() {
            return Err(guasto("extra"));
        }
        Ok(n)
    }
    /// A little-endian `u32` that is a value, not a length: no bound by the bytes left.
    fn scalar(&mut self) -> Result<usize> {
        let mut w = [0u8; 4];
        w.copy_from_slice(self.take(4)?);
        Ok(u32::from_le_bytes(w) as usize)
    }
    fn number(&mut self) -> Result<Option<f64>> {
        let there = self.take(1)?.first() == Some(&1);
        let mut w = [0u8; 8];
        w.copy_from_slice(self.take(8)?);
        Ok(there.then_some(f64::from_le_bytes(w)))
    }
    fn pair(&mut self) -> Result<Option<(f64, f64)>> {
        let (a, b) = (self.number()?, self.number()?);
        Ok(a.zip(b))
    }
    fn text(&mut self) -> Result<String> {
        let n = self.count()?;
        String::from_utf8(self.take(n)?.to_vec()).map_err(|_| guasto("extra"))
    }
    fn texts(&mut self) -> Result<Vec<(String, String)>> {
        (0..self.count()?)
            .map(|_| Ok((self.text()?, self.text()?)))
            .collect()
    }
    /// Step over the three lists of a build with `precursori` (the build without it keeps none of them).
    #[cfg(not(feature = "precursori"))]
    fn skip_precursor_block(&mut self) -> Result<()> {
        for _ in 0..self.count()? {
            (0..6).try_for_each(|_| self.number().map(drop))?;
            self.texts()?;
            self.texts()?;
            self.number()?;
            self.texts()?;
            self.number()?;
        }
        for _ in 0..2 {
            for _ in 0..self.count()? {
                (0..3).try_for_each(|_| self.text().map(drop))?;
                self.texts()?;
            }
        }
        Ok(())
    }
    #[cfg(feature = "mobility")]
    fn frame(&mut self) -> Result<Frame> {
        let n = self.count()?;
        // sixteen bytes a point, checked before any allocation
        let len = n.checked_mul(8).ok_or_else(|| guasto("extra"))?;
        let mz = self.take(len)?.chunks_exact(8);
        let mz = mz.filter_map(|w| w.try_into().ok().map(f64::from_le_bytes));
        let mz: Vec<f64> = mz.collect();
        let array = self.take(1)?[0];
        let mut column = || -> Result<Column> {
            if self.take(1)?[0] == 4 {
                let b = self.take(len / 2)?.chunks_exact(4);
                let v = b.filter_map(|w| w.try_into().ok().map(f32::from_le_bytes));
                return Ok(Column::F32(v.collect()));
            }
            let b = self.take(len)?.chunks_exact(8);
            let v = b.filter_map(|w| w.try_into().ok().map(f64::from_le_bytes));
            Ok(Column::F64(v.collect()))
        };
        Ok(Frame {
            mz,
            intensity: column()?,
            mobility: column()?,
            array,
            curve: None,
        })
    }
    fn arrays(&mut self) -> Result<Vec<crate::mzml::Extra>> {
        (0..self.count()?)
            .map(|_| {
                let index = self.scalar()?;
                let (cv, name) = (self.text()?, self.text()?);
                let n = self.count()?;
                // a value is eight bytes: a count past the block is a broken answer, not an allocation
                if n > self.0.len() / 8 {
                    return Err(guasto("extra"));
                }
                let values = (0..n)
                    .map(|_| {
                        let mut w = [0u8; 8];
                        w.copy_from_slice(self.take(8)?);
                        Ok(f64::from_le_bytes(w))
                    })
                    .collect::<Result<Vec<_>>>()?;
                Ok(crate::mzml::Extra {
                    index,
                    cv,
                    name,
                    values,
                })
            })
            .collect()
    }
    #[cfg(feature = "precursori")]
    fn terms(&mut self) -> Result<Vec<CvPar>> {
        (0..self.count()?)
            .map(|_| {
                Ok(CvPar {
                    accession: self.text()?,
                    name: self.text()?,
                    value: self.text()?,
                    unit: self.texts()?.pop(),
                })
            })
            .collect()
    }
    #[cfg(feature = "precursori")]
    fn precursors(&mut self) -> Result<Vec<Precursore>> {
        (0..self.count()?)
            .map(|_| {
                Ok(Precursore {
                    selected_mz: self.number()?,
                    charge: self.number()?.map(|c| c as i32),
                    intensity: self.number()?,
                    iso_target: self.number()?,
                    iso_lower: self.number()?,
                    iso_upper: self.number()?,
                    activation: self.texts()?,
                    energy: {
                        let name = self.texts()?.pop().map(|t| t.0);
                        let value = self.number()?;
                        name.zip(value)
                    },
                    spectrum_ref: self.texts()?.pop().map(|t| t.0),
                    ms_level: self.number()?.map(|v| v as u8),
                })
            })
            .collect()
    }
}

/// The extras of a block written by `encode_extra`.
pub fn decode_extra(b: &[u8]) -> Result<SpectrumExtra> {
    let mut i = In(b);
    let flags = i.take(1)?.first().copied().unwrap_or(0);
    let mut e = SpectrumExtra {
        sim: flags & SIM != 0,
        observed: flags & OBSERVED != 0,
        no_window: flags & NO_WINDOW != 0,
        beam: flags & BEAM != 0,
        untimed: flags & UNTIMED != 0,
        window: i.pair()?,
        ce: i.number()?,
        iso_half: i.number()?,
        tic: i.number()?,
        declustering: i.number()?,
        // a number that is not a small whole one is no term of the list: read as no combination
        combination: i
            .number()?
            .map(|v| v as u16)
            .filter(|v| combination_name(*v).is_some()),
        rt_end: i.number()?,
        product: i.number()?,
        product_half: i.number()?,
        ..SpectrumExtra::default()
    };
    e.params = i.texts()?;
    e.base_peak = i.pair()?;
    #[cfg(feature = "precursori")]
    {
        e.precursors = i.precursors()?;
        e.scan_params = i.terms()?;
        e.cv_params = i.terms()?;
    }
    #[cfg(not(feature = "precursori"))]
    i.skip_precursor_block()?;
    e.arrays = i.arrays()?;
    e.ic = i.take(1)?.first().copied().unwrap_or(0);
    e.fill_ms = i.number()?;
    e.preset = i.number()?.map(|v| v as u32);
    e.charge = i.number()?.map(|v| v as i32);
    #[cfg(feature = "mobility")]
    if flags & FRAME != 0 {
        e.frame = Some(i.frame()?);
    }
    Ok(e)
}

#[cfg(test)]
#[path = "extra_tests.rs"]
mod tests;
