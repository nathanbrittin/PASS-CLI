//! `Encoding::array`: one `<binaryDataArray>` of a spectrum or a chromatogram (floats, integers or numpress, zlib, base64).

use std::fmt::Write as _;

use base64::Engine;

use super::encoding::{Data, Encoding};
use super::{spectrum_head_into, SpectrumExtra};
#[cfg(feature = "mobility")]
use super::{Column, Frame};
use crate::error::Result;
use crate::mzml::Spectrum;
use crate::numpress::{self, Np};

/// The charge array: 32-bit integers in the files of the other programs, and here.
const CHARGE: &str = "MS:1000516";

/// The values as 32-bit integers; `None` when one would change (then they stay floats).
fn whole(v: &[f64]) -> Option<Vec<i32>> {
    v.iter()
        .map(|&x| (f64::from(x as i32) == x).then_some(x as i32))
        .collect()
}

impl Encoding {
    /// Appends to `s` the whole `<spectrum>` number `index`: head, the m/z and intensity arrays, closing tags.
    pub fn spettro(
        &mut self,
        index: usize,
        sp: &Spectrum,
        extra: &SpectrumExtra,
        s: &mut String,
    ) -> Result<()> {
        spectrum_head_into(s, index, sp, extra);
        #[cfg(feature = "mobility")]
        if let Some(f) = super::frame::of(sp, extra) {
            return self.frame(s, f, extra);
        }
        // an extra array of another length than the peaks does not belong to them
        let own = || {
            extra
                .arrays
                .iter()
                .filter(|a| a.values.len() == sp.mz.len())
        };
        let _ = writeln!(s, "<binaryDataArrayList count=\"{}\">", 2 + own().count());
        let res = self
            .arrays(s, sp)
            .and_then(|()| own().try_for_each(|a| self.extra(s, a)));
        *s += "</binaryDataArrayList></spectrum>\n";
        res
    }

    /// An extra per-peak array.
    fn extra(&mut self, s: &mut String, a: &crate::mzml::Extra) -> Result<()> {
        // a named non-standard array keeps its name as the value of the term
        let (label, value) = if a.cv == "MS:1000786" {
            ("non-standard data array", a.name.as_str())
        } else {
            (a.name.as_str(), "")
        };
        let charges = (a.cv == CHARGE).then(|| whole(&a.values)).flatten();
        let data = charges.as_deref().map_or(Data::F64(&a.values), Data::I32);
        self.array_as(s, data, (&a.cv, label, value), None)
    }

    #[cfg(feature = "mobility")]
    /// The arrays of a frame: its m/z and intensities, the mobility of each point, then the extra arrays that have a value for each point.
    fn frame(&mut self, s: &mut String, f: &Frame, extra: &SpectrumExtra) -> Result<()> {
        let own = || {
            let all = extra.arrays.iter();
            all.filter(|a| a.values.len() == f.mz.len())
        };
        let _ = writeln!(s, "<binaryDataArrayList count=\"{}\">", 3 + own().count());
        // the short logged floats keep 1/K0 within 1e-4, less than a scan of the ramp
        let np = self.opz.numpress && f.mz.len() >= 3;
        let (mz, y, mob) = if np {
            (
                Data::Np(Np::Linear, &f.mz),
                coded(&f.intensity),
                coded(&f.mobility),
            )
        } else {
            (Data::F64(&f.mz), plain(&f.intensity), plain(&f.mobility))
        };
        let res = self
            .array(s, "mz", "mz", mz)
            .and_then(|()| self.array(s, "intensity", "counts", y))
            .and_then(|()| {
                let ((acc, name), unit) = (f.term(), f.unit());
                let unit = (!unit.is_empty()).then_some(unit);
                self.array_as(s, mob, (acc, name, ""), unit)
            })
            .and_then(|()| own().try_for_each(|a| self.extra(s, a)));
        *s += "</binaryDataArrayList></spectrum>\n";
        res
    }

    fn arrays(&mut self, s: &mut String, sp: &Spectrum) -> Result<()> {
        let np = self.opz.numpress && sp.mz.len() >= 3;
        if np {
            self.array(s, "mz", "mz", Data::Np(Np::Linear, &sp.mz))?;
        } else {
            self.array(s, "mz", "mz", Data::F64(&sp.mz))?;
        }
        let data = match (&sp.wide, np) {
            (Some(w), false) => Data::F64(w),
            (None, false) => Data::F32(&sp.intensity),
            (Some(w), true) => Data::Np(Np::Slof, w),
            (None, true) => Data::NpF32(&sp.intensity),
        };
        self.array(s, "intensity", "counts", data)
    }

    /// Appends `<binaryDataArray>` to `s`: the values as little-endian numbers (or a numpress codec), zlib (level `Opzioni::livello`) and base64.
    pub fn array(&mut self, s: &mut String, kind: &str, unit: &str, data: Data) -> Result<()> {
        {
            let (cv, label) = kind_term(kind);
            self.array_as(s, data, (cv, label, ""), Some(unit))
        }
    }

    /// `array` for an array named by its own term `(accession, name)`; no `unit`: no unit on the array (an extra array). A `MS:1000786` array
    /// carries its name as the value of the term.
    pub(super) fn array_as(
        &mut self,
        s: &mut String,
        data: Data,
        term: (&str, &str, &str),
        unit: Option<&str>,
    ) -> Result<()> {
        self.raw.clear();
        // (accession, name) of the number type or of the numpress codec, and whether zlib follows
        let (acc, name, zlib): (&str, &str, bool) = match &data {
            Data::F64(v) => {
                le_bytes(&mut self.raw, v, |x| x.to_le_bytes());
                ("MS:1000523", "64-bit float", true)
            }
            Data::F32(v) => {
                le_bytes(&mut self.raw, v, |x| x.to_le_bytes());
                ("MS:1000521", "32-bit float", true)
            }
            Data::I32(v) => {
                le_bytes(&mut self.raw, v, |x| x.to_le_bytes());
                ("MS:1000519", "32-bit integer", true)
            }
            Data::Np(Np::Slof, v) => {
                numpress::encode_slof_into(&mut self.raw, v, numpress::slof_fixed_point(v));
                ("MS:1002314", "", false)
            }
            Data::NpF32(v) => {
                numpress::encode_slof_f32_into(&mut self.raw, v, numpress::slof_fixed_point_f32(v));
                ("MS:1002314", "", false)
            }
            Data::Np(_, v) => {
                numpress::encode_linear_into(&mut self.raw, v, numpress::linear_fixed_point(v));
                ("MS:1002312", "", false)
            }
        };
        let is_np = matches!(data, Data::Np(..) | Data::NpF32(..));
        let mut zlib = zlib;
        if is_np {
            // zlib after the codec only when it makes the array smaller
            self.deflate()?;
            zlib = self.packed.len() < self.raw.len();
            if !zlib {
                std::mem::swap(&mut self.packed, &mut self.raw);
            }
        } else {
            self.deflate()?;
        }
        let len = self.packed.len().div_ceil(3) * 4;
        write_array_head(s, len, is_np, (acc, name), zlib, term, unit);
        // The Base64 encoder appends in chunks. Grow once for a large payload,
        // leaving room for the closing tags and the next array header.
        const MARKUP: usize = 1024;
        if len > MARKUP && len > s.capacity() - s.len() {
            s.reserve(len + MARKUP);
        }
        base64::engine::general_purpose::STANDARD.encode_string(&self.packed, s);
        s.push_str("</binary></binaryDataArray>\n");
        Ok(())
    }
}

fn write_array_head(
    s: &mut String,
    len: usize,
    is_np: bool,
    (acc, name): (&str, &str),
    zlib: bool,
    term: (&str, &str, &str),
    unit: Option<&str>,
) {
    let _ = write!(s, "<binaryDataArray encodedLength=\"{len}\">");
    if is_np {
        // the values are 64-bit floats once decoded; the codec (and zlib with it) replaces the compression term
        let (acc, name) = np_term(acc, zlib);
        s.push_str("<cvParam cvRef=\"MS\" accession=\"MS:1000523\" name=\"64-bit float\" value=\"\"/><cvParam cvRef=\"MS\" accession=\"");
        s.push_str(acc);
        s.push_str("\" name=\"");
        s.push_str(name);
        s.push_str("\" value=\"\"/>");
    } else {
        s.push_str("<cvParam cvRef=\"MS\" accession=\"");
        s.push_str(acc);
        s.push_str("\" name=\"");
        s.push_str(name);
        s.push_str("\" value=\"\"/><cvParam cvRef=\"MS\" accession=\"MS:1000574\" name=\"zlib compression\" value=\"\"/>");
    }
    s.push_str("<cvParam cvRef=\"MS\" accession=\"");
    s.push_str(term.0);
    s.push_str("\" name=\"");
    super::text::esc_into(s, term.1);
    s.push_str("\" value=\"");
    super::text::esc_into(s, term.2);
    if let Some(unit) = unit {
        let (unit_acc, unit_name) = unit_term(unit);
        s.push_str("\" unitCvRef=\"");
        s.push_str(&unit_acc[..2]);
        s.push_str("\" unitAccession=\"");
        s.push_str(unit_acc);
        s.push_str("\" unitName=\"");
        s.push_str(unit_name);
        s.push_str("\"/><binary>");
    } else {
        s.push_str("\"/><binary>");
    }
}

/// `out` = the little-endian bytes of `v` (`N` bytes each): sized once and filled in chunks, which the compiler turns into one copy on a little-endian
/// machine (the crate forbids `unsafe`, so no cast of the slice to bytes).
fn le_bytes<T: Copy, const N: usize>(out: &mut Vec<u8>, v: &[T], to_le: impl Fn(T) -> [u8; N]) {
    out.resize(v.len() * N, 0);
    for (c, x) in out.chunks_exact_mut(N).zip(v) {
        c.copy_from_slice(&to_le(*x));
    }
}

/// (accession, name) of the unit of an array.
fn unit_term(unit: &str) -> (&'static str, &'static str) {
    match unit {
        "time" => ("UO:0000031", "minute"),
        "mz" => ("MS:1000040", "m/z"),
        "nm" => ("UO:0000018", "nanometer"),
        "au" => ("UO:0000269", "absorbance unit"),
        "pascal" => ("UO:0000110", "pascal"),
        "ul/min" => ("UO:0000271", "microliters per minute"),
        "cps" => ("MS:1000814", "counts per second"),
        "percent" => ("UO:0000187", "percent"),
        "celsius" => ("UO:0000027", "degree Celsius"),
        "kelvin" => ("UO:0000012", "kelvin"),
        #[cfg(feature = "mobility")]
        "k0" => ("MS:1002814", "volt-second per square centimeter"),
        #[cfg(feature = "mobility")]
        "ms" => ("UO:0000028", "millisecond"),
        _ => ("MS:1000131", "number of detector counts"),
    }
}

#[cfg(feature = "mobility")]
fn plain(c: &Column) -> Data<'_> {
    match c {
        Column::F32(v) => Data::F32(v),
        Column::F64(v) => Data::F64(v),
    }
}

/// `c` as short logged floats.
#[cfg(feature = "mobility")]
fn coded(c: &Column) -> Data<'_> {
    match c {
        Column::F32(v) => Data::NpF32(v),
        Column::F64(v) => Data::Np(Np::Slof, v),
    }
}

/// (accession, name) of the kind of an array.
fn kind_term(kind: &str) -> (&'static str, &'static str) {
    match kind {
        "time" => ("MS:1000595", "time array"),
        "mz" => ("MS:1000514", "m/z array"),
        "wavelength" => ("MS:1000617", "wavelength array"),
        "pressure" => ("MS:1000821", "pressure array"),
        "flow" => ("MS:1000820", "flow rate array"),
        "temperature" => ("MS:1000822", "temperature array"),
        _ => ("MS:1000515", "intensity array"),
    }
}

/// The numpress term of a codec (`acc`: slof or linear) with or without zlib after it.
fn np_term(acc: &str, zlib: bool) -> (&'static str, &'static str) {
    match (acc, zlib) {
        ("MS:1002314", false) => ("MS:1002314", "MS-Numpress short logged float compression"),
        ("MS:1002314", true) => (
            "MS:1002748",
            "MS-Numpress short logged float compression followed by zlib compression",
        ),
        (_, false) => ("MS:1002312", "MS-Numpress linear prediction compression"),
        (_, true) => (
            "MS:1002746",
            "MS-Numpress linear prediction compression followed by zlib compression",
        ),
    }
}
