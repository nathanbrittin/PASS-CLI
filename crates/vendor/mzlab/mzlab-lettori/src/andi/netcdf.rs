//! A netCDF-3 file, read only (classic `CDF\x01`, 64-bit offset `CDF\x02` and 64-bit data `CDF\x05`; the Unidata documentation, "The NetCDF File Format"): the header (`numrecs`,
//! dimensions, global attributes, variables with their attributes) and the data of a variable, big-endian, record variables included. Every number read from the file (name lengths,
//! counts, dimensions, offsets) is checked against `Limiti` and against the size of the file before it allocates or reads. netCDF-4 (HDF5) goes through `hdf.rs`.

use mzlab_core::error::{Error, Result};
use mzlab_core::idxread::ReadAt;
use mzlab_core::readers::Limits;

mod counts;
mod cur;
mod hdf;
mod pieces;

use cur::Cur;
pub(super) use hdf::classic;

/// The bytes of the window the header is read through.
const WINDOW: u64 = 1 << 16;
/// The longest name of a dimension, attribute or variable.
const NAME_MAX: u64 = 1 << 12;
const TAG_DIM: u32 = 0x0A;

const TAG_VAR: u32 = 0x0B;
const TAG_ATT: u32 = 0x0C;

impl Kind {
    /// The nc_type `n`; the unsigned and 64-bit integers only exist in the 64-bit data format (`wide`).
    fn da(n: u32, wide: bool) -> Result<Kind> {
        Ok(match n {
            1 => Kind::Byte,
            2 => Kind::Char,
            3 => Kind::Short,
            4 => Kind::Int,
            5 => Kind::Float,
            6 => Kind::Double,
            7 if wide => Kind::UByte,
            8 if wide => Kind::UShort,
            9 if wide => Kind::UInt,
            10 if wide => Kind::Int64,
            11 if wide => Kind::UInt64,
            _ => return Err(broken("unknown nc_type")),
        })
    }
    pub fn width(self) -> u64 {
        match self {
            Kind::Byte | Kind::Char | Kind::UByte => 1,
            Kind::Short | Kind::UShort => 2,
            Kind::Int | Kind::Float | Kind::UInt => 4,
            Kind::Double | Kind::Int64 | Kind::UInt64 => 8,
        }
    }
    /// Appends to `out` the values of the big-endian elements of `b` (a whole number of them): the type is matched once for the piece, not for each element.
    fn values(self, b: &[u8], out: &mut Vec<f64>) {
        match self {
            Kind::Byte => out.extend(b.iter().map(|&x| f64::from(x as i8))),
            Kind::UByte | Kind::UShort | Kind::UInt | Kind::Int64 | Kind::UInt64 => {
                out.extend(b.chunks_exact(self.width() as usize).map(|x| self.value(x)))
            }
            Kind::Char => out.extend(b.iter().map(|&x| f64::from(x))),
            Kind::Short => out.extend(
                b.chunks_exact(2)
                    .map(|x| f64::from(i16::from_be_bytes([x[0], x[1]]))),
            ),
            Kind::Int => out.extend(
                b.chunks_exact(4)
                    .map(|x| f64::from(i32::from_be_bytes([x[0], x[1], x[2], x[3]]))),
            ),
            Kind::Float => out.extend(
                b.chunks_exact(4)
                    .map(|x| f64::from(f32::from_be_bytes([x[0], x[1], x[2], x[3]]))),
            ),
            Kind::Double => out.extend(
                b.chunks_exact(8)
                    .map(|x| f64::from_be_bytes([x[0], x[1], x[2], x[3], x[4], x[5], x[6], x[7]])),
            ),
        }
    }

    /// One big-endian value of this type.
    fn value(self, b: &[u8]) -> f64 {
        let a = |n: usize| -> [u8; 8] {
            let mut x = [0u8; 8];
            x[..n].copy_from_slice(&b[..n]);
            x
        };
        match self {
            Kind::Byte => f64::from(b[0] as i8),
            Kind::Char => f64::from(b[0]),
            Kind::Short => f64::from(i16::from_be_bytes([b[0], b[1]])),
            Kind::Int => f64::from(i32::from_be_bytes([b[0], b[1], b[2], b[3]])),
            Kind::Float => f64::from(f32::from_be_bytes([b[0], b[1], b[2], b[3]])),
            Kind::Double => f64::from_be_bytes(a(8)),
            Kind::UByte => f64::from(b[0]),
            Kind::UShort => f64::from(u16::from_be_bytes([b[0], b[1]])),
            Kind::UInt => f64::from(u32::from_be_bytes([b[0], b[1], b[2], b[3]])),
            Kind::Int64 => i64::from_be_bytes(a(8)) as f64,
            Kind::UInt64 => u64::from_be_bytes(a(8)) as f64,
        }
    }
}

/// The most bytes of a variable held at once when it is decoded.
const PIECE: usize = 1 << 18;

impl Cdf {
    /// Parses the header of the file `data` of `dim` bytes.
    pub fn open(data: &mut dyn ReadAt, dim: u64, limits: &Limits) -> Result<Cdf> {
        let mut c = Cur {
            data,
            dim,
            pos: 0,
            buf: Vec::new(),
            base: 0,
            limits: *limits,
            wide: false,
        };
        let m = c.bytes(4.min(dim)).map_err(|_| broken("too short"))?;
        if m.starts_with(b"\x89HDF") {
            return Err(Error::new("err.file.netcdf4"));
        }
        if m.len() < 4 || &m[..3] != b"CDF" || !matches!(m[3], 1 | 2 | 5) {
            return Err(broken("not a netCDF-3 file"));
        }
        c.wide = m[3] == 5;
        let v64 = m[3] != 1;
        let numrecs = c.count()?;
        let streaming = numrecs
            == if c.wide {
                u64::MAX
            } else {
                u64::from(u32::MAX)
            };
        let mut cdf = Cdf {
            numrecs,
            dim: Vec::new(),
            att: Vec::new(),
            var: Vec::new(),
            recsize: 0,
            size: dim,
            streaming,
            unfinished: false,
        };
        cdf.sizes(&mut c)?;
        cdf.att = c.attributes()?;
        cdf.variables(&mut c, v64)?;
        cdf.record();
        cdf.counts_agree(c.pos)?;
        Ok(cdf)
    }

    fn sizes(&mut self, c: &mut Cur) -> Result<()> {
        for _ in 0..c.list(TAG_DIM)? {
            c.name()?;
            let length = c.count()?;
            self.dim.push(Dim { length });
        }
        Ok(())
    }

    fn variables(&mut self, c: &mut Cur, v64: bool) -> Result<()> {
        for _ in 0..c.list(TAG_VAR)? {
            let name = c.name()?;
            let n = c.count()?;
            let nd = c.limits.ok_entries(n)?;
            let mut dims = Vec::new();
            for _ in 0..nd {
                let d = usize::try_from(c.count()?).unwrap_or(usize::MAX);
                if d >= self.dim.len() {
                    return Err(broken("dimension id out of range"));
                }
                dims.push(d);
            }
            let att = c.attributes()?;
            let kind = Kind::da(c.u32()?, c.wide)?;
            let vsize = c.count()?;
            let begin = c.offset(v64)?;
            let record = dims.first().is_some_and(|&d| self.dim[d].length == 0);
            self.var.push(Var {
                name,
                dims,
                att,
                tipo: kind,
                vsize,
                begin,
                record,
            });
        }
        Ok(())
    }

    /// `recsize` (a single record variable is not padded), and `numrecs` when the file says "streaming".
    fn record(&mut self) {
        let rec: Vec<&Var> = self.var.iter().filter(|v| v.record).collect();
        self.recsize = match rec.as_slice() {
            [v] => per_record(&self.dim, v).saturating_mul(v.tipo.width()),
            _ => rec.iter().map(|v| v.vsize).sum(),
        };
        let start = rec.iter().map(|v| v.begin).min().unwrap_or(0);
        let held = (self.size.saturating_sub(start))
            .checked_div(self.recsize)
            .unwrap_or(0);
        // a writer stopped before its end leaves `numrecs` at 0 with the records in the file
        self.unfinished = self.numrecs == 0 && held > 0;
        if self.streaming || self.unfinished {
            self.numrecs = held;
        }
    }

    pub fn find(&self, name: &str) -> Option<&Var> {
        self.var.iter().find(|v| v.name == name)
    }

    /// A global attribute as text.
    pub fn text(&self, name: &str) -> Option<&str> {
        self.att.iter().find_map(|a| match &a.val {
            Val::Testo(t) if a.name == name => Some(t.trim()).filter(|t| !t.is_empty()),
            _ => None,
        })
    }

    /// A global attribute as a number.
    pub fn number(&self, name: &str) -> Option<f64> {
        self.att.iter().find_map(|a| match &a.val {
            Val::Num(n) if a.name == name => n.first().copied(),
            _ => None,
        })
    }

    /// The length of a dimension (the number of records for the unlimited one).
    pub fn length_dim(&self, d: usize) -> u64 {
        match self.dim.get(d) {
            Some(x) if x.length == 0 => self.numrecs,
            Some(x) => x.length,
            None => 0,
        }
    }

    /// The number of elements of a variable.
    /// Elements `da..da + n` of `v` lie whole in the file (inside the variable and before the end of a copy cut short).
    pub fn whole(&self, v: &Var, da: u64, n: u64) -> bool {
        let Some(e) = n.checked_sub(1).and_then(|k| da.checked_add(k)) else {
            return true;
        };
        let w = v.tipo.width();
        let pos = if v.record {
            let epr = per_record(&self.dim, v).max(1);
            v.begin
                .saturating_add((e / epr).saturating_mul(self.recsize))
                .saturating_add((e % epr).saturating_mul(w))
        } else {
            v.begin.saturating_add(e.saturating_mul(w))
        };
        e < self.elements(v) && pos.saturating_add(w) <= self.size
    }

    /// The elements of `v` as a count to read: more values than the file has bytes for is damage (`err.file.cdfDamaged`), a count that fits
    /// but passes `limits` is a file too big for memory.
    pub fn count(&self, v: &Var, limits: &Limits) -> Result<usize> {
        let n = self.elements(v);
        if n.saturating_mul(v.tipo.width()) > self.size {
            return Err(broken(
                "a variable holds more values than the file has bytes",
            ));
        }
        limits.ok_entries(n)
    }

    /// The elements of `v` that lie whole in the file from its first: fewer than `elements` in a copy cut short.
    pub fn held(&self, v: &Var) -> u64 {
        let (mut a, mut b) = (0, self.elements(v));
        while a < b {
            let m = a + (b - a).div_ceil(2);
            if self.whole(v, m - 1, 1) {
                a = m;
            } else {
                b = m - 1;
            }
        }
        a
    }

    pub fn elements(&self, v: &Var) -> u64 {
        v.dims
            .iter()
            .fold(1u64, |a, &d| a.saturating_mul(self.length_dim(d)))
    }

    /// Elements `da..da + n` of `v` as numbers (`scale_factor` and `add_offset` are not applied here).
    pub fn read(
        &self,
        data: &mut dyn ReadAt,
        limits: &Limits,
        v: &Var,
        da: u64,
        n: u64,
    ) -> Result<Vec<f64>> {
        limits.ok_entries(n)?;
        // the values are decoded piece by piece, never the whole window as bytes first
        self.check(limits, v, da, n)?;
        let mut out = Vec::new();
        out.try_reserve_exact(n as usize)
            .map_err(|_| Error::memory_budget())?;
        self.to_pieces(data, v, da, n, |b| v.tipo.values(b, &mut out))?;
        Ok(out)
    }

    /// The strings of a `char` variable (rows of its last dimension, trailing NULs and spaces cut).
    pub fn strings(&self, data: &mut dyn ReadAt, limits: &Limits, v: &Var) -> Result<Vec<String>> {
        let row = v.dims.last().map_or(1, |&d| self.length_dim(d)).max(1);
        let n = self.elements(v);
        let b = self.raw_values(data, limits, v, 0, n)?;
        Ok(b.chunks(row as usize)
            .map(|r| {
                // the text ends at its first zero: past it, or without one that was ever written, lie the bytes the exporter had in memory
                let s = text_of(r.split(|&c| c == 0).next().unwrap_or_default());
                let s = s.trim();
                let junk = s.contains(|c: char| c.is_control() && !c.is_whitespace());
                if junk {
                    String::new()
                } else {
                    s.to_string()
                }
            })
            .collect())
    }
}

/// The text of a file older than UTF-8: Latin-1 when it is not UTF-8.
fn text_of(b: &[u8]) -> String {
    std::str::from_utf8(b).map_or_else(
        |_| b.iter().map(|&c| char::from(c)).collect(),
        str::to_string,
    )
}

impl Var {
    /// An attribute of the variable as a number.
    pub fn number(&self, name: &str) -> Option<f64> {
        self.att.iter().find_map(|a| match &a.val {
            Val::Num(n) if a.name == name => n.first().copied(),
            _ => None,
        })
    }
    pub fn text(&self, name: &str) -> Option<&str> {
        self.att.iter().find_map(|a| match &a.val {
            Val::Testo(t) if a.name == name => Some(t.trim()),
            _ => None,
        })
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    Byte,
    Char,
    Short,
    Int,
    Float,
    Double,
    UByte,
    UShort,
    UInt,
    Int64,
    UInt64,
}

pub struct Dim {
    /// 0: the unlimited (record) dimension.
    pub length: u64,
}

pub enum Val {
    Testo(String),
    Num(Vec<f64>),
}

pub struct Attr {
    pub name: String,
    pub val: Val,
}

pub struct Var {
    pub name: String,
    pub dims: Vec<usize>,
    pub att: Vec<Attr>,
    pub tipo: Kind,
    pub vsize: u64,
    pub begin: u64,
    /// Its first dimension is the unlimited one.
    pub record: bool,
}

pub struct Cdf {
    pub numrecs: u64,
    pub dim: Vec<Dim>,
    pub att: Vec<Attr>,
    pub var: Vec<Var>,
    /// Bytes of one record (all the record variables).
    pub recsize: u64,
    pub size: u64,
    /// `numrecs` was not written ("streaming"): it is counted from the bytes of the file.
    pub streaming: bool,
    /// The writer never wrote `numrecs` (an export stopped half way): counted like a streaming one, and the read says the file is cut.
    pub unfinished: bool,
}

/// A header that does not match the bytes of the file: one notice for a cut copy and a damaged one.
pub(super) fn broken(why: &str) -> Error {
    Error::new("err.file.cdfDamaged").with("detail", why)
}

/// Elements of a variable per record (the product of its dimensions after the unlimited one).
fn per_record(dim: &[Dim], v: &Var) -> u64 {
    v.dims[1..]
        .iter()
        .fold(1u64, |a, &d| a.saturating_mul(dim[d].length))
}

/// `x * scale_factor + add_offset` for the stored numbers of `v` (the file keeps `(t - offset) / factor`).
pub(super) fn scale(x: &mut [f64], v: &Var) {
    let (f, o) = (
        v.number("scale_factor").unwrap_or(1.0),
        v.number("add_offset").unwrap_or(0.0),
    );
    if f != 1.0 || o != 0.0 {
        x.iter_mut().for_each(|y| *y = *y * f + o);
    }
}
