//! netCDF-4 (an HDF5 file) seen as a netCDF-3 one: a header in the 64-bit data format is built from the root group (datasets are variables,
//! their shapes the dimensions, the attributes of one value) and the data are read from the datasets as they are asked, turned big-endian.
//! The reader of netCDF-3 then reads both alike. Groups, strings and compound types of netCDF-4 are not part of the ANDI standards.

use crate::hdf5::value::Val;
use crate::hdf5::{Dataset, Dtype, File};
use mzlab_core::error::Result;
use mzlab_core::idxread::ReadAt;
use mzlab_core::readers::Limits;

/// How HDF5 names a dimension that has no variable of its own.
const ONLY_DIMENSION: &str = "This is a netCDF dimension but not a netCDF variable";

/// The nc_type of a datatype, `None` for one netCDF-3 has no name for.
fn nc_type(t: &Dtype) -> Option<u32> {
    Some(match (t.class, t.size, t.signed) {
        (0, 1, true) => 1,
        (3, 1, _) => 2,
        (0, 2, true) => 3,
        (0, 4, true) => 4,
        (1, 4, _) => 5,
        (1, 8, _) => 6,
        (0, 1, false) => 7,
        (0, 2, false) => 8,
        (0, 4, false) => 9,
        (0, 8, true) => 10,
        (0, 8, false) => 11,
        _ => return None,
    })
}

struct Variable {
    name: String,
    kind: u32,
    data: Dataset,
    attributes: Vec<(String, Val)>,
    /// Where its values start in the file built.
    begin: u64,
}

impl Variable {
    fn bytes(&self) -> u64 {
        self.data.len.saturating_mul(self.data.dtype.size as u64)
    }
}

struct Classic {
    head: Vec<u8>,
    file: File,
    vars: Vec<Variable>,
}

fn put(out: &mut Vec<u8>, n: u64) {
    out.extend(n.to_be_bytes());
}

fn tag(out: &mut Vec<u8>, t: u32) {
    out.extend(t.to_be_bytes());
}

fn padded(out: &mut Vec<u8>, b: &[u8]) {
    out.extend(b);
    out.resize(out.len().next_multiple_of(4), 0);
}

fn attributes(out: &mut Vec<u8>, a: &[(String, Val)]) {
    tag(out, if a.is_empty() { 0 } else { 0x0C });
    put(out, a.len() as u64);
    for (name, v) in a {
        put(out, name.len() as u64);
        padded(out, name.as_bytes());
        let (kind, n, b) = match v {
            Val::S(s) => (2, s.len(), s.as_bytes().to_vec()),
            Val::F(x) => (6, 1, x.to_be_bytes().to_vec()),
            Val::I(x) => (6, 1, (*x as f64).to_be_bytes().to_vec()),
            v => (6, 1, (v.u() as f64).to_be_bytes().to_vec()),
        };
        tag(out, kind);
        put(out, n as u64);
        padded(out, &b);
    }
}

/// The header: dimensions (one for each length), global attributes and variables.
fn header(global: &[(String, Val)], vars: &[Variable]) -> Vec<u8> {
    let mut lengths: Vec<u64> = Vec::new();
    for d in vars.iter().flat_map(|v| v.data.dims.iter()) {
        if !lengths.contains(d) {
            lengths.push(*d);
        }
    }
    let mut out = b"CDF\x05".to_vec();
    put(&mut out, 0); // no records, but for the dimensions of length 0
    tag(&mut out, if lengths.is_empty() { 0 } else { 0x0A });
    put(&mut out, lengths.len() as u64);
    for (i, &n) in lengths.iter().enumerate() {
        let name = format!("d{i}");
        put(&mut out, name.len() as u64);
        padded(&mut out, name.as_bytes());
        put(&mut out, n);
    }
    attributes(&mut out, global);
    tag(&mut out, if vars.is_empty() { 0 } else { 0x0B });
    put(&mut out, vars.len() as u64);
    for v in vars {
        put(&mut out, v.name.len() as u64);
        padded(&mut out, v.name.as_bytes());
        put(&mut out, v.data.dims.len() as u64);
        for d in &v.data.dims {
            put(
                &mut out,
                lengths.iter().position(|n| n == d).unwrap_or(0) as u64,
            );
        }
        attributes(&mut out, &v.attributes);
        tag(&mut out, v.kind);
        put(&mut out, v.bytes().saturating_add(3) & !3);
        put(&mut out, v.begin);
    }
    out
}

fn values(f: &mut File, addr: u64) -> Result<Vec<(String, Val)>> {
    Ok(f.attributes(addr, &|_| true)?
        .into_iter()
        .filter_map(|(n, v)| Some((n, v.ok()?)))
        .filter(|(_, v)| matches!(v, Val::S(_) | Val::F(_) | Val::I(_) | Val::U(_)))
        .collect())
}

/// The netCDF-4 file `data` of `size` bytes as a netCDF one in the 64-bit data format, and its size.
pub(in crate::andi) fn classic(
    data: Box<dyn ReadAt>,
    size: u64,
    limits: &Limits,
) -> Result<(Box<dyn ReadAt>, u64)> {
    let mut file = File::open(data, size, limits)?;
    let Some(root) = file.lookup("")? else {
        return Err(super::broken("no root group"));
    };
    let global = values(&mut file, root)?;
    let mut vars = Vec::new();
    for (name, addr) in file.members(root)? {
        // a group or a named type is no variable
        let Ok(data) = file.dataset_at(addr, &name) else {
            continue;
        };
        let Some(kind) = nc_type(&data.dtype) else {
            continue;
        };
        let attributes = values(&mut file, addr)?;
        if attributes
            .iter()
            .any(|(n, v)| n == "NAME" && v.s().starts_with(ONLY_DIMENSION))
        {
            continue;
        }
        vars.push(Variable {
            name,
            kind,
            data,
            attributes,
            begin: 0,
        });
    }
    // a variable without values is a record one with no records: it comes after the others
    vars.sort_by_key(|v| v.data.len == 0);
    let mut at = header(&global, &vars).len() as u64;
    for v in &mut vars {
        v.begin = at;
        at = at.saturating_add(v.bytes().saturating_add(3) & !3);
    }
    let head = header(&global, &vars);
    Ok((Box::new(Classic { head, file, vars }), at))
}

impl ReadAt for Classic {
    fn read_at(&mut self, off: u64, buf: &mut [u8]) -> Result<()> {
        buf.fill(0);
        let end = off.saturating_add(buf.len() as u64);
        if let Some(h) = self.head.get(off as usize..) {
            let n = h.len().min(buf.len());
            buf[..n].copy_from_slice(&h[..n]);
        }
        for v in &mut self.vars {
            let (a, b) = (off.max(v.begin), end.min(v.begin.saturating_add(v.bytes())));
            if a >= b {
                continue;
            }
            let w = v.data.dtype.size as u64;
            let (first, last) = ((a - v.begin) / w, (b - v.begin).div_ceil(w));
            let mut x = self.file.read_raw(&mut v.data, first, last - first)?;
            if !v.data.dtype.big_endian && w > 1 {
                x.chunks_exact_mut(w as usize).for_each(<[u8]>::reverse);
            }
            let skip = (a - v.begin - first * w) as usize;
            let n = (b - a) as usize;
            buf[(a - off) as usize..][..n].copy_from_slice(&x[skip..skip + n]);
        }
        Ok(())
    }
}
