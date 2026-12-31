//! ANDI-MS (ASTM E1947) in netCDF's classic format: the `.cdf` files that GC-MS
//! and LC-MS data systems export. It holds one MS level and no precursors.
//!
//! The layout is described in the NetCDF Classic Format Specification; values
//! are big-endian, and variables along the unlimited dimension are interleaved.

use super::Output;
use crate::{Error, RawSpectrum, Result};
use std::{
    collections::HashMap,
    io::{ErrorKind, Read},
};

const DIMENSIONS: u32 = 0x0a;
const VARIABLES: u32 = 0x0b;
const ATTRIBUTES: u32 = 0x0c;

fn damaged() -> Error {
    Error::Format("the netCDF file is truncated or damaged".to_owned())
}

/// Sequential reading of the header.
struct Cursor<'a> {
    data: &'a [u8],
    at: usize,
}

impl<'a> Cursor<'a> {
    fn take(&mut self, len: usize) -> Result<&'a [u8]> {
        let bytes = self
            .data
            .get(self.at..)
            .and_then(|rest| rest.get(..len))
            .ok_or_else(damaged)?;
        self.at += len;
        Ok(bytes)
    }

    fn word(&mut self) -> Result<u32> {
        Ok(u32::from_be_bytes(self.take(4)?.try_into().map_err(|_| damaged())?))
    }

    fn long(&mut self) -> Result<u64> {
        Ok(u64::from_be_bytes(self.take(8)?.try_into().map_err(|_| damaged())?))
    }

    /// Bytes followed by padding to a multiple of four.
    fn padded(&mut self, len: usize) -> Result<&'a [u8]> {
        let bytes = self.take(len)?;
        self.take(len.wrapping_neg() % 4)?;
        Ok(bytes)
    }

    fn name(&mut self) -> Result<&'a [u8]> {
        let len = self.word()? as usize;
        self.padded(len)
    }

    /// The number of entries of a list that is either absent or tagged.
    fn list(&mut self, tag: u32) -> Result<u32> {
        let found = self.word()?;
        let count = self.word()?;
        if found == tag || (found == 0 && count == 0) {
            Ok(count)
        } else {
            Err(damaged())
        }
    }

    fn attributes(&mut self) -> Result<HashMap<&'a [u8], Attribute<'a>>> {
        let mut attributes = HashMap::new();
        for _ in 0..self.list(ATTRIBUTES)? {
            let name = self.name()?;
            let kind = self.word()?;
            let count = self.word()? as usize;
            let len = count.checked_mul(size(kind)?).ok_or_else(damaged)?;
            attributes.insert(
                name,
                Attribute {
                    kind,
                    data: self.padded(len)?,
                },
            );
        }
        Ok(attributes)
    }
}

fn size(kind: u32) -> Result<usize> {
    match kind {
        1 | 2 => Ok(1),
        3 => Ok(2),
        4 | 5 => Ok(4),
        6 => Ok(8),
        _ => Err(damaged()),
    }
}

/// One number of the netCDF type `kind`; `bytes` has its size.
fn value(kind: u32, bytes: &[u8]) -> f64 {
    let mut eight = [0; 8];
    eight[..bytes.len()].copy_from_slice(bytes);
    let two = [eight[0], eight[1]];
    let four = [eight[0], eight[1], eight[2], eight[3]];
    match kind {
        1 => f64::from(eight[0] as i8),
        3 => f64::from(i16::from_be_bytes(two)),
        4 => f64::from(i32::from_be_bytes(four)),
        5 => f64::from(f32::from_be_bytes(four)),
        _ => f64::from_be_bytes(eight),
    }
}

struct Attribute<'a> {
    kind: u32,
    data: &'a [u8],
}

impl Attribute<'_> {
    fn text(&self) -> String {
        String::from_utf8_lossy(self.data).trim_matches(['\0', ' ']).to_owned()
    }

    fn number(&self) -> Option<f64> {
        let size = size(self.kind).ok()?;
        (self.kind != 2).then(|| self.data.get(..size).map(|bytes| value(self.kind, bytes)))?
    }
}

struct Variable<'a> {
    attributes: HashMap<&'a [u8], Attribute<'a>>,
    kind: u32,
    /// Offset of the first value, and from one value to the next.
    begin: usize,
    stride: usize,
    len: usize,
}

struct File<'a> {
    data: &'a [u8],
    attributes: HashMap<&'a [u8], Attribute<'a>>,
    variables: HashMap<&'a [u8], Variable<'a>>,
}

impl<'a> File<'a> {
    fn parse(data: &'a [u8]) -> Result<Self> {
        let wide = data.get(3) == Some(&2);
        let mut header = Cursor { data, at: 4 };
        let records = header.word()? as usize;
        let mut dimensions = Vec::new();
        for _ in 0..header.list(DIMENSIONS)? {
            header.name()?;
            // Zero marks the unlimited dimension.
            dimensions.push(header.word()? as usize);
        }
        let attributes = header.attributes()?;
        let mut found = Vec::new();
        for _ in 0..header.list(VARIABLES)? {
            let name = header.name()?;
            let mut shape = Vec::new();
            for _ in 0..header.word()? {
                shape.push(*dimensions.get(header.word()? as usize).ok_or_else(damaged)?);
            }
            let attributes = header.attributes()?;
            let kind = header.word()?;
            header.word()?; // vsize, which overflows for large variables
            let begin = if wide {
                usize::try_from(header.long()?).map_err(|_| damaged())?
            } else {
                header.word()? as usize
            };
            let record = shape.first() == Some(&0);
            let per_record = shape
                .iter()
                .skip(usize::from(record))
                .try_fold(1usize, |all, &n| all.checked_mul(n))
                .ok_or_else(damaged)?;
            let bytes = per_record.checked_mul(size(kind)?).ok_or_else(damaged)?;
            found.push((name, attributes, kind, begin, record, per_record, bytes));
        }
        let record_variables: Vec<usize> = found.iter().filter(|v| v.4).map(|v| v.6).collect();
        // Each record variable is padded to four bytes, unless it is the only one.
        let record_size = match record_variables[..] {
            [only] => only,
            _ => record_variables.iter().map(|bytes| bytes.next_multiple_of(4)).sum(),
        };
        let mut variables = HashMap::new();
        for (name, attributes, kind, begin, record, per_record, _) in found {
            // Only variables with one value per record are read along the unlimited dimension.
            let (stride, len) = match (record, per_record) {
                (true, 1) => (record_size, records),
                (true, _) => continue,
                (false, n) => (size(kind)?, n),
            };
            let variable = Variable {
                attributes,
                kind,
                begin,
                stride,
                len,
            };
            variables.insert(name, variable);
        }
        Ok(File {
            data,
            attributes,
            variables,
        })
    }

    fn variable(&self, name: &str) -> Option<&Variable<'a>> {
        self.variables.get(name.as_bytes())
    }

    fn global(&self, name: &str) -> Option<String> {
        self.attributes.get(name.as_bytes()).map(Attribute::text)
    }

    /// Values `from..from + count`, scaled as their variable says.
    fn values(&self, variable: &Variable, from: usize, count: usize) -> Result<Vec<f64>> {
        if from.checked_add(count).is_none_or(|end| end > variable.len) {
            return Err(damaged());
        }
        let size = size(variable.kind)?;
        let attribute = |name: &str| variable.attributes.get(name.as_bytes()).and_then(Attribute::number);
        let scale = attribute("scale_factor").unwrap_or(1.0);
        let offset = attribute("add_offset").unwrap_or(0.0);
        (from..from + count)
            .map(|i| {
                let at = i
                    .checked_mul(variable.stride)
                    .and_then(|at| at.checked_add(variable.begin));
                let bytes = at.and_then(|at| self.data.get(at..)?.get(..size)).ok_or_else(damaged)?;
                Ok(value(variable.kind, bytes) * scale + offset)
            })
            .collect()
    }

    /// How many values of `variable` lie inside the file.
    fn stored(&self, variable: &Variable) -> Result<usize> {
        let room = self
            .data
            .len()
            .checked_sub(variable.begin.saturating_add(size(variable.kind)?));
        Ok(room
            .map_or(0, |room| room / variable.stride.max(1) + 1)
            .min(variable.len))
    }

    fn column(&self, name: &str) -> Result<Vec<f64>> {
        let variable = self.variable(name).ok_or_else(|| {
            Error::Format(format!(
                "this netCDF file has no '{name}': it is not an ANDI-MS mass spectrometry file"
            ))
        })?;
        self.values(variable, 0, variable.len)
    }
}

pub(super) fn read(mut input: impl Read, output: &mut Output) -> Result<Option<String>> {
    let mut data = Vec::new();
    // A gzip file that is cut still hands over what it holds; the caller reports it.
    if let Err(error) = input.read_to_end(&mut data) {
        if error.kind() != ErrorKind::UnexpectedEof {
            return Err(error.into());
        }
    }
    let file = File::parse(&data)?;

    let points = file.column("point_count")?;
    let starts = file.column("scan_index")?;
    let times = file.column("scan_acquisition_time")?;
    let missing = |name: &str| {
        Error::Format(format!(
            "this netCDF file has no '{name}': it is not an ANDI-MS mass spectrometry file"
        ))
    };
    let mz = file.variable("mass_values").ok_or_else(|| missing("mass_values"))?;
    let intensity = file
        .variable("intensity_values")
        .ok_or_else(|| missing("intensity_values"))?;
    if points.len() != starts.len() || points.len() != times.len() {
        return Err(damaged());
    }
    let numbers = file
        .variable("actual_scan_number")
        .and_then(|v| file.values(v, 0, v.len).ok());
    let totals = file
        .variable("total_intensity")
        .and_then(|v| file.values(v, 0, v.len).ok());

    let polarity = match file.global("test_ionization_polarity").and_then(|p| p.chars().next()) {
        Some('P' | 'p') => 1,
        Some('N' | 'n') => -1,
        _ => 0,
    };
    let profile = file
        .global("experiment_type")
        .is_some_and(|t| t.starts_with("Continuum"));
    output.instrument = ["instrument_model", "instrument_name"].iter().find_map(|name| {
        let variable = file.variable(name)?;
        let bytes = data.get(variable.begin..)?.get(..variable.len)?;
        let text = Attribute {
            kind: 2,
            data: bytes.split(|&b| b == 0).next()?,
        }
        .text();
        (!text.is_empty()).then_some(text)
    });

    // The header declares this many points; a cut file holds fewer.
    let declared = mz.len.min(intensity.len);
    let stored = declared.min(file.stored(mz)?).min(file.stored(intensity)?);
    // Some programs drop points and keep the old counts, which then run into the
    // next scan. Where that scan starts is what bounds this one.
    let gap = |index: usize| {
        let next = starts.get(index + 1).map_or(declared as f64, |&next| next);
        (next >= starts[index]).then(|| next - starts[index])
    };
    let stale = (0..points.len().saturating_sub(1)).any(|i| gap(i).is_some_and(|gap| points[i] > gap));
    if stale {
        output.notes.push(
            "This netCDF file states more points per scan than lie between the scan starts, as when a program removed points and kept the old counts. Each scan was read up to the start of the next."
                .to_owned(),
        );
    }
    let mut lost = 0u32;

    for (index, ((&count, &start), &time)) in points.iter().zip(&starts).zip(&times).enumerate() {
        // Negative counts and offsets saturate to zero and are caught as damage.
        if count < 0.0 || start < 0.0 {
            return Err(damaged());
        }
        let count = match gap(index) {
            Some(gap) if stale => count.min(gap),
            _ => count,
        };
        let (start, count) = (start as usize, count as usize);
        if start.saturating_add(count) > stored {
            lost += 1;
            continue;
        }
        let scan = numbers
            .as_ref()
            .and_then(|all| all.get(index))
            .filter(|&&n| n >= 1.0)
            .map_or(index as u32 + 1, |&n| n as u32);
        output.emit(RawSpectrum {
            index: index as u32,
            scan,
            ms_level: 1,
            profile,
            rt_s: time as f32,
            polarity,
            tic: totals
                .as_ref()
                .and_then(|all| all.get(index))
                .map_or(f32::NAN, |&v| v as f32),
            bpi: f32::NAN,
            mz: file.values(mz, start, count)?,
            intensity: file
                .values(intensity, start, count)?
                .into_iter()
                .map(|v| v as f32)
                .collect(),
            ..Default::default()
        })?;
    }
    Ok((lost > 0).then(|| {
        format!(
            "the netCDF file is incomplete: {lost} of {} scans point past the end of its data",
            points.len()
        )
    }))
}
