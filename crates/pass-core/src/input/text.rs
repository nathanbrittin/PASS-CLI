//! Peak lists as text: MGF, and the MS1 and MS2 formats of the SEQUEST family.

use super::{format_error, Output};
use crate::{
    library::{parse_charge, push_peaks},
    Error, RawSpectrum, Result,
};
use std::io::{BufRead, Read};

/// Longer lines are not peak lists.
const MAX_LINE_BYTES: u64 = 4 << 20;

/// Calls `each` with every line, trimmed, and its number. Returns true when
/// the last line could not be read and lacks its newline: the file is cut.
fn lines(mut input: impl BufRead, mut each: impl FnMut(&str, usize) -> Result<()>) -> Result<bool> {
    let mut bytes = Vec::new();
    for number in 1.. {
        bytes.clear();
        if (&mut input).take(MAX_LINE_BYTES).read_until(b'\n', &mut bytes)? == 0 {
            break;
        }
        if bytes.len() as u64 == MAX_LINE_BYTES && bytes.last() != Some(&b'\n') {
            return Err(format_error("a line is longer than 4 MB; this is not a peak list"));
        }
        let line = bytes.strip_prefix(b"\xef\xbb\xbf").unwrap_or(&bytes);
        match each(String::from_utf8_lossy(line.trim_ascii()).as_ref(), number) {
            Ok(()) => {}
            Err(Error::Format(_)) if bytes.last() != Some(&b'\n') => return Ok(true),
            Err(error) => return Err(error),
        }
    }
    Ok(false)
}

fn blank(index: u32, ms_level: u8) -> RawSpectrum {
    RawSpectrum {
        index,
        scan: index + 1,
        ms_level,
        tic: f32::NAN,
        bpi: f32::NAN,
        ..Default::default()
    }
}

fn peaks(raw: &mut RawSpectrum, line: &str, number: usize) -> Result<()> {
    if push_peaks(line, &mut raw.mz, &mut raw.intensity) {
        Ok(())
    } else {
        Err(Error::Format(format!(
            "line {number} is not a peak (m/z and intensity)"
        )))
    }
}

/// The number a value starts with: `12.5`, `12.5-13.0`, `445.1 9000`.
fn first_number(value: &str) -> Option<f64> {
    let value = value.trim_start();
    let end = value
        .char_indices()
        .skip(1)
        .find(|&(_, c)| c.is_ascii_whitespace() || c == ',' || c == '-')
        .map_or(value.len(), |(at, _)| at);
    value[..end].parse().ok().filter(|v: &f64| v.is_finite())
}

pub(super) fn read_mgf(input: impl BufRead, output: &mut Output) -> Result<Option<String>> {
    let mut block: Option<RawSpectrum> = None;
    let mut blocks = 0u32;
    let cut = lines(input, |line, number| {
        if line.is_empty() || line.starts_with(['#', ';', '!', '/']) {
            return Ok(());
        }
        if line.eq_ignore_ascii_case("BEGIN IONS") {
            if block.replace(blank(blocks, 2)).is_some() {
                return Err(Error::Format(format!(
                    "line {number}: the block before has no END IONS"
                )));
            }
            blocks += 1;
            return Ok(());
        }
        if line.eq_ignore_ascii_case("END IONS") {
            return match block.take() {
                Some(raw) if matches!(raw.ms_level, 1 | 2) => output.emit(raw),
                Some(_) => {
                    output.skip();
                    Ok(())
                }
                None => Err(Error::Format(format!("line {number}: END IONS without BEGIN IONS"))),
            };
        }
        // Lines outside a block are settings of the search engine.
        let Some(raw) = &mut block else {
            return Ok(());
        };
        if !line.starts_with(|c: char| c.is_ascii_alphabetic()) {
            return peaks(raw, line, number);
        }
        let Some((key, value)) = line.split_once('=') else {
            return Err(Error::Format(format!("line {number} is neither a field nor a peak")));
        };
        let value = value.trim();
        let is = |name: &str| key.trim().eq_ignore_ascii_case(name);
        if is("PEPMASS") {
            raw.precursor_mz = first_number(value).map_or(0.0, |v| v as f32);
        } else if is("CHARGE") {
            let (charge, sign) = parse_charge(value);
            raw.charge = charge;
            if raw.polarity == 0 {
                raw.polarity = sign;
            }
        } else if is("RTINSECONDS") {
            raw.rt_s = first_number(value).map_or(0.0, |v| v as f32);
        } else if is("SCANS") {
            raw.scan = first_number(value).map_or(raw.scan, |v| v as u32);
        } else if is("MSLEVEL") {
            raw.ms_level = value.parse().unwrap_or(2);
        } else if is("IONMODE") || is("POLARITY") {
            match value.chars().next() {
                Some('p' | 'P' | '+') => raw.polarity = 1,
                Some('n' | 'N' | '-') => raw.polarity = -1,
                _ => {}
            }
        }
        Ok(())
    })?;
    Ok((cut || block.is_some()).then(|| "the file ends inside a block; it is truncated or damaged".to_owned()))
}

/// MS1 and MS2 differ only in that an `S` line of MS2 names a precursor. They
/// give retention times in minutes and no polarity.
pub(super) fn read_msn(input: impl BufRead, output: &mut Output) -> Result<Option<String>> {
    let mut block: Option<RawSpectrum> = None;
    let mut blocks = 0u32;
    // `Z` lines of the current block.
    let mut charges = 0u32;
    let cut = lines(input, |line, number| {
        let mut fields = line.split_ascii_whitespace();
        match fields.next() {
            None | Some("H" | "D") => {}
            Some("S") => {
                if let Some(raw) = block.take() {
                    output.emit(raw)?;
                }
                let scan = fields.next().and_then(|v| v.parse().ok());
                let precursor = fields.nth(1);
                let mut raw = blank(blocks, if precursor.is_some() { 2 } else { 1 });
                raw.scan = scan.unwrap_or(raw.scan);
                raw.precursor_mz = precursor.and_then(first_number).map_or(0.0, |v| v as f32);
                block = Some(raw);
                blocks += 1;
                charges = 0;
            }
            Some("I") => {
                if let Some(raw) = &mut block {
                    match (fields.next(), fields.next()) {
                        (Some("RTime" | "RetTime"), Some(value)) => {
                            raw.rt_s = first_number(value).map_or(0.0, |v| (v * 60.0) as f32);
                        }
                        (Some("InstrumentType"), Some(value)) => raw.ion_trap = value == "ITMS",
                        _ => {}
                    }
                }
            }
            Some("Z") => {
                if let (Some(raw), Some(value)) = (&mut block, fields.next()) {
                    let charge = value.parse().unwrap_or(0);
                    // Differing charge lines: the charge is not known.
                    raw.charge = if charges == 0 || raw.charge == charge {
                        charge
                    } else {
                        0
                    };
                    charges += 1;
                }
            }
            Some(_) => match &mut block {
                Some(raw) => peaks(raw, line, number)?,
                None => return Err(Error::Format(format!("line {number}: peaks before the first spectrum"))),
            },
        }
        Ok(())
    })?;
    match block.take() {
        // Its last peaks are missing.
        Some(_) if cut => Ok(Some("the file ends inside a line; it is truncated".to_owned())),
        Some(raw) => output.emit(raw).map(|()| None),
        None => Err(format_error("the file holds no spectra")),
    }
}
