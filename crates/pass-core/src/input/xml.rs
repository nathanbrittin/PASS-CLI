//! mzXML and mzData, the XML formats that preceded mzML.

use super::{inflate, numbers, Output};
use crate::{Error, RawSpectrum, Result};
use quick_xml::{
    events::{BytesStart, Event},
    Reader,
};
use std::{io::BufRead, str::FromStr};

/// Calls `open` at the start of each element, `close` at its end, with the text
/// it holds directly. Returns why the input ran out, unless the root element
/// was closed.
fn walk<R: BufRead, S>(
    input: R,
    state: &mut S,
    open: impl Fn(&mut S, &BytesStart) -> Result<()>,
    close: impl Fn(&mut S, &[u8], &[u8]) -> Result<()>,
) -> Result<Option<String>> {
    let cut = || Some("the file ends early; it is truncated or damaged".to_owned());
    let mut reader = Reader::from_reader(input);
    // An empty element is reported as a start and an end.
    reader.config_mut().expand_empty_elements = true;
    let mut buffer = Vec::new();
    let mut text = Vec::new();
    let mut depth = 0u32;
    let mut rooted = false;
    loop {
        buffer.clear();
        let event = match reader.read_event_into(&mut buffer) {
            Ok(event) => event,
            // A syntax error is the input ending inside a tag, comment or the like.
            Err(quick_xml::Error::Syntax(_)) => return Ok(cut()),
            Err(e) => return Err(Error::Format(format!("the XML is damaged ({e})"))),
        };
        match event {
            Event::Start(element) => {
                depth += 1;
                text.clear();
                open(state, &element)?;
            }
            Event::Text(part) => text.extend_from_slice(&part),
            Event::End(element) => {
                close(state, element.local_name().as_ref(), text.trim_ascii())?;
                text.clear();
                // The parser rejects an end tag without its start.
                depth -= 1;
                rooted |= depth == 0;
            }
            Event::Eof => break,
            _ => {}
        }
    }
    Ok(if rooted && depth == 0 { None } else { cut() })
}

fn attribute(element: &BytesStart, name: &str) -> Option<String> {
    let value = element.try_get_attribute(name).ok().flatten()?.value;
    let value = String::from_utf8_lossy(&value);
    Some(match quick_xml::escape::unescape(&value) {
        Ok(plain) => plain.into_owned(),
        Err(_) => value.into_owned(),
    })
}

fn parsed<T: FromStr>(element: &BytesStart, name: &str) -> Option<T> {
    attribute(element, name)?.trim().parse().ok()
}

fn number<T: FromStr>(text: &[u8]) -> Option<T> {
    std::str::from_utf8(text).ok()?.trim().parse().ok()
}

fn polarity(value: &str) -> i8 {
    match value.trim().chars().next() {
        Some('+' | 'p' | 'P') => 1,
        Some('-' | 'n' | 'N') => -1,
        _ => 0,
    }
}

/// A spectrum before its values are read.
fn blank(index: u32, scan: u32) -> RawSpectrum {
    RawSpectrum {
        index,
        scan,
        ms_level: 1,
        tic: f32::NAN,
        bpi: f32::NAN,
        ..Default::default()
    }
}

/// Numbers of 32 or 64 bits from base64, possibly zlib-compressed.
fn decode(text: &[u8], precision: u32, big_endian: bool, zlib: bool) -> std::result::Result<Vec<f64>, String> {
    let bytes = base64_simd::forgiving_decode_to_vec(text).map_err(|_| "a binary array is not valid base64")?;
    let bytes = if zlib && !bytes.is_empty() {
        inflate(&bytes)?
    } else {
        bytes
    };
    match (precision, big_endian) {
        (32, true) => numbers(&bytes, |b| f64::from(f32::from_be_bytes(b))),
        (32, false) => numbers(&bytes, |b| f64::from(f32::from_le_bytes(b))),
        (64, true) => numbers(&bytes, f64::from_be_bytes),
        (64, false) => numbers(&bytes, f64::from_le_bytes),
        _ => Err("a binary array has a missing or unsupported number type".to_owned()),
    }
}

/// Seconds of an `xs:duration` such as `PT2M3.5S`.
fn duration(value: &str) -> Option<f64> {
    let mut seconds = 0.0;
    let mut digits = String::new();
    for c in value.trim().strip_prefix('P')?.chars() {
        let unit = match c {
            '0'..='9' | '.' => {
                digits.push(c);
                continue;
            }
            'T' => continue,
            'D' => 86_400.0,
            'H' => 3600.0,
            'M' => 60.0,
            'S' => 1.0,
            _ => return None,
        };
        seconds += unit * digits.parse::<f64>().ok()?;
        digits.clear();
    }
    digits.is_empty().then_some(seconds)
}

struct MzxmlScan {
    raw: RawSpectrum,
    peaks_count: Option<usize>,
    window: Option<f64>,
    precision: u32,
    zlib: bool,
    big_endian: bool,
}

struct Mzxml<'a, 'b> {
    output: &'a mut Output<'b>,
    /// The scan whose peaks have not been read yet. Scans may nest, but each
    /// one's peaks precede its children.
    scan: Option<MzxmlScan>,
    scans: u32,
    /// `dataProcessing centroided`, for scans that do not say.
    centroided: Option<bool>,
    /// `msInstrumentID` of the configuration being read, and of the first one.
    instrument: u32,
    first_instrument: Option<u32>,
    /// Configurations with an ion trap as analyser.
    traps: Vec<u32>,
}

impl Mzxml<'_, '_> {
    fn open(&mut self, element: &BytesStart) -> Result<()> {
        match element.local_name().as_ref() {
            b"msInstrument" => {
                self.instrument = parsed(element, "msInstrumentID").unwrap_or(1);
                self.first_instrument.get_or_insert(self.instrument);
            }
            b"msModel" => {
                let model = attribute(element, "value").unwrap_or_default();
                let model = model.trim();
                if self.output.instrument.is_none() && !model.is_empty() && !model.eq_ignore_ascii_case("unknown") {
                    self.output.instrument = Some(model.to_owned());
                }
            }
            b"msMassAnalyzer" => {
                let analyser = attribute(element, "value").unwrap_or_default().to_ascii_lowercase();
                if analyser.contains("ion trap") || analyser.contains("iontrap") || analyser == "itms" {
                    self.traps.push(self.instrument);
                }
            }
            b"dataProcessing" => {
                if let Some(value) = attribute(element, "centroided") {
                    self.centroided = Some(value == "1" || value == "true");
                }
            }
            b"scan" => self.start_scan(element)?,
            b"precursorMz" => {
                if let Some(scan) = &mut self.scan {
                    scan.raw.charge = parsed(element, "precursorCharge").unwrap_or(0);
                    scan.window = parsed(element, "windowWideness");
                }
            }
            b"peaks" => {
                if let Some(scan) = &mut self.scan {
                    scan.precision = parsed(element, "precision").unwrap_or(32);
                    scan.big_endian = attribute(element, "byteOrder").is_none_or(|order| order == "network");
                    match attribute(element, "compressionType").as_deref() {
                        None | Some("none") => {}
                        Some("zlib") => scan.zlib = true,
                        Some(other) => {
                            return Err(Error::Format(format!("unsupported peak compression ({other})")));
                        }
                    }
                    let order = attribute(element, "contentType").or_else(|| attribute(element, "pairOrder"));
                    if let Some(order) = order.filter(|order| order != "m/z-int") {
                        return Err(Error::Format(format!("unsupported peak contents ({order})")));
                    }
                }
            }
            _ => {}
        }
        Ok(())
    }

    fn start_scan(&mut self, element: &BytesStart) -> Result<()> {
        // A parent scan without peaks ends where its first child starts.
        self.flush()?;
        let index = self.scans;
        self.scans += 1;
        let level = parsed(element, "msLevel").unwrap_or(1u8);
        let mut raw = blank(index, parsed(element, "num").unwrap_or(index + 1));
        raw.ms_level = level;
        raw.profile = match attribute(element, "centroided") {
            Some(value) => value == "0" || value == "false",
            None => self.centroided == Some(false),
        };
        if let Some(value) = attribute(element, "retentionTime") {
            raw.rt_s = duration(&value)
                .ok_or_else(|| Error::Format(format!("scan {}: unreadable retention time", raw.scan)))?
                as f32;
        }
        raw.polarity = attribute(element, "polarity").map_or(0, |value| polarity(&value));
        let filter = attribute(element, "filterLine").unwrap_or_default();
        let configuration = parsed(element, "msInstrumentID").or(self.first_instrument);
        raw.ion_trap = if filter.contains("ITMS") {
            true
        } else if filter.contains("FTMS") {
            false
        } else {
            configuration.is_some_and(|id| self.traps.contains(&id))
        };
        raw.tic = parsed(element, "totIonCurrent")
            .filter(|v: &f32| v.is_finite())
            .unwrap_or(f32::NAN);
        raw.bpi = parsed(element, "basePeakIntensity")
            .filter(|v: &f32| v.is_finite())
            .unwrap_or(f32::NAN);
        self.scan = Some(MzxmlScan {
            raw,
            peaks_count: parsed(element, "peaksCount"),
            window: None,
            precision: 32,
            zlib: false,
            big_endian: true,
        });
        Ok(())
    }

    fn close(&mut self, name: &[u8], text: &[u8]) -> Result<()> {
        match name {
            b"precursorMz" => {
                if let Some(scan) = &mut self.scan {
                    let mz: f64 = number(text)
                        .ok_or_else(|| Error::Format(format!("scan {}: unreadable precursor m/z", scan.raw.scan)))?;
                    scan.raw.precursor_mz = mz as f32;
                    scan.raw.isolation = scan
                        .window
                        .filter(|width| *width > 0.0 && *width < 2.0 * mz)
                        .map(|width| [(mz - width / 2.0) as f32, (mz + width / 2.0) as f32]);
                }
            }
            b"peaks" => {
                if let Some(mut scan) = self.scan.take() {
                    let fail = |reason: &str| Error::Format(format!("scan {}: {reason}", scan.raw.scan));
                    let values = decode(text, scan.precision, scan.big_endian, scan.zlib).map_err(|e| fail(&e))?;
                    // Some converters write one pair of zeros for a scan without peaks.
                    let none = scan.peaks_count == Some(0) && values.iter().all(|&v| v == 0.0);
                    if !none {
                        if values.len() % 2 != 0 || scan.peaks_count.is_some_and(|n| n != values.len() / 2) {
                            return Err(fail("the peak list does not have the declared number of peaks"));
                        }
                        (scan.raw.mz, scan.raw.intensity) =
                            values.as_chunks::<2>().0.iter().map(|&[mz, i]| (mz, i as f32)).unzip();
                    }
                    self.finish(scan.raw)?;
                }
            }
            b"scan" => self.flush()?,
            _ => {}
        }
        Ok(())
    }

    /// A scan that had no peak list.
    fn flush(&mut self) -> Result<()> {
        match self.scan.take() {
            Some(scan) => self.finish(scan.raw),
            None => Ok(()),
        }
    }

    fn finish(&mut self, raw: RawSpectrum) -> Result<()> {
        if matches!(raw.ms_level, 1 | 2) {
            self.output.emit(raw)
        } else {
            self.output.skip();
            Ok(())
        }
    }
}

pub(super) fn read_mzxml(input: impl BufRead, output: &mut Output) -> Result<Option<String>> {
    let mut state = Mzxml {
        output,
        scan: None,
        scans: 0,
        centroided: None,
        instrument: 1,
        first_instrument: None,
        traps: Vec::new(),
    };
    walk(input, &mut state, Mzxml::open, Mzxml::close)
}

#[derive(Clone, Copy, PartialEq)]
enum Array {
    Mz,
    Intensity,
    Other,
}

struct Mzdata<'a, 'b> {
    output: &'a mut Output<'b>,
    raw: Option<RawSpectrum>,
    /// `spectrumList count`.
    declared: Option<u32>,
    found: u32,
    array: Array,
    precision: u32,
    big_endian: bool,
    length: Option<usize>,
    /// The last analyser listed is an ion trap.
    ion_trap: bool,
}

impl Mzdata<'_, '_> {
    fn open(&mut self, element: &BytesStart) -> Result<()> {
        match element.local_name().as_ref() {
            b"spectrumList" => self.declared = parsed(element, "count"),
            b"analyzer" => self.ion_trap = false,
            b"spectrum" => {
                let index = self.found;
                self.found += 1;
                let mut raw = blank(index, parsed(element, "id").unwrap_or(index + 1));
                raw.ion_trap = self.ion_trap;
                self.raw = Some(raw);
            }
            b"acqSpecification" => {
                if let Some(raw) = &mut self.raw {
                    raw.profile = attribute(element, "spectrumType").is_some_and(|t| t == "continuous");
                }
            }
            b"spectrumInstrument" => {
                if let Some(raw) = &mut self.raw {
                    raw.ms_level = parsed(element, "msLevel").unwrap_or(1);
                }
            }
            b"cvParam" | b"userParam" => self.parameter(element),
            b"mzArrayBinary" => self.array = Array::Mz,
            b"intenArrayBinary" => self.array = Array::Intensity,
            b"data" => {
                self.precision = parsed(element, "precision").unwrap_or(0);
                self.big_endian = attribute(element, "endian").is_some_and(|e| e == "big");
                self.length = parsed(element, "length");
            }
            _ => {}
        }
        Ok(())
    }

    /// Terms are matched by accession, or by name where a writer gives none.
    fn parameter(&mut self, element: &BytesStart) {
        let name = attribute(element, "name").unwrap_or_default();
        let accession = attribute(element, "accession").unwrap_or_default();
        let value = attribute(element, "value").unwrap_or_default();
        let is = |term: &str, id: &str| name == term || accession == id;
        let real = || value.trim().parse::<f64>().ok().filter(|v| v.is_finite());
        if is("AnalyzerType", "PSI:1000010") {
            self.ion_trap = value.replace(' ', "").to_ascii_lowercase().contains("iontrap");
            return;
        }
        let Some(raw) = &mut self.raw else {
            return;
        };
        if is("Polarity", "PSI:1000037") {
            raw.polarity = polarity(&value);
        } else if is("TimeInMinutes", "PSI:1000038") {
            raw.rt_s = real().map_or(raw.rt_s, |v| (v * 60.0) as f32);
        } else if is("TimeInSeconds", "PSI:1000039") {
            raw.rt_s = real().map_or(raw.rt_s, |v| v as f32);
        } else if is("MassToChargeRatio", "PSI:1000040") {
            // The first precursor listed, where there are several.
            if raw.precursor_mz == 0.0 {
                raw.precursor_mz = real().map_or(0.0, |v| v as f32);
            }
        } else if is("ChargeState", "PSI:1000041") {
            raw.charge = value.trim().trim_end_matches(['+', '-']).parse().unwrap_or(0);
        } else if name == "totIonCurrent" {
            raw.tic = real().map_or(f32::NAN, |v| v as f32);
        } else if name == "basePeakIntensity" {
            raw.bpi = real().map_or(f32::NAN, |v| v as f32);
        }
    }

    fn close(&mut self, name: &[u8], text: &[u8]) -> Result<()> {
        match name {
            b"instrumentName" => {
                let instrument = String::from_utf8_lossy(text);
                if !instrument.is_empty() {
                    self.output.instrument = Some(instrument.into_owned());
                }
            }
            b"mzArrayBinary" | b"intenArrayBinary" => self.array = Array::Other,
            b"data" if self.array != Array::Other => {
                if let Some(raw) = &mut self.raw {
                    let fail = |reason: &str| Error::Format(format!("spectrum {}: {reason}", raw.scan));
                    let values = decode(text, self.precision, self.big_endian, false).map_err(|e| fail(&e))?;
                    if self.length.is_some_and(|n| n != values.len()) {
                        return Err(fail("a binary array does not have the declared length"));
                    }
                    if self.array == Array::Mz {
                        raw.mz = values;
                    } else {
                        raw.intensity = values.into_iter().map(|v| v as f32).collect();
                    }
                }
            }
            b"spectrum" => {
                if let Some(raw) = self.raw.take() {
                    if matches!(raw.ms_level, 1 | 2) {
                        self.output.emit(raw)?;
                    } else {
                        self.output.skip();
                    }
                }
            }
            _ => {}
        }
        Ok(())
    }
}

pub(super) fn read_mzdata(input: impl BufRead, output: &mut Output) -> Result<Option<String>> {
    let mut state = Mzdata {
        output,
        raw: None,
        declared: None,
        found: 0,
        array: Array::Other,
        precision: 0,
        big_endian: false,
        length: None,
        ion_trap: false,
    };
    let cut = walk(input, &mut state, Mzdata::open, Mzdata::close)?;
    match state.declared {
        Some(n) if cut.is_none() && n != state.found => Err(Error::Format(format!(
            "the file is truncated or damaged: the spectrum list declares {n} spectra but {} could be read",
            state.found
        ))),
        _ => Ok(cut),
    }
}
