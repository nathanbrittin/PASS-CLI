//! The optical controllers whose samples are not plain `f64` traces: the field of a diode array (one spectrum per instant) and the channels of a detector that
//! writes several wavelengths per sample. Both have an index like the MS one (one row per instant: time, range, packet type) after their run header; the layout
//! was read from files of versions 63 and 66 (Accela PDA, UltiMate 3000 and Vanquish DAD) and gives the numbers of the vendor library to the last bit.
use std::io::{Read, Seek};

use super::head::SECOND_MS;
use super::*;

/// Packet types of the index rows.
const FIELD: u32 = 10;
const CHANNELS: u32 = 12;
/// Evenly spaced values: a sampled signal, or the inputs of the A/D converter of the mass spectrometer.
const EVEN: u32 = 13;
/// More values than any run holds (as the matrix of an mzML): a larger claim is a damaged header.
const MAX_VALUES: u64 = 64_000_000;
/// Wavelength channels of one spectrum, and channels per sample of a detector: more is a damaged header.
const MAX_WAVELENGTHS: u32 = 8192;
const MAX_CHANNELS: u32 = 26;

/// Longer than any run (about two months): a later time is a damaged index.
const MAX_MINUTES: f64 = 1e5;

/// What the index and the first packet of a diode-array controller say, without the absorbances ([`RawFileReader::pda_field`]).
#[derive(Debug, Clone, PartialEq)]
pub struct PdaField {
    /// Index of the controller in the file.
    pub controller: usize,
    pub time_min: Vec<f64>,
    /// The total absorbance of each spectrum as the instrument wrote it, in mAU.
    pub total_mau: Vec<f64>,
    pub start_nm: f64,
    pub stop_nm: f64,
    pub step_nm: f64,
    /// Wavelengths of each spectrum.
    pub channels: usize,
    /// Counts per absorbance unit.
    scale: f64,
    /// Address of the first spectrum and bytes from one to the next.
    first: u64,
    stride: u64,
}

/// The rows of a controller's index: sizes by version (the 64-bit offset closes the row from version 64 on).
struct Rows {
    bytes: Vec<u8>,
    size: usize,
    wide: bool,
}

impl Rows {
    fn read<R: Read + Seek>(r: &mut BinaryReader<R>, rh: &RunHeader, n: u64, v: u32) -> Result<Self> {
        let wide = v >= 64;
        let size = if wide { 72 } else { 64 };
        r.seek_to(rh.scan_index_addr)?;
        r.check_count(n, size as u64)?;
        let bytes = r.read_bytes(size * n as usize)?;
        Ok(Self { bytes, size, wide })
    }
    fn rows(&self) -> impl Iterator<Item = &[u8]> {
        self.bytes.chunks_exact(self.size)
    }
    /// The offset of the packet's closing record from the controller's data address.
    fn offset(&self, row: &[u8]) -> u64 {
        if self.wide {
            u64_at(row, 64)
        } else {
            u64::from(u32_at(row, 0))
        }
    }
}

/// The unit in the label of a trace, which can start with the trace's name: the text in the closing brackets (`Pump 1 Pressure (bar)`), else what follows
/// the name (`Pump_Pressure bar`).
pub(super) fn label_unit<'a>(label: &'a str, name: &str) -> &'a str {
    let label = label.trim();
    let after = label.strip_prefix(name);
    let bracket = after
        .unwrap_or(label)
        .strip_suffix(')')
        .and_then(|t| t.rsplit_once('('))
        .map(|(_, unit)| unit);
    // the Eksigent pumps write the unit first and then the code that ends the name: `psi Pc` of `Eksigent NanoLC Flows Pc`
    let before = || {
        let (unit, code) = label.split_once(' ')?;
        let same = name.rsplit_once(' ').is_some_and(|(_, last)| last == code);
        same.then_some(unit)
    };
    bracket.or(after).or_else(before).unwrap_or_default().trim()
}

/// The title and the unit of a value axis (`Pressure (bar)`); `None` when it names no unit in brackets (`volts`).
fn axis_title(axis: &str) -> Option<(&str, &str)> {
    let (title, unit) = axis.trim().strip_suffix(')')?.rsplit_once('(')?;
    let (title, unit) = (title.trim(), unit.trim());
    (!title.is_empty() && !unit.is_empty()).then_some((title, unit))
}

/// The unit in the channel label: [`label_unit`], or the whole label where Chromeleon writes only the unit (`bar`, `counts`).
pub(super) fn channel_unit<'a>(label: &'a str, name: &str) -> &'a str {
    const LONGEST: usize = 8;
    let (unit, bare) = (label_unit(label, name), label.trim());
    let is_unit = bare != name && bare.len() <= LONGEST && !bare.contains(char::is_whitespace);
    if unit.is_empty() && is_unit {
        bare
    } else {
        unit
    }
}

/// The name and the unit of the one detector of a gas chromatograph run by Chrom-Card (a flame ionization detector), which writes no name at all: its value axis
/// is `mVolts` and one more character that was never set.
pub(super) fn unnamed_detector(axis: &str) -> Option<(&'static str, &'static str)> {
    let rest = axis.trim().strip_prefix("mVolts")?;
    (rest.chars().count() <= 1).then_some(("Detector", "mV"))
}

/// A pump clock can step back by a few milliseconds between two samples: the samples in the order of their times.
pub(super) fn in_time_order(times: &mut [f64], values: &mut [f64]) {
    if times.is_sorted() {
        return;
    }
    let mut pairs: Vec<(f64, f64)> = times.iter().copied().zip(values.iter().copied()).collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    for ((t, v), pair) in times.iter_mut().zip(values.iter_mut()).zip(pairs) {
        (*t, *v) = pair;
    }
}

fn u32_at(b: &[u8], at: usize) -> u32 {
    let mut w = [0u8; 4];
    if let Some(s) = b.get(at..at + 4) {
        w.copy_from_slice(s);
    }
    u32::from_le_bytes(w)
}

fn u64_at(b: &[u8], at: usize) -> u64 {
    u64::from(u32_at(b, at)) | (u64::from(u32_at(b, at + 4)) << 32)
}

fn f64_at(b: &[u8], at: usize) -> f64 {
    f64::from_bits(u64_at(b, at))
}

/// The times of the samples of a multi-channel detector. Its index holds the time at which each block of samples was handed over, so those times come in bunches;
/// the samples themselves are spaced by the sampling rate of the index (Hz), the first one interval after the start, as msconvert gives them. A rate that does
/// not cover the run (within 5%) is not used: even spacing between the start and the end, or the index times when the run header has none.
fn channel_times(rows: &Rows, rh: &RunHeader) -> Vec<f64> {
    let times = || rows.rows().map(|b| f64_at(b, 32));
    let n = times().count();
    let (t0, t1) = (rh.sample_info.start_time, rh.sample_info.end_time);
    let span = t1 - t0;
    if n < 2 || !(t0.is_finite() && span.is_finite() && span > 0.0) {
        return times().collect();
    }
    let rate = rows.rows().next().map_or(0.0, |b| f64_at(b, 24));
    let step = 1.0 / (rate * 60.0);
    let even = span / (n - 1) as f64;
    if (step / even - 1.0).abs() <= 0.05 {
        (1..=n).map(|i| t0 + i as f64 * step).collect()
    } else {
        (0..n).map(|i| t0 + i as f64 * even).collect()
    }
}

/// Samples of a controller with data and no scan events; `None` for the MS controller, an empty one or one without an index after its run header.
fn samples(rh: &RunHeader) -> Option<u64> {
    let info = &rh.sample_info;
    (rh.ntrailer == 0
        && info.last_scan_number >= info.first_scan_number
        && rh.data_addr < rh.own_addr
        && rh.scan_index_addr > rh.own_addr)
        .then(|| u64::from(info.last_scan_number) - u64::from(info.first_scan_number) + 1)
}

/// The packet type of the first index row.
fn packet_type<R: Read + Seek>(r: &mut BinaryReader<R>, rh: &RunHeader) -> Result<u32> {
    r.seek_to(rh.scan_index_addr.saturating_add(8))?;
    r.read_u32()
}

const DAMAGED: Error = Error::UnsupportedOperation("optical controller of an unknown layout");

impl RawFileReader {
    /// The diode-array field of the file (the first one with spectra), `None` without one. An error names a field that is there and cannot be read.
    pub fn pda_field<R: Read + Seek>(&self, source: &mut R) -> Result<Option<PdaField>> {
        self.pda_field_in(&mut self.bounded(source))
    }

    pub(super) fn pda_field_in<R: Read + Seek>(&self, r: &mut BinaryReader<R>) -> Result<Option<PdaField>> {
        for (controller, &addr) in self.raw_file_info.preamble.run_header_addrs.iter().enumerate() {
            if addr == 0 || self.unread_header(addr) {
                continue;
            }
            r.seek_to(addr)?;
            let Ok(rh) = RunHeader::read(r, self.version) else {
                continue;
            };
            let Some(n) = samples(&rh).filter(|_| !self.is_ms_run(&rh)) else {
                continue;
            };
            if packet_type(r, &rh).is_ok_and(|t| t == FIELD) {
                return self.field_at(r, controller, &rh, n).map(Some);
            }
        }
        Ok(None)
    }

    /// A packet is `channels` counts (`i32`) and a closing record: range and step in nm at 16, 24 and 32, counts per absorbance unit at 56, channels at 64.
    fn field_at<R: Read + Seek>(
        &self,
        r: &mut BinaryReader<R>,
        controller: usize,
        rh: &RunHeader,
        n: u64,
    ) -> Result<PdaField> {
        let rows = Rows::read(r, rh, n, self.version)?;
        let tail: u64 = if rows.wide { 80 } else { 72 };
        let first = rows.rows().next().map_or(0, |b| rows.offset(b));
        r.seek_to(rh.data_addr.checked_add(first).ok_or(DAMAGED)?)?;
        let close = r.read_bytes(tail as usize)?;
        let (start_nm, stop_nm, step_nm) = (f64_at(&close, 16), f64_at(&close, 24), f64_at(&close, 32));
        let (scale, channels) = (f64_at(&close, 56), u32_at(&close, 64));
        let span = f64::from(channels.saturating_sub(1)) * step_nm;
        let counts = 4 * u64::from(channels);
        let stride = counts + tail;
        let sound = (1..=MAX_WAVELENGTHS).contains(&channels)
            && start_nm > 0.0
            && step_nm > 0.0
            && (stop_nm - start_nm - span).abs() <= 0.5 * step_nm
            && scale.is_finite()
            && scale > 0.0
            && first == counts
            && n.saturating_mul(u64::from(channels)) <= MAX_VALUES
            && rows
                .rows()
                .enumerate()
                .all(|(i, b)| u32_at(b, 8) == FIELD && rows.offset(b) == first + i as u64 * stride);
        if !sound {
            return Err(DAMAGED);
        }
        let per_mau = scale / 1000.0;
        let time_min: Vec<f64> = rows.rows().map(|b| f64_at(b, 32)).collect();
        let total_mau: Vec<f64> = rows.rows().map(|b| f64_at(b, 56) / per_mau).collect();
        if !time_min.iter().chain(&total_mau).all(|x| x.is_finite()) {
            return Err(DAMAGED);
        }
        Ok(PdaField {
            controller,
            time_min,
            total_mau,
            start_nm,
            stop_nm,
            step_nm,
            channels: channels as usize,
            scale,
            first: rh.data_addr,
            stride,
        })
    }

    /// The absorbances of `field` in mAU, one spectrum after the other (`channels` values each).
    pub fn pda_matrix<R: Read + Seek>(&self, source: &mut R, field: &PdaField) -> Result<Vec<f32>> {
        let mut r = self.bounded(source);
        let n = field.time_min.len();
        r.seek_to(field.first)?;
        r.check_count(n as u64, field.stride)?;
        let per_mau = field.scale / 1000.0;
        let mut out = Vec::with_capacity(n * field.channels);
        let mut packet = vec![0u8; field.stride as usize];
        for _ in 0..n {
            r.read_bytes_into(&mut packet)?;
            out.extend(
                packet
                    .chunks_exact(4)
                    .take(field.channels)
                    .map(|b| (f64::from(u32_at(b, 0) as i32) / per_mau) as f32),
            );
        }
        Ok(out)
    }

    /// The channels of a controller that writes several per sample (`f64`, one after the other), one trace each. A UV detector writes millionths of an absorbance
    /// unit: traces in mAU named `UV channel A`, `B`... as the instrument method letters them. The A/D converter of the mass spectrometer writes the volts of its
    /// inputs, named `Analog Input 1`, `2`... as the scan trailer does. A pump that writes the same layout titles its value axis `Pressure (bar)`: its channel is
    /// `Pump Pressure 1`, in that unit, and a channel it never wrote (zero in every sample) is left out. Empty when the controller is neither.
    pub(super) fn many_channels<R: Read + Seek>(
        &self,
        r: &mut BinaryReader<R>,
        controller: usize,
        addr: u64,
    ) -> Result<Vec<AnalogTrace>> {
        r.seek_to(addr)?;
        let rh = RunHeader::read(r, self.version)?;
        let at = r.position();
        let Some(n) = samples(&rh).filter(|_| !self.is_ms_run(&rh)) else {
            return Ok(Vec::new());
        };
        // the index row counts the channels after the packet type: of a detector, then of an A/D converter
        let kind = packet_type(r, &rh).unwrap_or(0);
        let volts = kind == EVEN;
        if !volts && kind != CHANNELS {
            return Ok(Vec::new());
        }
        let (detector, inputs) = (r.read_u32()?, r.read_u32()?);
        let per_sample = if volts { inputs } else { detector };
        let stride = 8 * u64::from(per_sample);
        // one channel per sample is a plain trace (`analog_trace`), and the Dionex ones write their time after the value
        if !(2..=MAX_CHANNELS).contains(&per_sample)
            || n.saturating_mul(u64::from(per_sample)) > MAX_VALUES
            || rh.data_addr.checked_add(n * stride) != Some(rh.own_addr)
        {
            return Ok(Vec::new());
        }
        let strings = read_inst_id_strings(r, at, 9);
        let text = |i: usize| strings.get(i).map(|t| t.trim().to_string()).unwrap_or_default();
        // the inputs are read at each scan: their index has the true, uneven times
        let indexed = volts.then(|| self.sample_times(r, &rh, n)).flatten();
        let time_min = match indexed {
            Some(t) => t,
            None => channel_times(&Rows::read(r, &rh, n, self.version)?, &rh),
        };
        if !time_min.iter().all(|t| t.is_finite()) {
            return Err(DAMAGED);
        }
        r.seek_to(rh.data_addr)?;
        r.check_count(n, stride)?;
        let data = r.read_bytes((n * stride) as usize)?;
        let axis = text(7);
        let titled = axis_title(&axis).filter(|_| volts);
        let (unit, per_unit) = match titled {
            Some((_, unit)) => (unit, 1.0),
            None if volts => ("V", 1.0),
            None => ("mAU", 1000.0),
        };
        let name = |c: usize| {
            if let Some((title, _)) = titled {
                let pump = if title == "Pressure" { "Pump " } else { "" };
                format!("{pump}{title} {}", c + 1)
            } else if volts {
                format!("Analog Input {}", c + 1)
            } else {
                format!("UV channel {}", char::from(b'A' + c as u8))
            }
        };
        Ok((0..per_sample as usize)
            .map(|c| AnalogTrace {
                controller,
                name: name(c),
                unit: unit.into(),
                driver: text(1),
                model: text(2),
                serial: text(3),
                time_min: time_min.clone(),
                values: data
                    .chunks_exact(stride as usize)
                    .map(|b| f64_at(b, 8 * c) / per_unit)
                    .collect(),
            })
            .filter(|t| titled.is_none() || t.values.iter().any(|v| *v != 0.0))
            .collect())
    }

    /// The samples of a plain trace whose index rows stand for one sample or more, each a value and its time: the Eksigent nanoLC pumps put the first three in one
    /// row, so the run holds more samples than the run header counts. `None` unless the rows follow one another up to the last sample and the time of each row is
    /// the one of its first sample.
    pub(super) fn block_samples<R: Read + Seek>(&self, r: &mut BinaryReader<R>, rh: &RunHeader, n: u64) -> Option<u64> {
        samples(rh)?;
        let len = rh.own_addr - rh.data_addr;
        if len % 16 != 0 || len / 16 <= n || len / 8 > MAX_VALUES {
            return None;
        }
        let rows = Rows::read(r, rh, n, self.version).ok()?;
        r.seek_to(rh.data_addr).ok()?;
        r.check_count(len, 1).ok()?;
        let data = r.read_bytes(len as usize).ok()?;
        let mut next = 0;
        for row in rows.rows() {
            let sample = data.get(usize::try_from(next).ok()?..)?;
            if rows.offset(row) != next || sample.len() < 16 || f64_at(sample, 8).to_bits() != f64_at(row, 32).to_bits()
            {
                return None;
            }
            next += 16 * u64::from(u32_at(row, 12));
        }
        (next == len).then_some(len / 16)
    }

    /// The time of each sample of a plain trace, from the controller's index: a device that writes a value when something happens (an autosampler) has uneven
    /// times, and some pumps leave the times of the run header at zero. `None` without an index, or when its times are not in order (a damaged or cut one).
    pub(super) fn sample_times<R: Read + Seek>(
        &self,
        r: &mut BinaryReader<R>,
        rh: &RunHeader,
        n: u64,
    ) -> Option<Vec<f64>> {
        samples(rh)?;
        let rows = Rows::read(r, rh, n, self.version).ok()?;
        let times: Vec<f64> = rows.rows().map(|b| f64_at(b, 32)).collect();
        let (first, last) = (*times.first()?, *times.last()?);
        let sound = times.is_sorted() && first >= 0.0 && last <= MAX_MINUTES && (last > first || n == 1);
        sound.then_some(times)
    }

    /// Whether the index of the controller at `addr` can be reached; `Ok` for one that has none (the MS controller, an empty one).
    pub(super) fn optical_index<R: Read + Seek>(&self, r: &mut BinaryReader<R>, addr: u64) -> Result<()> {
        r.seek_to(addr)?;
        let rh = RunHeader::read(r, self.version)?;
        if samples(&rh).is_some() && !self.is_ms_run(&rh) {
            packet_type(r, &rh)?;
        }
        Ok(())
    }

    /// Controllers whose run header the open could not read (a second MS controller, left unread by choice, is not one).
    pub fn unread_controllers(&self) -> usize {
        self.warnings
            .iter()
            .filter(|w| matches!(w, Warning::Skipped { stage: "RunHeader", detail, .. } if detail != SECOND_MS))
            .count()
    }

    /// Whether `rh` is the run header of the scans this reader opened.
    pub(super) fn is_ms_run(&self, rh: &RunHeader) -> bool {
        self.num_scans > 0 && (rh.ntrailer > 0 || rh.data_addr == self.data_addr)
    }

    /// Whether the open already said that the run header at `addr` cannot be read.
    pub(super) fn unread_header(&self, addr: u64) -> bool {
        self.warnings
            .iter()
            .any(|w| matches!(w, Warning::Skipped { stage: "RunHeader", offset, .. } if *offset == addr))
    }
}
