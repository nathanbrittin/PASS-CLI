//! The detectors of a ChemStation run, in files beside its mass spectra: the UV spectra of a diode array (`dad1.uv`) and one trace for each signal of a detector
//! (`dad1A.ch`, `FID1A.ch`). Layouts and what was seen of them: `docs/agenti/agilent-detectors.md`. Numbers are big-endian in the head and in the traces,
//! little-endian in the UV records.

use crate::mzml::{ChromKind, Chromatogram};
use crate::wiff::dad::DadData;

/// Where the points of a trace begin, and the UV records.
const CH_DATA: usize = 0x1800;
const UV_DATA: usize = 0x1000;
/// The factor of the UV values in version 131.
const UV_FACTOR: usize = 0xC0D;
/// Where the UV records of version 31 begin.
const UV_DATA_31: usize = 0x200;
/// The head of a UV record: its kind (67 for differences, 70 for the values themselves as `f64`), its length, the time (ms), the first and last wavelength and the step (twentieths of nm), 8 bytes of settings.
const UV_HEAD: usize = 22;
const UV_KIND: u16 = 67;
const UV_KIND_PLAIN: u16 = 70;
const UV_VERSIONS: [&[u8]; 2] = [b"31", b"131"];

#[path = "detector_ch.rs"]
mod ch;
use ch::{places, signal};

fn at<const N: usize>(b: &[u8], from: usize) -> Option<[u8; N]> {
    b.get(from..)?.first_chunk().copied()
}

fn f64_at(b: &[u8], from: usize) -> Option<f64> {
    at(b, from)
        .map(f64::from_be_bytes)
        .filter(|v| v.is_finite())
}

/// The factor of the counts; a head without a usable one is not a file of these.
fn scale(b: &[u8], from: usize) -> Option<f64> {
    f64_at(b, from).filter(|v| *v != 0.0)
}

/// The file is one of a detector, of a version that is read.
pub(super) fn known(head: &[u8]) -> bool {
    let v = version(head);
    UV_VERSIONS.contains(&v) || ch::VERSIONS.contains(&v)
}

/// The UV spectra of OpenLab: a record of values holds them divided by the factor of the head twice.
pub(super) fn scale_twice(mut b: Vec<u8>) -> Vec<u8> {
    let plain = at(&b, UV_DATA).map(u16::from_le_bytes) == Some(UV_KIND_PLAIN);
    if let Some(factor) = scale(&b, UV_FACTOR).filter(|_| plain && version(&b) == b"131") {
        b[UV_FACTOR..UV_FACTOR + 8].copy_from_slice(&(factor * factor).to_be_bytes());
    }
    b
}

/// The channel a file of these says it is of (`DAD1A`).
pub(super) fn channel(b: &[u8]) -> Option<String> {
    let says = places(b).says_of(b);
    let name = says.split(',').next()?.trim();
    let plain = name.len() <= 12 && name.bytes().all(|c| c.is_ascii_alphanumeric());
    (plain && !name.is_empty()).then(|| name.to_string())
}

pub(super) fn is_detector(name: &str) -> bool {
    let ext = name.rsplit_once('.').map_or("", |(_, e)| e);
    !name.starts_with('.')
        && ["uv", "ch", "it"]
            .iter()
            .any(|e| ext.eq_ignore_ascii_case(e))
}

/// The version a file begins with, as a text after its length.
fn version(b: &[u8]) -> &[u8] {
    let n = b.first().map_or(0, |n| usize::from(*n));
    b.get(1..1 + n).unwrap_or(&[])
}

/// The spectra of a diode array: the times and the total of each, and the head of the matrix, which is decoded again when asked.
#[derive(Debug, Clone)]
pub(crate) struct Uv {
    bytes: std::sync::Arc<Vec<u8>>,
    /// Where its records begin, and their kind.
    data: usize,
    kind: u16,
    scale: f64,
    /// First, last wavelength and step in twentieths of nm.
    axis: [u16; 3],
    time: Vec<f64>,
    total: Vec<f64>,
    /// Spectra the head declares and the file does not give.
    pub(super) lost: usize,
}

/// The absorbances of a record in counts, added to `out`: each value is the difference from the one before, or -32768 and the value itself in 4 bytes.
fn uv_row(mut b: &[u8], channels: usize, scale: f64, out: &mut Vec<f32>) -> Option<f64> {
    let (mut v, mut sum) = (0i32, 0i64);
    for _ in 0..channels {
        let d = i16::from_le_bytes(at(b, 0)?);
        b = &b[2..];
        if d == i16::MIN {
            v = i32::from_le_bytes(at(b, 0)?);
            b = &b[4..];
        } else {
            v = v.wrapping_add(i32::from(d));
        }
        sum += i64::from(v);
        out.push((f64::from(v) * scale) as f32);
    }
    b.is_empty().then_some(sum as f64 * scale)
}

/// The same of a record of values.
fn plain_row(b: &[u8], channels: usize, scale: f64, out: &mut Vec<f32>) -> Option<f64> {
    let (values, rest) = b.as_chunks::<8>();
    let values = values.iter().map(|v| f64::from_le_bytes(*v) * scale);
    let from = out.len();
    out.extend(values.clone().map(|v| v as f32));
    let read = out[from..].iter().all(|v| v.is_finite());
    (rest.is_empty() && out.len() - from == channels && read).then(|| values.sum())
}

impl Uv {
    /// `None` when the file is not of the version known, or has no spectrum that reads.
    pub(super) fn read(bytes: std::sync::Arc<Vec<u8>>) -> Option<Uv> {
        let b = bytes.as_slice();
        let (data, factor) = match version(b) {
            b"31" => (UV_DATA_31, 0x13E),
            b"131" => (UV_DATA, UV_FACTOR),
            _ => return None,
        };
        let (declared, scale) = (u32::from_be_bytes(at(b, 0x116)?), scale(b, factor)?);
        let head = b.get(data..)?;
        let word = |k| at(head, k).map(u16::from_le_bytes);
        let axis = [word(8)?, word(10)?, word(12)?];
        let kind = word(0).filter(|k| [UV_KIND, UV_KIND_PLAIN].contains(k))?;
        if axis[2] == 0 || axis[1] < axis[0] || axis[0] == 0 {
            return None;
        }
        let mut uv = Uv {
            bytes: bytes.clone(),
            data,
            kind,
            scale,
            axis,
            time: Vec::new(),
            total: Vec::new(),
            lost: 0,
        };
        (uv.time, uv.total, _) = uv.rows(false);
        uv.lost = (declared as usize).saturating_sub(uv.time.len());
        (!uv.time.is_empty()).then_some(uv)
    }

    fn channels(&self) -> usize {
        usize::from((self.axis[1] - self.axis[0]) / self.axis[2]) + 1
    }

    /// The times (min), the totals and, when `keep`, the matrix. A record that does not decode, or on other wavelengths, is left out; the first that is no
    /// record at all (the table of the times, the end of a cut file) ends the walk.
    fn rows(&self, keep: bool) -> (Vec<f64>, Vec<f64>, Vec<f32>) {
        let (mut time, mut total, mut matrix) = (Vec::new(), Vec::new(), Vec::new());
        let n = self.channels();
        let mut rest = self.bytes.get(self.data..).unwrap_or(&[]);
        while let Some(head) = rest.first_chunk::<UV_HEAD>() {
            let word = |k: usize| u16::from_le_bytes([head[k], head[k + 1]]);
            let len = usize::from(word(2));
            if word(0) != self.kind || len < UV_HEAD || len > rest.len() {
                break;
            }
            let (record, after) = rest.split_at(len);
            rest = after;
            let start = if keep { matrix.len() } else { 0 };
            matrix.truncate(start);
            let same = [word(8), word(10), word(12)] == self.axis;
            let row = if self.kind == UV_KIND {
                uv_row
            } else {
                plain_row
            };
            let sum = row(&record[UV_HEAD..], n, self.scale, &mut matrix).filter(|_| same);
            match sum {
                Some(sum) => {
                    let ms = u32::from_le_bytes([head[4], head[5], head[6], head[7]]);
                    time.push(f64::from(ms) / 60000.0);
                    total.push(sum);
                }
                None => matrix.truncate(start),
            }
        }
        (time, total, matrix)
    }

    pub(super) fn trace(&self) -> Chromatogram {
        chromatogram(
            "DAD TWC".into(),
            "mAU".into(),
            self.time.clone(),
            self.total.clone(),
        )
    }

    #[cfg(any(not(target_family = "wasm"), feature = "uv-out", feature = "mappa-dad"))]
    pub(super) fn matrix(&self) -> DadData {
        let (time_min, twc_mau, matrix_mau) = self.rows(true);
        let nm = |k: usize| (f64::from(self.axis[0]) + k as f64 * f64::from(self.axis[2])) / 20.0;
        let ends = time_min.first().zip(time_min.last());
        DadData {
            duration_min: ends.map_or(0.0, |(a, b)| b - a),
            time_min,
            twc_mau,
            wavelengths_nm: (0..self.channels()).map(nm).collect(),
            wl_start_nm: nm(0),
            wl_stop_nm: nm(self.channels() - 1),
            wl_step_nm: f64::from(self.axis[2]) / 20.0,
            matrix_mau,
        }
    }
}

fn chromatogram(id: String, unit: String, time: Vec<f64>, intensity: Vec<f64>) -> Chromatogram {
    Chromatogram {
        index: 0,
        id,
        kind: if unit == "mAU" {
            ChromKind::Pda
        } else {
            ChromKind::Analog
        },
        q1: None,
        q3: None,
        unit,
        time,
        intensity,
    }
}

/// What the detector files of a folder give.
#[derive(Default)]
pub(super) struct Found {
    pub(super) uv: Option<Uv>,
    pub(super) traces: Vec<Chromatogram>,
    pub(super) notes: Vec<String>,
    /// The files read, no longer listed as not decoded.
    pub(super) files: Vec<String>,
    /// How many files of a known layout do not read whole.
    pub(super) damaged: usize,
}

/// Reads `files` (name, bytes), in order: the total of the diode array comes first, then the traces by name.
pub(super) fn read(files: &[(String, std::sync::Arc<Vec<u8>>)]) -> Found {
    let mut found = Found::default();
    for (name, bytes) in files {
        let is_uv = name.to_ascii_lowercase().ends_with(".uv");
        let known: &[&[u8]] = if is_uv { &UV_VERSIONS } else { &ch::VERSIONS };
        let v = version(bytes);
        let note = if !v.is_empty() && !known.contains(&v) {
            // a layout never seen, or no file of a detector: said in the document, and nothing of it counts as damaged
            let v = String::from_utf8_lossy(v.get(..8).unwrap_or(v));
            Some(format!("version {v} of the file is not known"))
        } else {
            let note = if is_uv {
                found.take_uv(name, bytes)
            } else {
                found.take_signal(name, bytes)
            };
            found.damaged += usize::from(note.is_some());
            note
        };
        found
            .notes
            .extend(note.map(|text| format!("{name}: {text}")));
    }
    found
}

impl Found {
    fn take_uv(&mut self, name: &str, bytes: &std::sync::Arc<Vec<u8>>) -> Option<String> {
        let uv = Uv::read(bytes.clone()).filter(|_| self.uv.is_none());
        let Some(uv) = uv else {
            return Some("its spectra are not read".into());
        };
        let n = uv.time.len();
        let note = (uv.lost > 0).then(|| format!("{n} of {} UV spectra read", n + uv.lost));
        self.traces.insert(0, uv.trace());
        self.uv = Some(uv);
        self.files.push(name.into());
        note
    }

    fn take_signal(&mut self, name: &str, bytes: &[u8]) -> Option<String> {
        match signal(name, bytes) {
            Ok((t, note)) => {
                self.traces.push(t);
                self.files.push(name.into());
                note
            }
            Err(e) => Some(e),
        }
    }
}

impl super::AgilentD {
    /// The detector files of a ChemStation run: their traces, the UV spectra, and the names of the ones not read.
    pub(crate) fn with_detectors(mut self, files: &[(String, std::sync::Arc<Vec<u8>>)]) -> Self {
        use sha1::{Digest as _, Sha1};
        let found = read(files);
        // a run without mass spectra: nothing else tells of it
        let told = found.files.first().filter(|_| self.records.is_empty());
        if let Some((name, b)) = files.iter().find(|(n, _)| Some(n) == told) {
            let p = places(b);
            let said = p.run.map(|(what, from)| (what, p.text(b, from)));
            let said = said.into_iter().filter(|(_, value)| !value.is_empty());
            self.metadata
                .extend(said.map(|(what, value)| super::meta::Item {
                    origin: name.clone(),
                    name: what.into(),
                    value,
                }));
        }
        for (name, b) in files {
            let sha: String = (Sha1::digest(b.as_slice()).iter())
                .map(|x| format!("{x:02x}"))
                .collect();
            self.file_sha1.push((name.clone(), sha));
            if !found.files.contains(name) {
                self.metadata.push(super::meta::Item {
                    origin: name.clone(),
                    name: "undecoded bytes".into(),
                    value: b.len().to_string(),
                });
            }
        }
        self.uv = found.uv;
        self.detectors_lost = found.damaged;
        let small = self.traces.len();
        for t in found.traces {
            // a MassHunter GC writes the same trace in `AcqData` too: that one stays, with the unit only the `.ch` has
            let known = self.traces[..small].iter_mut();
            match known.into_iter().find(|h| same_points(h, &t)) {
                Some(h) => h.unit = t.unit,
                None => self.traces.push(t),
            }
        }
        self.notes.extend(found.notes);
        self
    }
}

/// The same points, as far as the 4 bytes of a value in `AcqData` tell.
fn same_points(a: &Chromatogram, b: &Chromatogram) -> bool {
    let near = |(x, y): (&f64, &f64)| (x - y).abs() <= 1e-6 * x.abs().max(y.abs());
    a.time.len() == b.time.len()
        && a.time.iter().zip(&b.time).all(near)
        && a.intensity.iter().zip(&b.intensity).all(near)
}

#[cfg(test)]
#[path = "detector_tests.rs"]
mod tests;
