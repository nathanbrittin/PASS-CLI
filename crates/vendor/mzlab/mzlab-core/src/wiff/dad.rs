//! Optical DAD / PDA detector streams (`SampleSubtree/SampleN/Devices/Device_K/DAD/`) and real-time device analog logs (`Channel`, `DevRealTimeHeader`, `DevData`),
//! plus high-resolution TOF / SCIEX OS sample streams (`Wiff2SampleInfo`, `DDERealTimeData`, `TDCInfo`, `TDCStatistics`, `TOFCalibrationData`, `Itc`, and `.wiff.scan`
//! `0xffffffff` TDC blocks). Spec: `docs/agenti/wiff-full-spec.md`.

use super::span;
pub use super::tof_tokens::{decode_old_tof_block, decode_tof_block};
use crate::mzml::{ChromKind, Chromatogram};
use crate::ole::Ole;

pub(super) fn u8_at(b: &[u8], at: usize) -> Option<u8> {
    b.get(at).copied()
}

pub(super) fn u16_at(b: &[u8], at: usize) -> Option<u16> {
    Some(u16::from_le_bytes(b.get(at..at + 2)?.try_into().ok()?))
}

pub(super) fn u32_at(b: &[u8], at: usize) -> Option<u32> {
    Some(u32::from_le_bytes(b.get(at..at + 4)?.try_into().ok()?))
}

fn f32_at(b: &[u8], at: usize) -> Option<f32> {
    u32_at(b, at).map(f32::from_bits).filter(|v| v.is_finite())
}

fn f64_at(b: &[u8], at: usize) -> Option<f64> {
    let v = f64::from_le_bytes(b.get(at..at + 8)?.try_into().ok()?);
    v.is_finite().then_some(v)
}

/// Complete 3D optical DAD / PDA dataset of one sample (`DADSampleHeader`, `DADIdx`, `DADRealTimeData`).
#[derive(Debug, Clone, PartialEq)]
pub struct DadData {
    pub time_min: Vec<f64>,
    pub twc_mau: Vec<f64>,
    pub wavelengths_nm: Vec<f64>,
    pub wl_start_nm: f64,
    pub wl_stop_nm: f64,
    pub wl_step_nm: f64,
    pub duration_min: f64,
    /// Row-major 2D absorbance matrix in $\text{mAU}$ ($N_t \times N_\lambda$ elements).
    pub matrix_mau: Vec<f32>,
}

impl DadData {
    pub fn read(ole: &Ole, sample: u32) -> Option<DadData> {
        read_dad(ole, sample)
    }
    pub fn points(&self) -> usize {
        self.time_min.len()
    }
    pub fn channels(&self) -> usize {
        self.wavelengths_nm.len()
    }
    pub fn spectrum_at(&self, t_idx: usize) -> Option<&[f32]> {
        let n_ch = self.channels();
        let start = t_idx.checked_mul(n_ch)?;
        self.matrix_mau.get(start..start + n_ch)
    }
    /// The absorbance of each point summed over the wavelengths: the total trace of a file that states none.
    pub fn row_sums(&self) -> Vec<f64> {
        let sum = |row: &[f32]| row.iter().map(|&v| f64::from(v)).sum();
        let rows = self.matrix_mau.chunks_exact(self.channels().max(1));
        rows.map(sum).collect()
    }
    pub fn twc_chromatogram(&self, index: usize) -> Chromatogram {
        Chromatogram {
            index,
            id: "DAD TWC".into(),
            kind: ChromKind::Pda,
            q1: None,
            q3: None,
            unit: "mAU".into(),
            time: self.time_min.clone(),
            intensity: self.twc_mau.clone(),
        }
    }
    pub fn wavelength_chromatogram(
        &self,
        nm: f64,
        bandwidth_nm: Option<f64>,
        index: usize,
    ) -> Option<Chromatogram> {
        dad_wl_chrom(self, nm, bandwidth_nm, index)
    }
    #[cfg(feature = "mappa-dad")]
    pub fn to_map_json(&self) -> String {
        super::dad_map::dad_to_map_json(self)
    }
}

fn header_path(ole: &Ole, sample: u32) -> Option<String> {
    let prefix = format!("SampleSubtree/Sample{sample}/Devices/");
    ole.paths_list()
        .find(|p| p.starts_with(&prefix) && p.ends_with("/DAD/DADSampleHeader"))
        .map(str::to_string)
}

/// The sample has a DAD storage (nothing of it is read).
pub(super) fn present(ole: &Ole, sample: u32) -> bool {
    header_path(ole, sample).is_some()
}

fn read_dad(ole: &Ole, sample: u32) -> Option<DadData> {
    let h_path = header_path(ole, sample)?;
    let h = ole.read(&h_path)?;
    let (mut n_pts, n_ch) = (
        usize::try_from(u32_at(&h, 34)?).ok()?,
        usize::try_from(u32_at(&h, 38)?).ok()?,
    );
    let (dur, wl0, wl1, step) = (
        f64::from(f32_at(&h, 46)?),
        f64::from(f32_at(&h, 50)?),
        f64::from(f32_at(&h, 54)?),
        f64::from(f32_at(&h, 58)?),
    );
    let expected_span = (0..n_ch).last().map(|last| last as f64 * step)?;
    if n_pts == 0 || step <= 0.0 || ((wl1 - wl0) - expected_span).abs() > 0.5 * step {
        return None;
    }
    let idx = ole.read(&h_path.replace("DADSampleHeader", "DADIdx"))?;
    let rtd_path = h_path.replace("DADSampleHeader", "DADRealTimeData");
    let rtd = ole.read(&rtd_path)?;
    if ole.is_lost(&rtd_path) {
        // a copy cut short keeps the rows it holds; its last sector may be written in part
        let held = rtd.iter().rposition(|&b| b != 0)? + 1;
        let rows = held.saturating_sub(32) / n_ch.checked_mul(4)?;
        n_pts = Some(rows.min(n_pts)).filter(|&n| n > 0)?;
    }
    if idx.len() < span(32, 8, n_pts)? {
        return None;
    }
    let (mut time_min, mut twc_mau) = (Vec::with_capacity(n_pts), Vec::with_capacity(n_pts));
    for i in 0..n_pts {
        time_min.push(f64::from(f32_at(&idx, 32 + 8 * i)?));
        twc_mau.push(f64::from(f32_at(&idx, 36 + 8 * i)?));
    }
    let total = n_pts.checked_mul(n_ch)?;
    let raw = rtd.get(32..span(32, 4, total)?)?;
    let mut matrix_mau = Vec::with_capacity(total);
    for c in raw.chunks_exact(4) {
        if let Ok(arr) = c.try_into() {
            matrix_mau.push(f32::from_le_bytes(arr));
        }
    }
    let wavelengths_nm = (0..n_ch).map(|j| wl0 + j as f64 * step).collect();
    Some(DadData {
        time_min,
        twc_mau,
        wavelengths_nm,
        wl_start_nm: wl0,
        wl_stop_nm: wl1,
        wl_step_nm: step,
        duration_min: dur,
        matrix_mau,
    })
}

fn dad_wl_chrom(
    dad: &DadData,
    nm: f64,
    bandwidth_nm: Option<f64>,
    index: usize,
) -> Option<Chromatogram> {
    let n_ch = dad.channels();
    if n_ch == 0 {
        return None;
    }
    let half = bandwidth_nm
        .unwrap_or(0.0)
        .max(0.0)
        .max(0.5 * dad.wl_step_nm)
        * 0.5;
    let cols: Vec<usize> = if bandwidth_nm.is_some_and(|b| b > 0.0) {
        dad.wavelengths_nm
            .iter()
            .enumerate()
            .filter(|&(_, &w)| (w - nm).abs() <= half + 1e-6)
            .map(|(j, _)| j)
            .collect()
    } else {
        let best = dad
            .wavelengths_nm
            .iter()
            .enumerate()
            .map(|(j, &w)| (j, w, (w - nm).abs()))
            .filter(|x| x.2 <= 0.5 * dad.wl_step_nm + 1e-6)
            .min_by(|a, b| a.2.total_cmp(&b.2).then(a.1.total_cmp(&b.1)))
            .map(|x| x.0)?;
        vec![best]
    };
    if cols.is_empty() {
        return None;
    }
    let inv = 1.0 / cols.len() as f64;
    let intensity = (0..dad.points())
        .map(|i| {
            let row = dad
                .matrix_mau
                .get(i * n_ch..(i + 1) * n_ch)
                .unwrap_or_default();
            cols.iter()
                .filter_map(|&j| row.get(j))
                .map(|&v| f64::from(v))
                .sum::<f64>()
                * inv
        })
        .collect();
    Some(Chromatogram {
        index,
        id: format!("DAD {nm} nm"),
        kind: ChromKind::Pda,
        q1: None,
        q3: None,
        unit: "mAU".into(),
        time: dad.time_min.clone(),
        intensity,
    })
}

/// Real-time auxiliary device channel (pressure, flow rate, oven temperature) from `Devices/Device_K/{Channel, DevRealTimeHeader, DevData}`.
#[derive(Debug, Clone, PartialEq)]
pub struct DeviceChannel {
    pub device_index: u32,
    pub channel_index: u16,
    pub name: String,
    pub unit: String,
    /// Seconds between two points (the reciprocal of the rate the channel header gives).
    pub step_s: f64,
    pub scale_min: f32,
    pub scale_max: f32,
    pub time_min: Vec<f64>,
    pub values: Vec<f64>,
}

/// Reads all real-time auxiliary device channels (`Column Pressure`, `Pump A Flowrate`, `Oven: Temperature`, etc.) of `sample`.
pub fn device_channels(ole: &Ole, sample: u32) -> Vec<DeviceChannel> {
    let mut out = Vec::new();
    for dev in 0..8u32 {
        let base = format!("SampleSubtree/Sample{sample}/Devices/Device_{dev}/");
        let Some(ch) = ole.read(&format!("{base}Channel")) else {
            continue;
        };
        let Some(n_ch) = u16_at(&ch, 36).map(usize::from).filter(|&n| n > 0) else {
            continue;
        };
        let mut metas = Vec::with_capacity(n_ch);
        let mut p = 38usize;
        for _ in 0..n_ch {
            let Some(nlen) = u16_at(&ch, p + 4).map(usize::from) else {
                break;
            };
            let Some(name_slice) = ch.get(p + 6..p + 6 + nlen) else {
                break;
            };
            let name = utf16_str(name_slice);
            p += 6 + nlen;
            let Some(ulen) = u16_at(&ch, p).map(usize::from) else {
                break;
            };
            let Some(unit_slice) = ch.get(p + 2..p + 2 + ulen) else {
                break;
            };
            let unit = utf16_str(unit_slice).trim_matches(['(', ')']).to_string();
            p += 2 + ulen;
            if p + 22 > ch.len() {
                break;
            }
            // the f64 of the channel header is the sampling rate in Hz (2.0 = one point every 0.5 s, 1.0 = every second): ProteoWizard's times agree on every deposit with device traces
            let Some(dt_s) = f64_at(&ch, p)
                .filter(|r| r.is_finite() && *r > 0.0)
                .map(|r| 1.0 / r)
            else {
                break;
            };
            let idx = u16_at(&ch, p + 8).unwrap_or(0);
            let smin = f32_at(&ch, p + 10).unwrap_or(0.0);
            let smax = f32_at(&ch, p + 14).unwrap_or(0.0);
            p += 22;
            metas.push((idx, name, unit, dt_s, smin, smax));
        }
        if metas.len() != n_ch {
            continue;
        }
        let total = ole
            .read(&format!("{base}DevRealTimeHeader"))
            .and_then(|h| u32_at(&h, 32))
            .and_then(|v| usize::try_from(v).ok())
            .unwrap_or(0);
        let data = ole.read(&format!("{base}DevData")).unwrap_or_default();
        let n_pts = if total >= n_ch && span(32, 8, total).is_some_and(|n| data.len() >= n) {
            total / n_ch
        } else {
            0
        };
        for (c, (idx, name, unit, dt_s, scale_min, scale_max)) in metas.into_iter().enumerate() {
            let mut time_min = Vec::with_capacity(n_pts);
            let mut values = Vec::with_capacity(n_pts);
            for k in 0..n_pts {
                if let Some(v) = f64_at(&data, 32 + 8 * (k * n_ch + c)) {
                    time_min.push((k as f64 * dt_s) / 60.0);
                    values.push(v);
                }
            }
            out.push(DeviceChannel {
                device_index: dev,
                channel_index: idx,
                name,
                unit,
                step_s: dt_s,
                scale_min,
                scale_max,
                time_min,
                values,
            });
        }
    }
    out
}

fn utf16_str(b: &[u8]) -> String {
    let u: Vec<u16> = b
        .chunks_exact(2)
        .filter_map(|c| Some(u16::from_le_bytes(c.try_into().ok()?)))
        .collect();
    String::from_utf16_lossy(&u)
        .trim_end_matches('\0')
        .to_string()
}

/// One 32-byte IDA/DDA dynamic precursor selection entry from `SampleSubtree/SampleN/DDERealTimeData`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DdeEntry {
    pub cycle: usize,
    pub experiment: usize,
    /// Dynamically triggered precursor $m/z$ (`0.0` when the dependent slot was not triggered).
    pub precursor_mz: f64,
    /// Triggered MS1 survey peak apex intensity (counts) on SCIEX OS / TripleTOF.
    pub precursor_intensity: f64,
    pub charge_state: u16,
    pub flags: u16,
    /// Charge an enhanced resolution scan gave to the precursor (QTRAP, `candidate_charge`); `None` when the run holds none.
    pub charge: Option<u16>,
}

/// The charge of the precursor of the `DDERealTimeData` row at `at`. An Analyst QTRAP numbers from 1 every ion its survey proposed: the row names one at +8,
/// and `DDERealTimeDataEx` (`ex`) lists them all after 32 bytes, 76 each: number (u32), m/z (f64), time (u32, ms), charge (u16, 0 not known).
fn candidate_charge(b: &[u8], at: usize, ex: &[u8]) -> Option<u16> {
    let n = u32_at(b, at + 8).filter(|n| *n > 0)?;
    let row = ex.get(32..)?.chunks_exact(76).nth(n as usize - 1)?;
    let ion = f64_at(row, 4)?;
    let slot = f64_at(b, at)?;
    #[expect(
        clippy::cast_possible_truncation,
        reason = "QTRAP 6500 slots can store the survey mass rounded to binary32"
    )]
    let rounded = f64::from(ion as f32);
    let same =
        u32_at(row, 0)? == n && slot.is_finite() && slot > 0.0 && (slot == ion || slot == rounded);
    u16_at(row, 16).filter(|z| same && *z > 0)
}

/// Reads `SampleSubtree/SampleN/DDERealTimeData` (32 bytes per dependent scan slot `cycle * (n_exp - 1) + (exp - 1)`).
pub fn dde_records(ole: &Ole, sample: u32, n_exp: usize) -> Vec<DdeEntry> {
    let Some(b) = ole.read(&format!("SampleSubtree/Sample{sample}/DDERealTimeData")) else {
        return Vec::new();
    };
    let dep = n_exp.saturating_sub(1);
    if dep == 0 || b.len() < 32 {
        return Vec::new();
    }
    let ex = ole
        .read(&format!("SampleSubtree/Sample{sample}/DDERealTimeDataEx"))
        .unwrap_or_default();
    let n = (b.len() - 32) / 32;
    (0..n)
        .map(|k| {
            let at = 32 + 32 * k;
            DdeEntry {
                cycle: k / dep,
                experiment: (k % dep) + 1,
                precursor_mz: f64_at(&b, at).unwrap_or(0.0),
                precursor_intensity: f64_at(&b, at + 16).unwrap_or(0.0),
                charge_state: u16_at(&b, at + 24).unwrap_or(0),
                flags: u16_at(&b, at + 26).unwrap_or(0),
                charge: candidate_charge(&b, at, &ex),
            }
        })
        .collect()
}

/// `Wiff2SampleInfo` (`WiffNSampleInfo`, 126 bytes): links `.wiff` sample `N` to its SCIEX OS `.wiff2` acquisition GUID and timestamp ID.
#[derive(Debug, Clone, PartialEq)]
pub struct Wiff2SampleInfo {
    pub sample_number: u32,
    pub sample_guid: [u8; 16],
    pub link_id: String,
    pub batch_guid: [u8; 16],
}

pub fn wiff2_sample_info(ole: &Ole, sample: u32) -> Option<Wiff2SampleInfo> {
    let prefix = format!("SampleSubtree/Sample{sample}/");
    let path = ole
        .paths_list()
        .find(|p| p.starts_with(&prefix) && p.ends_with("SampleInfo"))?;
    let b = ole.read(path)?;
    if b.len() < 126 {
        return None;
    }
    let sample_number = u32_at(&b, 32)?;
    let sample_guid: [u8; 16] = b.get(36..52)?.try_into().ok()?;
    let len = usize::from(u16_at(&b, 52)?).min(56);
    let link_id = String::from_utf8_lossy(b.get(54..54 + len)?).to_string();
    let batch_guid: [u8; 16] = b.get(110..126)?.try_into().ok()?;
    Some(Wiff2SampleInfo {
        sample_number,
        sample_guid,
        link_id,
        batch_guid,
    })
}

/// High-resolution TOF calibration and TDC metadata (`TDCInfo`, `TOFCalibrationData`, `Itc`, `TDCStatistics`).
#[derive(Debug, Clone, PartialEq)]
pub struct TofSampleData {
    /// TDC tick period in nanoseconds, as `TDCInfo` states it: `0.025` ns on ZenoTOF and TripleTOF 6600 files, `0.0251` on a TripleTOF 5600 (1 / 38.4 GHz on older SCIEX OS runs).
    pub tdc_bin_time_ns: f64,
    pub initial_a: f64,
    pub initial_t0: f64,
    /// Per-scan `(cal_a, cal_t0, flags)` from `TOFCalibrationData`.
    pub scan_calibration: Vec<(f64, f64, u32)>,
    /// Per-scan Ion Transmission Control (`Itc`) scaling factor.
    pub itc: Vec<f64>,
    /// Number of 20-byte records in `TDCStatistics`.
    pub tdc_statistics_count: usize,
}

/// The tick of the first QSTAR files, which do not state it: the resolution of their time-to-digital converter.
const OLD_TICK_NS: f64 = 0.625;

impl TofSampleData {
    pub fn read(ole: &Ole, sample: u32) -> Option<TofSampleData> {
        let base = format!("SampleSubtree/Sample{sample}/");
        let tdc_bin_time_ns = match ole.read(&format!("{base}TDCInfo")) {
            Some(tdc) => f64_at(&tdc, 32)?,
            None if ole.long_heads() => OLD_TICK_NS,
            None => return None,
        };
        let cal = ole.read(&format!("{base}TOFCalibrationData"))?;
        let (initial_a, initial_t0, n_scans) = (
            f64_at(&cal, 32)?,
            f64_at(&cal, 40)?,
            usize::try_from(u32_at(&cal, 52)?).ok()?,
        );
        if cal.len() < span(56, 20, n_scans)? {
            return None;
        }
        let scan_calibration = (0..n_scans)
            .map(|i| {
                // a row of a scan never acquired is not finite: kept, so that the index stays the scan's
                let (at, f) = (56 + 20 * i, |v: Option<f64>| v.unwrap_or(f64::NAN));
                let (a, t0) = (f(f64_at(&cal, at)), f(f64_at(&cal, at + 8)));
                (a, t0, u32_at(&cal, at + 16).unwrap_or(0))
            })
            .collect();
        let itc = ole
            .read(&format!("{base}Itc"))
            .map(|b| {
                (0..b.len().saturating_sub(32) / 8)
                    .filter_map(|i| f64_at(&b, 32 + 8 * i))
                    .collect()
            })
            .unwrap_or_default();
        let tdc_statistics_count = ole
            .read(&format!("{base}TDCStatistics"))
            .and_then(|b| u32_at(&b, 32))
            .and_then(|v| usize::try_from(v).ok())
            .unwrap_or(0);
        Some(TofSampleData {
            tdc_bin_time_ns,
            initial_a,
            initial_t0,
            scan_calibration,
            itc,
            tdc_statistics_count,
        })
    }

    /// The `(a, t0)` that scan `scan_idx` is read with: its own row, or the calibration of the run when the stream keeps no row at all (QSTAR, which has
    /// one calibration for the whole run). With rows, a scan that has none, or one that is not finite, gives `None`: never a guess.
    pub fn calibration_of(&self, scan_idx: usize) -> Option<(f64, f64)> {
        let (a, t0) = if self.scan_calibration.is_empty() {
            (self.initial_a, self.initial_t0)
        } else {
            let &(a, t0, _) = self.scan_calibration.get(scan_idx)?;
            (a, t0)
        };
        (a.is_finite() && t0.is_finite() && a > 0.0).then_some((a, t0))
    }

    /// Converts a TDC tick index `bin` into $m/z$ using scan `scan_idx`'s `(a, t0)` calibration: $m/z = ((\text{bin} \times \Delta t_{\text{TDC}} - t_0) \times a)^2$; a bin before `t0` has no m/z (0.0).
    pub fn bin_to_mz(&self, scan_idx: usize, bin: u32) -> f64 {
        let (a, t0) = self
            .scan_calibration
            .get(scan_idx)
            .map_or((self.initial_a, self.initial_t0), |&(a, t0, _)| (a, t0));
        let root = (f64::from(bin) * self.tdc_bin_time_ns - t0) * a;
        root.max(0.0) * root.max(0.0)
    }
}

/// Ticks per bin of experiment `experiment` (0-based) of `sample`: the u32 at +56 of its `ExperimentHeaderEx` (4, 8, 6 and 80 seen: a method setting,
/// never a constant); `None` when the stream is missing or holds 0. Found by fitting ProteoWizard's m/z (`docs/agenti/wiff-tof-check.md`).
pub fn tof_bin_step(ole: &Ole, sample: u32, experiment: usize) -> Option<u32> {
    let m = super::method_no(ole, sample);
    let base = format!("MethodSubtree/Method{m}/");
    let exp = crate::methodinfo::periods::folder(ole, &base, experiment);
    u32_at(&ole.read(&format!("{exp}ExperimentHeaderEx"))?, 56).filter(|&v| v > 0)
}

#[cfg(test)]
#[path = "dad_tests.rs"]
mod tests;
