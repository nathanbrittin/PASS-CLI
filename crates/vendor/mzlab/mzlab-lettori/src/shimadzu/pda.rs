//! The UV matrix of a photodiode array detector (`PDA 3D Raw Data`): one block per spectrum, its values coded as differences. Written from the files
//! themselves (docs/agenti/shimadzu.md). The file proves the decoding: `Max Plot` holds the maximum of every spectrum, coded the same way, so a
//! spectrum whose maximum is another is damaged and left out, and `CheckSum` the sum of the whole stream, which tells a change that no maximum shows.

use mzlab_core::error::Result;
use mzlab_core::mzml::Chromatogram;
use mzlab_core::ole::Ole;
use mzlab_core::readers::{Limits, Losses};
use mzlab_core::wiff::dad::DadData;

use super::meta::Meta;

const STORAGE: &str = "PDA 3D Raw Data";
/// The first bytes of a block, and the bytes of its head.
const MARK: u32 = 0x4352;
const HEAD: usize = 24;
/// A byte among the coded values that is a mark of the detector, not a value: as a code it would be a step above 2^33 counts.
const FLAG: u8 = 0x82;
/// mAU of one count: the axis of `3D Data Item` counts in uAU.
const MAU: f64 = 1e-3;
/// Where `Status` names its unit.
const UNIT: usize = 36;
/// Where `CheckSum` holds the sum of `3D Raw Data` and its length.
const SUM: usize = 48;
const SUM_LEN: usize = 56;

pub(super) fn u32_at(b: &[u8], a: usize) -> Option<u32> {
    Some(u32::from_le_bytes(b.get(a..a + 4)?.try_into().ok()?))
}

fn u16_at(b: &[u8], a: usize) -> Option<usize> {
    let v: [u8; 2] = b.get(a..a + 2)?.try_into().ok()?;
    Some(usize::from(u16::from_le_bytes(v)))
}

/// The bytes of the block at `at` as its head declares them, inside the stream or not; `None` where no block starts.
pub(super) fn length(b: &[u8], at: usize) -> Option<usize> {
    let n = u32_at(b, at + 12)? as usize;
    (u32_at(b, at)? == MARK && n >= HEAD).then_some(n)
}

/// The values of the whole block `b` into `out`: runs between two equal lengths, each value a difference from the one before it in its run. The high
/// half of its first byte says how many bytes it takes (`n / 2 + 1`) and, when odd, that it is negative; the rest is big-endian two's complement.
/// A byte 0x82 is a mark of the detector, not a value. A damaged block leaves in `out` the runs before the damage.
pub(super) fn values(b: &[u8], out: &mut Vec<i64>) -> Option<()> {
    out.clear();
    let n = u32_at(b, 8)? as usize;
    let mut at = HEAD;
    while at < b.len() {
        let len = u16_at(b, at)?;
        let run = b.get(at + 2..at + 2 + len)?;
        if u16_at(b, at + 2 + len)? != len {
            return None;
        }
        at += len + 4;
        let kept = out.len();
        if run_of(run, n, out).is_none() {
            out.truncate(kept);
            return None;
        }
    }
    (out.len() == n).then_some(())
}

/// The values of a run, added to `out`, which holds `n` at most.
fn run_of(mut run: &[u8], n: usize, out: &mut Vec<i64>) -> Option<()> {
    let mut v = 0i64;
    while let Some(&first) = run.first() {
        if first == FLAG {
            run = &run[1..];
            continue;
        }
        let code = first >> 4;
        let (bytes, rest) = run.split_at_checked(usize::from(code / 2) + 1)?;
        let low = bytes[1..]
            .iter()
            .fold(i64::from(first & 15), |a, &x| a << 8 | i64::from(x));
        let span = 1i64 << (8 * bytes.len() - 4);
        v = v.checked_add(if code % 2 == 1 { low - span } else { low })?;
        if out.len() == n {
            return None;
        }
        out.push(v);
        run = rest;
    }
    Some(())
}

/// The sum of the little-endian words of `b`, a last odd byte alone, in 16 bits.
pub(super) fn sum(b: &[u8]) -> u32 {
    let words = b.chunks(2).map(|c| match *c {
        [a, b] => u32::from(u16::from_le_bytes([a, b])),
        _ => u32::from(c[0]),
    });
    words.fold(0u32, u32::wrapping_add) & 0xffff
}

/// Whether the stream is not the one `check` was made of; a file that says nothing of it is not blamed.
fn altered(raw: &[u8], check: &[u8]) -> bool {
    let said = u32_at(check, SUM).zip(u32_at(check, SUM_LEN));
    said.is_some_and(|(s, n)| n as usize != raw.len() || s != sum(raw))
}

/// The matrix of the detector and the spectra of it that cannot be read.
pub(super) struct Pda {
    pub(super) data: DadData,
    lost: usize,
    /// The stream is not what its sum says, though every spectrum could be read.
    altered: bool,
}

impl Pda {
    /// The detector of `ole`; what of it cannot be read goes into the warnings of `meta`. `None` for a file without one.
    pub(super) fn read(ole: &Ole, meta: &mut Meta, limits: &Limits) -> Result<Option<Pda>> {
        let get = |n: &str| ole.read(&format!("{STORAGE}/{n}")).unwrap_or_default();
        let raw = get("3D Raw Data");
        if raw.is_empty() {
            return Ok(None);
        }
        let (status, waves) = (get("Status"), get("Wavelength Table"));
        let Some(shape) = Shape::of(&status, &waves) else {
            meta.warnings
                .push(format!("{STORAGE} ({} bytes)", raw.len()));
            return Ok(None);
        };
        let cells = (shape.scans as u64).saturating_mul(shape.waves.len() as u64);
        // a value takes at least one byte: a count that the stream cannot hold is not reserved
        limits.fits(cells.min(raw.len() as u64).saturating_mul(4))?;
        let mut read = shape.matrix(&raw, &get("Max Plot"));
        if read.lost > 0 {
            meta.warnings.push(format!(
                "{} of {} UV spectra not decoded",
                read.lost, shape.scans
            ));
        } else if altered(&raw, &get("CheckSum")) {
            read.altered = true;
            meta.warnings
                .push("the UV spectra do not agree with the checksum of the file".into());
        }
        Ok((!read.data.time_min.is_empty()).then_some(read))
    }

    /// The trace of the detector: the sum of each spectrum.
    pub(super) fn trace(&self, index: usize) -> Chromatogram {
        self.data.twc_chromatogram(index)
    }
}

/// `l` with what the detector lost: its trace is then a damaged one, or one past the end of a copy cut short.
pub(super) fn told(l: Losses, uv: Option<&Pda>, cut: bool) -> Losses {
    if uv.is_none_or(|p| p.lost == 0 && !p.altered) {
        l
    } else if cut {
        l.with_cut_end(true)
    } else {
        l.with_damaged_total(0, 1)
    }
}

/// What the other streams say of the matrix.
struct Shape {
    scans: usize,
    /// First time and interval, ms.
    start: f64,
    step: f64,
    waves: Vec<f64>,
}

impl Shape {
    /// `None` when a stream is short, the wavelengths do not rise or the unit is another.
    fn of(status: &[u8], table: &[u8]) -> Option<Shape> {
        let u = |k: usize| u32_at(status, 4 * k);
        let n = u32_at(table, 0)? as usize;
        let waves: Vec<f64> = table
            .get(4..n.checked_mul(4)?.checked_add(4)?)?
            .chunks_exact(4)
            .filter_map(|c| Some(f64::from(u32_at(c, 0)?) / 100.0))
            .collect();
        let known = status.get(UNIT..UNIT + 4)? == b"mAU\0" && u(6)? > 0;
        let rising = !waves.is_empty() && waves.windows(2).all(|w| w[0] < w[1]);
        (known && rising).then_some(Shape {
            scans: u(1)? as usize,
            start: f64::from(u(4)?),
            step: f64::from(u(6)?),
            waves,
        })
    }

    /// The spectra of `raw`, one after the other: a damaged one is left out and its place in time is kept; the ones after a lost head are lost too.
    fn matrix(&self, raw: &[u8], plot: &[u8]) -> Pda {
        let (mut row, mut tops) = (Vec::new(), Vec::new());
        let whole = length(plot, 0).and_then(|n| values(plot.get(..n)?, &mut tops));
        // without the maxima of all the spectra there is nothing to check them against
        let checked = whole.is_some() && tops.len() == self.scans;
        let (mut time_min, mut twc_mau, mut matrix_mau) = (Vec::new(), Vec::new(), Vec::new());
        let mut at = 0;
        for k in 0..self.scans {
            let Some(len) = length(raw, at) else { break };
            let block = at.checked_add(len).and_then(|end| raw.get(at..end));
            let Some(block) = block else { break };
            at += len;
            let good = values(block, &mut row).is_some()
                && row.len() == self.waves.len()
                && (!checked || row.iter().max() == tops.get(k));
            if good {
                time_min.push((self.start + self.step * k as f64) / 60_000.0);
                twc_mau.push(row.iter().sum::<i64>() as f64 * MAU);
                matrix_mau.extend(row.iter().map(|&v| (v as f64 * MAU) as f32));
            }
        }
        let (start, stop) = (self.waves[0], self.waves[self.waves.len() - 1]);
        Pda {
            lost: self.scans - time_min.len(),
            altered: false,
            data: DadData {
                wl_start_nm: start,
                wl_stop_nm: stop,
                wl_step_nm: (stop - start) / (self.waves.len().max(2) - 1) as f64,
                duration_min: time_min.last().copied().unwrap_or(0.0),
                wavelengths_nm: self.waves.clone(),
                time_min,
                twc_mau,
                matrix_mau,
            },
        }
    }
}
