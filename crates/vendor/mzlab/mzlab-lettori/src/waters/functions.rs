//! `_FUNCTNS.INF`: one 416-byte record per acquisition function (scan time, dwell times, the acquisition range or the 32 slots of channels).

use super::chroms::decimal;
use super::folder::{f32_at, u16_at};
use super::inf::{FunctionExt, Mode};
use mzlab_core::error::Result;
use mzlab_core::readers::Limits;

pub(super) const RECORD: usize = 416;
const SLOTS: usize = 32;

#[derive(Debug, Clone)]
pub(super) struct Function {
    /// 1-based, the `nnn` of `_FUNCnnn.*`.
    pub(super) indice: u32,
    pub(super) kind: u8,
    pub(super) below: u8,
    /// Seconds per scan cycle (`+0x002`).
    pub(super) cycle_s: f32,
    pub(super) tof_depth: u16,
    /// The ion a triple quadrupole isolates in a product ion scan (`+0x018`); another value in the functions of other types.
    set_mass: f32,
    /// Slots of channels: Q1 (`+0xA0`), Q3 (`+0x120`) and dwell time in seconds (`+0x20`); only the slots with Q1 > 0 are channels.
    pub(super) q1: Vec<f32>,
    pub(super) q3: Vec<f32>,
    pub(super) dwell_s: Vec<f32>,
}

impl Function {
    /// Channels of a function of SIR or MRM (the low nibble of the type is 9).
    pub(super) fn mirato(&self) -> bool {
        self.kind & 0x0F == 9
    }

    /// The spectra of a diode array: wavelengths where a mass function has m/z (`uv.rs`).
    pub(super) fn optical(&self) -> bool {
        self.kind & 0x1F == 0x0C
    }

    /// A function whose scans are mass spectra.
    pub(super) fn scanning(&self) -> bool {
        !self.mirato() && !self.optical()
    }

    /// A full or product ion scan of a time of flight (types 16 and 18).
    pub(super) fn flight(&self) -> bool {
        matches!(self.kind & 0x1F, 16 | 18)
    }

    /// Bit 7 of the subtype marks the function of the lock mass (the reference).
    pub(super) fn riferimento(&self) -> bool {
        self.scanning() && self.below & 0x80 != 0
    }

    /// The sign of the ion mode, bits 5 to 9 of the first word: 1 EI-, 2/3 CI, 4/5 FAB, 6/7 thermospray (DART too), 8/9 electrospray, 10/11 atmospheric
    /// pressure, 12/13 laser; the odd ones are negative. 0 is EI+ and also what an unset record holds, so it says nothing.
    pub(super) fn polarity(&self) -> Option<i8> {
        let mode = (u16::from_le_bytes([self.kind, self.below]) >> 5) & 0x1F;
        match mode {
            1..=13 if !self.optical() => Some(if mode.is_multiple_of(2) { 1 } else { -1 }),
            _ => None,
        }
    }

    /// What the type says of a scan of a quadrupole when `_extern.inf` has no title for the function (a triple or single quadrupole writes none):
    /// 0 is a full scan and 11 a full scan of the second quadrupole («MS2 Scan»: the first one passes every ion, so it has no precursor), 6 a product ion
    /// scan, whose precursor stands only in this record. The titles of a TOF run say more than its type.
    pub(super) fn complete(&self, x: &mut FunctionExt) {
        if !x.label.is_empty() || self.riferimento() {
            return;
        }
        match self.kind & 0x1F {
            0 | 11 => x.mode = Mode::Ms,
            6 => {
                x.mode = Mode::Figlie;
                let mass = Some(decimal(self.set_mass)).filter(|m| m.is_finite() && *m > 0.0);
                x.set_mass = x.set_mass.or(mass);
                x.ce = x.ce_msms.or(x.ce);
            }
            _ => {}
        }
    }

    /// Acquisition range of a scanning function.
    pub(super) fn interval(&self) -> Option<(f64, f64)> {
        let (a, b) = (*self.q1.first()?, *self.q3.first()?);
        (a.is_finite() && b.is_finite() && a > 0.0 && b > a).then_some((a as f64, b as f64))
    }

    /// The channels as (Q1, Q3, dwell s), slots with Q1 > 0 in order.
    pub(super) fn channels(&self) -> Vec<(f32, f32, f32)> {
        (0..self.q1.len())
            .filter(|&i| self.q1[i] > 0.0)
            .map(|i| (self.q1[i], self.q3[i], self.dwell_s[i]))
            .collect()
    }
}

/// The record of a time-of-flight function that `_FUNCTNS.INF` no longer gives (`rebuild.rs`): no range, no channels, no ion mode.
pub(super) fn flight(indice: u32, reference: bool) -> Function {
    Function {
        indice,
        kind: 0x12,
        below: if reference { 0x80 } else { 0 },
        cycle_s: 0.0,
        tof_depth: 0,
        set_mass: 0.0,
        q1: vec![0.0; SLOTS],
        q3: vec![0.0; SLOTS],
        dwell_s: vec![0.0; SLOTS],
    }
}

/// The functions of `bytes` (`open` refuses an empty file first); `None` when the size is no multiple of the record (a file cut inside a record).
pub(super) fn read(b: &[u8], limits: &Limits) -> Result<Option<Vec<Function>>> {
    if !b.len().is_multiple_of(RECORD) {
        return Ok(None);
    }
    let n = limits.ok_entries((b.len() / RECORD) as u64)?;
    Ok(Some(
        (0..n)
            .map(|i| {
                let r = &b[i * RECORD..(i + 1) * RECORD];
                let slot = |base: usize| -> Vec<f32> {
                    (0..SLOTS).map(|k| f32_at(r, base + 4 * k)).collect()
                };
                Function {
                    indice: i as u32 + 1,
                    kind: r[0],
                    below: r[1],
                    cycle_s: f32_at(r, 2),
                    tof_depth: u16_at(r, 0x10),
                    set_mass: f32_at(r, 0x18),
                    q1: slot(0xA0),
                    q3: slot(0x120),
                    dwell_s: slot(0x20),
                }
            })
            .collect(),
    ))
}
