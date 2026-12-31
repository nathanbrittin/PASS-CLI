//! The spectra of the diode array of a MassHunter run: `AcqData/DAD1.sd` says when each was taken and where its values are in `DAD1.sp`.
//! The values are read when the matrix is asked for: of an open run only the times and the totals stay in memory. Layout: `docs/agenti/agilent-detectors.md`.

use crate::idxread::ReadAt;
use crate::mzml::{ChromKind, Chromatogram};
#[cfg(any(not(target_family = "wasm"), feature = "uv-out", feature = "mappa-dad"))]
use crate::{error::Result, wiff::dad::DadData, window::Windowed};

/// The head of an `.sd`, up to its first record, and the length of a record.
const HEAD: usize = 164;
const RECORD: usize = 80;
/// The end of the head: evenly spaced wavelengths, then `f64` values with a factor of 1. The only layout seen; another one is not decoded.
const LAYOUT: [u8; 64] = [
    1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 1, 0, 0, 0, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0xf0,
    0x3f, 6, 0, 0, 0, 3, 0, 0, 0, 2, 0, 0, 0, 10, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0xf0, 0x3f, 6, 0, 0,
    0, 2, 0, 0, 0,
];
/// Before the values of a spectrum in the `.sp`: its first wavelength and the step.
const VALUES: usize = 16;

fn at<const N: usize>(b: &[u8], from: usize) -> Option<[u8; N]> {
    b.get(from..)?.first_chunk().copied()
}

fn u32_at(b: &[u8], from: usize) -> Option<usize> {
    at(b, from).map(|v| u32::from_le_bytes(v) as usize)
}

fn f64_at(b: &[u8], from: usize) -> Option<f64> {
    (at(b, from).map(f64::from_le_bytes)).filter(|v| v.is_finite())
}

/// The wavelengths of a spectrum: the first and the step (nm), and how many.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Axis {
    first: f64,
    step: f64,
    points: usize,
}

/// One spectrum: its time (min), the total of its values (mAU) and where they begin.
struct Row {
    time: f64,
    total: f64,
    at: u64,
}

pub(super) struct Spectra {
    rows: Vec<Row>,
    axis: Axis,
    /// The `.sp` and its length.
    #[cfg_attr(target_family = "wasm", allow(dead_code))]
    data: Box<dyn ReadAt>,
    #[cfg_attr(target_family = "wasm", allow(dead_code))]
    len: u64,
    /// Spectra the `.sd` declares and the two files do not hold.
    pub(super) lost: usize,
}

fn row(record: &[u8]) -> Option<(Axis, Row)> {
    let axis = Axis {
        first: f64_at(record, 48)?,
        step: f64_at(record, 20)?,
        points: u32_at(record, 44)?,
    };
    let known = u32_at(record, 28)? == 1
        && axis.step > 0.0
        && axis.points > 0
        && u32_at(record, 40)? == axis.points.checked_mul(8)?.checked_add(VALUES)?;
    let row = Row {
        time: f64_at(record, 4)?,
        // the file has the mean
        total: f64_at(record, 12)? * axis.points as f64,
        at: u64::from_le_bytes(at(record, 32)?),
    };
    known.then_some((axis, row))
}

impl Spectra {
    /// `None` when the `.sd` is not laid out as the ones known, or no spectrum of it is in the `.sp` (`data`, of `len` bytes).
    pub(super) fn read(sd: &[u8], data: Box<dyn ReadAt>, len: u64) -> Option<Spectra> {
        if sd.get(HEAD - LAYOUT.len()..HEAD)? != LAYOUT || u32_at(sd, 76)? != HEAD {
            return None;
        }
        let declared = u32_at(sd, 80)?;
        let (mut rows, mut axis, mut free) = (Vec::new(), None, 0);
        for record in sd[HEAD..].chunks_exact(RECORD).take(declared) {
            let Some((of, row)) = row(record) else {
                continue;
            };
            let Some(end) = (row.at.checked_add((VALUES + 8 * of.points) as u64))
                .filter(|end| *end <= len && row.at >= free)
            else {
                continue;
            };
            // spectra on other wavelengths do not fit in one matrix
            if *axis.get_or_insert(of) == of {
                free = end;
                rows.push(row);
            }
        }
        let lost = declared.saturating_sub(rows.len());
        let axis = axis.filter(|_| !rows.is_empty())?;
        Some(Spectra {
            rows,
            axis,
            data,
            len,
            lost,
        })
    }

    pub(super) fn found(&self) -> usize {
        self.rows.len()
    }

    /// The total of the spectra, named as in the runs of the other makers.
    pub(super) fn trace(&self) -> Chromatogram {
        Chromatogram {
            index: 0,
            id: "DAD TWC".into(),
            kind: ChromKind::Pda,
            q1: None,
            q3: None,
            unit: "mAU".into(),
            time: self.rows.iter().map(|r| r.time).collect(),
            intensity: self.rows.iter().map(|r| r.total).collect(),
        }
    }

    #[cfg(any(not(target_family = "wasm"), feature = "uv-out", feature = "mappa-dad"))]
    pub(super) fn matrix(&mut self) -> Result<DadData> {
        let Axis {
            first,
            step,
            points,
        } = self.axis;
        let mut data = Windowed::new(&mut self.data, self.len);
        let mut values = vec![0u8; 8 * points];
        let mut matrix = Vec::with_capacity(self.rows.len() * points);
        for r in &self.rows {
            data.read_at(r.at + VALUES as u64, &mut values)?;
            let row = values.as_chunks::<8>().0;
            matrix.extend(row.iter().map(|v| f64::from_le_bytes(*v) as f32));
        }
        let nm = |k: usize| first + k as f64 * step;
        let ends = self.rows.first().zip(self.rows.last());
        Ok(DadData {
            duration_min: ends.map_or(0.0, |(a, b)| b.time - a.time),
            time_min: self.rows.iter().map(|r| r.time).collect(),
            twc_mau: self.rows.iter().map(|r| r.total).collect(),
            wavelengths_nm: (0..points).map(nm).collect(),
            wl_start_nm: nm(0),
            wl_stop_nm: nm(points - 1),
            wl_step_nm: step,
            matrix_mau: matrix,
        })
    }
}
