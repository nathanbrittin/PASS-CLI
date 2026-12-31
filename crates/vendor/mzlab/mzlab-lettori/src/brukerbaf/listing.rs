//! What `open` collects from the records of the file: the leading ones (`Leading`), then one row of the index for each spectrum (`Listing`).

use super::blocks;
use super::calib::{self, Calibration};
use super::offsets::{Ids, Offsets};
use super::records::{self as rec, Acquisition, Segment, Source, Values};
use super::row::Row;
use super::salvage;
use super::{broken, f32_at};
use mzlab_core::error::Result;
use mzlab_core::readers::{Limits, ScanEntry};
use std::collections::BTreeMap;

/// The records before the first segment.
pub struct Leading {
    /// The program that wrote the file, and the serial number of the instrument.
    pub writer: Option<String>,
    pub serial: Option<String>,
    pub acquisition: Acquisition,
    /// Where the first segment starts.
    pub end: u64,
}

impl Leading {
    pub fn read(src: &mut Source, mut at: u64, limits: &Limits) -> Result<Leading> {
        let (mut writer, mut serial, mut header) = (None, None, None);
        while at < src.dim {
            let (len, tag) = src.head(at, limits)?;
            match tag {
                rec::WRITER => writer = rec::texts(&src.bytes(at, len, limits)?, 8, 1).pop(),
                rec::INSTRUMENT => serial = blocks::serial(&src.bytes(at, len, limits)?),
                rec::ACQUISITION => header = Some(rec::acquisition(&src.bytes(at, len, limits)?)?),
                rec::SEGMENT | rec::SPECTRUM => break,
                _ => {}
            }
            at += len;
        }
        let acquisition = header.ok_or_else(|| broken("no acquisition header"))?;
        Ok(Leading {
            writer,
            serial,
            acquisition,
            end: at,
        })
    }
}

/// The leading records and where the two tables are.
pub struct Start {
    pub leading: Leading,
    /// `None` when the first record, which points at it, is lost.
    pub summary_at: Option<u64>,
    pub trailer_at: u64,
    pub damaged: bool,
}

impl Start {
    /// From the first record; when that is lost, from the records after the damage (`salvage`).
    pub fn read(src: &mut Source, limits: &Limits) -> Result<Start> {
        match src.record(0, rec::POINTERS, limits) {
            Ok(first) => {
                let (summary_at, trailer_at) = rec::pointers(&first);
                Ok(Start {
                    leading: Leading::read(src, first.len() as u64, limits)?,
                    summary_at: Some(summary_at),
                    trailer_at,
                    damaged: false,
                })
            }
            Err(e) => Ok(Start {
                leading: salvage::leading(src, limits).map_err(|_| e)?,
                summary_at: None,
                trailer_at: 0,
                damaged: true,
            }),
        }
    }
}

/// The spectra that can be read, in the order of the file.
#[derive(Default)]
pub struct Listing {
    /// Time in ms, row and entry of the index.
    pub list: Vec<(u32, Row, ScanEntry)>,
    /// Calibration and values of the first spectrum.
    pub first: (Option<Calibration>, Values),
    pub damaged: usize,
    /// At least one spectrum has a calibration of a known kind.
    pub calibrated: bool,
}

impl Listing {
    pub fn read(
        src: &mut Source,
        offsets: &Offsets,
        acquisition: &Acquisition,
        segments: &[Segment],
        sums: &BTreeMap<u32, (f64, f64)>,
        limits: &Limits,
    ) -> Listing {
        let ids = Ids::of(acquisition);
        let mut out = Listing::default();
        for &at in &offsets.spectra {
            let Ok(s) = src
                .record(at, rec::SPECTRUM, limits)
                .and_then(|r| rec::spectrum(&r))
            else {
                out.damaged += 1;
                continue;
            };
            let calibration = calib::parse(&s.calibration);
            out.calibrated |= calibration.is_some();
            let (profile, lines) = (
                offsets.profiles.get(&s.id).copied(),
                offsets.lines.get(&s.id).copied(),
            );
            // the sums of the summary table, else those the line block itself keeps
            let (tic, base) = sums.get(&s.id).copied().unwrap_or_else(|| {
                let b = lines
                    .and_then(|l| src.bytes(l + 44, 8, limits).ok())
                    .unwrap_or_default();
                let v = |i: usize| f32_at(&b, i).map_or(0.0, f64::from);
                (v(4), v(0))
            });
            let number = |id| acquisition.number(&s.values, id);
            let mut row = Row {
                at,
                profile,
                lines,
                id: s.id,
                blocks: s.blocks,
                mode: s.kind[2],
                width: number(ids.width).filter(|w| *w > 0.0).unwrap_or(0.0),
                energy: number(ids.energy).unwrap_or(0.0).abs(),
                charge: number(ids.charge).map_or(0, |z| z as i32).max(0),
                fragmentation: ids
                    .fragmentation
                    .and_then(|id| Some(acquisition.definitions.get(&id)?.word(number(Some(id))?))),
                window: ids.window(acquisition, segments, &s),
                precursors: s.precursors,
                base,
            };
            let ft = calibration.as_ref().is_some_and(calib::Calibration::is_ft);
            if out.first.0.is_none() {
                out.first = (calibration, s.values);
            }
            let entry = row.entry(ft, s.rt_ms, s.kind[0], tic);
            out.list.push((s.rt_ms, row, entry));
        }
        out
    }
}
