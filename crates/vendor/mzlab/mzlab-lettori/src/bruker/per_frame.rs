//! The side tables with one thing to say of a frame (`.tdf` and `.tsf`): `MaldiFrameInfo`, the column and the row of the laser in a MALDI imaging run of a
//! timsTOF flex, and `ErrorLog`, the messages of the instrument.

use super::sqlite_min::Sqlite;
use super::tables::{rows, side, Data};
use mzlab_core::error::Result;
use mzlab_core::readers::Limits;
use mzlab_core::scantable::raster::{self, Stop};
use mzlab_core::scantable::{place, PIXEL};
use std::collections::HashMap;

/// The pixel of each frame, by the `Id` of the frame.
pub type Pixels = HashMap<i64, (i64, i64)>;

impl Data {
    /// `MaldiFrameInfo`, absent without a MALDI source. The spots of a run of single spectra are places on the target, not pixels of an image.
    pub(super) fn pixels(&mut self, db: &mut Sqlite, limits: &Limits) -> Result<()> {
        let kind = self.meta.get("MaldiApplicationType");
        if kind.is_some_and(|k| k == "SingleSpectra") {
            return Ok(());
        }
        let mut at = Pixels::new();
        let mut stops = Vec::new();
        let columns = [
            "Frame",
            "XIndexPos",
            "YIndexPos",
            "RegionNumber",
            "MotorPositionX",
            "MotorPositionY",
        ];
        let r = rows(db, limits, "MaldiFrameInfo", &columns, |r| {
            if let (Some(f), Some(x), Some(y)) = (r[0].i64(), r[1].i64(), r[2].i64()) {
                at.insert(f, (x, y));
                if let (Some(a), Some(b)) = (r[4].f64(), r[5].f64()) {
                    stops.push(Stop {
                        region: r[3].i64().unwrap_or(0),
                        at: [x as f64, y as f64],
                        motor: [a, b],
                    });
                }
            }
        });
        side(&mut self.damaged, "MaldiFrameInfo", r)?;
        self.pixels = at;
        self.pixel_size = raster::step(&stops);
        Ok(())
    }

    /// `ErrorLog`: the messages of the instrument, each at the time of the frame it names (absent when the file lacks that frame).
    pub(super) fn errors(&mut self, db: &mut Sqlite, limits: &Limits) -> Result<()> {
        let mut out = Vec::new();
        let frames = &self.frames;
        let r = rows(db, limits, "ErrorLog", &["Frame", "Message"], |r| {
            if let Some(t) = r[1].as_text() {
                let at = r[0].i64().and_then(|id| {
                    let k = frames.binary_search_by_key(&id, |f| f.id).ok()?;
                    Some(frames[k].moment / 60.0)
                });
                out.push((at, t));
            }
        });
        side(&mut self.damaged, "ErrorLog", r)?;
        self.log = out;
        Ok(())
    }

    /// The pixel of the frame at `k` of `frames` as the parameters of its spectra.
    pub(super) fn pixel_of(&self, k: usize) -> Vec<(String, String)> {
        let at = self.frames.get(k).and_then(|f| self.pixels.get(&f.id));
        at.map_or_else(Vec::new, |&(x, y)| {
            place(PIXEL, x as f64, y as f64).to_vec()
        })
    }
}
