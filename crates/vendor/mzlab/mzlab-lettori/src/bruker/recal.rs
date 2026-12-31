//! A recalibration made after the run: `calibration.sqlite`, written by DataAnalysis, MetaboScape or TASQ beside a timsTOF or a BAF run (docs/agenti/bruker.md,
//! "Recalibration"). Each state holds a mass law for every frame, the temperature already inside, and the law of the mobility. The last state is the one the
//! Bruker programs use, so it takes the place of the laws of the acquisition. A file that cannot be used changes nothing, and is said (`Recal::told`).
use super::calib::{MzCal, Residual};
use super::mobility::TimsCal;
use super::sqlite_min::{Sqlite, Val};
use super::tables::{rows, Data};
use mzlab_core::error::Result;
use mzlab_core::method::SrcFile;
use mzlab_core::readers::{FileSet, Limits, Losses};
use std::collections::HashMap;

const FILE: &str = "calibration.sqlite";

/// `calibration.sqlite` of a run; empty for a folder without it.
#[derive(Default)]
pub struct Recal {
    file: Option<(String, u64)>,
    db: Option<Sqlite>,
    /// The file is there and its last state cannot be used.
    pub lost: bool,
}

/// The laws of one state.
pub struct State {
    /// `(column, value)` of its row, for the document.
    about: Vec<(String, String)>,
    masses: HashMap<i64, MzCal>,
    /// The FT-ICR laws (models 4 and 5): the mode and the constants `C1` to `C3`; the size and top of the frequency axis are those of the acquisition.
    ft: HashMap<i64, (u32, [f64; 3])>,
    ramps: HashMap<i64, TimsCal>,
    /// The laws of each frame: of the mass, and of the mobility where the state has one.
    frames: HashMap<i64, (i64, Option<i64>)>,
}

impl Recal {
    /// Takes the file out of `fs` and puts its last state in `data`.
    pub fn take(fs: &mut FileSet, limits: &Limits, data: &mut Data) -> Recal {
        let (mut r, state) = Recal::open(fs, limits);
        r.lost |= state.is_some_and(|s| !s.replaces(data));
        r
    }

    /// Takes the file out of `fs`: with its last state, for the reader to use.
    pub fn open(fs: &mut FileSet, limits: &Limits) -> (Recal, Option<State>) {
        let Some(i) = fs.find(FILE) else {
            return Default::default();
        };
        let m = fs.members.remove(i);
        let mut r = Recal {
            file: Some((m.name, m.dim)),
            ..Recal::default()
        };
        let opened = (limits.fits(m.dim)).and_then(|()| Sqlite::open(m.data, m.dim, None, limits));
        let Ok(mut db) = opened else {
            r.lost = true;
            return (r, None);
        };
        // no state: a file that no program has written one in
        let state = State::last(&mut db, limits);
        r.lost = state.is_err();
        r.db = Some(db);
        (r, state.ok().flatten())
    }

    pub fn told(&self, l: Losses) -> Losses {
        l.with_lost_recalibration(self.lost)
    }

    /// The file, for the sources of the document and of the mzML.
    pub fn file(&mut self) -> Option<SrcFile> {
        let (name, bytes) = self.file.clone()?;
        Some(SrcFile {
            name,
            sha1: self.db.as_mut().and_then(Sqlite::sha1),
            bytes,
        })
    }
}

impl State {
    fn last(db: &mut Sqlite, limits: &Limits) -> Result<Option<State>> {
        let columns = ["Id", "DateTime", "Source"];
        let mut last: Option<(i64, Vec<(String, String)>)> = None;
        rows(db, limits, "CalibrationState", &columns, |r| {
            if let Some(id) = r[0]
                .i64()
                .filter(|id| last.as_ref().is_none_or(|l| l.0 < *id))
            {
                let text = |(k, v): (&&str, &Val)| Some((k.to_string(), v.as_text()?));
                last = Some((id, columns.iter().zip(r).filter_map(text).collect()));
            }
        })?;
        let Some((id, about)) = last else {
            return Ok(None);
        };
        let mut s = State {
            about,
            masses: HashMap::new(),
            ft: HashMap::new(),
            ramps: HashMap::new(),
            frames: HashMap::new(),
        };
        let mut clock = None;
        let c = ["CalibrationState", "DigitizerTimebase", "DigitizerDelay"];
        rows(db, limits, "DigitizerConstants", &c, |r| {
            if r[0].i64() == Some(id) {
                clock = r[1].f64().zip(r[2].f64());
            }
        })?;
        let c = laws("FrameMzCalibration", db);
        let c: Vec<&str> = c.iter().map(String::as_str).collect();
        let at = |r: &[Val], i: usize| r[i].f64().unwrap_or(f64::NAN);
        rows(db, limits, "FrameMzCalibration", &c, |r| {
            if let (true, Some(law), Some(model)) = (r[0].i64() == Some(id), r[1].i64(), r[2].i64())
            {
                if matches!(model, 4 | 5) {
                    s.ft.insert(law, (model as u32, [at(r, 4), at(r, 5), at(r, 6)]));
                    return;
                }
                // a time of flight needs the clock of the digitizer: without it the law is left out
                let Some((timebase, delay)) = clock else {
                    return;
                };
                let residual = match model {
                    2 => Residual::of_row(&r[8..]),
                    _ => Residual::default(),
                };
                let m = MzCal {
                    model,
                    timebase,
                    delay,
                    c: [at(r, 3), at(r, 4), at(r, 5), at(r, 6), at(r, 7)],
                    residual,
                    ..MzCal::default()
                };
                s.masses.insert(law, m);
            }
        })?;
        let c = ["CalibrationState", "FrameId", "FrameMzCalibrationId"];
        rows(db, limits, "FrameMzCalibrationMapping", &c, |r| {
            if let (true, Some(f), Some(law)) = (r[0].i64() == Some(id), r[1].i64(), r[2].i64()) {
                s.frames.insert(f, (law, None));
            }
        })?;
        let c = laws("TimsCalibration", db);
        let c: Vec<&str> = c.iter().map(String::as_str).collect();
        rows(db, limits, "TimsCalibration", &c, |r| {
            if r[0].i64() == Some(id) {
                let (law, ramp) = TimsCal::of_row(&c, r);
                s.ramps.insert(law, ramp);
            }
        })?;
        let c = ["CalibrationState", "FrameId", "TimsCalibrationId"];
        rows(db, limits, "TimsCalibrationMapping", &c, |r| {
            if r[0].i64() == Some(id)
                && let Some(x) = r[1].i64().and_then(|f| s.frames.get_mut(&f))
            {
                x.1 = r[2].i64();
            }
        })?;
        Ok(Some(s))
    }

    /// The mass law of each of the `n` spectra of a BAF run, by number from 1; `None` when one has no usable law.
    pub fn each(&self, n: usize) -> Option<Vec<MzCal>> {
        let law = |id: i64| self.masses.get(&self.frames.get(&id)?.0);
        (1..=n as i64)
            .map(|id| law(id).filter(|c| c.validate()).cloned())
            .collect()
    }

    /// The FT-ICR law of each of the `n` spectra of a BAF run, as `each`.
    pub fn each_ft(&self, n: usize) -> Option<Vec<(u32, [f64; 3])>> {
        let law = |id: i64| self.ft.get(&self.frames.get(&id)?.0).copied();
        (1..=n as i64).map(law).collect()
    }

    /// The date and the program, as `(column, value)`.
    pub fn about(&self) -> &[(String, String)] {
        &self.about
    }

    /// Puts the laws in `data`; `false`, with `data` as it was, when a frame has no usable mass law here.
    fn replaces(self, data: &mut Data) -> bool {
        let usable = |id: i64| {
            let law = self.frames.get(&id).and_then(|f| self.masses.get(&f.0));
            law.is_some_and(MzCal::validate)
        };
        if !data.frames.iter().all(|f| usable(f.id)) {
            return false;
        }
        // the two sets of ids are not one: the ramps change only when every frame has its own here
        let ramp = |id: i64| self.frames[&id].1.filter(|r| self.ramps.contains_key(r));
        let mobility = data.frames.iter().all(|f| ramp(f.id).is_some());
        for f in &mut data.frames {
            if mobility {
                f.tims = ramp(f.id).unwrap_or(0);
            }
            f.cal = self.frames[&f.id].0;
        }
        if mobility {
            // the document says the constants that are used
            data.tims.clear();
            if let Some(t) = data.frames.first().and_then(|f| self.ramps.get(&f.tims)) {
                let c = t.c.iter().enumerate();
                let c = c.map(|(i, c)| (format!("C{i}"), c.to_string()));
                data.tims.push(("ModelType".into(), t.model.to_string()));
                data.tims.extend(c);
            }
            data.ramps = self.ramps;
        }
        data.cal = self.masses;
        data.recalibration = self.about;
        true
    }
}

/// The columns of `FrameMzCalibration` and of `TimsCalibration`: the state, the id, the model and the constants the table has.
fn laws(table: &str, db: &Sqlite) -> Vec<String> {
    let last = match db.table(table) {
        Some(t) if t.col("C10").is_some() => 18,
        _ => 9,
    };
    let c = ["CalibrationState", "Id", "ModelType"].map(String::from);
    c.into_iter()
        .chain((0..=last).map(|i| format!("C{i}")))
        .collect()
}
