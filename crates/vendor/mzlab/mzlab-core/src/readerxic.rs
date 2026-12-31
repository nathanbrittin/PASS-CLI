//! An XIC read straight from the scans of a vendor file while its `.mzidx` is still being built (`docs/agenti/xic-before-index.md`): the numbers
//! `Routes::xic_raw` gives once the index exists, bit for bit. A scan belongs to the level and polarity its table row says (the row the index
//! builder makes, `mzidx_reader::row`), its points are the ones the builder takes (`mzidx_reader::cut`), a survey scan of a high-resolution
//! file is narrowed to `f32` as its section stores it, and the points of a window are summed in the order of their stored m/z.
//! The scans are read in pieces (`piece`) that any number of readers may work on; `Trace` joins them in file order, so a partial answer is a prefix.

use crate::error::Result;
use crate::idxcycle::{cycles_of, join_points, joined_scans, Cycles};
use crate::mzidx_reader::{cut, row, rows_of_header};
use crate::mzml::Spectrum;
use crate::readers::{Reader, Skips};
use crate::scantable::hr_of;

/// What the row of one scan says of it (`Rows::last_facts`).
pub(crate) struct Facts {
    pub level: u8,
    pub pol: i8,
    pub rt: f64,
    pub an: &'static str,
    pub res: Option<f64>,
    pub profile: bool,
    pub lock: bool,
    pub sim: bool,
    /// The filter: it says the voltage and the mass range of the scan (`idxcycle`).
    pub filter: String,
}

/// What is asked: the windows `(centre, half width)` in Da (the m/z offset already added to the centre), the MS level and the polarity part of a
/// mixed file (`Routes::pol`).
#[derive(Clone, Debug, PartialEq)]
pub struct Ask {
    pub windows: Vec<(f64, f64)>,
    pub level: u8,
    pub pol: Option<i8>,
}

/// The scans of one part of the section, in file order: one time per scan and, per scan and window, the sum over the points as `f64` and (survey
/// level only) as the `f32` of a high-resolution section; which of the two is the answer is known when every survey row is.
#[derive(Clone, Debug, Default, PartialEq)]
struct Points {
    rt: Vec<f64>,
    wide: Vec<f64>,
    narrow: Vec<f64>,
    /// The place in the file of every scan and how many of them the file labels profile (the probe of `rawxic::reader`).
    at: Vec<u32>,
    profile: usize,
    /// Which scans are SIM scans (`scanturn`).
    sim: Vec<bool>,
    /// The filter (empty without a FAIMS voltage) and the polarity of each scan (`idxcycle`).
    kinds: Vec<(String, i8)>,
}

impl Points {
    fn extend(&mut self, p: Points) {
        self.rt.extend(p.rt);
        self.wide.extend(p.wide);
        self.narrow.extend(p.narrow);
        self.at.extend(p.at);
        self.profile += p.profile;
        self.sim.extend(p.sim);
        self.kinds.extend(p.kinds);
    }
}

/// The scans `k0..k1` of the file as the question sees them.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Piece {
    pub k0: usize,
    pub k1: usize,
    own: Points,
    /// The scans of a lock mass: the answer of a level that has no other (`Index::trace_section`).
    lock: Points,
    /// Analyzer and resolving power of every survey row of the piece, whatever its polarity (`scantable::hr_of`).
    survey: Vec<(&'static str, Option<f64>)>,
}

/// The stored m/z and intensity of point `j` (`mzidx::Group::put`).
#[inline]
pub(crate) fn stored(s: &Spectrum, j: usize, narrow: bool) -> (f64, f64) {
    let (mz, it) = (s.mz.get(j).copied().unwrap_or(0.0), s.intensity_f64(j));
    if narrow {
        (f64::from(mz as f32), f64::from(it as f32))
    } else {
        (mz, it)
    }
}

/// The sum of the points of `s` whose stored m/z lies in `lo..=hi`, added in the order the index holds them (stored m/z ascending, equal m/z in
/// the order of the scan); `sorted`: the m/z of the scan ascend, so the window is one run of it.
fn sum(s: &Spectrum, (centre, tol): (f64, f64), narrow: bool, sorted: bool) -> f64 {
    let (mut lo, mut hi) = (centre - tol, centre + tol);
    if narrow {
        (lo, hi) = (f64::from(lo as f32), f64::from(hi as f32));
    }
    let n = s.mz.len();
    let mut y = 0.0;
    if sorted {
        let at = |v: f64, right: bool| {
            let (mut a, mut b) = (0, n);
            while a < b {
                let mid = a + (b - a) / 2;
                let x = stored(s, mid, narrow).0;
                if if right { x <= v } else { x < v } {
                    a = mid + 1;
                } else {
                    b = mid;
                }
            }
            a
        };
        for j in at(lo, false)..at(hi, true) {
            y += stored(s, j, narrow).1;
        }
        return y;
    }
    let mut inside: Vec<(f64, f64)> = (0..n)
        .map(|j| stored(s, j, narrow))
        .filter(|p| p.0 >= lo && p.0 <= hi)
        .collect();
    crate::sortc::by(&mut inside, |a, b| a.0.total_cmp(&b.0));
    for p in inside {
        y += p.1;
    }
    y
}

/// What every piece of one reader needs and is read once: the level each index entry names and the empty scan table of the sample.
pub struct Walker {
    levels: Vec<u8>,
    header: crate::mzmlwrite::Header,
}

impl Walker {
    pub fn new(l: &mut dyn Reader, c: usize) -> Result<Walker> {
        let levels = l.index_without_tic(c)?.iter().map(|e| e.livello).collect();
        Ok(Walker {
            levels,
            header: crate::readers_mzml::table_header(l, c)?,
        })
    }

    /// Scans of the sample.
    pub fn len(&self) -> usize {
        self.levels.len()
    }

    pub fn is_empty(&self) -> bool {
        self.levels.is_empty()
    }
}

/// The analyzer of the scans of `level` (of polarity `pol`) that are no lock mass: the first one a scan names, as `Routes::level_analyzer` reads it from
/// the index. A file that declares none has it from its peaks before the first row (`scantable::reader_names_it`).
pub fn first_analyzer(
    l: &mut dyn Reader,
    c: usize,
    level: u8,
    pol: Option<i8>,
) -> Result<Option<&'static str>> {
    let w = Walker::new(l, c)?;
    let mut rows = rows_of_header(&w.header)?;
    let mut skips = Skips::default();
    for (k, &declared) in w.levels.iter().enumerate() {
        if declared != 0 && declared != level {
            continue;
        }
        let s = l.scan(c, k);
        let s = cut(skips.take(l, (c, k), s)?)?;
        row(&mut rows, l, (c, k), &s, None)?;
        let Some(f) = rows.last_facts() else {
            continue;
        };
        let own = pol.is_none_or(|q| f.pol == q || f.pol == 0);
        if f.level == level && own && !f.lock && !matches!(f.an, "" | "?") {
            return Ok(Some(f.an));
        }
    }
    Ok(None)
}

/// The scans `k0..k1` of sample `c` for `ask` (one piece: a reader that gives many keeps its `Walker`).
pub fn piece(l: &mut dyn Reader, c: usize, ask: &Ask, k0: usize, k1: usize) -> Result<Piece> {
    Walker::new(l, c)?.piece(l, c, ask, k0, k1)
}

impl Walker {
    /// The scans `k0..k1` of sample `c` for `ask`. A scan whose index entry names another level is not decoded (the entry and the scan of a
    /// reader say one level); a scan whose data do not decode has no points, as in the index.
    pub fn piece(
        &self,
        l: &mut dyn Reader,
        c: usize,
        ask: &Ask,
        k0: usize,
        k1: usize,
    ) -> Result<Piece> {
        let levels = &self.levels;
        let k1 = k1.min(levels.len());
        let mut p = Piece {
            k0,
            k1,
            ..Piece::default()
        };
        let mut rows = rows_of_header(&self.header)?;
        let mut skips = Skips::default();
        for (k, &declared) in levels.iter().enumerate().take(k1).skip(k0) {
            if declared != 0 && declared != ask.level {
                continue;
            }
            let s = l.scan(c, k);
            let s = cut(skips.take(l, (c, k), s)?)?;
            row(&mut rows, l, (c, k), &s, None)?;
            let Some(f) = rows.last_facts() else {
                continue;
            };
            if f.level != ask.level {
                continue;
            }
            if f.level == 1 {
                p.survey.push((f.an, f.res));
            }
            let member = match ask.pol {
                None => true,
                Some(q @ (1 | -1)) => f.pol == q || f.pol == 0,
                Some(_) => false,
            };
            if !member {
                continue;
            }
            let to = if f.lock { &mut p.lock } else { &mut p.own };
            to.rt.push(f.rt);
            to.at.push(k as u32);
            to.profile += usize::from(f.profile);
            to.sim.push(f.sim);
            to.kinds.push((f.filter, f.pol));
            let sorted = s.mz.windows(2).all(|w| w[0] <= w[1]);
            for &w in &ask.windows {
                to.wide.push(sum(&s, w, false, sorted));
                if f.level == 1 {
                    to.narrow.push(sum(&s, w, true, sorted));
                }
            }
        }
        Ok(p)
    }
}

/// The pieces of one question joined in file order.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Trace {
    windows: usize,
    /// Scans of the file covered so far (`0..upto`).
    pub upto: usize,
    own: Points,
    lock: Points,
    survey: Vec<(&'static str, Option<f64>)>,
    level: u8,
}

impl Trace {
    pub fn new(ask: &Ask) -> Trace {
        Trace {
            windows: ask.windows.len(),
            level: ask.level,
            ..Trace::default()
        }
    }

    /// Adds the piece that starts where the trace ends; any other piece is refused (`false`) and changes nothing.
    pub fn push(&mut self, p: Piece) -> bool {
        if p.k0 != self.upto {
            return false;
        }
        self.upto = p.k1;
        self.own.extend(p.own);
        self.lock.extend(p.lock);
        self.survey.extend(p.survey);
        true
    }

    /// The scans the trace is made of: those of a lock mass only while no other was read.
    fn points(&self) -> &Points {
        if self.own.rt.is_empty() {
            &self.lock
        } else {
            &self.own
        }
    }

    /// The place in the file of every scan of the trace.
    pub fn at(&self) -> &[u32] {
        &self.points().at
    }

    /// How many scans of the trace the file labels profile.
    pub fn profile(&self) -> usize {
        self.points().profile
    }

    /// Scans of the section read so far.
    pub fn len(&self) -> usize {
        self.points().rt.len()
    }

    pub fn is_empty(&self) -> bool {
        self.points().rt.is_empty()
    }

    /// Whether the survey scans read so far make the file high-resolution (`Table::hr1`): their sums are then the `f32` ones.
    pub fn hr(&self) -> bool {
        hr_of(&self.survey)
    }

    /// The time of every scan read so far and the trace of window `w`, not rounded (`Routes::xic_whole` of the scans covered).
    pub fn raw(&self, w: usize) -> (Vec<f64>, Vec<f64>) {
        let p = self.points();
        let from = if self.hr() && !p.narrow.is_empty() {
            &p.narrow
        } else {
            &p.wide
        };
        let y = from
            .iter()
            .skip(w)
            .step_by(self.windows.max(1))
            .copied()
            .collect();
        (p.rt.clone(), y)
    }

    /// The turns of the scans of the trace (`scanturn`); `None` when full and SIM scans do not take turns.
    pub fn turns(&self) -> Option<Vec<crate::scanturn::Turn>> {
        (self.level == 1)
            .then(|| crate::scanturn::turns(&self.points().sim))
            .flatten()
    }

    /// Whether the scans of the trace change polarity in turns (`polturn`).
    pub(crate) fn switches(&self) -> bool {
        crate::polturn::takes_turns(self.points().kinds.iter().map(|k| k.1))
    }

    /// The cycles of the scans of the trace, when it joins them (`Index::trace_joins`).
    fn joins(&self) -> Option<Cycles> {
        let of: Vec<(&str, i8)> = (self.points().kinds.iter())
            .map(|(f, p)| (f.as_str(), *p))
            .collect();
        (self.level == 1 && !self.own.rt.is_empty())
            .then(|| cycles_of(1, &of))
            .flatten()
    }

    /// The scans each point adds up (`idxcycle::joined_scans`).
    pub(crate) fn adds(&self) -> String {
        self.joins().map_or(String::new(), |_| {
            joined_scans(self.points().kinds.iter().map(|c| c.0.as_str()))
        })
    }

    /// The trace of window `w` in one type of scan and with one point for each cycle, not rounded: `Routes::xic_raw` of the scans covered.
    pub fn one(&self, w: usize) -> (Vec<f64>, Vec<f64>) {
        let (rt, y) = self.raw(w);
        let turns = self.turns();
        if let Some(c) = self.joins().filter(|_| turns.is_none()) {
            return (join_points(&c, &rt, true), join_points(&c, &y, false));
        }
        crate::scanturn::one_type(turns.as_deref(), rt, y)
    }

    /// `[rt(n), y(n)]` of window `w` rounded as `Routes::xic_into` rounds them (the numbers of `api/xicbin`).
    pub fn rounded(&self, w: usize) -> Vec<f64> {
        let (rt, y) = self.one(w);
        let mut out: Vec<f64> = rt.iter().map(|&x| crate::json::round(x, 4)).collect();
        out.extend(crate::smallint::rounded(&y));
        out
    }

    /// The answer of the worker op `natxic` (site and app, same bytes): `[state, scans read, scans of the sample]` (state 1 = whole), then for
    /// each window in the order asked `n, rt(n), y(n)` rounded as [`Trace::rounded`]. With one window it is `[state, read, total, n, rt, y]`.
    pub fn answer(&self, done: bool, total: usize) -> Vec<f64> {
        let mut out = vec![f64::from(u8::from(done)), self.upto as f64, total as f64];
        for w in 0..self.windows {
            let points = self.rounded(w);
            out.push((points.len() / 2) as f64);
            out.extend(points);
        }
        out
    }
}
