//! What the LC of a Bruker run measured (docs/agenti/bruker.md, "The LC"): `chromatography-data.sqlite`, written by HyStar 4 beside the mass data, or the
//! `.unt` (`unt.rs`) and the `.u2` (`u2.rs`) of the HyStar before it. In the first
//! `TraceSources` + `TraceChunks` hold the traces (UV signals, pressure, flow, composition, temperatures), `SpectrumSources` + `Spectra` the matrix of a
//! diode array. The mass data never depend on it: what cannot be read is counted (`Lc::told`) and the run opens.
use super::sqlite_min::{Sqlite, Val};
use super::{u2, unt};
use crate::traces::matrix;
use mzlab_core::error::{Error, Result};
use mzlab_core::method::{sha1_hex_bytes, SrcFile};
use mzlab_core::mzml::{ChromKind, Chromatogram};
use mzlab_core::pressure_unit::pascal_per;
use mzlab_core::readers::{ChromatogramEntry, FileSet, Limits, Losses};
use mzlab_core::wiff::dad::DadData;

const FILE: &str = "chromatography-data.sqlite";
/// `TraceSources.Type` of a mass chromatogram (`BPC,+MS`): the mass data give it already.
const MASS: i64 = 1;
/// And of the signal of an optical detector, whose unit some drivers leave out.
const OPTICAL: i64 = 3;
/// `YAxisUnit` of a matrix in mAU.
const MAU: i64 = 9;
/// The wavelengths a detector can have (nm): an axis outside them is no UV/Vis spectrum.
const NM: std::ops::RangeInclusive<f64> = 100.0..=1200.0;

/// The traces and the optical matrix of the LC; empty for a folder without its files.
#[derive(Default)]
pub struct Lc {
    file: Option<(String, u64)>,
    db: Option<Sqlite>,
    /// The files of HyStar 3, with their SHA-1.
    older: Vec<SrcFile>,
    traces: Vec<Chromatogram>,
    dad: Option<DadData>,
    /// Traces and detectors not read whole (1 for a file that does not open).
    lost: usize,
}

/// A trace of `TraceSources` while its chunks are read.
struct Trace {
    id: i64,
    out: Chromatogram,
    scale: f64,
    damaged: bool,
}

impl Lc {
    /// Takes the files of the LC out of `fs` and reads them.
    pub fn take(fs: &mut FileSet, limits: &Limits) -> Lc {
        let Some(i) = fs.find(FILE) else {
            return Lc::older(fs, limits);
        };
        let m = fs.members.remove(i);
        let mut lc = Lc {
            file: Some((m.name, m.dim)),
            ..Lc::default()
        };
        let opened = (limits.fits(m.dim)).and_then(|()| Sqlite::open(m.data, m.dim, None, limits));
        let Ok(mut db) = opened else {
            lc.lost = 1;
            return lc;
        };
        db.tolerant = true;
        for part in [Lc::read_traces, Lc::read_matrix] {
            lc.lost += part(&mut lc, &mut db).unwrap_or(1);
            // a damaged page or record of the tables: what it held is not known
            let (pages, records) = db.take_skips();
            lc.lost = lc.lost.max(usize::from(pages + records > 0));
        }
        lc.db = Some(db);
        lc
    }

    /// The `.unt` and the `.u2` of `fs`. The matrix is the one of the first detector with spectra: HyStar writes an empty `.u2` for a run without any.
    fn older(fs: &mut FileSet, limits: &Limits) -> Lc {
        let mut lc = Lc::default();
        while let Some(i) = fs.members.iter().position(|m| is_older(&m.name)) {
            let mut m = fs.members.remove(i);
            let mut b = Vec::new();
            let read = limits.fits(m.dim.saturating_mul(4)).and_then(|()| {
                b.resize(m.dim as usize, 0);
                m.data.read_at(0, &mut b)
            });
            if read.is_err() {
                lc.lost += 1;
                continue;
            }
            if u2::is_name(&m.name) {
                let found = u2::read(&b);
                lc.lost += found.lost;
                match found.dad {
                    Some(_) if lc.dad.is_some() => lc.lost += 1,
                    Some(d) => lc.dad = Some(d),
                    None => {}
                }
            } else {
                let found = unt::read(&b);
                lc.lost += found.lost;
                lc.traces.extend(found.traces);
            }
            lc.older.push(SrcFile {
                name: m.name,
                sha1: Some(sha1_hex_bytes(&b)),
                bytes: m.dim,
            });
        }
        for k in 1..lc.traces.len() {
            if lc.traces[..k].iter().any(|t| t.id == lc.traces[k].id) {
                lc.traces[k].id = format!("{} #{}", lc.traces[k].id, k + 1);
            }
        }
        lc
    }

    /// The traces, each in the order of its times; how many of them are damaged.
    fn read_traces(&mut self, db: &mut Sqlite) -> Result<usize> {
        let mut list: Vec<Trace> = Vec::new();
        rows(
            db,
            "TraceSources",
            ["Id", "Description", "Type", "Unit", "Instrument"],
            |[id, description, kind, unit, device]| {
                let mass = kind.i64() == Some(MASS);
                if let (Some(id), Some(text), false) = (id.i64(), description.text(), mass) {
                    let mut t = Trace::new(id, text, unit.i64(), device.text().unwrap_or(""));
                    if kind.i64() == Some(OPTICAL) {
                        t.out.kind = ChromKind::Pda;
                    }
                    list.push(t);
                }
            },
        )?;
        rows(
            db,
            "TraceChunks",
            ["Trace", "Times", "Intensities"],
            |[id, time, y]| {
                let id = id.i64();
                let Some(t) = list.iter_mut().find(|t| Some(t.id) == id) else {
                    return;
                };
                match (&time, &y) {
                    (Val::Blob(time), Val::Blob(y)) => t.chunk(time, y),
                    _ => t.damaged = true,
                }
            },
        )?;
        let lost = list.iter().filter(|t| t.damaged).count();
        for t in list {
            let mut out = t.out;
            if out.time.is_empty() {
                continue;
            }
            in_order(&mut out);
            // two devices can give the same name
            let same = |v: &[Chromatogram], id: &str| v.iter().any(|x| x.id == id);
            if same(&self.traces, &out.id) {
                out.id = format!("{} #{}", out.id, t.id);
            }
            self.traces.push(out);
        }
        Ok(lost)
    }

    /// The matrix of the first detector that has spectra; 1 when some of its spectra cannot be read, or another detector is left out.
    fn read_matrix(&mut self, db: &mut Sqlite) -> Result<usize> {
        let mut found: Vec<(i64, Vec<f64>)> = Vec::new();
        let mut odd = 0;
        rows(
            db,
            "SpectrumSources",
            ["Id", "XAxis", "YAxisUnit"],
            |[id, axis, unit]| {
                let nm = match &axis {
                    Val::Blob(b) => numbers(b, f64::from_le_bytes),
                    _ => None,
                };
                let up = |v: &Vec<f64>| v.len() > 1 && v.windows(2).all(|w| w[0] < w[1]);
                let nm = nm.filter(|v| up(v) && v.iter().all(|x| NM.contains(x)));
                match (id.i64(), nm, unit.i64()) {
                    (Some(id), Some(nm), Some(MAU)) => found.push((id, nm)),
                    _ => odd += 1,
                }
            },
        )?;
        let mut times: Vec<Vec<(f64, Vec<f32>)>> = vec![Vec::new(); found.len()];
        rows(
            db,
            "Spectra",
            ["Source", "Time", "Intensities"],
            |[source, time, y]| {
                let source = source.i64();
                let Some(k) = found.iter().position(|(id, _)| Some(*id) == source) else {
                    return;
                };
                let row = match &y {
                    Val::Blob(b) => numbers(b, f32::from_le_bytes),
                    _ => None,
                };
                let row = row.filter(|v| v.len() == found[k].1.len());
                match (time.f64().filter(|t| t.is_finite()), row) {
                    (Some(t), Some(v)) if v.iter().all(|x| x.is_finite()) => times[k].push((t, v)),
                    _ => odd += 1,
                }
            },
        )?;
        for ((_, nm), rows) in found.into_iter().zip(times) {
            if rows.is_empty() {
                continue;
            }
            if self.dad.is_some() {
                odd += 1;
                continue;
            }
            let rows = rows.into_iter().map(|(t, y)| (t / 60.0, y)).collect();
            self.dad = Some(matrix(nm, rows));
        }
        Ok(odd.min(1))
    }

    /// The traces of the LC, for the list that follows those of the mass spectrometer; the total of the diode array comes last.
    pub fn entries(&self) -> impl Iterator<Item = ChromatogramEntry> + '_ {
        let one = |c: &Chromatogram| ChromatogramEntry {
            id: c.id.clone(),
            tipo: c.kind,
            unita: c.unit.clone(),
            terms: Default::default(),
        };
        let total = self.dad.as_ref().map(|d| one(&d.twc_chromatogram(0)));
        self.traces.iter().map(one).chain(total)
    }

    /// Every trace of the LC.
    #[cfg(any(feature = "brukerftms", feature = "tutte"))]
    pub fn all(&self) -> Vec<Chromatogram> {
        let total = self.dad.as_ref().map(|d| d.twc_chromatogram(0));
        self.traces.iter().cloned().chain(total).collect()
    }

    /// The trace `id`, numbered after the `first` traces of the mass spectrometer.
    pub fn trace(&self, id: &str, first: usize) -> Result<Chromatogram> {
        if let Some(i) = self.traces.iter().position(|t| t.id == id) {
            let mut c = self.traces[i].clone();
            c.index = first + i;
            return Ok(c);
        }
        let total = self.dad.as_ref();
        let total = total.map(|d| d.twc_chromatogram(first + self.traces.len()));
        total
            .filter(|c| c.id == id)
            .ok_or_else(|| Error::new("err.channel.unknown").with("id", id))
    }

    pub fn dad(&self) -> Option<DadData> {
        self.dad.clone()
    }

    /// `l` with what the LC lost.
    pub fn told(&self, l: Losses) -> Losses {
        l.with_detectors(self.lost)
    }

    /// The files, for the sources of the document and of the mzML.
    pub fn files(&mut self) -> Vec<SrcFile> {
        let one = self.file.clone().map(|(name, bytes)| SrcFile {
            name,
            sha1: self.db.as_mut().and_then(Sqlite::sha1),
            bytes,
        });
        one.into_iter().chain(self.older.iter().cloned()).collect()
    }

    /// The traces, the matrix and what was lost, for a run without mass spectra.
    pub(super) fn into_run(self) -> crate::traces::Run {
        crate::traces::Run {
            masses: None,
            traces: self.traces,
            dad: self.dad,
            lost: self.lost,
        }
    }
}

impl Trace {
    /// `Pressure - [Psi]`: the name and its unit, which the file writes in brackets; the code of the unit where it does not.
    fn new(id: i64, text: &str, code: Option<i64>, device: &str) -> Trace {
        let parts = text.trim().strip_suffix(']');
        let parts = parts.and_then(|t| t.rsplit_once('['));
        let (name, unit) = match parts {
            Some((n, u)) => (n.trim_end_matches([' ', '-']), u.trim()),
            None => (
                text.trim(),
                match code {
                    Some(2) => "µL/min",
                    Some(3) => "bar",
                    Some(4) => "%",
                    Some(5) => "°C",
                    Some(MAU) => "mAU",
                    _ => "",
                },
            ),
        };
        let unit = unit.replace("µl", "µL");
        let pressure = pascal_per(&unit);
        let kind = match unit.as_str() {
            _ if pressure.is_some() => ChromKind::Pressure,
            "mAU" | "AU" => ChromKind::Pda,
            _ => ChromKind::Analog,
        };
        let name = [name, device].into_iter().find(|n| !n.is_empty());
        Trace {
            id,
            scale: pressure.unwrap_or(1.0),
            damaged: false,
            out: Chromatogram {
                index: 0,
                id: name.map_or_else(|| format!("trace {id}"), String::from),
                kind,
                q1: None,
                q3: None,
                unit: pressure.map_or(unit, |_| "pascal".into()),
                time: Vec::new(),
                intensity: Vec::new(),
            },
        }
    }

    /// Adds the points of a row of `TraceChunks`: times in seconds, values.
    fn chunk(&mut self, time: &[u8], y: &[u8]) {
        let read = numbers(time, f64::from_le_bytes).zip(numbers(y, f32::from_le_bytes));
        let Some((time, y)) = read.filter(|(t, y)| t.len() == y.len()) else {
            self.damaged = true;
            return;
        };
        for (t, y) in time.into_iter().zip(y) {
            if t.is_finite() && y.is_finite() {
                self.out.time.push(t / 60.0);
                self.out.intensity.push(f64::from(y) * self.scale);
            } else {
                self.damaged = true;
            }
        }
    }
}

/// A `.unt` or a `.u2`.
pub(super) fn is_older(name: &str) -> bool {
    unt::is_name(name) || u2::is_name(name)
}

/// The rows of `table` as the values of `columns` (NULL for a column the table lacks); no row when the file has no such table.
fn rows<const N: usize>(
    db: &mut Sqlite,
    table: &str,
    columns: [&str; N],
    mut f: impl FnMut([Val; N]),
) -> Result<()> {
    let Some(t) = db.table(table).cloned() else {
        return Ok(());
    };
    let at = columns.map(|c| t.col(c));
    db.rows(&t, |v| {
        f(at.map(|i| i.and_then(|i| v.get(i)).cloned().unwrap_or(Val::Null)));
        Ok(true)
    })
}

/// The little-endian numbers of a blob; `None` when it ends inside one.
fn numbers<T, const N: usize>(b: &[u8], of: fn([u8; N]) -> T) -> Option<Vec<T>> {
    let (whole, rest) = b.as_chunks::<N>();
    rest.is_empty()
        .then(|| whole.iter().map(|x| of(*x)).collect())
}

/// Puts the points of `c` in the order of their times, each once: a chunk can be out of turn, and one pump driver writes every point three times.
pub(super) fn in_order(c: &mut Chromatogram) {
    if c.time.is_sorted_by(|a, b| a < b) {
        return;
    }
    let pairs = c.time.iter().copied().zip(c.intensity.iter().copied());
    let mut pairs: Vec<(f64, f64)> = pairs.collect();
    mzlab_core::sortc::by_first(&mut pairs);
    pairs.dedup();
    (c.time, c.intensity) = pairs.into_iter().unzip();
}
