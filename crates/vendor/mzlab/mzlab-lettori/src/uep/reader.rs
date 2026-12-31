//! A `.uep` as a `Reader`: each injection of the package is a sample, and the scans of all its functions are in the order of time.

use super::broken;
use super::channels::{self, Channels, DERIVED, RESULTS};
use super::doc::{About, Facts};
use super::lock::Origin;
use super::package::{read_until, read_xml, Injection, Package, MAGIC};
use super::run::{self, Run};
use crate::lockratio::ppm;
use crate::tof_frames;
use mzlab_core::error::{Error, Result};
use mzlab_core::lock_mass::{OFF, PARAM as LOCK};
use mzlab_core::method::{self, SrcFile};
use mzlab_core::mzml::{ChromKind, Chromatogram, Spectrum};
use mzlab_core::mzmlwrite::{Header, SpectrumExtra};
use mzlab_core::pressure_unit::pascal_per;
use mzlab_core::readers::{
    ChromatogramEntry, Fiducia, Field, FileSet, Format, Limits, Losses, Reader, ReaderEntry,
    Sample, ScanEntry, CONTRATTO, TRUNCATED,
};

const EXTENSION: &str = ".uep";
const UNITS: &str = "number of detector counts";

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "waters-uep",
    contratto: CONTRATTO,
    estensioni: &[EXTENSION],
    riconosci: recognize,
    open,
};

/// A file of this name that does not start as a package is a cut or damaged copy (`ONLY_HERE`).
fn recognize(fs: &mut FileSet) -> Fiducia {
    match fs.find(EXTENSION) {
        Some(i) if fs.testa(i, MAGIC.len()) == MAGIC => Fiducia::Si,
        _ => Fiducia::No,
    }
}

/// An injection of the package that has scans or traces to show.
struct Shot {
    parts: Injection,
    facts: Facts,
}

struct UepReader {
    package: Package,
    limits: Limits,
    shots: Vec<Shot>,
    samples: Vec<Sample>,
    /// The injection read last: the rows of its scans.
    run: Option<(usize, Run)>,
    /// The m/z are given as measured (`leave_lock_mass`).
    uncorrected: bool,
    sha1: Option<Option<String>>,
    /// The version of UNIFI, the same for the whole package.
    version: Option<String>,
    /// The instrument, looked for once.
    model: Option<Option<String>>,
}

/// The channels acquired; with the table of the lock mass when `table` asks for it, which follows them.
fn channels_of(p: &mut Package, i: &Injection, table: bool, limits: &Limits) -> Result<Channels> {
    let last = if table { RESULTS } else { DERIVED };
    let xml = read_until(&mut p.file, i.channels, last, limits)?;
    Ok(channels::read(xml))
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let i = fs.find(EXTENSION).ok_or_else(|| fs.not_accepted())?;
    let mut package = Package::open(fs.members.remove(i), limits)?;
    let mut found = Vec::new();
    let mut unread: Vec<String> = Vec::new();
    for parts in std::mem::take(&mut package.injections) {
        let c = channels_of(&mut package, &parts, false, limits)?;
        let scans = run::scans_of(&package, &c);
        for (_, kind) in c.unread {
            if !unread.contains(&kind) {
                unread.push(kind);
            }
        }
        if scans == 0 {
            continue;
        }
        let facts = match parts.result {
            Some(r) => Facts::read(read_xml(&mut package.file, r, limits)?),
            None => Facts::default(),
        };
        found.push((Shot { parts, facts }, scans));
    }
    if found.is_empty() {
        return Err(match unread.is_empty() {
            true => broken("no scan in the package"),
            false => Error::new("err.file.uepChannels").with("channels", unread.join(", ")),
        });
    }
    // the package lists them in the order of its database; the ones without a time go last
    mzlab_core::sortc::slice_by(&mut found, |a, b| {
        let of = |s: &Shot| (s.facts.started.is_none(), s.facts.started.clone());
        of(&a.0).cmp(&of(&b.0))
    });
    let mut samples = Vec::with_capacity(found.len());
    let mut shots = Vec::with_capacity(found.len());
    for (k, (mut shot, scans)) in found.into_iter().enumerate() {
        if shot.facts.name.is_empty() {
            shot.facts.name = format!("injection {}", k + 1);
        }
        samples.push(Sample {
            id: k as u32,
            name: shot.facts.name.clone(),
            scansioni: scans,
            size: None,
        });
        shots.push(shot);
    }
    Ok(Box::new(UepReader {
        version: package.version.clone(),
        package,
        limits: *limits,
        shots,
        samples,
        run: None,
        uncorrected: false,
        sha1: None,
        model: None,
    }))
}

fn bad(name: &'static str, value: usize) -> Error {
    Error::new("error.badIndex").with(name, value)
}

/// A chromatogram of a run before its points are read.
#[derive(Clone, Copy)]
enum Line {
    Tic,
    Bpc,
    /// The TIC of a function of the lock mass.
    Lock(usize),
    Trace(usize),
}

impl UepReader {
    fn run(&mut self, c: usize) -> Result<&Run> {
        if self.run.as_ref().is_none_or(|r| r.0 != c) {
            let shot = self.shots.get(c).ok_or_else(|| bad("c", c))?;
            self.run = None;
            let p = &mut self.package;
            let channels = channels_of(p, &shot.parts, true, &self.limits)?;
            let mut run = Run::read(p, channels, &self.limits)?;
            run.uncorrected = self.uncorrected;
            self.run = Some((c, run));
        }
        match &self.run {
            Some((_, r)) => Ok(r),
            None => Err(bad("c", c)),
        }
    }

    fn row(&mut self, c: usize, k: usize) -> Result<&Run> {
        let r = self.run(c)?;
        (k < r.index.len()).then_some(r).ok_or_else(|| bad("k", k))
    }

    fn files(&mut self) -> Vec<SrcFile> {
        let m = &mut self.package.file;
        let sum = self.sha1.get_or_insert_with(|| {
            let known = m.sha1.clone();
            known.or_else(|| method::sha1_dyn(&mut *m.data, m.dim).ok())
        });
        vec![SrcFile {
            name: m.name.clone(),
            sha1: sum.clone(),
            bytes: m.dim,
        }]
    }

    fn about(&mut self, c: usize) -> Result<About<'_>> {
        self.run(c)?;
        let files = self.files();
        if self.model.is_none() {
            let records = &self.shots[c].parts.records;
            let found = run::instrument(&mut self.package, records, &self.limits);
            self.model = Some(found);
        }
        let Some((_, run)) = &self.run else {
            return Err(bad("c", c));
        };
        Ok(About {
            facts: &self.shots[c].facts,
            run,
            model: self.model.as_ref().and_then(|m| m.as_deref()),
            version: self.version.as_deref(),
            files,
            sample: c as u32,
        })
    }

    /// The chromatograms of an injection, with what each is made from.
    fn lines(&mut self, c: usize) -> Result<Vec<(Line, ChromatogramEntry)>> {
        let run = self.run(c)?;
        let one = |id: String, tipo: ChromKind, unit: &str| ChromatogramEntry {
            id,
            tipo,
            unita: unit.into(),
            terms: Default::default(),
        };
        let mut out = vec![
            (Line::Tic, one("TIC".into(), ChromKind::Tic, UNITS)),
            (Line::Bpc, one("BPC".into(), ChromKind::Bpc, UNITS)),
        ];
        for (i, f) in run.channels.functions.iter().enumerate() {
            if f.is_lock() {
                let id = format!("lock mass function={} TIC", f.number);
                out.push((Line::Lock(i), one(id, ChromKind::Other, UNITS)));
            }
        }
        for (i, t) in run.channels.traces.iter().enumerate() {
            let pressure = t.kind.starts_with("pressure");
            let (tipo, unit) = match pressure {
                true => (ChromKind::Pressure, "pascal"),
                false => (ChromKind::Analog, t.unit.as_str()),
            };
            let mut id = t.name.clone();
            if out.iter().any(|(_, e)| e.id == id) {
                id = format!("{id} ({})", i + 1);
            }
            out.push((Line::Trace(i), one(id, tipo, unit)));
        }
        Ok(out)
    }
}

impl Reader for UepReader {
    fn format(&self) -> Format {
        Format::Altro(ENTRY.id)
    }

    fn not_carried(&self) -> &'static [(&'static str, &'static str)] {
        crate::not_carried::UEP
    }

    fn samples(&self) -> &[Sample] {
        &self.samples
    }

    fn leave_lock_mass(&mut self, c: usize) -> Result<bool> {
        self.uncorrected = true;
        if let Some((_, run)) = &mut self.run {
            run.uncorrected = true;
        }
        Ok(self.run(c)?.lock.is_some())
    }

    fn missing(&mut self, c: usize) -> usize {
        self.run(c).map_or(0, |r| r.lost)
    }

    fn losses(&mut self, c: usize) -> Result<Losses> {
        let r = self.run(c)?;
        let (read, lost) = (r.index.len(), r.lost);
        Ok(Losses::of(read + lost, read, TRUNCATED).with_cut_end(self.package.cut))
    }

    fn index(&mut self, c: usize) -> Result<&[ScanEntry]> {
        Ok(&self.run(c)?.index)
    }

    fn scan(&mut self, c: usize, k: usize) -> Result<Spectrum> {
        self.row(c, k)?;
        let Some((_, run)) = &self.run else {
            return Err(bad("c", c));
        };
        let found = run.points(&mut self.package.file, &run.scans[k], &self.limits)?;
        let mut points = Vec::with_capacity(found.len());
        for (at, y) in found {
            let point = u32::try_from(at).ok().zip(i32::try_from(y).ok());
            let (at, y) = point.ok_or_else(|| broken("a point of a scan is out of range"))?;
            points.push((at, 0, y));
        }
        let mz = run.mz(k);
        let mz = |at: u32| Some(mz(i64::from(at))).filter(|m| *m > 0.0);
        let bins = tof_frames::sum(&tof_frames::finished(points, mz));
        Ok(tof_frames::spectrum(k, &run.index[k], &bins, mz))
    }

    fn scan_header(&mut self, c: usize, k: usize) -> Result<Vec<Field>> {
        let run = self.row(c, k)?;
        let s = &run.scans[k];
        let f = &run.channels.functions[s.function];
        let field = |name: &str, value: String, unit: Option<&str>| Field {
            name: name.into(),
            valore: value,
            unita: unit.map(Into::into),
            cv: None,
        };
        let mut out = vec![
            field("function", f.number.to_string(), None),
            field("scan", (s.row + 1).to_string(), None),
        ];
        if let Some((a, b)) = f.range {
            out.push(field("scan range", format!("{a}-{b}"), Some("m/z")));
        }
        match run.energy(s) {
            Some((a, b)) if a != b => {
                let ramp = format!("{a}-{b}");
                out.push(field("collision energy ramp", ramp, Some("eV")));
            }
            Some((a, _)) => out.push(field("collision energy", a.to_string(), Some("eV"))),
            None => {}
        }
        let positive = |name| run.value(s, name).filter(|v| *v > 0.0);
        let more = [
            ("cone voltage", "coneVoltageVector", "V"),
            ("scan time", "scanTimeVector", "s"),
        ];
        for (name, column, unit) in more {
            if let Some(v) = positive(column) {
                out.push(field(name, v.to_string(), Some(unit)));
            }
        }
        if let Some(r) = f.resolution {
            out.push(field("nominal resolution", r.to_string(), None));
        }
        if f.is_lock() {
            out.push(field("role", "lock mass reference".into(), None));
        } else if f.is_high() {
            let text = "MSe, no precursor selection";
            out.push(field("acquisition", text.into(), None));
        }
        if let Some(p) = run.index[k].precursore {
            out.push(field("precursor", p.to_string(), Some("m/z")));
        }
        if let (Some(r), Some(l)) = (run.ratio(k), &run.lock) {
            let by = match l.origin {
                Origin::Table => "lock mass correction (UNIFI table)",
                Origin::Scans => "lock mass correction (measured by mzLab)",
            };
            out.push(field(by, ppm(r).to_string(), Some("ppm")));
        }
        if run.left_out(k) {
            out.push(field(LOCK, OFF.into(), None));
        }
        Ok(out)
    }

    fn scan_extra(&mut self, c: usize, k: usize, s: &Spectrum) -> SpectrumExtra {
        let Ok(run) = self.row(c, k) else {
            return SpectrumExtra::default();
        };
        let row = &run.scans[k];
        let fragmented = s.level > 1;
        let energy = run.energy(row).filter(|_| fragmented);
        let mut params = Vec::new();
        if let Some((a, b)) = energy.filter(|(a, b)| a != b) {
            params.push(("collision energy ramp (eV)".into(), format!("{a}-{b}")));
        }
        if let Some(r) = run.ratio(k) {
            params.push(("lock mass correction (ppm)".into(), ppm(r).to_string()));
        }
        if run.left_out(k) {
            params.push((LOCK.into(), OFF.into()));
        }
        SpectrumExtra {
            window: run.channels.functions[row.function].range,
            // of a ramp, its middle
            ce: energy.map(|(a, b)| (a + b) / 2.0),
            beam: fragmented,
            params,
            ..SpectrumExtra::default()
        }
    }

    fn chromatograms(&mut self, c: usize) -> Result<Vec<ChromatogramEntry>> {
        Ok(self.lines(c)?.into_iter().map(|l| l.1).collect())
    }

    fn chromatogram(&mut self, c: usize, id: &str) -> Result<Chromatogram> {
        let lines = self.lines(c)?;
        let found = lines.into_iter().enumerate().find(|(_, l)| l.1.id == id);
        let (index, (line, entry)) =
            found.ok_or_else(|| Error::new("err.channel.unknown").with("id", id))?;
        let Some((_, run)) = &self.run else {
            return Err(bad("c", c));
        };
        let of = |keep: &dyn Fn(usize) -> bool, value: fn(&ScanEntry) -> f64| {
            let rows = run.index.iter().zip(&run.scans);
            rows.filter(|(_, s)| keep(s.function))
                .map(|(e, _)| (e.rt, value(e)))
                .unzip()
        };
        // the lock mass is another flow, sprayed now and then: it is not of the chromatogram
        let analytes = |i: usize| !run.channels.functions[i].is_lock();
        let (time, intensity) = match line {
            Line::Tic => of(&analytes, |e| e.tic),
            Line::Bpc => of(&analytes, |e| e.base_peak.unwrap_or(0.0)),
            Line::Lock(i) => of(&|f| f == i, |e| e.tic),
            Line::Trace(i) => {
                let t = &run.channels.traces[i];
                let (time, mut y) = run.trace(&mut self.package, t, &self.limits)?;
                if entry.tipo == ChromKind::Pressure {
                    // UNIFI writes no unit: its pumps count in psi, as the limits of the method do
                    let by = pascal_per(&t.unit).or_else(|| pascal_per("psi"));
                    y.iter_mut().for_each(|v| *v *= by.unwrap_or(1.0));
                }
                (time, y)
            }
        };
        Ok(Chromatogram {
            index,
            id: entry.id,
            kind: entry.tipo,
            q1: None,
            q3: None,
            unit: entry.unita,
            time,
            intensity,
        })
    }

    fn method(&mut self, c: usize) -> Result<String> {
        Ok(self.about(c)?.document())
    }

    fn mzml_header(&mut self, c: usize) -> Result<Option<Header>> {
        Ok(Some(self.about(c)?.header()))
    }
}
