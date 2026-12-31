//! An mzData file (PSI, version 1.05 and 1.04) as a `Reader`: spectra with level, retention time, polarity and precursors, TIC and BPC chromatograms computed from the
//! scans, the header of the file as `method/1`. One pass over the bytes finds each `<spectrum>`; `scan(c, k)` reads only the bytes of spectrum `k` (`mzdata_scan.rs`).
//! The file may be named `.xml` (as the PSI samples are) or `.mzdata`; the content decides. Input only: mzLab writes mzML. Written from the mzData schema.

use std::cell::RefCell;

use mzlab_core::error::{Error, Result};
use mzlab_core::idxread::ReadAt;
use mzlab_core::method::{self, obj, sha1_hex, text, Source, SrcFile, V};
use mzlab_core::mzml::{ChromKind, Chromatogram, Spectrum};
use mzlab_core::mzmlwrite::{activation_from_name, Header, Precursore, SpectrumExtra};
use mzlab_core::readers::{
    losses_if_cut, ChromatogramEntry, Fiducia, Field, FileSet, Format, Limits, Losses, Position,
    Reader, ReaderEntry, Sample, ScanEntry, CONTRATTO,
};

use super::cut_end::unclosed;
use super::mzdata_head::{cabin, Cabin};
use super::mzdata_pass::{pass, Row};
use super::mzdata_scan::{self as sc, Desc};
use super::mzml_extra::{by_id, has_scan};
use super::mzxml_scan::{attr, name, tags};

const HEAD: usize = 4096;
/// The most bytes of the start of a spectrum read to learn its description.
const DESC_MAX: u64 = 1 << 20;
const UNITS: &str = "number of detector counts";

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "mzdata",
    contratto: CONTRATTO,
    // `.xml` alone is not listed: it is any XML (the folders of the makers hold many), so the content decides. MassHunter exports `x.mzdata.xml`
    estensioni: &[".mzdata", ".mzdata.xml"],
    riconosci: recognize,
    open,
};

fn member(fs: &FileSet) -> Option<usize> {
    fs.find(".mzdata").or_else(|| fs.find(".xml"))
}

fn recognize(fs: &mut FileSet) -> Fiducia {
    let Some(i) = member(fs) else {
        return Fiducia::No;
    };
    let head = fs.testa(i, HEAD);
    if String::from_utf8_lossy(&head).contains("<mzData") {
        Fiducia::Si
    } else {
        Fiducia::No
    }
}

pub struct MzdataReader {
    data: Box<dyn ReadAt>,
    dim: u64,
    name: String,
    limits: Limits,
    samples: Vec<Sample>,
    rows: Vec<Row>,
    indice: Vec<ScanEntry>,
    bpi: Vec<f64>,
    summed: bool,
    dropped: usize,
    /// Some spectrum states its time: without one the times of the index are a 0 that stands for "not stated".
    timed: bool,
    /// The file ends before its root element closes.
    cut: bool,
    declared: usize,
    cabin: Cabin,
    /// The positions of `indice` sorted by id.
    by_id: Vec<u32>,
    sha1: Option<Option<String>>,
    last: RefCell<Option<(usize, SpectrumExtra)>>,
}

fn rd(data: &mut dyn ReadAt, da: u64, n: u64) -> Result<Vec<u8>> {
    let mut b = Vec::new();
    b.try_reserve_exact(usize::try_from(n).map_err(|_| Error::memory_budget())?)
        .map_err(|_| Error::memory_budget())?;
    b.resize(n as usize, 0);
    data.read_at(da, &mut b)?;
    Ok(b)
}

fn native(d: &Desc, k: usize) -> String {
    if d.id.is_empty() {
        format!("scan={}", k + 1)
    } else {
        format!("scan={}", d.id)
    }
}

/// The filter of a spectrum: its scan mode when it is not a plain scan (the SRM traces are found by it).
fn filter(d: &Desc) -> String {
    let m = d.scan_mode.to_ascii_lowercase();
    if ["sim", "srm", "mrm", "crm"].iter().any(|x| m.contains(x)) {
        d.scan_mode.clone()
    } else {
        String::new()
    }
}

impl MzdataReader {
    fn one(&self, c: usize) -> Result<()> {
        (c == 0)
            .then_some(())
            .ok_or_else(|| Error::new("error.badIndex").with("c", c))
    }

    fn byte(&mut self, k: usize) -> Result<Vec<u8>> {
        let r = *self
            .rows
            .get(k)
            .ok_or_else(|| Error::new("error.badIndex").with("k", k))?;
        if r.end - r.start > self.limits.byte {
            return Err(Error::fixed_limit("mzData spectrum", self.limits.byte));
        }
        rd(self.data.as_mut(), r.start, r.end - r.start)
    }

    /// The two arrays of spectrum `k` and whether the intensities are 64-bit.
    fn arrays(&mut self, k: usize) -> Result<(Vec<f64>, Vec<f64>, bool)> {
        let byte = self.byte(k)?;
        let t = String::from_utf8_lossy(&byte);
        sc::arrays(&t, &self.limits)
    }

    fn sums(&mut self) -> Result<()> {
        if self.summed {
            return Ok(());
        }
        for k in 0..self.indice.len() {
            let (_, it, wide) = match self.arrays(k) {
                // a damaged spectrum has no sums: not a number, so that the guard of the readers counts it and never shows a 0
                Err(e) if ["err.file.xml", "err.file.base64"].contains(&e.key) => {
                    self.indice[k].tic = f64::NAN;
                    continue;
                }
                a => a?,
            };
            let y = |&x: &f64| if wide { x } else { f64::from(x as f32) };
            self.indice[k].tic = it.iter().map(y).sum();
            self.bpi[k] = it.iter().map(y).fold(0.0, f64::max);
        }
        self.summed = true;
        Ok(())
    }

    fn extra(&self, d: &Desc) -> SpectrumExtra {
        let precursors = d
            .precursors
            .iter()
            .filter_map(|p| {
                let mz = p.mz?;
                let r = format!("scan={}", p.spectrum_ref);
                Some(Precursore {
                    selected_mz: Some(mz),
                    charge: p.charge.map(|z| z as i32).filter(|&z| z > 0),
                    intensity: p.intensity,
                    iso_target: Some(mz),
                    activation: activation_from_name(&p.method)
                        .map(|(a, n)| vec![(a.to_string(), n.to_string())])
                        .unwrap_or_default(),
                    energy: p.energy.map(|e| ("MS:1000045".to_string(), e)),
                    spectrum_ref: (!p.spectrum_ref.is_empty()
                        && has_scan(&self.indice, &self.by_id, &r))
                    .then_some(r),
                    ..Precursore::default()
                })
            })
            .collect();
        SpectrumExtra {
            sim: d.scan_mode.to_ascii_lowercase().contains("sim"),
            window: d.window,
            precursors,
            untimed: !self.timed,
            ..SpectrumExtra::default()
        }
    }

    fn sha1(&mut self) -> Option<String> {
        if self.sha1.is_none() {
            let dim = self.dim;
            self.sha1 = Some(sha1_hex(&mut self.data, dim).ok());
        }
        self.sha1.clone().flatten()
    }

    fn document(&mut self) -> String {
        let sha1 = self.sha1();
        let src = Source {
            format: "mzdata",
            files: vec![SrcFile {
                name: self.name.clone(),
                sha1,
                bytes: self.dim,
            }],
            sample: None,
        };
        let c = &self.cabin;
        let software = c
            .software
            .iter()
            .filter_map(|(n, v)| obj(vec![("name", text(n)), ("version", text(v))]))
            .collect();
        let s = |t: &Option<String>| t.as_deref().and_then(text);
        obj(vec![
            ("schema", Some(V::s(method::SCHEMA))),
            ("origin", method::origin(&src, None)),
            (
                "instrument",
                obj(vec![
                    ("model", s(&c.model)),
                    ("software", Some(V::Arr(software))),
                ]),
            ),
            (
                "ms",
                obj(vec![("source", obj(vec![("type", s(&c.source))]))]),
            ),
        ])
        .map_or_else(String::new, |d| d.json())
    }
}

impl Reader for MzdataReader {
    fn format(&self) -> Format {
        Format::Altro("mzdata")
    }

    fn samples(&self) -> &[Sample] {
        &self.samples
    }

    fn missing(&mut self, c: usize) -> usize {
        if c != 0 {
            return 0;
        }
        self.declared
            .saturating_sub(self.indice.len())
            .max(self.dropped)
    }

    fn losses(&mut self, c: usize) -> Result<Losses> {
        Ok(losses_if_cut(self.cut, self, c)?.with_no_times(!self.timed))
    }

    fn index(&mut self, c: usize) -> Result<&[ScanEntry]> {
        self.one(c)?;
        self.sums()?;
        Ok(&self.indice)
    }

    fn scan(&mut self, c: usize, k: usize) -> Result<Spectrum> {
        self.one(c)?;
        let (mz, it, wide) = self.arrays(k)?;
        let byte = self.byte(k)?;
        let t = String::from_utf8_lossy(&byte);
        let d = sc::desc(&t)?;
        if let Some(why) = d.broken {
            return Err(Error::new("err.file.xml").with("detail", why));
        }
        *self.last.borrow_mut() = Some((k, self.extra(&d)));
        let v = self
            .indice
            .get(k)
            .cloned()
            .ok_or_else(|| Error::new("error.badIndex").with("k", k))?;
        let mut s = Spectrum {
            index: k,
            id: v.id,
            level: v.livello,
            rt: v.rt,
            polarity: v.polarita,
            profile: d.profile,
            filter: v.filtro,
            precursor: v.precursore,
            intensity: it.iter().map(|&x| x as f32).collect(),
            wide: wide.then_some(it),
            mz,
        };
        crate::order::sort_points(&mut s, &mut []);
        Ok(s)
    }

    fn scan_header(&mut self, c: usize, k: usize) -> Result<Vec<Field>> {
        self.one(c)?;
        let byte = self.byte(k)?;
        let t = String::from_utf8_lossy(&byte);
        let d = sc::desc(&t)?;
        let f = |n: &str, v: String| Field {
            name: n.into(),
            valore: v,
            unita: None,
            cv: None,
        };
        let mut out = vec![f("id", d.id.clone())];
        out.extend(d.level.map(|l| f("msLevel", l.to_string())));
        out.extend(d.rt.map(|r| f("TimeInMinutes", r.to_string())));
        for p in &d.precursors {
            out.extend(p.mz.map(|m| f("precursor.MassToChargeRatio", m.to_string())));
            out.extend(p.charge.map(|m| f("precursor.ChargeState", m.to_string())));
            out.extend(
                p.energy
                    .map(|m| f("precursor.CollisionEnergy", m.to_string())),
            );
        }
        Ok(out)
    }

    fn chromatograms(&mut self, c: usize) -> Result<Vec<ChromatogramEntry>> {
        self.one(c)?;
        Ok(["TIC", "BPC"]
            .into_iter()
            .zip([ChromKind::Tic, ChromKind::Bpc])
            .map(|(id, tipo)| ChromatogramEntry {
                id: id.into(),
                tipo,
                unita: UNITS.into(),
                terms: Default::default(),
            })
            .collect())
    }

    fn chromatogram(&mut self, c: usize, id: &str) -> Result<Chromatogram> {
        self.one(c)?;
        let (tic, kind, index) = match id {
            "TIC" => (true, ChromKind::Tic, 0),
            "BPC" => (false, ChromKind::Bpc, 1),
            _ => return Err(Error::new("err.channel.unknown").with("id", id)),
        };
        self.sums()?;
        // a damaged spectrum (`sums`) gives no point
        let whole = || (0..self.indice.len()).filter(|&k| !self.indice[k].tic.is_nan());
        let one: Vec<usize> = whole().filter(|&k| self.indice[k].livello == 1).collect();
        let k = if one.is_empty() {
            whole().collect()
        } else {
            one
        };
        // a spectrum whose time is no time takes the one before it, as its row does behind the readers' guard
        let mut last = 0.0;
        let time = k
            .iter()
            .map(|&i| {
                let rt = self.indice[i].rt;
                last = if rt.is_finite() { rt } else { last };
                last
            })
            .collect();
        Ok(Chromatogram {
            index,
            id: id.to_string(),
            kind,
            q1: None,
            q3: None,
            unit: UNITS.to_string(),
            time,
            intensity: k
                .iter()
                .map(|&i| if tic { self.indice[i].tic } else { self.bpi[i] })
                .collect(),
        })
    }

    fn method(&mut self, c: usize) -> Result<String> {
        self.one(c)?;
        Ok(self.document())
    }

    fn mzml_header(&mut self, c: usize) -> Result<Option<Header>> {
        self.one(c)?;
        let doc = self.document();
        let sha1 = self.sha1();
        let c = &self.cabin;
        let mut h = Header {
            run: c.sample.clone().unwrap_or_else(|| {
                self.name
                    .rsplit_once('.')
                    .map_or(&*self.name, |(s, _)| s)
                    .to_string()
            }),
            software: ("mzLab".into(), env!("CARGO_PKG_VERSION").into()),
            instrument: c.model.clone().map(|m| ("MS:1000031".to_string(), m)),
            ..Header::default()
        };
        for (k, v, acc, cv) in [
            ("source", &c.source, "MS:1000008", "ionization type"),
            ("analyzer", &c.analyzer, "MS:1000443", "mass analyzer type"),
            ("detector", &c.detector, "MS:1000026", "detector type"),
        ] {
            if let Some(v) = v {
                h.components
                    .push((k.to_string(), acc.to_string(), format!("{cv}: {v}")));
            }
        }
        h.sources.push(self.name.clone());
        h.source_sha1.extend(sha1);
        h.extra_software = c
            .software
            .iter()
            .map(|(n, v)| ("MS:1000799".to_string(), n.clone(), v.clone()))
            .collect();
        h.run_params.push((method::USERPARAM.to_string(), doc));
        Ok(Some(h))
    }

    fn extra_mzml(&self, s: &Spectrum) -> SpectrumExtra {
        match self.last.borrow().as_ref() {
            Some((k, e)) if *k == s.index => e.clone(),
            _ => SpectrumExtra::default(),
        }
    }
}

/// The index entries of the spectra, from the description at the start of each (the arrays are not read), and whether one of them states its time.
fn build_index(data: &mut Box<dyn ReadAt>, rows: &[Row]) -> Result<(Vec<ScanEntry>, bool)> {
    let mut index = Vec::with_capacity(rows.len());
    let mut timed = false;
    for (k, r) in rows.iter().enumerate() {
        let mut n = 16384u64.min(r.end - r.start);
        let b = loop {
            let b = rd(data.as_mut(), r.start, n)?;
            let whole = n >= r.end - r.start || n >= DESC_MAX;
            if whole || String::from_utf8_lossy(&b).contains("</spectrumDesc>") {
                break b;
            }
            n = (n * 4).min(r.end - r.start);
        };
        let t = String::from_utf8_lossy(&b);
        let d = sc::desc(&t)?;
        let broken = d.broken.is_some();
        timed |= d.rt.is_some() || broken;
        // a level that cannot be read: a precursor still says that it is not an MS1
        let level = d
            .level
            .or((broken && !d.precursors.is_empty()).then_some(2));
        index.push(ScanEntry {
            id: native(&d, k),
            rt: d.rt.unwrap_or(if broken { f64::NAN } else { 0.0 }),
            livello: level.unwrap_or(1).max(1),
            polarita: d.polarity,
            tic: 0.0,
            base_peak: None,
            filtro: filter(&d),
            precursore: d.precursors.iter().rev().find_map(|p| p.mz),
            position: Some(Position {
                membro: 0,
                offset: r.start,
                length: u32::try_from(r.end - r.start).map_err(|_| Error::memory_budget())?,
            }),
        });
    }
    Ok((index, timed))
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let i = member(&fs).ok_or_else(|| fs.not_accepted())?;
    let refused = fs.not_accepted();
    let m = fs.members.get_mut(i).ok_or(refused)?;
    let name = m
        .name
        .rsplit(['/', '\\'])
        .next()
        .unwrap_or("x.xml")
        .to_string();
    let dim = m.dim;
    let sha1 = m.sha1.take().map(Some);
    let mut data: Box<dyn ReadAt> = std::mem::replace(&mut m.data, Box::new(Vec::<u8>::new()));
    let cut = unclosed(&mut *data, dim, "mzData")?;
    let (rows, dropped) = pass(&mut data, dim, limits)?;
    if rows.is_empty() {
        return Err(Error::new("err.file.xml").with("detail", "no spectra"));
    }
    let head = rd(&mut data, 0, rows[0].start.min(DESC_MAX))?;
    let head = String::from_utf8_lossy(&head).into_owned();
    let mut declared = 0usize;
    tags(&head, &mut |g, _| {
        if name_is(g, "spectrumList") {
            declared = attr(g, "count").trim().parse().unwrap_or(0);
        }
        true
    });
    // `<spectrumList count>` sits before the first spectrum, in the head read above
    let (index, timed) = build_index(&mut data, &rows)?;
    let bpi = vec![0.0; index.len()];
    let stem = mzlab_core::runname::cut(&name)
        .or_else(|| Some(name.rsplit_once('.')?.0))
        .unwrap_or(&name)
        .to_string();
    Ok(Box::new(MzdataReader {
        data,
        dim,
        name,
        limits: *limits,
        samples: vec![Sample {
            id: 1,
            name: stem,
            scansioni: index.len(),
            size: None,
        }],
        rows,
        by_id: by_id(&index),
        indice: index,
        bpi,
        summed: false,
        dropped,
        timed,
        cut,
        declared,
        cabin: cabin(&head),
        sha1,
        last: RefCell::new(None),
    }))
}

fn name_is(g: &str, n: &str) -> bool {
    name(g) == n
}
