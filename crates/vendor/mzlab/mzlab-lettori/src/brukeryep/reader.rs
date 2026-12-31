//! A Bruker `.d` folder with `Analysis.yep` as a `Reader`: the points from the profile block of each spectrum, or from its lines when it has no profile (as msconvert does).

use super::blocks::{self, Block, Source, MAGIC};
use super::broken;
use super::header::{Texts, YepHeader};
use super::params::{self, Dictionary, Values};
use super::spectrum;
use crate::bruker::lc::Lc;
use mzlab_core::error::{Error, Result};
use mzlab_core::method::{sha1_dyn, SrcFile};
use mzlab_core::mzml::{ChromKind, Chromatogram, Spectrum};
use mzlab_core::mzmlwrite::{Header, Precursore, SpectrumExtra};
use mzlab_core::readers::{
    ChromatogramEntry, Fiducia, Field, FileSet, Format, Limits, Losses, Reader, ReaderEntry,
    Sample, ScanEntry, CONTRATTO, SPECTRUM_DAMAGED, TRUNCATED,
};
use mzlab_core::wiff::dad::DadData;
use std::collections::BTreeMap;

const UNITS: &str = "number of detector counts";
/// The `id` of `ENTRY`.
const ID: &str = ENTRY.id;

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "bruker-yep",
    contratto: CONTRATTO,
    estensioni: &[".d"],
    riconosci: recognize,
    open,
};

/// A folder with `Analysis.yep`; one that does not start as such a file is `Forse`, and `open` says what is wrong.
fn recognize(fs: &mut FileSet) -> Fiducia {
    match fs.find("analysis.yep") {
        Some(i) if fs.testa(i, MAGIC.len()) == MAGIC => Fiducia::Si,
        Some(_) => Fiducia::Forse,
        None => Fiducia::No,
    }
}

fn open(fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    YepReader::open(fs, limits).map(|r| Box::new(r) as Box<dyn Reader>)
}

/// The `.d` folder of a member (`\` in a folder picked on Windows).
fn folder(name: &str) -> &str {
    name.rsplit_once(['/', '\\']).map_or(name, |x| x.0)
}

/// Where the points of a spectrum are, and what its mzML says beside them.
struct Row {
    block: Block,
    profile: bool,
    window: Option<(f64, f64)>,
    precursors: Vec<Precursore>,
}

impl Row {
    fn read(
        number: u32,
        block: Block,
        s: &spectrum::Block,
        names: &Dictionary,
        limits: &Limits,
    ) -> Result<(Row, ScanEntry)> {
        let (_, y) = s.points(limits)?;
        let value = |n: &str| names.number(&s.values, n);
        let level = s.precursors.len() as u8 + 1;
        let precursore = s.precursors.last().copied();
        let filtro = match precursore {
            None => "ITMS MS".to_string(),
            Some(p) => format!("ITMS MS{level} {p:.4}"),
        };
        // the totals of the file are of the spectrum before the rolling average, which the points already have
        let entry = ScanEntry {
            id: format!("scan={number}"),
            rt: s.minutes(),
            livello: level,
            polarita: match value("iIonNeg") {
                Some(0.0) => 1,
                Some(1.0) => -1,
                _ => 0,
            },
            tic: y.iter().sum(),
            base_peak: Some(y.iter().copied().fold(0.0, f64::max)),
            filtro,
            precursore,
            position: None,
        };
        let row = Row {
            block,
            profile: s.profile,
            window: value("rScanBegin")
                .zip(value("rScanEnd"))
                .filter(|w| w.0 < w.1),
            precursors: chain(&s.precursors, &s.values, names),
        };
        Ok((row, entry))
    }
}

/// The isolation of every stage, with the width, the charge and the fragmentation the parameters give.
fn chain(precursors: &[f64], values: &Values, names: &Dictionary) -> Vec<Precursore> {
    let value = |n: &str| names.number(values, n);
    let same = |v: f64, mz: f64| (v - mz).abs() < 1e-3;
    let one = |(k, &mz): (usize, &f64)| {
        let stage = k + 2;
        // an isolation chosen by the instrument is `rMassAto2`; one of the method `rIsolMass101R` (stage 1, ion 01)
        let auto = value(&format!("rMassAto{stage}")).is_some_and(|v| same(v, mz));
        let fixed = (1..=10)
            .map(|i| format!("{}{i:02}R", k + 1))
            .find(|n| value(&format!("rIsolMass{n}")).is_some_and(|v| same(v, mz)));
        let width = match &fixed {
            _ if auto => value("rIslWdthRep"),
            Some(n) => value(&format!("rIsolWidth{n}")),
            None => None,
        };
        let half = width.filter(|w| *w > 0.0).map(|w| w / 2.0);
        let charge = value(&format!("iTrgChrgAto{stage:02}")).filter(|z| auto && *z > 0.0);
        let whole = fixed.is_some_and(|n| value(&format!("iOnFrag{n}")) == Some(0.0));
        // with its source of reagent ions on, the trap may transfer electrons: the file is not known to say which spectra
        let known = !whole && value("iEtdSourceOn") != Some(1.0);
        Precursore {
            selected_mz: Some(mz),
            charge: charge.map(|z| z as i32),
            iso_target: Some(mz),
            iso_lower: half,
            iso_upper: half,
            activation: known
                .then(|| ("MS:1000133".into(), "collision-induced dissociation".into()))
                .into_iter()
                .collect(),
            ms_level: (precursors.len() > 1).then_some(k as u8 + 1),
            ..Precursore::default()
        }
    };
    precursors.iter().enumerate().map(one).collect()
}

struct YepReader {
    name: String,
    source: Source,
    limits: Limits,
    names: Dictionary,
    header: YepHeader,
    rows: Vec<Row>,
    index: Vec<ScanEntry>,
    samples: Vec<Sample>,
    /// Spectra that cannot be read, and why.
    missing: usize,
    cause: &'static str,
    sha1: Option<Option<String>>,
    lc: Lc,
    start_damaged: bool,
}

/// The blocks of the run by what they hold.
#[derive(Default)]
struct Parts {
    texts: Texts,
    names: Dictionary,
    /// Number of a spectrum -> its profile and its lines.
    spectra: BTreeMap<u32, [Option<Block>; 2]>,
    /// The table at the end is there.
    finished: bool,
}

impl Parts {
    fn new(src: &mut Source, list: &[Block], limits: &Limits) -> Result<Parts> {
        let mut out = Parts::default();
        for b in list {
            let t = &mut out.texts;
            let into = match (b.kind, b.spectrum, b.part) {
                (blocks::RUN, ..) => &mut t.run,
                (blocks::WRITER, ..) => &mut t.writer,
                (blocks::DEVICE, ..) => &mut t.device,
                (blocks::INSTRUMENT, ..) => &mut t.instrument,
                (blocks::SAMPLE, ..) => &mut t.sample,
                (blocks::SPECTRUM, 0, blocks::DICTIONARY) => {
                    out.names = Dictionary::new(&src.read(b, limits)?);
                    continue;
                }
                (blocks::SPECTRUM, n @ 1.., p @ (blocks::PROFILE | blocks::LINES)) => {
                    let k = usize::from(p == blocks::LINES);
                    out.spectra.entry(n).or_default()[k] = Some(*b);
                    continue;
                }
                (blocks::TABLE, ..) => {
                    out.finished = true;
                    continue;
                }
                _ => continue,
            };
            // the texts are a courtesy: a run without them still opens
            if let Ok(d) = src.read(b, limits) {
                if into.is_empty() {
                    *into = params::texts(&d);
                }
                if b.kind == blocks::RUN && t.started.is_none() {
                    t.started = params::date(&d);
                }
            }
        }
        Ok(out)
    }
}

impl YepReader {
    fn open(mut fs: FileSet, limits: &Limits) -> Result<YepReader> {
        let i = fs.find("analysis.yep").ok_or_else(|| fs.not_accepted())?;
        // an overwritten start is no reason to give up: the blocks after it are found by their marker
        let start_damaged = fs.testa(i, MAGIC.len()) != MAGIC;
        let lc = Lc::take(&mut fs, limits);
        let i = fs.find("analysis.yep").ok_or_else(|| fs.not_accepted())?;
        let m = fs.members.remove(i);
        let mut source = Source {
            data: m.data,
            dim: m.dim,
        };
        let (list, cut) = source.blocks(limits)?;
        let parts = Parts::new(&mut source, &list, limits)?;
        let cut = cut || !parts.finished;
        let (mut rows, mut index) = (Vec::new(), Vec::new());
        let mut first = None;
        for (&n, of) in &parts.spectra {
            let Some((block, profile)) = pick(of) else {
                continue;
            };
            let read = source
                .read(&block, limits)
                .and_then(|d| spectrum::Block::new(d, profile))
                .and_then(|s| Ok((Row::read(n, block, &s, &parts.names, limits)?, s.values)));
            if let Ok(((row, entry), values)) = read {
                rows.push(row);
                index.push(entry);
                first.get_or_insert(values);
            }
        }
        if rows.is_empty() {
            return Err(broken("no spectrum"));
        }
        // the spectra are numbered from 1 without a gap
        let last = parts.spectra.keys().next_back().map_or(0, |&n| n as usize);
        let missing = last.saturating_sub(rows.len()).min(limits.entries);
        Ok(YepReader {
            samples: vec![Sample {
                id: 0,
                name: folder(&m.name).to_string(),
                scansioni: rows.len(),
                size: None,
            }],
            header: YepHeader::new(parts.texts, &parts.names, &first.unwrap_or_default()),
            name: m.name,
            source,
            limits: *limits,
            names: parts.names,
            rows,
            index,
            missing: missing.max(usize::from(cut)),
            cause: if cut { TRUNCATED } else { SPECTRUM_DAMAGED },
            sha1: None,
            lc,
            start_damaged,
        })
    }

    fn one(&self, c: usize) -> Result<()> {
        (c == 0)
            .then_some(())
            .ok_or_else(|| Error::new("error.badIndex").with("c", c))
    }

    fn block(&mut self, k: usize) -> Result<spectrum::Block> {
        let r = self
            .rows
            .get(k)
            .ok_or_else(|| Error::new("error.badIndex").with("k", k))?;
        let (block, profile) = (r.block, r.profile);
        spectrum::Block::new(self.source.read(&block, &self.limits)?, profile)
    }

    fn files(&mut self) -> Vec<SrcFile> {
        let src = &mut self.source;
        let sha1 = self
            .sha1
            .get_or_insert_with(|| sha1_dyn(&mut *src.data, src.dim).ok());
        let mut out = vec![SrcFile {
            name: self.name.clone(),
            sha1: sha1.clone(),
            bytes: src.dim,
        }];
        out.extend(self.lc.files());
        out
    }
}

/// The profile of a spectrum, or its lines.
fn pick(of: &[Option<Block>; 2]) -> Option<(Block, bool)> {
    of[0].map(|b| (b, true)).or(of[1].map(|b| (b, false)))
}

impl Reader for YepReader {
    fn format(&self) -> Format {
        Format::Altro(ID)
    }

    fn not_carried(&self) -> &'static [(&'static str, &'static str)] {
        crate::not_carried::BRUKER_YEP
    }

    fn samples(&self) -> &[Sample] {
        &self.samples
    }

    fn missing(&mut self, _c: usize) -> usize {
        self.missing
    }

    fn losses(&mut self, c: usize) -> Result<Losses> {
        self.one(c)?;
        let n = self.rows.len();
        let l = Losses::of(n + self.missing, n, self.cause);
        Ok(self.lc.told(l.with_start_damaged(self.start_damaged)))
    }

    fn index(&mut self, c: usize) -> Result<&[ScanEntry]> {
        self.one(c)?;
        Ok(&self.index)
    }

    fn scan(&mut self, c: usize, k: usize) -> Result<Spectrum> {
        self.one(c)?;
        let s = self.block(k)?;
        let (mz, y) = s.points(&self.limits)?;
        let e = &self.index[k];
        Ok(Spectrum {
            index: k,
            id: e.id.clone(),
            level: e.livello,
            rt: e.rt,
            polarity: e.polarita,
            profile: s.profile,
            filter: e.filtro.clone(),
            precursor: e.precursore,
            mz,
            intensity: y.iter().map(|&v| v as f32).collect(),
            wide: y.iter().any(|&v| f64::from(v as f32) != v).then_some(y),
        })
    }

    /// Every parameter the instrument wrote for the spectrum.
    fn scan_header(&mut self, c: usize, k: usize) -> Result<Vec<Field>> {
        self.one(c)?;
        let values = self.block(k)?.values;
        let field = |(d, raw): (&params::Definition, [u8; 4])| Field {
            name: d.label().to_string(),
            valore: d.word(raw),
            unita: Some(d.unit.clone()).filter(|u| !u.is_empty()),
            cv: None,
        };
        Ok(self.names.known(&values).map(field).collect())
    }

    fn chromatograms(&mut self, c: usize) -> Result<Vec<ChromatogramEntry>> {
        self.one(c)?;
        let one = |(id, tipo): (&str, ChromKind)| ChromatogramEntry {
            id: id.into(),
            tipo,
            unita: UNITS.into(),
            terms: Default::default(),
        };
        Ok([("TIC", ChromKind::Tic), ("BPC", ChromKind::Bpc)]
            .into_iter()
            .map(one)
            .chain(self.lc.entries())
            .collect())
    }

    /// TIC and BPC of the MS scans (of every scan in a run with none).
    fn chromatogram(&mut self, c: usize, id: &str) -> Result<Chromatogram> {
        self.one(c)?;
        let (index, kind) = match id {
            "TIC" => (0, ChromKind::Tic),
            "BPC" => (1, ChromKind::Bpc),
            _ => return self.lc.trace(id, 2),
        };
        let ms1 = self.index.iter().any(|e| e.livello == 1);
        let rows = || self.index.iter().filter(|e| !ms1 || e.livello == 1);
        let y = |e: &ScanEntry| match index {
            0 => e.tic,
            _ => e.base_peak.unwrap_or(0.0),
        };
        Ok(Chromatogram {
            index,
            id: id.into(),
            kind,
            q1: None,
            q3: None,
            unit: UNITS.into(),
            time: rows().map(|e| e.rt).collect(),
            intensity: rows().map(y).collect(),
        })
    }

    fn dad_data(&mut self, c: usize) -> Result<Option<DadData>> {
        self.one(c)?;
        Ok(self.lc.dad())
    }

    fn method(&mut self, c: usize) -> Result<String> {
        self.one(c)?;
        let f = self.files();
        Ok(self.header.document(f))
    }

    fn mzml_header(&mut self, c: usize) -> Result<Option<Header>> {
        self.one(c)?;
        let f = self.files();
        Ok(Some(self.header.mzml(folder(&self.name), f)))
    }

    fn extra_mzml(&self, s: &Spectrum) -> SpectrumExtra {
        let Some(r) = self.rows.get(s.index) else {
            return SpectrumExtra::default();
        };
        SpectrumExtra {
            window: r.window,
            precursors: r.precursors.clone(),
            ..SpectrumExtra::default()
        }
    }
}
