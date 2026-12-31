//! An mzXML file (ISB, versions 1.x to 3.x; 1.x has `<msRun>` as its root) as a `Lettore`: spectra with level, precursor, polarity and retention time, TIC and BPC chromatograms computed from the scans, the header of the file
//! as `method/1`. The index comes from `<index name="scan">` or from one pass over the bytes (`mzxml_index.rs`); `scansione(c, k)` reads only the bytes of scan `k` (`mzxml_scan.rs`).
//! SRM/MRM scans become chromatograms through `mzlab_lettori::srm::SrmFromScans`, which wraps every reader of this crate. Written from the mzXML schema (ISB); not from any program's code.

use std::cell::RefCell;

use super::cut_end::unclosed;
use super::mzxml_entry::entry;
use super::mzxml_extra::{extra_of, profile};
use super::mzxml_header::{self as header, Cabin};
use super::mzxml_index::{self, Row};
use super::mzxml_precursors::ascending;
use super::mzxml_scan::{self as scan, attr, each, Tag};
use super::mzxml_window::{peak_sums, Window};
use mzlab_core::error::{Error, Result};
use mzlab_core::idxread::ReadAt;
use mzlab_core::method::sha1_hex;
use mzlab_core::mzml::{ChromKind, Chromatogram, Spectrum};
use mzlab_core::mzmlwrite::{Header, SpectrumExtra};
use mzlab_core::readers::{
    damages_one, losses_if_cut, ChromatogramEntry, Fiducia, Field, FileSet, Format, Limits, Losses,
    Reader, ReaderEntry, Sample, ScanEntry, CONTRATTO,
};

/// The bytes of the start of the file that `riconosci` looks at.
const HEAD: usize = 4096;
/// The most bytes of the start of a scan read to learn its attributes (the peaks come after them), and of the header of the file.
const SCAN_HEAD: u64 = 1 << 20;
const UNITS: &str = "number of detector counts";
/// The most `nameValue`/`precursorMz` elements kept for a scan.
pub(super) const CAP: usize = 256;

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "mzxml",
    contratto: CONTRATTO,
    estensioni: &[".mzxml"],
    riconosci: recognize,
    open,
};

impl MzxmlReader {
    fn one(&self, c: usize) -> Result<()> {
        (c == 0)
            .then_some(())
            .ok_or_else(|| Error::new("error.badIndex").with("c", c))
    }

    fn read(&mut self, da: u64, n: u64) -> Result<Vec<u8>> {
        let mut b = Vec::new();
        b.try_reserve_exact(usize::try_from(n).map_err(|_| Error::memory_budget())?)
            .map_err(|_| Error::memory_budget())?;
        b.resize(n as usize, 0);
        self.data.read_at(da, &mut b)?;
        Ok(b)
    }

    /// The bytes of scan `k`; an index entry that does not point at a `<scan` is an error with a key.
    fn byte(&mut self, k: usize) -> Result<Vec<u8>> {
        let r = *self
            .rows
            .get(k)
            .ok_or_else(|| Error::new("error.badIndex").with("k", k))?;
        if r.end - r.start > self.limits.byte {
            return Err(Error::fixed_limit("mzXML scan", self.limits.byte));
        }
        let b = self.read(r.start, r.end - r.start)?;
        if !b.starts_with(b"<scan") {
            return Err(Error::new("err.file.xml").with("detail", "index offset is not a scan"));
        }
        Ok(b)
    }

    /// Scan `k`: its attributes and its peaks, and the extra of its mzML spectrum.
    fn spectrum(&mut self, k: usize) -> Result<(Spectrum, SpectrumExtra)> {
        let byte = self.byte(k)?;
        let text = scan::text(&byte);
        let t = scan::head(&text, CAP)?;
        if let Some(why) = t.broken.or_else(|| scan::odd_level(t.scan)) {
            return Err(Error::new("err.file.xml").with("detail", why));
        }
        let count = number(t.scan, "peaksCount").map(|n| n.max(0.0) as usize);
        let p = match &t.peaks {
            Some((g, corpo)) => scan::peaks(g, corpo, count, &self.limits)?,
            None if count.is_some_and(|n| n > 0) => {
                return Err(Error::new("err.file.xml").with("detail", "no <peaks>"))
            }
            None => scan::Peaks {
                mz: Vec::new(),
                intensities: Vec::new(),
                a_64_bit: false,
            },
        };
        let v = self
            .indice
            .get(k)
            .cloned()
            .ok_or_else(|| Error::new("error.badIndex").with("k", k))?;
        let profilo = profile(&t, &self.cabin, &p);
        let mut s = Spectrum {
            index: k,
            id: v.id,
            level: v.livello,
            rt: v.rt,
            polarity: v.polarita,
            profile: profilo,
            filter: v.filtro,
            precursor: v.precursore,
            intensity: p.intensities.iter().map(|&x| x as f32).collect(),
            wide: p.a_64_bit.then_some(p.intensities),
            mz: p.mz,
        };
        crate::order::sort_points(&mut s, &mut []);
        let mut extra = extra_of(&t, (&self.indice, self.ascending), &self.cabin);
        extra.untimed = !self.timed;
        Ok((s, extra))
    }
}

impl MzxmlReader {
    /// Fills in the TIC (`tic`) or the base peak intensity of the scans whose attributes do not say it, from their peaks; a scan parsed for one
    /// also gets the other, so the second pass finds nothing left to parse.
    fn complete(&mut self, tic: bool) -> Result<()> {
        for k in 0..self.indice.len() {
            let (missing_tic, missing_bpi) = (!self.known_tic[k], self.bpi[k].is_none());
            if !(if tic { missing_tic } else { missing_bpi }) {
                continue;
            }
            // a scan that does not decode has no sum: whoever reads it counts it, and the others stay
            let (tic_k, bpi_k) = match self.sums(k) {
                Err(e) if damages_one(&e) => (0.0, 0.0),
                r => r?,
            };
            if missing_tic {
                self.indice[k].tic = tic_k;
                self.known_tic[k] = true;
            }
            if missing_bpi {
                self.bpi[k] = Some(bpi_k);
            }
        }
        Ok(())
    }

    /// TIC and base peak intensity of scan `k` from its peaks, without building the spectrum.
    fn sums(&mut self, k: usize) -> Result<(f64, f64)> {
        let byte = self.byte(k)?;
        peak_sums(&byte, &self.limits)
    }

    /// The scans a chromatogram sums: the MS1 ones, or all of them when the file has no MS1.
    fn choices(&self) -> Vec<usize> {
        let one: Vec<usize> = (0..self.indice.len())
            .filter(|&k| self.indice[k].livello == 1)
            .collect();
        if one.is_empty() {
            (0..self.indice.len()).collect()
        } else {
            one
        }
    }

    fn trace(&mut self, id: &str) -> Result<Chromatogram> {
        let (tic, kind, index) = match id {
            "TIC" => (true, ChromKind::Tic, 0),
            "BPC" => (false, ChromKind::Bpc, 1),
            _ => return Err(Error::new("err.channel.unknown").with("id", id)),
        };
        self.complete(tic)?;
        let k = self.choices();
        // a scan whose time is no time takes the one before it, as its row does behind the readers' guard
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
                .map(|&i| {
                    if tic {
                        self.indice[i].tic
                    } else {
                        self.bpi[i].unwrap_or(0.0)
                    }
                })
                .collect(),
        })
    }

    fn sha1(&mut self) -> Option<String> {
        if self.sha1.is_none() {
            let dim = self.dim;
            self.sha1 = Some(sha1_hex(&mut self.data, dim).ok());
        }
        self.sha1.clone().flatten()
    }
}

impl Reader for MzxmlReader {
    fn format(&self) -> Format {
        Format::Altro("mzxml")
    }

    fn not_carried(&self) -> &'static [(&'static str, &'static str)] {
        use mzlab_core::conv::OUT_OF_MODEL;
        &[(
            "text of the header elements, scanOrigin, maldi, separation, spotting and processingOperation",
            OUT_OF_MODEL,
        )]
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
            .max(self.discarded)
    }

    fn losses(&mut self, c: usize) -> Result<Losses> {
        Ok(losses_if_cut(self.cut, self, c)?.with_no_times(!self.timed))
    }

    fn index(&mut self, c: usize) -> Result<&[ScanEntry]> {
        self.one(c)?;
        self.complete(true)?;
        Ok(&self.indice)
    }

    fn scan(&mut self, c: usize, k: usize) -> Result<Spectrum> {
        self.one(c)?;
        let (s, e) = self.spectrum(k)?;
        *self.last.borrow_mut() = Some((k, e));
        Ok(s)
    }

    fn scan_header(&mut self, c: usize, k: usize) -> Result<Vec<Field>> {
        self.one(c)?;
        let byte = self.byte(k)?;
        let text = scan::text(&byte);
        let t = scan::head(&text, CAP)?;
        let mut out = Vec::new();
        let add = |out: &mut Vec<Field>, pre: &str, g: Tag| {
            each(g, &mut |n, v| out.push(field(&format!("{pre}{n}"), v)))
        };
        add(&mut out, "", t.scan);
        for (g, body) in &t.precursori {
            add(&mut out, "precursorMz.", g);
            out.push(field("precursorMz", body));
        }
        if let Some((g, _)) = &t.peaks {
            add(&mut out, "peaks.", g);
        }
        for g in &t.values {
            out.push(field(attr(g, "name"), attr(g, "value")));
        }
        Ok(out)
    }

    fn chromatograms(&mut self, c: usize) -> Result<Vec<ChromatogramEntry>> {
        self.one(c)?;
        Ok(["TIC", "BPC"]
            .into_iter()
            .zip([ChromKind::Tic, ChromKind::Bpc])
            .map(|(id, kind)| ChromatogramEntry {
                id: id.into(),
                tipo: kind,
                unita: UNITS.into(),
                terms: Default::default(),
            })
            .collect())
    }

    fn chromatogram(&mut self, c: usize, id: &str) -> Result<Chromatogram> {
        self.one(c)?;
        self.trace(id)
    }

    fn method(&mut self, c: usize) -> Result<String> {
        self.one(c)?;
        let sha1 = self.sha1();
        Ok(header::document(&self.cabin, &self.name, self.dim, sha1))
    }

    fn mzml_header(&mut self, c: usize) -> Result<Option<Header>> {
        self.one(c)?;
        let sha1 = self.sha1();
        let doc = header::document(&self.cabin, &self.name, self.dim, sha1.clone());
        Ok(Some(header::header(&self.cabin, &self.name, sha1, doc)))
    }

    fn extra_mzml(&self, s: &Spectrum) -> SpectrumExtra {
        match self.last.borrow().as_ref() {
            Some((k, e)) if *k == s.index => e.clone(),
            _ => SpectrumExtra::default(),
        }
    }
}

impl MzxmlReader {
    /// The header of the file (before the first scan).
    fn read_head(&mut self) -> Result<()> {
        let fine = self.rows[0].start.min(SCAN_HEAD);
        let b = self.read(0, fine)?;
        let text = header::decode(&b);
        self.cabin = header::read(&text, &self.limits)?;
        scan::tags(&text, &mut |g, _| {
            if scan::name(g) == "msRun" {
                let n = number(g, "scanCount").map_or(0, |n| n.max(0.0) as usize);
                self.declared = self.declared.max(n);
            }
            true
        });
        Ok(())
    }

    /// The index entries, from the attributes at the start of each scan.
    fn build_index(&mut self) -> Result<()> {
        let mut fin = Window::default();
        for k in 0..self.rows.len() {
            let r = self.rows[k];
            let mut n = 4096u64;
            let (known, bpi, timed, v) = loop {
                let b = fin.read(
                    self.data.as_mut(),
                    self.dim,
                    r.start,
                    (r.end - r.start).min(n),
                )?;
                if b.windows(6).any(|w| w == b"<peaks") || n >= r.end - r.start || n >= SCAN_HEAD {
                    let text = scan::text(b);
                    let t = scan::head(&text, CAP)?;
                    break (
                        number(t.scan, "totIonCurrent").is_some(),
                        number(t.scan, "basePeakIntensity"),
                        !attr(t.scan, "retentionTime").is_empty(),
                        entry(k, r, &t)?,
                    );
                }
                n *= 4;
            };
            self.known_tic.push(known);
            self.bpi.push(bpi);
            self.timed |= timed;
            self.indice.push(v);
        }
        self.ascending = ascending(&self.indice);
        Ok(())
    }
}

pub struct MzxmlReader {
    data: Box<dyn ReadAt>,
    dim: u64,
    name: String,
    limits: Limits,
    samples: Vec<Sample>,
    rows: Vec<Row>,
    indice: Vec<ScanEntry>,
    ascending: bool,
    /// Whether the file says the TIC / the base peak intensity of each scan (`false`: computed from the peaks when asked).
    known_tic: Vec<bool>,
    bpi: Vec<Option<f64>>,
    /// The scans the file says it has (`scanCount`, the `<offset>`s of its index) and those the pass left out as damaged, to count those a damaged copy lacks.
    declared: usize,
    discarded: usize,
    /// Some scan has a `retentionTime` (it is optional): without one the times of the index are a 0 that stands for "not stated".
    timed: bool,
    /// The file ends before its root element closes.
    cut: bool,
    cabin: Cabin,
    sha1: Option<Option<String>>,
    /// The extra of the spectrum `scansione` read last (the writer asks for it right after).
    last: RefCell<Option<(usize, SpectrumExtra)>>,
}

fn recognize(fs: &mut FileSet) -> Fiducia {
    let Some(i) = fs.find(".mzxml") else {
        return Fiducia::No;
    };
    let head = fs.testa(i, HEAD);
    if root(&head).is_some() {
        Fiducia::Si
    } else {
        Fiducia::No
    }
}

/// The root element of the start of an mzXML: `mzXML`, or `msRun` in the versions 1.x, whose namespace tells it from other uses of that name.
pub(super) fn root(head: &[u8]) -> Option<&'static str> {
    let text = String::from_utf8_lossy(head);
    if text.contains("<mzXML") {
        Some("mzXML")
    } else {
        (text.contains("<msRun") && text.contains("sashimi.sourceforge.net")).then_some("msRun")
    }
}

pub(super) fn number(t: Tag, n: &str) -> Option<f64> {
    attr(t, n)
        .trim()
        .parse()
        .ok()
        .filter(|x: &f64| x.is_finite())
}

fn field(name: &str, value: &str) -> Field {
    Field {
        name: name.into(),
        valore: value.into(),
        unita: None,
        cv: None,
    }
}

fn open(mut fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let i = fs.find(".mzxml").ok_or_else(|| fs.not_accepted())?;
    let refused = fs.not_accepted();
    let m = fs.members.get_mut(i).ok_or(refused)?;
    let name = m
        .name
        .rsplit(['/', '\\'])
        .next()
        .unwrap_or("x.mzXML")
        .to_string();
    let dim = m.dim;
    let sha1 = m.sha1.take().map(Some);
    let mut data: Box<dyn ReadAt> = std::mem::replace(&mut m.data, Box::new(Vec::<u8>::new()));
    let mut start = vec![0u8; dim.min(HEAD as u64) as usize];
    data.read_at(0, &mut start)?;
    let cut = unclosed(&mut *data, dim, root(&start).unwrap_or("mzXML"))?;
    let mzxml_index::Pass {
        rows: righe,
        discarded,
        indexed: indicizzate,
    } = mzxml_index::rows(&mut data, dim, limits)?;
    if righe.is_empty() {
        // whole and with nothing refused: a run of MRM or SIM traces, which mzXML cannot hold
        if !cut && discarded == 0 && indicizzate == 0 {
            return Err(Error::new("err.file.mzxmlNoScans"));
        }
        return Err(Error::new("err.file.xml").with("detail", "no scans"));
    }
    let mut l = MzxmlReader {
        data,
        dim,
        name,
        limits: *limits,
        samples: Vec::new(),
        rows: righe,
        indice: Vec::new(),
        ascending: true,
        known_tic: Vec::new(),
        bpi: Vec::new(),
        declared: indicizzate,
        discarded,
        timed: false,
        cut,
        cabin: Cabin::default(),
        sha1,
        last: RefCell::new(None),
    };
    l.read_head()?;
    l.build_index()?;
    let stem = l
        .name
        .rsplit_once('.')
        .map_or(l.name.as_str(), |(s, _)| s)
        .to_string();
    l.samples = vec![Sample {
        id: 1,
        name: stem,
        scansioni: l.indice.len(),
        size: None,
    }];
    Ok(Box::new(l))
}
