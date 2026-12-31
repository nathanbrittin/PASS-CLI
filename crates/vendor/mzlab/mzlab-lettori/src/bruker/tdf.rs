//! A Bruker timsTOF `.d` folder as a `Lettore` (docs/agenti/bruker.md): `analysis.tdf` + `analysis.tdf_bin` (TIMS on) and `analysis.tsf` + `analysis.tsf_bin` (TIMS off, MALDI).
//! The tables come from `sqlite_min`, the peaks of a frame from `blocco` (TDF) or `tsf`, the cut of a frame into spectra from `spettri`.
use super::block::{decode, read_block, Peaks};
use super::guess;
use super::header::BrukerHeader;
use super::lc::Lc;
use super::recal::Recal;
use super::spectra::{build, summed, Desc};
use super::sqlite_min::Sqlite;
use super::tables::Data;
use super::tdf_helpers::{
    absent, bad_index, cartella, cut_ones, keep_calibrated, legacy_key, no_calibration, recognize,
    sum_scan, take,
};
use super::tsf;
use mzlab_core::error::{Error, Result};
use mzlab_core::idxread::ReadAt;
use mzlab_core::mzml::{ChromKind, Chromatogram, Spectrum};
use mzlab_core::readers::{
    ChromatogramEntry, Fiducia, Field, FileSet, Format, Limits, Losses, Reader, ReaderEntry,
    Sample, ScanEntry, BRUKER_NO_CALIBRATION, CONTRATTO, SPECTRUM_DAMAGED,
};

use mzlab_core::mzmlwrite::{Header, SpectrumExtra};
use mzlab_core::wiff::dad::DadData;
use traces::maximum;

/// Cause of the spectra whose frames lie past the end of a `*_bin` cut short (`Reader::losses`).
pub const CUT_BIN: &str = mzlab_core::readers::BRUKER_CUT_BIN;

#[path = "extra.rs"]
mod extra;
#[path = "traces.rs"]
mod traces;

const UNITS: &str = "Arbitrary Intensity Units";

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "bruker-tdf",
    contratto: CONTRATTO,
    estensioni: &[".d"],
    riconosci: recognize_tdf,
    open: open_tdf,
};

pub const ENTRY_TSF: ReaderEntry = ReaderEntry {
    id: "bruker-tsf",
    contratto: CONTRATTO,
    estensioni: &[".d"],
    riconosci: recognize_tsf,
    open: open_tsf,
};

impl BrukerReader {
    fn open(mut fs: FileSet, limits: &Limits, tsf: bool) -> Result<BrukerReader> {
        let base = if tsf { "analysis.tsf" } else { "analysis.tdf" };
        let bin = format!("{base}_bin");
        let first_one = fs
            .members
            .first()
            .map(|m| m.name.clone())
            .unwrap_or_default();
        let Some(db_m) = take(&mut fs, base) else {
            return Err(match fs.find(&bin) {
                Some(_) => absent(&first_one, base),
                None => legacy_key(&fs).map_or_else(|| fs.not_accepted(), Error::new),
            });
        };
        let lc = Lc::take(&mut fs, limits);
        let bin_m = take(&mut fs, &bin).ok_or_else(|| absent(&db_m.name, &bin))?;
        let wal = take(&mut fs, &format!("{base}-wal")).map(|m| (m.data, m.dim));
        let mut db = Sqlite::open(db_m.data, db_m.dim, wal, limits)?;
        // a damaged page or record of a table is left out and counted (`Sqlite::left_out`), the rest of the run is read
        db.tolerant = true;
        let mut data = Data::read(&mut db, limits)?;
        let recal = Recal::take(&mut fs, limits, &mut data);
        let mut desc = build(&data);
        limits.ok_entries(desc.len() as u64)?;
        // a copy of `*_bin` cut short: the spectra of the frames past its end leave the index and are counted, the rest reads
        let mut bin = bin_m.data;
        let pos: Vec<i64> = data.frames.iter().map(|f| f.pos).collect();
        let cut = cut_ones(&pos, &mut *bin, bin_m.dim);
        let all = desc.len();
        desc.retain(|d| !cut[d.frame]);
        let missing_ones = all - desc.len();
        // the spectra of a frame without a usable MzCalibration have no m/z: left out and counted; a run with none left is refused
        let uncalibrated = keep_calibrated(&mut desc, &data)?;
        let mut header = BrukerHeader::read(&data, tsf);
        header.uncalibrated = uncalibrated;
        header.no_mobility = if tsf { 0 } else { data.without_mobility() };
        header.left_out = std::mem::take(&mut db.left_out);
        let unlisted = super::tables::unlisted(&header.left_out, &data.frames);
        let (compression, guessed) = match tsf {
            true => (2, None),
            false => guess::compression(&data, &mut *bin, bin_m.dim, &cut, limits)?,
        };
        let newer = (!tsf).then(|| guess::schema(&data)).flatten();
        header.program = super::hystar::read(&mut fs.members);
        header.guesses = newer.into_iter().chain(guessed).collect();
        // how the database of an unverified version is made, for the user who wants to share it
        for g in &mut header.guesses {
            g.head = mzlab_core::version_guess::head::tables(db.layout());
        }
        let samples = vec![Sample {
            id: 0,
            name: cartella(&db_m.name).unwrap_or("").to_string(),
            scansioni: desc.len(),
            size: None,
        }];
        let mut l = BrukerReader {
            tsf,
            name: db_m.name,
            bin_name: bin_m.name,
            db,
            bin,
            dim_bin: bin_m.dim,
            dim_db: db_m.dim,
            data,
            desc,
            limits: *limits,
            testata: header,
            campioni: samples,
            indice: Vec::new(),
            known_tic: false,
            maxima: Vec::new(),
            cache: None,
            sha1: db_m.sha1.map(Some),
            bin_sha1: bin_m.sha1,
            compressione: compression,
            missing_ones,
            uncalibrated,
            unlisted,
            lc,
            recal,
        };
        l.build_index();
        Ok(l)
    }

    fn build_index(&mut self) {
        self.indice.reserve_exact(self.desc.len());
        for d in &mut self.desc {
            let f = &self.data.frames[d.frame];
            let (id, filtro) = d.names.take().map_or_else(Default::default, |n| *n);
            self.indice.push(ScanEntry {
                id,
                rt: f.moment / 60.0,
                livello: d.livello,
                polarita: f.polarity,
                tic: if d.livello == 1 { f.raw_sum() } else { 0.0 },
                base_peak: None,
                filtro,
                precursore: d.mz_prec,
                position: None,
            });
        }
        self.known_tic = self.desc.iter().all(|d| d.livello == 1);
        self.maxima = vec![None; self.desc.len()];
    }

    fn one(&self, c: usize) -> Result<()> {
        (c == 0)
            .then_some(())
            .ok_or_else(|| Error::new("error.badIndex").with("c", c))
    }

    /// The peaks of frame `fi` (TDF), kept for the next call: the spectra of a frame come one after the other.
    fn peaks(&mut self, fi: usize) -> Result<&Peaks> {
        if self.cache.as_ref().is_none_or(|c| c.0 != fi) {
            let f = &self.data.frames[fi];
            let b = read_block(
                &mut *self.bin,
                self.dim_bin,
                u64::try_from(f.pos).unwrap_or(u64::MAX),
                &self.limits,
            )?;
            let p = decode(&b, self.compressione, f.scans, f.peaks, &self.limits)?;
            self.cache = Some((fi, p));
        }
        Ok(self
            .cache
            .as_ref()
            .map(|c| &c.1)
            .unwrap_or_else(|| unreachable!()))
    }

    /// TOF positions and intensities of spectrum `d`, and whether they are a profile.
    fn points(&mut self, d: &Desc) -> Result<(Vec<f64>, Vec<f64>, bool)> {
        if self.tsf {
            let f = &self.data.frames[d.frame];
            let camp = self
                .data
                .meta
                .get("DigitizerNumSamples")
                .and_then(|v| v.parse().ok())
                .unwrap_or(0);
            let l = tsf::read_frame(
                &mut *self.bin,
                self.dim_bin,
                u64::try_from(f.pos).unwrap_or(u64::MAX),
                f.peaks,
                camp,
                &self.limits,
            )?;
            return Ok((l.tof, l.int, l.profile));
        }
        let scan = d.scan.clone();
        let s = summed(self.peaks(d.frame)?, &scan);
        Ok((
            s.iter().map(|x| f64::from(x.0)).collect(),
            s.iter().map(|x| x.1 as f64).collect(),
            false,
        ))
    }

    fn spectrum(&mut self, k: usize) -> Result<Spectrum> {
        let d = self.desc.get(k).cloned().ok_or_else(|| bad_index(k))?;
        let f = self.data.frames[d.frame].clone();
        let cal = self
            .data
            .cal
            .get(&f.cal)
            .filter(|c| c.validate())
            .ok_or_else(|| no_calibration(f.id))?
            .clone();
        let (tof, y, profilo) = self.points(&d)?;
        self.maxima[k] = Some(maximum(&y));
        let broad = y.iter().any(|&x| x > 16_777_216.0);
        let factor = cal.factor(f.t1, f.t2);
        let mz: Vec<f64> = tof.iter().map(|&t| cal.mz(t, factor)).collect();
        let v = &self.indice[k];
        Ok(Spectrum {
            index: k,
            id: v.id.clone(),
            level: d.livello,
            rt: v.rt,
            polarity: v.polarita,
            profile: profilo,
            filter: v.filtro.clone(),
            precursor: d.mz_prec,
            mz,
            intensity: y.iter().map(|&x| x as f32).collect(),
            wide: broad.then_some(y),
        })
    }

    /// The TIC of the spectra cut from a frame, summed from their points (a frame's own sum is in `Frames`).
    fn complete(&mut self) -> Result<()> {
        if self.known_tic {
            return Ok(());
        }
        for k in 0..self.desc.len() {
            if self.desc[k].livello != 1 {
                // a frame that cannot be read leaves a 0: the error comes when the spectrum itself is asked for
                let d = self.desc[k].clone();
                if let Some(t) = self.sum_points(&d) {
                    self.indice[k].tic = t;
                }
            }
        }
        self.known_tic = true;
        Ok(())
    }

    /// The sum of the intensities of spectrum `d`; for a TDF frame straight from the points of its scan ranges (the counts are whole numbers, so the order of the sum does not matter).
    fn sum_points(&mut self, d: &Desc) -> Option<f64> {
        if self.tsf {
            return self.points(d).ok().map(|(_, y, _)| y.iter().sum());
        }
        let p = self.peaks(d.frame).ok()?;
        Some(sum_scan(p, &d.scan))
    }
}

impl Reader for BrukerReader {
    fn format(&self) -> Format {
        Format::Altro(if self.tsf { "bruker-tsf" } else { "bruker-tdf" })
    }

    fn not_carried(&self) -> &'static [(&'static str, &'static str)] {
        match self.testata.no_mobility {
            0 => crate::not_carried::BRUKER,
            _ => crate::not_carried::BRUKER_NO_MOBILITY,
        }
    }

    fn samples(&self) -> &[Sample] {
        &self.campioni
    }

    fn missing(&mut self, _c: usize) -> usize {
        self.missing_ones + self.uncalibrated + self.unlisted
    }

    fn losses(&mut self, c: usize) -> Result<Losses> {
        self.one(c)?;
        let n = self.desc.len();
        // a cut `_bin` keeps its cause; the frames without calibration are counted in `method/1.warnings` too, so both are said when both occur
        // and so are the damaged pages of the tables the spectra are listed by
        let cause = if self.missing_ones > 0 {
            CUT_BIN
        } else if self.uncalibrated > 0 {
            BRUKER_NO_CALIBRATION
        } else {
            SPECTRUM_DAMAGED
        };
        let l = Losses::of(n + self.missing(c), n, cause);
        // the masses first, as in a BAF run
        Ok(self.lc.told(self.recal.told(l)))
    }

    fn index(&mut self, c: usize) -> Result<&[ScanEntry]> {
        self.one(c)?;
        self.complete()?;
        Ok(&self.indice)
    }

    // the decoding of every MS2 frame for its TIC is left to the callers that read it
    fn index_without_tic(&mut self, c: usize) -> Result<&[ScanEntry]> {
        self.one(c)?;
        Ok(&self.indice)
    }

    fn join_moving_windows(&mut self, c: usize) -> Result<Option<(usize, usize)>> {
        self.one(c)?;
        // the joining reads the names, which the index holds, and gives new ones
        for (d, e) in self.desc.iter_mut().zip(&mut self.indice) {
            let names = (std::mem::take(&mut e.id), std::mem::take(&mut e.filtro));
            d.names = Some(Box::new(names));
        }
        let joined = super::sweep::join(&mut self.desc);
        if joined.is_some() {
            self.indice.clear();
            self.build_index();
            self.campioni[0].scansioni = self.desc.len();
        } else {
            for (d, e) in self.desc.iter_mut().zip(&mut self.indice) {
                (e.id, e.filtro) = d.names.take().map_or_else(Default::default, |n| *n);
            }
        }
        Ok(joined)
    }

    fn scan(&mut self, c: usize, k: usize) -> Result<Spectrum> {
        self.one(c)?;
        self.spectrum(k)
    }

    /// Frame, scan range, isolation and collision energy of spectrum `k`.
    fn scan_header(&mut self, c: usize, k: usize) -> Result<Vec<Field>> {
        self.one(c)?;
        let d = self.desc.get(k).ok_or_else(|| bad_index(k))?;
        let f = &self.data.frames[d.frame];
        let field = |name: &str, value: String, units: Option<&str>, cv: Option<&str>| Field {
            name: name.into(),
            valore: value,
            unita: units.map(Into::into),
            cv: cv.map(Into::into),
        };
        let mut o = vec![field("frame", f.id.to_string(), None, None)];
        if !self.tsf {
            let r: Vec<String> = d.scan.iter().map(|s| format!("{}-{}", s.0, s.1)).collect();
            o.push(field("mobility scans [begin-end)", r.join(","), None, None));
            o.push(field("accumulation scans", f.scans.to_string(), None, None));
            if let Some((a, b)) = self.k0_range(d) {
                o.push(field(
                    "inverse reduced ion mobility range",
                    format!("{a:.4}-{b:.4}"),
                    Some("V·s/cm²"),
                    None,
                ));
            }
        }
        if let Some(w) = d.iso {
            o.push(field(
                "isolation window target m/z",
                w.mz.to_string(),
                Some("m/z"),
                Some("MS:1000827"),
            ));
            o.push(field(
                "isolation window width",
                w.width.to_string(),
                Some("m/z"),
                None,
            ));
            o.push(field(
                "collision energy",
                w.ce.to_string(),
                Some("eV"),
                Some("MS:1000045"),
            ));
        }
        if let Some(z) = d.load {
            o.push(field(
                "charge state",
                z.to_string(),
                None,
                Some("MS:1000041"),
            ));
        }
        if let Some(p) = d.precursor {
            o.push(field("precursor", p.to_string(), None, None));
        }
        Ok(o)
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
            .chain(self.lc.entries())
            .collect())
    }

    fn chromatogram(&mut self, c: usize, id: &str) -> Result<Chromatogram> {
        self.one(c)?;
        self.trace(id)
    }

    fn dad_data(&mut self, c: usize) -> Result<Option<DadData>> {
        self.one(c)?;
        Ok(self.lc.dad())
    }

    fn method(&mut self, c: usize) -> Result<String> {
        self.one(c)?;
        let (f, _) = self.file();
        Ok(self.testata.document(f))
    }

    fn mzml_header(&mut self, c: usize) -> Result<Option<Header>> {
        self.one(c)?;
        let (f, mut names) = self.file();
        // every source of the mzML carries its checksum (PSI mapping rule); only the conversion pays for reading the whole `*_bin`
        let known = self.bin_sha1.clone();
        names[1].1 =
            known.or_else(|| mzlab_core::method::sha1_dyn(&mut *self.bin, self.dim_bin).ok());
        let doc = self.testata.document(f);
        let folder = cartella(&self.name).unwrap_or(&self.name).to_string();
        Ok(Some(self.testata.header(&folder, &names, doc)))
    }

    fn extra_mzml(&self, s: &Spectrum) -> SpectrumExtra {
        self.header_extra(s)
    }

    fn scan_extra(&mut self, _c: usize, _k: usize, s: &Spectrum) -> SpectrumExtra {
        self.whole_extra(s)
    }

    // no row reads the points of the frame
    fn row_extra(&mut self, _c: usize, _k: usize, s: &Spectrum) -> SpectrumExtra {
        self.header_extra(s)
    }
}

fn recognize_tdf(fs: &mut FileSet) -> Fiducia {
    recognize(fs, "analysis.tdf")
}

fn recognize_tsf(fs: &mut FileSet) -> Fiducia {
    recognize(fs, "analysis.tsf")
}

fn open_tdf(fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    BrukerReader::open(fs, limits, false).map(|l| Box::new(l) as Box<dyn Reader>)
}

fn open_tsf(fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    BrukerReader::open(fs, limits, true).map(|l| Box::new(l) as Box<dyn Reader>)
}

pub struct BrukerReader {
    tsf: bool,
    /// Name of the database file as given (`x.d/analysis.tdf`).
    name: String,
    bin_name: String,
    db: Sqlite,
    bin: Box<dyn ReadAt>,
    dim_bin: u64,
    dim_db: u64,
    data: Data,
    desc: Vec<Desc>,
    limits: Limits,
    testata: BrukerHeader,
    campioni: Vec<Sample>,
    indice: Vec<ScanEntry>,
    known_tic: bool,
    /// The base peak intensity of every spectrum already decoded: the BPC after a full pass (index, mzML) decodes no frame again.
    maxima: Vec<Option<f64>>,
    cache: Option<(usize, Peaks)>,
    /// SHA-1 of the database: the one the caller has (`Member::sha1`), else computed once.
    sha1: Option<Option<String>>,
    /// The same for `*_bin`, when the caller has it.
    bin_sha1: Option<String>,
    compressione: u32,
    /// Spectra of frames whose block lies past the end of `*_bin`: not in the index.
    missing_ones: usize,
    /// Spectra of frames without a usable `MzCalibration`, left out.
    uncalibrated: usize,
    /// Spectra lost with a damaged page or record of a table that lists them (`tables::unlisted`), at least.
    unlisted: usize,
    /// The traces and the diode array of the LC.
    lc: Lc,
    recal: Recal,
}
