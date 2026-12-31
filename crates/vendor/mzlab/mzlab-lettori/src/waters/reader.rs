//! The `Lettore` of a MassLynx `.raw` folder: the functions of `_FUNCTNS.INF`, the scans of the scanning ones (MS, MSe, DDA) by position in `_FUNCnnn.DAT`, and the SIR/MRM channels,
//! the TIC, the lock mass and the analog traces as chromatograms (`chroms.rs`). The lock mass function is also in the spectra (level 1, filter "lock mass", as msconvert does); its correction is not applied.

use super::cuts::header_cut;
use super::dat::decode;
use super::folder::{read_error, text, Folder};
use super::idx;
use super::inf::{self, Extern, Inlet, Mode, WatersHeader};
use super::load::{Fun, Loading};
use super::lockmass;
use super::rebuild::{self, Listed};
use crate::lockratio::ppm;
use mzlab_core::error::{Error, Result};
use mzlab_core::mzml::{Chromatogram, Spectrum};
use mzlab_core::mzmlwrite::{Frame, Header, SpectrumExtra};
use mzlab_core::readers::{
    ChromatogramEntry, Fiducia, Field, FileSet, Format, Limits, Losses, Reader, ReaderEntry,
    Sample, ScanEntry, CONTRATTO,
};
use mzlab_core::runfolder::waters_data;
use mzlab_core::wiff::dad::DadData;

/// What a scan of an ion-mobility function says when its frame is missing or damaged.
const SUMMED: &str = "not read, the points are summed over the drift bins";

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "waters-raw",
    contratto: CONTRATTO,
    estensioni: &[".raw"],
    riconosci: recognize,
    open,
};

impl WatersReader {
    fn entry(&mut self, c: usize, k: usize) -> Result<(&Fun, usize, &ScanEntry)> {
        if c != 0 {
            return Err(Error::new("error.badIndex").with("c", c));
        }
        self.ready()?;
        let (i, r) = *self
            .map
            .get(k)
            .ok_or_else(|| Error::new("error.badIndex").with("k", k))?;
        Ok((&self.funs[i], r, &self.indice[k]))
    }
}

impl Reader for WatersReader {
    fn format(&self) -> Format {
        Format::Altro("waters-raw")
    }

    fn not_carried(&self) -> &'static [(&'static str, &'static str)] {
        use mzlab_core::conv::{IDENTITY, NOT_DECODED, OUT_OF_MODEL};
        &[
            ("CCS calibration (mob_cal.csv)", OUT_OF_MODEL),
            ("quadrupole positions of SONAR", NOT_DECODED),
            ("FUNC rows beyond Set Mass and Collision Energy, _HISTORY.INF, ramp parameters beyond _extern.inf, MALDI functions", NOT_DECODED),
            ("User Name, Submitter, Laboratory Name and computer paths", IDENTITY),
        ]
    }

    /// Every scan the index lists and the reader does not read (a DAT cut short, a member missing, a record width or a damaged part), as `losses`.
    fn missing(&mut self, c: usize) -> usize {
        self.losses(c).map_or(0, |l| l.lost())
    }

    fn losses(&mut self, c: usize) -> Result<Losses> {
        let n = self.index_without_tic(c)?.len();
        // the UV scans are checked when the matrix is read; what stops that read is told to who asks for the matrix
        let _ = self.optical();
        // the scans of a SIR/MRM function are checked when its channels are decoded
        if self.funs.iter().any(|f| f.f.mirato()) {
            self.all_chromatograms(c)?;
        }
        let damaged = self.bad + self.unlisted;
        let cut = self.ext.cut || self.funs.iter().any(|f| f.side_lost);
        Ok(super::counts::losses(&self.funs, c, n, damaged).with_settings_cut(cut))
    }

    fn samples(&self) -> &[Sample] {
        &self.samples
    }

    fn leave_lock_mass(&mut self, c: usize) -> Result<bool> {
        if c != 0 {
            return Err(Error::new("error.badIndex").with("c", c));
        }
        self.uncorrected = true;
        self.ready()?;
        Ok(matches!(self.lock, lockmass::State::Applies(_)))
    }

    fn index(&mut self, c: usize) -> Result<&[ScanEntry]> {
        if c != 0 {
            return Err(Error::new("error.badIndex").with("c", c));
        }
        self.ready()?;
        Ok(&self.indice)
    }

    fn scan(&mut self, c: usize, k: usize) -> Result<Spectrum> {
        let (f, r, v) = self.entry(c, k)?;
        let (cod, dat) = (
            f.cod.ok_or_else(|| read_error("record width"))?,
            f.dat.ok_or_else(|| read_error("no DAT"))?,
        );
        let (off, len) = idx::extension(&f.righe, r, cod.width() as u64, f.dat_len)?;
        let row = f.righe[r];
        let (tar, profile) = (f.tar.for_row(&row), cod.profilo(&row));
        let (livello, polarity, rt, precursor) = (v.livello, v.polarita, v.rt, v.precursore);
        let id = v.id.clone();
        let filter = v.filtro.clone();
        let ratio = self.ratio(rt).filter(|_| row.measured_profile());
        let b = self.c.read_from(dat, off, len)?;
        let (mut mz, mut intensity) = decode(cod, &b, &tar)?;
        if let Some(x) = ratio {
            mz.iter_mut().for_each(|m| *m *= x);
        }
        let drift = self.funs[self.map[k].0].drift.as_ref();
        let frame = drift.and_then(|d| d.frame(&mut self.c, r, &mz, &mut intensity));
        self.last = Some((k, frame));
        Ok(Spectrum {
            index: k,
            id,
            level: livello,
            rt,
            polarity,
            profile,
            filter,
            precursor,
            mz,
            intensity,
            wide: None,
        })
    }

    fn scan_header(&mut self, c: usize, k: usize) -> Result<Vec<Field>> {
        self.ready()?;
        let ratio = self.indice.get(k).and_then(|v| self.ratio(v.rt));
        let (f, r, v) = self.entry(c, k)?;
        let field = |name: &str, value: String, units: Option<&str>| Field {
            name: name.into(),
            valore: value,
            unita: units.map(Into::into),
            cv: None,
        };
        let mut out = vec![
            field("function", f.f.indice.to_string(), None),
            field("scan", (r + 1).to_string(), None),
        ];
        if let Some((a, b)) = f.f.interval() {
            out.push(field("scan range", format!("{a}-{b}"), Some("m/z")));
        }
        if let Some(ce) = energy(f, r) {
            out.push(field("collision energy", ce.to_string(), Some("eV")));
        }
        if let Some((a, b)) = f.ext.rampa {
            out.push(field(
                "collision energy ramp",
                format!("{a}-{b}"),
                Some("eV"),
            ));
        }
        if f.f.riferimento() {
            out.push(field("role", "lock mass reference".into(), None));
        } else if f.livello == 2 && v.precursore.is_none() {
            // MSe: the whole range is fragmented, msconvert's 775 +- 725 m/z "precursor" is only the scan range
            out.push(field(
                "acquisition",
                [
                    "MSe, no precursor selection",
                    "SONAR, summed over the quadrupole positions",
                ][usize::from(f.ext.sonar)]
                .into(),
                None,
            ));
        }
        if let Some(p) = v.precursore {
            out.push(field("precursor", p.to_string(), Some("m/z")));
        }
        if let Some(d) = &f.drift {
            let n = format!("{} bins of {:.4} ms", d.bins, d.step);
            out.push(field("ion mobility", n, None));
            if let Some(c) = &d.cal {
                out.push(field("CCS calibration", c.to_string(), None));
            }
        }
        let stored = f.righe[r].calibrated();
        out.push(field("m/z calibration", f.tar.label(stored).into(), None));
        if let Some(x) = ratio.filter(|_| f.righe[r].measured_profile()) {
            out.push(field(
                "lock mass correction (ppm)",
                ppm(x).to_string(),
                None,
            ));
        }
        if let Some(t) = &f.sts {
            let note =
                ["(not applied)", "(applied by the acquisition, if at all)"][usize::from(stored)];
            for (n, x) in t.all(r).into_iter().filter(|(n, _)| n.contains("ock mass")) {
                out.push(field(&format!("{n} {note}"), x.to_string(), None));
            }
        }
        Ok(out)
    }

    /// The scan range of the function and, for an MS2 spectrum (MSe too, which has no precursor), its collision energy: the cell of a Q-TOF or of a triple quadrupole is a beam-type one.
    fn scan_extra(&mut self, c: usize, k: usize, s: &Spectrum) -> SpectrumExtra {
        // `scan` keeps the frame of the last one; asked alone, it is read again
        if self.last.as_ref().is_none_or(|(n, _)| *n != k) {
            let _ = self.scan(c, k);
        }
        let last = self.last.take_if(|(n, _)| *n == k);
        let frame = last.and_then(|(_, f)| f);
        let Ok((f, r, _)) = self.entry(c, k) else {
            return SpectrumExtra::default();
        };
        let fragmented = s.level > 1;
        let mut params = super::chroms::place_of(f, r);
        if f.drift.is_some() && frame.is_none() {
            params.push(("drift times".into(), SUMMED.into()));
        }
        SpectrumExtra {
            window: f.f.interval(),
            ce: energy(f, r).filter(|_| fragmented),
            beam: fragmented,
            params,
            frame,
            ..Default::default()
        }
    }

    fn chromatograms(&mut self, c: usize) -> Result<Vec<ChromatogramEntry>> {
        Ok(self
            .all_chromatograms(c)?
            .iter()
            .map(|h| ChromatogramEntry {
                id: h.id.clone(),
                tipo: h.kind,
                unita: h.unit.clone(),
                terms: Default::default(),
            })
            .collect())
    }

    fn chromatogram(&mut self, c: usize, id: &str) -> Result<Chromatogram> {
        self.all_chromatograms(c)?
            .iter()
            .find(|h| h.id == id)
            .cloned()
            .ok_or_else(|| Error::new("err.channel.unknown").with("id", id))
    }

    fn dad_data(&mut self, c: usize) -> Result<Option<DadData>> {
        if c != 0 {
            return Err(Error::new("error.badIndex").with("c", c));
        }
        Ok(self.optical()?.cloned())
    }

    fn mzml_header(&mut self, c: usize) -> Result<Option<Header>> {
        if c != 0 {
            return Err(Error::new("error.badIndex").with("c", c));
        }
        self.ready()?;
        super::doc::file_header(self).map(Some)
    }

    fn method(&mut self, c: usize) -> Result<String> {
        if c != 0 {
            return Err(Error::new("error.badIndex").with("c", c));
        }
        self.ready()?;
        super::doc::document(self)
    }
}

/// The collision energy of scan `r` in eV: the one its `.STS` row holds, else the one the method gives the function.
fn energy(f: &Fun, r: usize) -> Option<f64> {
    let row = f.sts.as_ref().and_then(|t| t.energy(r));
    row.filter(|&x| x > 0.0).or(f.ext.ce)
}

impl WatersReader {
    /// What the m/z of the scans stored as measured is multiplied by at `rt`, when the folder is corrected.
    fn ratio(&self, rt: f64) -> Option<f64> {
        match &self.lock {
            lockmass::State::Applies(l) if !self.uncorrected => Some(l.ratios.at(rt)),
            _ => None,
        }
    }

    /// The chromatograms of the folder, built once.
    fn all_chromatograms(&mut self, c: usize) -> Result<&[Chromatogram]> {
        if c != 0 {
            return Err(Error::new("error.badIndex").with("c", c));
        }
        if self.chroms.is_none() {
            let v = super::chroms::all_of_them(self)?;
            self.chroms = Some(v);
        }
        Ok(self.chroms.as_deref().unwrap_or_default())
    }
}

/// Is the data of a function among the members? The first one may be missing: the others are read.
pub(super) fn has_data(fs: &FileSet) -> bool {
    let data = |m: &mzlab_core::readers::Member| waters_data(super::folder::base(&m.name));
    fs.members.iter().any(data)
}

/// A folder with the data of a function (`_FUNCnnn.DAT`) is a MassLynx folder; it is surer when `_FUNCTNS.INF` is there and has whole records.
fn recognize(fs: &mut FileSet) -> Fiducia {
    let base = |m: &mzlab_core::readers::Member| super::folder::base(&m.name).to_ascii_lowercase();
    if !has_data(fs) {
        return Fiducia::No;
    }
    match fs.members.iter().find(|m| base(m) == "_functns.inf") {
        Some(m) if m.dim > 0 && m.dim % 416 == 0 => Fiducia::Si,
        _ => Fiducia::Forse,
    }
}

pub struct WatersReader {
    pub(super) c: Folder,
    pub(super) funs: Vec<Fun>,
    pub(super) testata: WatersHeader,
    pub(super) ext: Extern,
    pub(super) inlet: Option<Inlet>,
    pub(super) analogiche: Vec<super::analog::Analog>,
    pub(super) samples: Vec<Sample>,
    pub(super) indice: Vec<ScanEntry>,
    /// For each row of `indice`: (function, row of its IDX).
    pub(super) map: Vec<(usize, usize)>,
    /// Whether the scans of `indice` were checked (`ready`).
    pub(super) checked: bool,
    /// The lock mass correction, found by `ready`, and whether the user leaves it out.
    pub(super) lock: lockmass::State,
    pub(super) uncorrected: bool,
    /// Scans `ready` left out as damaged.
    pub(super) bad: usize,
    /// Index rows of the functions past the end of a `_FUNCTNS.INF` cut short at a whole record.
    pub(super) unlisted: usize,
    /// What the reader did not decode: (key of the notice, where).
    pub(super) warnings: Vec<(String, String)>,
    pub(super) sha1: Option<Vec<Option<String>>>,
    /// The points over the drift time of the last scan read, with its place in the index (`scan_extra` asks for them after `scan`).
    pub(super) last: Option<(usize, Option<Frame>)>,
    chroms: Option<Vec<Chromatogram>>,
    /// The matrix of the diode array once read (`Some(None)`: there is none).
    pub(super) uv: Option<Option<DadData>>,
}

/// The MS level of function `i`; `lone`: the instrument has no quadrupole before its flight tube (`flight_alone`), so no function is an MS2.
fn level_of(funs: &[Fun], i: usize, lone: bool) -> u8 {
    let (f, x) = (&funs[i].f, &funs[i].ext);
    if f.riferimento() {
        return 1;
    }
    match x.mode {
        Mode::Riferimento => 1,
        Mode::Msms | Mode::Figlie => 2,
        Mode::Ms => {
            let partner = funs.iter().any(|g| {
                g.f.indice != f.indice
                    && g.f.scanning()
                    && !g.f.riferimento()
                    && g.ext.mode == Mode::Ms
                    && g.ext.rampa.is_none()
            });
            if x.rampa.is_some() && partner {
                2
            } else {
                1
            }
        }
        _ if lone || f.indice == 1 || funs.iter().filter(|g| g.f.scanning()).count() == 1 => 1,
        // no title says what the function is: the first one of the other polarity is the survey scan of a run that switches, not a high-energy scan
        _ => {
            1 + u8::from(
                funs[..i].iter().any(|g| {
                    g.f.scanning() && !g.f.riferimento() && g.polarita == funs[i].polarita
                }),
            )
        }
    }
}

/// A folder that gives nothing (no scan, no channel, no analogue trace) because a function with data has records of a width not read yet is refused with
/// that function named, rather than opened empty.
fn unknown_variant(name: &str, funs: &[Fun], without_analog: bool) -> Result<()> {
    let data = |f: &Fun| f.dat.is_some() && f.righe.iter().any(|r| r.count > 0);
    if !without_analog
        || funs
            .iter()
            .any(|f| data(f) && (f.f.mirato() || f.decoded()))
    {
        return Ok(());
    }
    match funs.iter().find(|f| data(f) && !f.f.mirato()) {
        Some(f) => Err(Error::new("err.file.recordVariant")
            .with("name", name)
            .with("function", f.f.indice.to_string())
            .with("type", format!("0x{:02X}", f.f.kind))),
        None => Ok(()),
    }
}

/// A notice of folder `name`: what is not decoded or was left out.
pub(super) fn note(w: &mut Vec<(String, String)>, name: &str, a: String) {
    w.push(("meta.notDecoded".to_string(), format!("{name}: {a}")));
}

impl WatersReader {
    /// The index of the spectra and the one sample, named as the acquisition named it.
    fn with_index(mut self) -> Self {
        self.build_index();
        let name = self
            .testata
            .get("Acquired Name")
            .map_or_else(|| self.c.name.clone(), str::to_string);
        self.samples = vec![Sample {
            id: 0,
            name,
            scansioni: self.indice.len(),
            size: None,
        }];
        self
    }
}

fn open(fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    let mut c = Folder::new(fs, *limits);
    let mut warnings = Vec::new();
    let Listed {
        ext,
        list,
        refusal,
        unlisted,
    } = rebuild::listed(&mut c, &mut warnings)?;
    let header = c.read("_HEADER.TXT")?;
    let has_header = header.is_some();
    let header_cut = header_cut(header.as_deref());
    let testata = header.map_or_else(WatersHeader::default, |b| inf::file_header(&text(&b)));
    let inlet = c.read("_INLET.INF")?.map(|b| inf::inlet(&text(&b)));
    let mut ld = Loading {
        ext: &ext,
        tars: &testata,
        header_cut,
        spent: 0,
        refusal,
    };
    let mut funs = Vec::new();
    for f in list {
        let (fun, av) = ld.load(&mut c, f)?;
        if let Some(a) = av {
            note(&mut warnings, &c.name, a);
        }
        funs.push(fun);
    }
    let lone = testata
        .get("Instrument")
        .is_some_and(super::doc::flight_alone);
    for i in 0..funs.len() {
        funs[i].livello = level_of(&funs, i, lone);
    }
    let header = has_header.then_some(&testata);
    warnings.extend(super::counts::notes(&c.name, &funs, &ext, header));
    let (analogiche, a) = super::analog::analog(&mut c);
    if let Some(a) = a {
        note(&mut warnings, &c.name, a);
    }
    // a folder whose every part with data was left out as damaged gives nothing: refused with the key of the first, as before any part was left out
    let data = funs
        .iter()
        .any(|f| f.dat.is_some() && f.righe.iter().any(|r| r.count > 0));
    if let Some(e) = ld.refusal.filter(|_| !data && analogiche.is_empty()) {
        return Err(e);
    }
    unknown_variant(&c.name, &funs, analogiche.is_empty())?;
    let l = WatersReader {
        c,
        funs,
        testata,
        ext,
        inlet,
        analogiche,
        samples: Vec::new(),
        indice: Vec::new(),
        map: Vec::new(),
        checked: false,
        lock: lockmass::State::None,
        uncorrected: false,
        bad: 0,
        unlisted,
        warnings,
        sha1: None,
        last: None,
        chroms: None,
        uv: None,
    };
    Ok(Box::new(l.with_index()))
}
