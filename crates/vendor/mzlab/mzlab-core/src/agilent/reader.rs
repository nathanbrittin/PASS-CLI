//! The Agilent `.D` folder as a `Lettore` (`readers.rs`): the scans by position, one at a time. The index (`MSScan.bin`) and the small side files are read
//! whole when the folder is opened, bounded by `Limiti`; `MSPeak.bin` is never read whole, a scan reads only its own bytes. The members of the `FileSet` are
//! named as in the folder (`AcqData/MSScan.bin`, `acqmeth.txt`, …); a folder with only `data.ms` is read from that.

use std::collections::BTreeMap;

use super::icp;
use super::ims::Ims;
use super::lcmsd::{self, FILES as MSD};
use super::run::sha1_of;
use super::scan::ScanRec;
use super::{AgilentD, Files, SCAN_SIM};
use crate::error::{Error, Result};
use crate::idxread::ReadAt;
use crate::method::{Source, SrcFile};
use crate::mzml::{ChromKind, Chromatogram, Spectrum};
use crate::mzmlwrite::{Header, SpectrumExtra};
use crate::readers::{
    ChromatogramEntry, Fiducia, Field, FileSet, Format, Limits, Position, Reader, ReaderEntry,
    Sample, ScanEntry, CONTRATTO,
};
use crate::window::Windowed;

#[path = "reader_lc.rs"]
mod lc;
pub use lc::variant;
pub(crate) use lc::PROFILE;
#[path = "reader_ims.rs"]
mod mobility;
#[path = "reader_name.rs"]
mod name;
#[path = "reader_signals.rs"]
mod signals;
#[path = "reader_small.rs"]
mod small;
use mobility::{take_ims, FRAMES, FRAMES_XSD, FRAME_METHODS};
use small::{has_index, read_small};
pub mod dx;
#[path = "reader_traces.rs"]
mod traces;
use traces::{listed, trace};
#[path = "reader_index.rs"]
mod scans;
use scans::{build_index, document, header_fields, Second};

/// The points of the scan `r`, from the file that holds them: as they are stored when `stored`, else checked and in order of m/z.
fn points(
    d: &AgilentD,
    peak: &mut Option<Box<dyn ReadAt>>,
    profile: &mut Option<Second>,
    r: &ScanRec,
    stored: bool,
) -> Result<(Vec<f64>, Vec<f64>)> {
    let mut none = Vec::<u8>::new();
    let mut data: &mut dyn ReadAt = match (profile.as_mut(), peak.as_mut()) {
        (Some(p), _) if AgilentD::is_profile(r) => &mut p.data,
        (_, Some(p)) => p,
        _ => &mut none,
    };
    match (stored, &d.inline) {
        (true, None) => d.stored_points(&mut data, r),
        _ => d.points_of(&mut data, r),
    }
}

impl AgilentReader {
    fn new(
        mut d: AgilentD,
        mut peak: Option<Box<dyn ReadAt>>,
        peak_member: u16,
        peak_len: u64,
        mut profile: Option<Second>,
        ims: Option<Ims>,
    ) -> Self {
        // the records of a frame are checked while its bins are read (`ims.rs`)
        if ims.is_none() {
            d.learn(|d, r| points(d, &mut peak, &mut profile, r, true));
        }
        let scans: Vec<usize> = (0..d.records.len())
            .filter(|&i| d.listed(&d.records[i]))
            .collect();
        let index = build_index(&d, &scans, peak_member, profile.as_ref().map(|p| p.member));
        let name = d
            .sample_name()
            .map_or_else(|| d.name.clone(), str::to_string);
        let samples = vec![Sample {
            id: 1,
            name,
            scansioni: scans.len(),
            size: None,
        }];
        AgilentReader {
            d,
            peak,
            peak_len,
            peak_sha1: None,
            profile,
            ims,
            scans,
            campioni: samples,
            indice: index,
            srm: None,
            sic: None,
            dad: None,
        }
    }

    /// The SRM chromatograms of the run, numbered after the TIC, the BPC and the SIC ones.
    fn srm(&mut self) -> Result<&[Chromatogram]> {
        if self.srm.is_none() {
            let first = self.survey() + self.sim_ions().len();
            let mut none = Vec::<u8>::new();
            // one type for both, so the decoder is in the program once
            let mut data: &mut dyn ReadAt = match self.peak.as_mut() {
                Some(p) => p,
                None => &mut none,
            };
            let (found, left_out) = self.d.srm_chromatograms(&mut data, first)?;
            if left_out > 0 {
                self.d.visits_lost = left_out;
                let n = self.d.data_file;
                self.d.notes.push(format!("{n}: {left_out} MRM visits whose points do not decode, left out of the SRM chromatograms"));
            }
            self.srm = Some(found);
        }
        Ok(self.srm.as_deref().unwrap_or(&[]))
    }

    /// The chromatograms before those of the ions: the TIC and the BPC, none in a run without mass spectra.
    fn survey(&self) -> usize {
        2 * usize::from(!self.d.records.is_empty())
    }

    fn one(&self, c: usize) -> Result<()> {
        (c == 0)
            .then_some(())
            .ok_or_else(|| Error::new("error.badIndex").with("c", c))
    }

    fn record(&self, k: usize) -> Result<(usize, &ScanRec)> {
        let i = *self
            .scans
            .get(k)
            .ok_or_else(|| Error::new("error.badIndex").with("k", k))?;
        Ok((i, &self.d.records[i]))
    }

    fn points(&mut self, r: &ScanRec) -> Result<(Vec<f64>, Vec<f64>)> {
        points(&self.d, &mut self.peak, &mut self.profile, r, false)
    }

    /// The ions of the SIM groups of the method, one per 0.01 m/z, ascending.
    fn sim_ions(&self) -> Vec<i64> {
        if self.d.quad_sim() {
            return Vec::new(); // their traces come with the SRM ones
        }
        let mut keys: Vec<i64> = self
            .d
            .method
            .iter()
            .filter(|m| m.mode == "SIM")
            .flat_map(|m| m.groups.iter().flat_map(|g| g.ions.iter()))
            .map(|(mz, _)| (mz * 100.0).round() as i64)
            .collect();
        crate::sortc::slice_ord(&mut keys);
        keys.dedup();
        keys
    }
}

const SCAN: &str = "AcqData/MSScan.bin";
const XSD: &str = "AcqData/MSScan.xsd";
pub const PEAK: &str = "AcqData/MSPeak.bin";
const TS: &str = "AcqData/MSTS.xml";
const DEVICES: &str = "AcqData/Devices.xml";
const CONTENTS: &str = "AcqData/Contents.xml";
const TREE: &str = "AcqData/MSTree2.bin";
const ACQMETH: &str = "acqmeth.txt";
const DATA_MS: &str = "data.ms";
/// The extension of a ChemStation file on its own.
const LOOSE: &str = ".ms";
/// The SIM half of a ChemStation Scan/SIM run.
const DATA_SIM: &str = "dataSim.ms";
/// The members read whole as the run, before `OTHERS`.
const RUN: [&str; 16] = [
    SCAN,
    XSD,
    TS,
    DEVICES,
    CONTENTS,
    TREE,
    ACQMETH,
    DATA_MS,
    DATA_SIM,
    MSD[0],
    MSD[1],
    MSD[2],
    MSD[3],
    FRAMES,
    FRAMES_XSD,
    FRAME_METHODS,
];
/// The frames of an ion-mobility run (`ims.rs`).
/// The other small files of the folder that the metadata keep (`AgilentD::metadata`).
const OTHERS: [&str; 12] = [
    "AcqData/sample_info.xml",
    "AcqData/sequence.xml",
    "AcqData-CumulativeAuditTrail.xml",
    "checksum.xml",
    "GC.ini",
    "PRE_POST.INI",
    "runstart.txt",
    "IndexedDataConverter.log",
    lcmsd::ACQ,
    lcmsd::INFO,
    icp::PAIRS,
    dx::ABOUT,
];

/// The index of the member named `name` (a path inside the folder, any case, with or without a folder in front). Of two with that name the one nearest to the
/// root: `AcqData/X.M/acqmeth.txt` is the saved method, `acqmeth.txt` beside it the one of the run (#7519).
fn find(fs: &FileSet, name: &str) -> Option<usize> {
    let tail = format!("/{}", name.to_ascii_lowercase());
    let path = |n: &str| format!("/{}", n.to_ascii_lowercase().replace('\\', "/"));
    let all = fs.members.iter().map(|m| path(&m.name)).enumerate();
    let named = all.filter(|(_, n)| n.ends_with(&tail));
    let best = named.min_by_key(|(_, n)| n.matches('/').count());
    best.map(|(i, _)| i)
        .or_else(|| (name == DATA_MS && alone(fs)).then_some(0))
}

/// One `.ms` file with any name and nothing beside it: a `data.ms` copied out of its folder.
fn alone(fs: &FileSet) -> bool {
    matches!(&fs.members[..], [m] if m.name.to_ascii_lowercase().ends_with(LOOSE) && !MSD.iter().any(|n| m.name.to_ascii_uppercase().ends_with(n)))
}

fn riconosci(fs: &mut FileSet) -> Fiducia {
    if let Some(i) = find(fs, SCAN) {
        let dim = fs.members[i].dim as i64;
        if dim == 0 {
            return if find(fs, PEAK).is_some()
                || find(fs, CONTENTS).is_some()
                || find(fs, TS).is_some()
            {
                Fiducia::Si
            } else {
                Fiducia::Forse
            };
        }
        let head = fs.testa(i, super::scan::HEADER_LEN);
        let start = head
            .get(88..92)
            .map(|b| i32::from_le_bytes([b[0], b[1], b[2], b[3]]) as i64);
        let fits =
            head.len() == super::scan::HEADER_LEN && start.is_some_and(|s| (92..=dim).contains(&s));
        return match (fits, find(fs, PEAK).is_some()) {
            (true, true) => Fiducia::Si,
            (true, false) => Fiducia::Forse,
            _ => Fiducia::No,
        };
    }
    match find(fs, DATA_MS).or_else(|| MSD.iter().find_map(|n| find(fs, n))) {
        Some(i) if fs.testa(i, 2) == [0x01, 0x32] => Fiducia::Si,
        // the points without their index: `open` names the missing file
        None if find(fs, PEAK).or_else(|| find(fs, PROFILE)).is_some() => Fiducia::Forse,
        None => small::only_detectors(fs),
        _ => Fiducia::No,
    }
}

fn open(fs: FileSet, limits: &Limits) -> Result<Box<dyn Reader>> {
    open_as(fs, limits, |_| ())
}

/// The run of the members, changed by `then` before anything is asked of it.
fn open_as(
    mut fs: FileSet,
    limits: &Limits,
    then: impl FnOnce(&mut AgilentReader),
) -> Result<Box<dyn Reader>> {
    let name = name::folder_name(&fs);
    limits.ok_entries(fs.members.len() as u64)?;
    let scans = has_index(&fs);
    let mut left = limits.byte;
    let frames = take_ims(&mut fs);
    let (small, unread) = read_small(&mut fs, &mut left, limits, frames.is_none())?;
    let get = |n: &str| {
        let one = small.iter().find(|(k, _)| *k == n);
        one.map(|(_, b)| b.as_slice())
    };
    let (peak_at, data_file) = small::points_file(&fs, frames.is_none());
    let mut lc = lc::read_lc(&mut fs, &mut left, limits)?;
    lc.unread.splice(0..0, unread);
    let icp = lc.icp(&mut fs, get(icp::PAIRS), get(DEVICES), (&mut left, limits))?;
    let [on_peak, on_profile] = [PEAK, PROFILE].map(|n| find(&fs, n).map(|i| fs.members[i].dim));
    let peak_len = peak_at.map_or(0, |i| fs.members[i].dim);
    let peak_sha1 = peak_at.and_then(|i| fs.members[i].sha1.take());
    let profile = Second::take(&mut fs, data_file);
    let others = small::others(&small);
    let signals = signals::found(&small);
    let files = Files {
        ms_scan: get(SCAN).unwrap_or(&[]),
        data_ms: get(DATA_MS).or(signals.first().map(|s| s.1)),
        data_name: signals.first().map_or("", |s| s.0),
        data_sim: get(DATA_SIM),
        ms_scan_xsd: get(XSD),
        ms_peak_len: on_peak.unwrap_or(0),
        ms_profile_len: on_profile.unwrap_or(0),
        ms_empty: on_peak.is_some() && on_profile.is_some(),
        ms_ts: get(TS),
        devices: get(DEVICES),
        icp: icp.is_some(),
        contents: get(CONTENTS),
        ms_tree: get(TREE),
        acqmeth: get(ACQMETH),
        others: &others,
    };
    limits.ok_entries((files.ms_scan.len() / 8) as u64)?;
    if signals.len() > 1 && files.ms_scan.is_empty() {
        return signals::open(&name, &files, &signals, |d| lc.apply(d, None, data_file));
    }
    let (d, ims) = match frames {
        Some(scan) => {
            let (d, i) = mobility::open_run(&name, scan, &fs, get, &files)?;
            (d, Some(i))
        }
        None if !scans => (AgilentD::without_scans(&name, &files), None),
        None => (icp::open(&name, &files, icp)?, None),
    };
    let d = lc.apply(d, get(DEVICES), data_file);
    let mut d = small::with_scans(d, scans, peak_len > 0)?;
    name::own_source(&fs, &mut d.file_sha1);
    if ims.is_some() {
        mobility::calibrate(&mut d);
        mobility::note_peaks(&mut d, &fs);
    }
    limits.ok_entries(d.records.len() as u64)?;
    let peak = peak_at.map(|i| small::take_data(&mut fs, i));
    let mut l = AgilentReader::new(d, peak, peak_at.unwrap_or(0) as u16, peak_len, profile, ims);
    l.peak_sha1 = peak_sha1;
    l.dad = lc.spectra.map(|s| s.0);
    then(&mut l);
    Ok(Box::new(l))
}

pub const ENTRY: ReaderEntry = ReaderEntry {
    id: "agilent-d",
    contratto: CONTRATTO,
    estensioni: &[".d", LOOSE, ".ch", ".uv"],
    riconosci,
    open,
};

/// The time and intensity of the SIC of each ion (key: m/z x 100).
type SicTraces = BTreeMap<i64, (Vec<f64>, Vec<f64>)>;

pub struct AgilentReader {
    d: AgilentD,
    peak: Option<Box<dyn ReadAt>>,
    peak_len: u64,
    /// SHA-1 of the file of `peak` when the caller has it (`Member::sha1`).
    peak_sha1: Option<String>,
    /// The file of the profile scans when `peak` holds only the others.
    profile: Option<Second>,
    /// The frames of an ion-mobility run: `peak` holds their points.
    ims: Option<Ims>,
    /// Indexes into `d.records` of the scans that have points (the ones the index lists).
    scans: Vec<usize>,
    campioni: Vec<Sample>,
    indice: Vec<ScanEntry>,
    /// The SRM chromatograms of an MRM run, read on first use.
    srm: Option<Vec<Chromatogram>>,
    /// The SIC of every ion found in the SIM scans, built on the first request so the data are read once.
    sic: Option<SicTraces>,
    /// The spectra of the diode array of a MassHunter run (`d.uv`: of a ChemStation one).
    #[cfg_attr(target_family = "wasm", allow(dead_code))]
    dad: Option<super::dad_spectra::Spectra>,
}

impl Reader for AgilentReader {
    fn format(&self) -> Format {
        Format::AgilentD
    }

    fn not_carried(&self) -> &'static [(&'static str, &'static str)] {
        crate::conv::AGILENT_EXT
    }

    fn samples(&self) -> &[Sample] {
        &self.campioni
    }

    fn index(&mut self, c: usize) -> Result<&[ScanEntry]> {
        self.one(c)?;
        Ok(&self.indice)
    }

    fn scan(&mut self, c: usize, k: usize) -> Result<Spectrum> {
        self.one(c)?;
        let (i, r) = self.record(k)?;
        let r = r.clone();
        let (mz, it) = match (&mut self.ims, &mut self.peak) {
            (Some(ims), Some(p)) => ims.sum(&self.d, i, p)?,
            _ => self.points(&r)?,
        };
        Ok(self.d.spectrum_of(k, &r, mz, it))
    }

    fn scan_profile(&mut self, c: usize, k: usize) -> Result<Option<Spectrum>> {
        self.one(c)?;
        let (i, r) = self.record(k)?;
        let at = self.d.profiles.get(i).copied().flatten();
        let Some(r) = at.filter(|_| self.ims.is_none()).map(|p| p.of(r)) else {
            return Ok(None);
        };
        let (mz, it) = self.points(&r)?;
        Ok(Some(self.d.spectrum_of(k, &r, mz, it)))
    }

    // the points of a scan come from its record and its block alone, whatever was read before; the frames of an ion-mobility run and the points of
    // `data.ms`, all in memory, stay with the one reader (no room is found for another)
    #[cfg(not(target_arch = "wasm32"))]
    fn worker_cache_bytes(&self) -> usize {
        if self.ims.is_some() || self.d.inline.is_some() {
            return usize::MAX;
        }
        let profile = std::mem::size_of::<Option<super::scan::ProfileAt>>();
        let record = std::mem::size_of::<ScanRec>() + self.d.extra_names.len() * 8 + profile;
        self.d.records.len().saturating_mul(record)
    }

    #[cfg(not(target_arch = "wasm32"))]
    fn worker_scan(&mut self, c: usize, k: usize, limit: usize) -> Option<Spectrum> {
        let (_, r) = self.record(k).ok()?;
        (r.points as usize <= limit).then(|| self.scan(c, k).ok())?
    }

    fn scan_header(&mut self, c: usize, k: usize) -> Result<Vec<Field>> {
        self.one(c)?;
        Ok(header_fields(&self.d, self.record(k)?.1))
    }

    fn missing(&mut self, c: usize) -> usize {
        self.d.losses(c, 0).lost()
    }
    fn losses(&mut self, c: usize) -> Result<crate::readers::Losses> {
        let n = self.index(c)?.len();
        self.srm()?; // the MRM visits whose points do not decode are counted there
        let lost = self.d.losses(c, n);
        Ok(mobility::losses(&self.ims, &self.d, lost)
            .with_detectors(self.d.detectors_lost)
            .with_traces(self.d.traces_damaged))
    }
    fn chromatograms(&mut self, c: usize) -> Result<Vec<ChromatogramEntry>> {
        self.one(c)?;
        listed(self)
    }

    fn chromatogram(&mut self, c: usize, id: &str) -> Result<Chromatogram> {
        self.one(c)?;
        trace(self, id)
    }

    #[cfg(any(not(target_family = "wasm"), feature = "uv-out", feature = "mappa-dad"))]
    fn dad_data(&mut self, c: usize) -> Result<Option<crate::wiff::dad::DadData>> {
        self.one(c)?;
        match (&self.d.uv, &mut self.dad) {
            (Some(uv), _) => Ok(Some(uv.matrix())),
            (_, dad) => dad.as_mut().map(|s| s.matrix()).transpose(),
        }
    }

    fn method(&mut self, c: usize) -> Result<String> {
        self.one(c)?;
        self.srm()?; // the MRM visits left out of the SRM chromatograms are counted in the document
        Ok(document(self))
    }

    fn mzml_header(&mut self, c: usize) -> Result<Option<Header>> {
        self.one(c)?;
        self.srm()?;
        let sha = match (&mut self.peak, self.d.of_data_file()) {
            (Some(_), true) if self.peak_sha1.is_some() => {
                self.peak_sha1.clone().unwrap_or_default()
            }
            (Some(p), true) => sha1_of(&mut Windowed::new(p, self.peak_len), self.peak_len)?,
            _ => String::new(),
        };
        let profile = match &mut self.profile {
            Some(p) => match &p.sha1 {
                Some(known) => known.clone(),
                None => sha1_of(&mut Windowed::new(&mut p.data, p.len), p.len)?,
            },
            None => String::new(),
        };
        Ok(Some(self.d.header(&sha, &profile)))
    }

    fn extra_mzml(&self, s: &Spectrum) -> SpectrumExtra {
        self.d.extra_of(s)
    }

    fn scan_extra(&mut self, c: usize, k: usize, s: &Spectrum) -> SpectrumExtra {
        #[cfg_attr(not(feature = "mobility"), allow(unused_mut))]
        let mut e = self.row_extra(c, k, s);
        #[cfg(feature = "mobility")]
        if let (Some(ims), Some(p), Some(&i)) = (&mut self.ims, &mut self.peak, self.scans.get(k)) {
            e.frame = mobility::frame(ims, &self.d, i, p, s);
        }
        e
    }

    // no row reads the points of the bins
    fn row_extra(&mut self, _c: usize, k: usize, s: &Spectrum) -> SpectrumExtra {
        let mut e = self.d.extra_of(s);
        if let (Some(ims), Some(&i), Some(_)) = (&self.ims, self.scans.get(k), s.precursor) {
            e.iso_half = ims.half(i);
        }
        e
    }
}
