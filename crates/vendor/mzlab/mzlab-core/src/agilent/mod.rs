//! Reader of Agilent MassHunter `.D` folders (GC/MS single quadrupole 5977, scan and SIM): `AcqData/MSScan.bin` is the index with one record per
//! scan, `AcqData/MSPeak.bin` the points. What was decoded from real files, how it was checked and what is NOT known (other detectors, LC/MS, MS/MS,
//! mobility, negative polarity) is written in `docs/agenti/agilent.md`. The folder is given as bytes of the small files and a reader of `MSPeak.bin`,
//! so the same code serves the browser (files picked from a folder) and the desktop.

mod allions;
mod audit;
mod dad_spectra;
mod datams;
mod detector;
mod doc;
mod icp;
mod ims;
mod inflate;
pub mod info;
mod lccal;
mod lcdoc;
mod lcmethod;
mod lcmodules;
pub mod lcms;
mod lcmsd;
mod lcplain;
mod lcprofile;
pub mod meta;
pub mod method;
mod module_traces;
mod peak;
mod points_check;
pub mod quant;
pub mod reader;
mod run;
pub mod scan;
mod srm;
mod srm_method;

use crate::error::{Error, Result};
use crate::readers::{text_end, AGILENT_NO_PEAKS, AGILENT_NO_PROFILE};
use info::{Contents, Device, Segment, Tree};
use method::AcqMethod;
pub use scan::ScanRec;
use std::cell::Cell;

/// `ScanType` values seen: 1 full scan, 2 selected ions.
pub const SCAN_FULL: i32 = 1;
pub const SCAN_SIM: i32 = 2;

/// The unit of the intensities, except in an ICP-MS run (`icp`).
const COUNTS: &str = "number of detector counts";

/// The files of the folder that are read whole (all small); `MSPeak.bin` is read by offset and only its size is needed here.
#[derive(Debug, Clone, Copy, Default)]
pub struct Files<'a> {
    pub ms_scan: &'a [u8],
    /// `data.ms`, the ChemStation file: the data of an older `.D` that has no `AcqData` (`ms_scan` empty); with `AcqData` it only adds its header to the metadata.
    pub data_ms: Option<&'a [u8]>,
    /// The member name of `data_ms` when it is not `data.ms` (`MSD1.MS` of an LC/MSD); empty for `data.ms`.
    pub data_name: &'a str,
    /// `dataSim.ms`, the SIM scans of a ChemStation Scan/SIM run next to `data.ms`: read with it when there is no `AcqData`.
    pub data_sim: Option<&'a [u8]>,
    /// `AcqData/MSScan.xsd`: the record layout of this file (the built-in layout of the GC/MS runs when it is missing).
    pub ms_scan_xsd: Option<&'a [u8]>,
    /// The size of `MSPeak.bin` (0: missing or empty).
    pub ms_peak_len: u64,
    /// The size of `MSProfile.bin`, where the profile scans are; the others are in `MSPeak.bin` (0: missing or empty).
    pub ms_profile_len: u64,
    /// The one of the two whose size is 0 is in the folder: the instrument writes an empty file when it has nothing for it.
    pub ms_empty: bool,
    pub ms_ts: Option<&'a [u8]>,
    pub devices: Option<&'a [u8]>,
    /// The run of an ICP-MS (`icp`): its records have a layout of their own.
    pub icp: bool,
    pub contents: Option<&'a [u8]>,
    pub ms_tree: Option<&'a [u8]>,
    pub acqmeth: Option<&'a [u8]>,
    /// Other small files of the folder, (path relative to the `.D`, bytes): `sample_info.xml`, `sequence.xml`, audit trail, `GC.ini`, `runstart.txt`... kept in `AgilentD::metadata`.
    pub others: &'a [(&'a str, &'a [u8])],
}

impl Files<'_> {
    /// The size of the file that holds the points of a record. When one of the two is missing the other holds every scan of a run of one kind; in a run of
    /// both kinds (`split`) it never answers for the missing one: its bytes are not those points.
    fn data_len(&self, r: &ScanRec, split: bool) -> u64 {
        let (peak, profile) = (self.ms_peak_len, self.ms_profile_len);
        let (own, other) = if AgilentD::is_profile(r) {
            (profile, peak)
        } else {
            (peak, profile)
        };
        match own {
            0 if other > 0 && split && r.bytes == 0 => u64::MAX, // no points to lose
            0 if !split || AgilentD::is_single(r) => other,
            _ => own,
        }
    }

    /// One of the two data files is missing and the records need both: profiles and other scans, or MRM visits, which no profile file holds. A file that is
    /// there but empty is no proof for the scans (their points are checked where they are read), it is for the visits.
    fn needs_both(&self, records: &[ScanRec]) -> bool {
        let mut full = records.iter().filter(|r| r.bytes > 0);
        let (mut profile, mut other) = (false, false);
        let visit = |r: &ScanRec| self.ms_peak_len == 0 && r.scan_type == lcms::SCAN_MRM;
        if (self.ms_peak_len == 0) == (self.ms_profile_len == 0) {
            return false;
        }
        full.any(|r| {
            // a damaged byte count also reads as a profile: the size it decodes to must fit
            let fits = r.uncompressed.map(u64::from) == Some(16 + 4 * u64::from(r.points))
                || AgilentD::is_linear_profile(r);
            profile |= fits && AgilentD::is_profile(r);
            other |= !AgilentD::is_profile(r) && !AgilentD::is_single(r);
            (profile && other && !self.ms_empty) || visit(r)
        })
    }

    /// The same for a record that holds several spectra: a lone `MSPeak.bin` is the file of all of them, the peak list is the one that fits it.
    fn spectrum_len(&self, r: &ScanRec) -> u64 {
        match self.ms_profile_len {
            0 => self.ms_peak_len,
            _ => self.data_len(r, true),
        }
    }
}

/// One run (one `.D` folder).
pub struct AgilentD {
    pub name: String,
    pub records: Vec<ScanRec>,
    pub segments: Vec<Segment>,
    pub device: Option<Device>,
    pub contents: Option<Contents>,
    pub tree: Option<Tree>,
    pub method: Option<AcqMethod>,
    /// Every name/value of the side files, with its origin (`meta::collect`), `Devices.xml`, `Contents.xml`, `MSTS.xml` and the method report included.
    pub metadata: Vec<meta::Item>,
    /// Names of `ScanRec::extra`.
    pub extra_names: Vec<String>,
    /// SHA-1 (hex) of each file given to `open`, by its path in the folder (`MSPeak.bin` is hashed while converting).
    pub file_sha1: Vec<(String, String)>,
    /// The points of every scan when the run comes from `data.ms` (m/z and abundances; `MSPeak.bin` does not exist then).
    pub(crate) inline: Option<Vec<(Vec<f64>, Vec<f64>)>>,
    /// Scans of a copy cut short that are left out (`scan::parse`): announced or begun in `MSScan.bin` but not whole in it or in `MSPeak.bin`.
    pub missing: usize,
    /// Scans whose index record is damaged, left out (`scan::parse`, `datams::parse`): the others are read.
    pub damaged: usize,
    /// The mass calibration of a Q-TOF run (`with_calibration`).
    pub(crate) calibration: lcms::Calibration,
    /// The LC/MS method of `AcqData/AcqMethod.xml` (`with_lc_files`).
    pub(crate) lcm: Option<lcmethod::LcMethod>,
    /// The transitions of that method, also of an older one that `lcm` does not hold.
    pub(crate) transitions: Vec<srm_method::Row>,
    /// Every device of `Devices.xml` (the first is the mass spectrometer).
    pub(crate) devices_all: Vec<Device>,
    /// The member that holds the points (`MSPeak.bin`, or `MSProfile.bin` of a profile run).
    pub data_file: &'static str,
    /// MRM visits left out of the SRM chromatograms because their points do not decode (counted when those are read).
    pub(crate) visits_lost: usize,
    /// The scans left out because their data file is not in the folder, and the cause that names it: they are in `missing` or `damaged` too.
    pub(crate) no_file: Option<&'static str>,
    /// The m/z range of an All Ions run (`find_all_ions`).
    pub(crate) all_ions: Option<(f64, f64)>,
    /// The run has its profile scans in a second file (`Files::ms_profile_len`).
    pub(crate) two_files: bool,
    /// Where the profile of each record lies when the record is the peak list of the maker (`scan::profiles_of`); empty for a run of one kind of spectrum.
    pub(crate) profiles: Vec<Option<scan::ProfileAt>>,
    /// Parts of the folder left out because they could not be read or decode (a side member, damaged MRM visits): `meta.damaged` in `warnings`.
    pub(crate) notes: Vec<String>,
    /// The traces of the LC modules (`module_traces`): pressure, flow, temperatures, wavelengths.
    pub(crate) traces: Vec<crate::mzml::Chromatogram>,
    /// The UV spectra of a ChemStation run.
    pub(crate) uv: Option<detector::Uv>,
    /// The detector files of a ChemStation run that do not read whole.
    pub(crate) detectors_lost: usize,
    /// The method of the run is cut short: what it says of the traces (energies, names, ions of a SIM) may be missing.
    pub(crate) settings_cut: bool,
    /// The name of an OpenLab run, whose scans are in files beside it (`reader/dx.rs`).
    pub(crate) beside: Option<String>,
    /// The traces of the LC modules that lost points (`module_traces`).
    pub(crate) traces_damaged: usize,
    /// What the records are seen to state about their points (`learn`).
    pub(crate) rules: Vec<points_check::Rule>,
    /// The unit of the TIC and of the BPC.
    pub(crate) unit: &'static str,
    /// The quadrupoles of an ICP-MS, 0 for any other instrument. Its points are in `inline`, read from the data file.
    pub(crate) icp_quads: usize,
}

impl AgilentD {
    /// `name`: the folder name (`xxx.D`). A folder without `AcqData/MSScan.bin` is `err.file.notAgilentD`, an index that is not understood is `err.file.agilent`.
    pub fn open(name: &str, f: &Files) -> Result<AgilentD> {
        if f.ms_scan.is_empty() {
            return match f.data_ms {
                Some(d) => Self::open_data_ms(name, f, d),
                None => Err(Error::new("err.file.notAgilentD").with("name", name)),
            };
        }
        let segments = f.ms_ts.map(info::segments).unwrap_or_default();
        let scans = segments.iter().map(|s| s.scans).sum::<usize>();
        let announced = Some(scans);
        let file_len = crate::agilent::scan::file_record_len(f.ms_scan, scans);
        let layout = match f.ms_scan_xsd {
            Some(x) => scan::Layout::from_xsd_ext_sized(&String::from_utf8_lossy(x), file_len)?
                .fit(f.ms_scan)
                .with_spectra(f.ms_scan, |r| f.spectrum_len(r), file_len),
            None if f.icp => icp::layout(),
            None => scan::Layout::builtin(),
        };
        let all = scan::parse(f.ms_scan, &layout, |_| u64::MAX, announced)?.0;
        let split = f.needs_both(&all);
        let (no_peaks, no_profile) = (Cell::new(0), Cell::new(0));
        let data_len = |r: &ScanRec| {
            let len = f.data_len(r, split);
            if len == 0 {
                let n = if AgilentD::is_profile(r) {
                    &no_profile
                } else {
                    &no_peaks
                };
                n.set(n.get() + 1);
            }
            len
        };
        let (records, missing, damaged) = scan::parse(f.ms_scan, &layout, data_len, announced)?;
        let mut notes = layout.skipped.clone();
        let (profiles, cut) = scan::profiles_of(f.ms_scan, &layout, &records, f.ms_profile_len);
        if cut > 0 {
            notes.push(format!(
                "{}: the profile of {cut} scans lies past its end, their peak list is read",
                reader::PROFILE
            ));
        }
        let mut no_file = None;
        for (n, file, cause) in [
            (no_profile.get(), reader::PROFILE, AGILENT_NO_PROFILE),
            (no_peaks.get(), reader::PEAK, AGILENT_NO_PEAKS),
        ] {
            if n > 0 {
                no_file = Some(cause);
                notes.push(format!("{file} is missing or empty: {n} scans left out"));
            }
        }
        if records.is_empty() {
            // An index with no spectrum file behind it is not a cut copy: name the empty file.
            return Err(if missing > 0 && no_file.is_some() {
                Error::new("err.file.agilentNoPeaks").with("name", name)
            } else if missing > 0 {
                Error::new("err.file.agilentCut").with("name", name)
            } else if damaged == 0 {
                Error::new("err.file.agilentEmpty").with("name", name)
            } else {
                Error::new("err.file.agilent").with("detail", "no scans")
            });
        }
        let layout = (layout.extra_names(), notes);
        let mut d = Self::of(name, f, (records, missing, damaged), layout);
        d.no_file = no_file;
        d.profiles = profiles;
        Ok(d.find_all_ions())
    }

    /// A run without mass spectra, whose detectors are read after.
    fn without_scans(name: &str, f: &Files) -> AgilentD {
        let mut d = Self::of(name, f, Default::default(), Default::default());
        d.inline = Some(Vec::new());
        d
    }

    /// The run of the records already read (they, the ones missing and the damaged ones), with the names of their extra fields and the notes on their layout.
    fn of(
        name: &str,
        f: &Files,
        (records, missing, damaged): (Vec<ScanRec>, usize, usize),
        (extra_names, notes): (Vec<String>, Vec<String>),
    ) -> AgilentD {
        AgilentD {
            name: name.to_string(),
            records,
            segments: f.ms_ts.map(info::segments).unwrap_or_default(),
            device: f.devices.and_then(|d| info::devices(d).into_iter().next()),
            contents: f.contents.and_then(info::contents),
            tree: f.ms_tree.and_then(info::tree),
            method: f.acqmeth.map(method::parse),
            metadata: metadata(f),
            extra_names,
            file_sha1: hashes(f),
            inline: None,
            missing,
            damaged,
            calibration: Default::default(),
            lcm: None,
            transitions: Vec::new(),
            devices_all: Vec::new(),
            data_file: "AcqData/MSPeak.bin",
            visits_lost: 0,
            no_file: None,
            two_files: f.ms_peak_len > 0 && f.ms_profile_len > 0,
            all_ions: None,
            notes,
            traces: Vec::new(),
            uv: None,
            detectors_lost: 0,
            beside: None,
            traces_damaged: 0,
            settings_cut: f.acqmeth.is_some_and(text_end::blank),
            rules: Vec::new(),
            profiles: Vec::new(),
            unit: COUNTS,
            icp_quads: 0,
        }
    }

    /// The scans of sample `c` declared and read, with `n` rows in the index: damaged records name their cause, a cut copy alone is a file that ends early.
    pub fn losses(&self, c: usize, n: usize) -> crate::readers::Losses {
        use crate::readers::{Losses, AGILENT_DAMAGED, TRUNCATED};
        let (cut, bad) = if c == 0 {
            (self.missing, self.damaged + self.visits_lost)
        } else {
            (0, 0)
        };
        let cause = match self.no_file {
            Some(k) => k,
            None if bad > 0 => AGILENT_DAMAGED,
            None => TRUNCATED,
        };
        // a run of MRM visits alone has no spectra: its visits are the items, read ones included
        let visits = if n == 0 && c == 0 && cut + bad > 0 {
            self.records.iter().filter(|r| self.is_mrm(r)).count()
        } else {
            0 // not counted for every scan of a run that has spectra (`mzidx_par` asks after each one)
        };
        if visits > 0 {
            let read = visits.saturating_sub(self.visits_lost);
            return Losses::of(read + cut + bad, read, cause).in_cycles();
        }
        Losses::of(n.saturating_add(cut).saturating_add(bad), n, cause)
    }

    /// +1 / -1 / 0 (not said). Code 0 is "positive" in the three runs (the tree says "Positive" for it); code 1 as negative is the vendor convention
    /// and has NOT been seen in a file; any other code is "not said".
    pub fn polarity_of(&self, r: &ScanRec) -> i8 {
        match r.polarity {
            0 => 1,
            1 => -1,
            _ => 0,
        }
    }

    /// A GC/MS run: `SeparationTechnique` 2 of `Contents.xml`, or without that file the type text of `data.ms` (an LC/MSD writes another one).
    pub fn is_gc(&self) -> bool {
        match &self.contents {
            Some(c) => c.separation == 2,
            None => self
                .field("data.ms", "file type")
                .is_some_and(info::gc_file_type),
        }
    }
}

/// False for a document nested deeper than 256 elements: no instrument writes one, and a tree of that depth is read recursively.
pub(super) fn shallow(b: &[u8]) -> bool {
    let (mut depth, mut i) = (0usize, 0usize);
    while let Some(k) = b.get(i..).and_then(|r| r.iter().position(|&c| c == b'<')) {
        i += k + 1;
        match b.get(i) {
            Some(b'/') => depth = depth.saturating_sub(1),
            Some(c) if c.is_ascii_alphabetic() => {
                let end = b
                    .get(i..)
                    .and_then(|r| r.iter().position(|&c| c == b'>'))
                    .map_or(b.len(), |e| i + e);
                if b.get(end.wrapping_sub(1)) != Some(&b'/') {
                    depth += 1;
                    if depth > 256 {
                        return false;
                    }
                }
            }
            _ => {}
        }
    }
    true
}

fn metadata(f: &Files) -> Vec<meta::Item> {
    let head = f
        .ms_scan
        .get(..scan::HEADER_LEN)
        .filter(|_| !f.ms_scan.is_empty());
    let named: [(&str, Option<&[u8]>); 7] = [
        ("AcqData/MSScan.bin#header", head),
        ("AcqData/MSTree2.bin", f.ms_tree),
        ("AcqData/MSTS.xml", f.ms_ts),
        ("AcqData/Devices.xml", f.devices),
        ("AcqData/Contents.xml", f.contents),
        ("acqmeth.txt", f.acqmeth),
        ("AcqData/MSScan.xsd", f.ms_scan_xsd),
    ];
    let mut list: Vec<(&str, &[u8])> = named
        .iter()
        .filter_map(|(n, b)| b.map(|b| (*n, b)))
        .collect();
    list.extend(f.others.iter().copied());
    list.retain(|(n, b)| !n.ends_with(".xml") || shallow(b));
    let mut items = meta::collect(&list);
    if let (false, Some(b)) = (f.ms_scan.is_empty(), f.data_ms)
        && let Ok(d) = datams::parse(b)
    {
        items.extend(datams::items(&d, b));
    }
    items
}

/// SHA-1 of the files given to `open` (path in the folder, hex).
fn hashes(f: &Files) -> Vec<(String, String)> {
    use sha1::{Digest as _, Sha1};
    let named: [(&str, Option<&[u8]>); 9] = [
        (
            "AcqData/MSScan.bin",
            Some(f.ms_scan).filter(|b| !b.is_empty()),
        ),
        (datams::main_file(f), f.data_ms),
        (datams::SIM_FILE, f.data_sim),
        ("AcqData/MSScan.xsd", f.ms_scan_xsd),
        ("AcqData/MSTS.xml", f.ms_ts),
        ("AcqData/Devices.xml", f.devices),
        ("AcqData/Contents.xml", f.contents),
        ("AcqData/MSTree2.bin", f.ms_tree),
        ("acqmeth.txt", f.acqmeth),
    ];
    let mut list: Vec<(&str, &[u8])> = named
        .iter()
        .filter_map(|(n, b)| b.map(|b| (*n, b)))
        .collect();
    list.extend(f.others.iter().copied());
    list.iter()
        .map(|(n, b)| {
            (
                n.to_string(),
                Sha1::digest(b).iter().map(|x| format!("{x:02x}")).collect(),
            )
        })
        .collect()
}

impl AgilentD {
    /// The value of a field of a side file (`metadata`), by origin and name.
    pub fn field(&self, origin: &str, name: &str) -> Option<&str> {
        self.metadata
            .iter()
            .find(|i| i.origin == origin && i.name == name)
            .map(|i| i.value.as_str())
    }

    /// Acquisition time as the instrument wrote it, with its UTC offset and without fractions of a second (`2025-05-15T16:00:45+01:00`).
    /// Without `Contents.xml` the date text of the ChemStation file, which has no zone.
    pub fn acquired(&self) -> Option<String> {
        self.contents
            .as_ref()
            .and_then(|c| acquired_text(&c.acquired))
            .or_else(|| {
                acquired_text(self.field(reader::dx::ABOUT, "ACMD/InjectionInfo/RunDateTime")?)
            })
            .or_else(|| {
                let mut files = std::iter::once("data.ms").chain(lcmsd::FILES);
                info::chemstation_date(files.find_map(|f| self.field(f, "date"))?)
            })
            .or_else(|| {
                // «18-Nov-10, 15:48:06» in a file of a detector
                let of = |i: &&meta::Item| i.name == "date" && detector::is_detector(&i.origin);
                let date = &self.metadata.iter().find(of)?.value;
                info::chemstation_date(&date.replace(['-', ','], " "))
            })
    }

    /// `Blank`, `Sample`, ... from `sequence.xml`.
    pub fn sample_type(&self) -> Option<&str> {
        self.field(
            "AcqData/sequence.xml",
            "SequenceTableDataSet/Sequence/SampleType",
        )
    }

    pub fn sample_name(&self) -> Option<&str> {
        self.field(
            "AcqData/sequence.xml",
            "SequenceTableDataSet/Sequence/SampleName",
        )
        .or_else(|| self.field(reader::dx::ABOUT, "ACMD/InjectionInfo/SampleName"))
    }
}

/// Seconds-resolution head of a file-derived `AcquiredTime` plus its zone; checked slicing because
/// the text comes from the folder and byte 19 may fall inside a multi-byte character (no panic).
fn acquired_text(raw: &str) -> Option<String> {
    let t = raw.trim();
    let head = t.get(..19)?;
    let tail = t.get(19..)?;
    let zone = tail.trim_start_matches(|c: char| c == '.' || c.is_ascii_digit());
    Some(format!("{head}{zone}"))
}

#[cfg(test)]
mod acquired_tests {
    use super::acquired_text;

    #[test]
    fn acquired_text_is_checked_on_short_empty_and_multibyte_input() {
        assert_eq!(acquired_text(""), None);
        assert_eq!(acquired_text("2025-05-15"), None);
        assert_eq!(acquired_text("2025-05-15T16:00:4\u{e9}"), None);
        assert_eq!(
            acquired_text("\u{e9}\u{e9}\u{e9}\u{e9}\u{e9}\u{e9}\u{e9}\u{e9}\u{e9}\u{e9}"),
            None
        );
        assert_eq!(
            acquired_text(" 2025-05-15T16:00:45.123+01:00 ").as_deref(),
            Some("2025-05-15T16:00:45+01:00")
        );
        assert_eq!(
            acquired_text("2025-05-15T16:00:45").as_deref(),
            Some("2025-05-15T16:00:45")
        );
    }
}
