//! The LC/MS part of the Agilent reader: members read besides the data, calibration, method report, and the `variante` probe.

use super::super::dad_spectra::Spectra;
use super::super::detector::is_detector;
use super::*;
use crate::readers::text_end;

/// The profile spectra of a Q-TOF run, where `MSPeak.bin` is empty or absent.
pub const PROFILE: &str = "AcqData/MSProfile.bin";
const MASS_CAL: &str = "AcqData/MSMassCal.bin";
const DEFAULT_CAL: &str = "AcqData/DefaultMassCal.xml";
/// The method report of an LC/MS run.
const ACQ_METHOD: &str = "AcqData/AcqMethod.xml";
/// The method of the mass spectrometer of a GC triple quadrupole, in the copy of the method folder (`AcqData/<name>.M/`): the run has no `AcqMethod.xml`.
const GC_METHOD: &str = "qqqacqmethod.xml";
/// The binary members of `AcqData` that are not decoded and are kept as size and SHA-1 when they are small (actuals…).
const UNDECODED_MAX: u64 = 4 << 20;

/// `MSMassCal[2].bin`: what the maker's program keeps of a file before each new calibration.
fn is_copy(file: &str) -> bool {
    let n = file
        .rsplit_once("].")
        .and_then(|(a, _)| a.rsplit_once('['))
        .map(|(_, n)| n);
    n.is_some_and(|n| !n.is_empty() && n.bytes().all(|b| b.is_ascii_digit()))
}

/// The members under `AcqData/` (not in a subfolder) that an LC/MS run keeps besides the data: (index, path in the folder). `MSPeak.bin`, `MSProfile.bin` and the
/// files `open` reads for the data are not among them.
fn lc_extras(fs: &FileSet) -> Vec<(usize, String)> {
    const KNOWN: [&str; 14] = [
        SCAN,
        XSD,
        TS,
        DEVICES,
        CONTENTS,
        TREE,
        PEAK,
        PROFILE,
        MASS_CAL,
        DEFAULT_CAL,
        ACQ_METHOD,
        FRAMES,
        "AcqData/sample_info.xml",
        "AcqData/sequence.xml",
    ];
    let mut extras: Vec<(usize, String)> = fs
        .members
        .iter()
        .enumerate()
        .filter_map(|(i, m)| {
            let path = m.name.replace('\\', "/");
            let parts: Vec<&str> = path.split('/').collect();
            let at = parts
                .iter()
                .rposition(|p| p.eq_ignore_ascii_case("AcqData"))?;
            let rest = &parts[at + 1..];
            let file = *rest.first().filter(|_| rest.len() == 1)?;
            let rel = format!("AcqData/{file}");
            let ext = file.rsplit_once('.')?.1.to_ascii_lowercase();
            let wanted = matches!(
                ext.as_str(),
                "xml" | "ini" | "cd" | "cg" | "sd" | "sp" | "ch" | "uv" | "pdf" | "bin"
            );
            (wanted && !is_copy(file) && !KNOWN.iter().any(|k| k.eq_ignore_ascii_case(&rel)))
                .then_some((i, rel))
        })
        .collect();
    // a browser gives the files in the order of the disk, the CLI by name: the mzML names them in one order
    crate::sortc::slice_by(&mut extras, |a, b| a.1.cmp(&b.1));
    extras
}

/// The detector files beside the scans of the run (`dad1.uv`, `dad1A.ch`, `FID1A.ch`), by name: (index, name). In a run without mass spectra, the ones
/// nearest to the root of the folder.
pub(super) fn detector_files(fs: &FileSet) -> Vec<(usize, String)> {
    let paths: Vec<String> = (fs.members.iter())
        .map(|m| m.name.replace('\\', "/"))
        .collect();
    let run = [DATA_MS, SCAN]
        .iter()
        .chain(&MSD)
        .find_map(|n| find(fs, n).map(|i| paths[i].len().saturating_sub(n.len())));
    let own = |p: &String| p.rfind('/').map_or(0, |k| k + 1);
    let near = || {
        let all = paths.iter().filter(|p| is_detector(&p[own(p)..]));
        all.min_by_key(|p| p.matches('/').count()).map(own)
    };
    let run = run.or_else(near);
    let mut found: Vec<(usize, String)> = Vec::new();
    for (i, p) in paths.iter().enumerate() {
        let at = own(p);
        let name = &p[at..];
        if Some(at) == run && is_detector(name) {
            found.push((i, name.to_string()));
        }
    }
    crate::sortc::slice_by(&mut found, |a, b| a.1.cmp(&b.1));
    found
}

/// Records looked at by `variante`.
const VARIANT_SCANS: usize = 64;

/// True when the folder is a variant that the plain GC/MS layout does not describe: an xsd with nested types,
/// or a record whose spectrum is not 16 bytes per point of the GC/MS layout (other formats, profile, compressed). Looks at the head of `MSScan.bin` and at the xsd
/// only. A folder that is not an Agilent `.D` is not a variant.
pub fn variant(fs: &mut FileSet) -> bool {
    let Some(i) = find(fs, SCAN) else {
        return false;
    };
    if find(fs, icp::TIMES).is_some() {
        return true;
    }
    let layout = match find(fs, XSD) {
        Some(x) if fs.members[x].dim <= (1 << 20) => {
            let xsd = fs.testa(x, fs.members[x].dim as usize);
            match crate::agilent::scan::Layout::from_xsd(&String::from_utf8_lossy(&xsd)) {
                Ok(l) => l,
                Err(_) => return true,
            }
        }
        _ => crate::agilent::scan::Layout::builtin(),
    };
    let head = fs.testa(i, crate::agilent::scan::HEADER_LEN);
    let Some(start) = head
        .get(88..92)
        .map(|b| i32::from_le_bytes([b[0], b[1], b[2], b[3]]))
        .filter(|s| *s >= 92)
    else {
        return false;
    };
    // a record that holds several spectra (a dual-mode TOF keeps the profile and the peak list): not the 16-byte GC layout
    let scans = find(fs, TS).map_or(0, |t| {
        let xml = fs.testa(t, (fs.members[t].dim as usize).min(1 << 20));
        crate::agilent::info::segments(&xml)
            .iter()
            .map(|s| s.scans)
            .sum::<usize>()
    });
    let rest = (fs.members[i].dim as usize).saturating_sub(start as usize);
    if scans > 0 && rest.is_multiple_of(scans) && layout.spectra_of(rest / scans).is_some() {
        return true;
    }
    let n = layout.record_len;
    let bytes = fs.testa(i, start as usize + VARIANT_SCANS * n);
    bytes.get(start as usize..).is_some_and(|rest| {
        rest.chunks_exact(n)
            .enumerate()
            .map(|(k, r)| crate::agilent::scan::record(&layout, k, r))
            .filter(|r| r.points > 0)
            .any(|r| {
                r.uncompressed.is_some_and(|u| u != r.bytes)
                    || r.format != 1
                    || r.bytes as usize != r.points as usize * 16
            })
    })
}

/// What an LC/MS run keeps besides the points, read within the byte budget of the folder.
pub(super) struct LcRead {
    cal: (Option<Vec<u8>>, Option<Vec<u8>>),
    method: Option<(String, Vec<u8>)>,
    files: Vec<(String, Vec<u8>)>,
    sizes: Vec<(String, u64)>,
    /// The detector files of a ChemStation run (`detector.rs`).
    detectors: Vec<(String, std::sync::Arc<Vec<u8>>)>,
    /// The spectra of the diode array of a MassHunter run, with the names of their two files.
    pub(super) spectra: Option<(Spectra, [String; 2])>,
    /// Side members that could not be read (`side`): left out and named in `warnings`.
    pub(super) unread: Vec<String>,
}

/// The bytes of member `i`, counted against what is left of `Limiti::byte`: in transfers of at most 1 MiB, so a host can stop between two of them. The first
/// is the window the browser already read to recognise `MSScan.bin`.
pub(super) fn read_all(
    fs: &mut FileSet,
    i: usize,
    left: &mut u64,
    limits: &Limits,
) -> Result<Vec<u8>> {
    const WINDOW: usize = 256 << 10;
    const BLOCK: usize = 1 << 20;
    let m = &mut fs.members[i];
    limits.fits_in(m.dim, *left)?;
    *left -= m.dim;
    let mut b = vec![0u8; m.dim as usize];
    let (first, rest) = b.split_at_mut(WINDOW.min(m.dim as usize));
    m.data.read_at(0, first)?;
    for (k, part) in rest.chunks_mut(BLOCK).enumerate() {
        m.data.read_at((WINDOW + k * BLOCK) as u64, part)?;
    }
    Ok(b)
}

/// A cancelled read stops the open also when the member is optional.
fn cancelled(e: &Error) -> bool {
    matches!(e.key, "err.load.cancelled" | "err.flow.cancelled")
}

/// Side member `n` (not the scan index, its layout or `data.ms`): one that cannot be read (I/O, byte budget) is left out and named in `unread`, never the run.
pub(super) fn side(
    fs: &mut FileSet,
    n: &str,
    left: &mut u64,
    unread: &mut Vec<String>,
    limits: &Limits,
) -> Result<Option<Vec<u8>>> {
    let Some(i) = find(fs, n) else {
        return Ok(None);
    };
    match read_all(fs, i, left, limits) {
        Ok(b) => Ok(Some(b)),
        Err(e) if cancelled(&e) => Err(e),
        Err(_) => {
            unread.push(n.to_string());
            Ok(None)
        }
    }
}

/// The path of the method of the run in its folder: the report of an LC/MS run, or the one in the first method folder of a GC triple quadrupole.
fn method_name(fs: &FileSet) -> String {
    let gc = || {
        let copy = |path: &str| {
            let path = path.replace('\\', "/");
            let mut parts = path.rsplit('/');
            let (file, folder, data) = (parts.next()?, parts.next()?, parts.next()?);
            let named = file.eq_ignore_ascii_case(GC_METHOD)
                && folder.to_ascii_lowercase().ends_with(".m")
                && data.eq_ignore_ascii_case("AcqData");
            named.then(|| format!("AcqData/{folder}/{file}"))
        };
        fs.members.iter().filter_map(|m| copy(&m.name)).min()
    };
    let report = find(fs, ACQ_METHOD).is_some();
    let own = if report { None } else { gc() };
    own.unwrap_or_else(|| ACQ_METHOD.into())
}

/// Reads the calibration, the method report and the small members of `AcqData` (a binary too large to hash is named by its size).
pub(super) fn read_lc(fs: &mut FileSet, left: &mut u64, limits: &Limits) -> Result<LcRead> {
    let mut unread = Vec::new();
    let cal = (
        side(fs, MASS_CAL, left, &mut unread, limits)?,
        side(fs, DEFAULT_CAL, left, &mut unread, limits)?,
    );
    let name = method_name(fs);
    let method = side(fs, &name, left, &mut unread, limits)?.map(|b| (name, b));
    let mut files = Vec::new();
    let mut sizes = Vec::new();
    let mut detectors = Vec::new();
    for (i, rel) in detector_files(fs) {
        match read_all(fs, i, left, limits) {
            Ok(b) => detectors.push((rel, std::sync::Arc::new(b))),
            Err(e) if cancelled(&e) => return Err(e),
            Err(_) => unread.push(rel),
        }
    }
    for (i, rel) in lc_extras(fs) {
        let dim = fs.members[i].dim;
        let trace = rel.get(rel.len() - 3..).is_some_and(|e| {
            [".cd", ".cg", ".sd"]
                .iter()
                .any(|k| e.eq_ignore_ascii_case(k))
        });
        if (dim > UNDECODED_MAX && !trace) || dim > *left {
            sizes.push((rel, dim));
        } else {
            match read_all(fs, i, left, limits) {
                Ok(b) => files.push((rel, b)),
                Err(e) if cancelled(&e) => return Err(e),
                Err(_) => unread.push(rel),
            }
        }
    }
    let spectra = spectra(fs, &files);
    Ok(LcRead {
        cal,
        method,
        spectra,
        files,
        sizes,
        detectors,
        unread,
    })
}

/// The first `.sd` with its `.sp` that reads.
fn spectra(fs: &mut FileSet, files: &[(String, Vec<u8>)]) -> Option<(Spectra, [String; 2])> {
    files.iter().find_map(|(name, sd)| {
        let stem = name.get(..name.len() - 3)?;
        if !name[stem.len()..].eq_ignore_ascii_case(".sd") {
            return None;
        }
        let values = format!("{stem}.sp");
        let at = find(fs, &values)?;
        let m = &mut fs.members[at];
        let data = std::mem::replace(&mut m.data, Box::new(Vec::<u8>::new()));
        Some((Spectra::read(sd, data, m.dim)?, [name.clone(), values]))
    })
}

impl LcRead {
    /// The method and the counts of an ICP-MS run, `None` for any other.
    pub(super) fn icp(
        &self,
        fs: &mut FileSet,
        pairs: Option<&[u8]>,
        devices: Option<&[u8]>,
        (left, limits): (&mut u64, &Limits),
    ) -> Result<Option<icp::Run>> {
        let times = (self.files.iter()).find(|(n, _)| n.eq_ignore_ascii_case(icp::TIMES));
        let method = icp::Method::read(times.map(|f| f.1.as_slice()), pairs, devices);
        let peaks = find(fs, PEAK).is_some_and(|i| fs.members[i].dim > 0);
        let Some(method) = method.filter(|_| !peaks) else {
            return Ok(None);
        };
        let counts = match find(fs, PROFILE) {
            Some(i) => read_all(fs, i, left, limits)?,
            None => Vec::new(),
        };
        Ok(Some((method, counts)))
    }

    /// The run with its calibration, method and LC files.
    pub(super) fn apply(
        &self,
        d: AgilentD,
        devices: Option<&[u8]>,
        data_file: &'static str,
    ) -> AgilentD {
        let d = d.with_calibration(self.cal.0.as_deref(), self.cal.1.as_deref());
        let refs: Vec<(&str, &[u8])> = self
            .files
            .iter()
            .map(|(n, b)| (n.as_str(), b.as_slice()))
            .collect();
        let sizes: Vec<(&str, u64)> = self.sizes.iter().map(|(n, s)| (n.as_str(), *s)).collect();
        let method = self.method.as_ref();
        let method = method.map(|(n, b)| (n.as_str(), b.as_slice()));
        let d = d.with_lc_files(method, devices, &refs, &sizes, data_file);
        let mut d = d.with_detectors(&self.detectors);
        d.settings_cut |= method.is_some_and(|(_, b)| text_end::stops(b));
        if let Some((s, files)) = &self.spectra {
            d.traces.insert(0, s.trace());
            // they are read: no longer listed as not decoded
            d.metadata
                .retain(|i| !files.contains(&i.origin) || !i.name.starts_with("undecoded"));
            if s.lost > 0 {
                let n = s.found();
                let of = n + s.lost;
                d.notes
                    .push(format!("{}: {n} of {of} UV spectra read", files[0]));
                d.detectors_lost += 1;
            }
        }
        d.detectors_lost += self.unread.iter().filter(|n| is_detector(n)).count();
        d.notes.extend(
            self.unread
                .iter()
                .map(|n| format!("{n}: could not be read")),
        );
        d
    }
}
