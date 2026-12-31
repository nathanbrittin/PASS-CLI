//! Shimadzu `.lcd` files, Waters `.raw` folders and SCIEX `.wiff` + `.wiff.scan`
//! pairs, read by the vendored mzLab readers (`crates/vendor/mzlab`).
//!
//! The spectra are the ones msconvert gives without filters: Waters without
//! lock-mass correction, SCIEX as profiles. What did not agree with such
//! conversions is refused or said in `RunInfo::notes`.

use super::{format_error, ByteSource, Folder, Output, ReadStats, RunInfo};
use crate::{Error, RawSpectrum, Result};
use mzlab_core::error::Error as VendorError;
use mzlab_core::idxread::ReadAt;
use mzlab_core::readers::{FileSet, Limits, Member, Reader};
use std::io::{Read, Seek, SeekFrom};
use std::{collections::BTreeSet, sync::Arc};

/// The start of an OLE2 compound document, as a `.lcd` or a `.wiff` is one.
pub(super) const OLE_MAGIC: &[u8] = b"\xd0\xcf\x11\xe0\xa1\xb1\x1a\xe1";

#[derive(Clone, Copy, PartialEq)]
enum Vendor {
    Shimadzu,
    Waters,
    Sciex,
}

impl Vendor {
    fn file(self) -> &'static str {
        match self {
            Vendor::Shimadzu => "Shimadzu .lcd file",
            Vendor::Waters => "Waters .raw folder",
            Vendor::Sciex => "SCIEX .wiff run",
        }
    }
}

/// A file of a [`Folder`] as mzLab reads it.
struct Source(Arc<dyn ByteSource>);

impl ReadAt for Source {
    fn read_at(&mut self, offset: u64, buf: &mut [u8]) -> mzlab_core::error::Result<()> {
        self.0
            .read_exact_at(offset, buf)
            .map_err(|e| VendorError::io("err.file.read", e))
    }
}

fn member(name: String, size: u64, data: Box<dyn ReadAt>) -> Member {
    // A given checksum keeps the readers from reading a whole file to make one.
    Member {
        name,
        dim: size,
        data,
        sha1: Some("-".to_owned()),
    }
}

/// Reads a single file that starts with [`OLE_MAGIC`], from the start of
/// `source`. Returns why only part of it was read, if so.
pub(super) fn read_file<R: Read + Seek>(mut source: R, output: &mut Output) -> Result<Option<String>> {
    let size = source.seek(SeekFrom::End(0))?;
    source.seek(SeekFrom::Start(0))?;
    // The reader holds the whole container; refuse before copying it.
    let limits = limits();
    limits
        .fits(size.saturating_mul(2))
        .map_err(|e| failed(Vendor::Shimadzu, &e))?;
    let mut data = Vec::with_capacity(size as usize);
    source.read_to_end(&mut data)?;
    let files = FileSet {
        members: vec![member("run.lcd".to_owned(), data.len() as u64, Box::new(data))],
    };
    spectra(Vendor::Shimadzu, files, output)
}

/// Whether `folder` is a Waters or SCIEX run, or a part of one.
pub(super) fn claims(folder: &Folder) -> bool {
    folder.files.iter().any(|(path, _)| {
        let lower = path.to_ascii_lowercase();
        is_waters_data(base(&lower)) || [".wiff", ".wiff.scan", ".wiff2"].iter().any(|e| lower.ends_with(e))
    })
}

/// Reads a folder that [`claims`] says is a Waters or SCIEX run.
pub(super) fn read_folder(
    folder: Folder,
    partial: bool,
    sink: &mut dyn FnMut(RawSpectrum) -> Result<()>,
) -> Result<RunInfo> {
    let waters = folder
        .files
        .iter()
        .any(|(path, _)| is_waters_data(base(&path.to_ascii_lowercase())));
    let (vendor, members) = if waters {
        (Vendor::Waters, waters_members(folder)?)
    } else {
        (Vendor::Sciex, sciex_members(folder)?)
    };
    let mut output = Output {
        sink,
        stats: ReadStats::default(),
        instrument: None,
        notes: Vec::new(),
    };
    // Compressed IMS data marks a run with ion mobility.
    let drift = waters && members.iter().any(|m| m.name.to_ascii_lowercase().ends_with(".cdt"));
    let cut = spectra(vendor, FileSet { members }, &mut output)?;
    if drift {
        output.notes.push(
            "Each ion-mobility scan is summed over its drift time; msconvert writes one spectrum per drift bin unless told to combine them."
                .to_owned(),
        );
    }
    output.finish(cut, partial, false)
}

fn base(path: &str) -> &str {
    path.rsplit('/').next().unwrap_or(path)
}

/// `_func001.dat`, the scans of a function of a MassLynx run; lower case.
fn is_waters_data(name: &str) -> bool {
    name.strip_prefix("_func")
        .and_then(|rest| rest.strip_suffix(".dat"))
        .is_some_and(|n| !n.is_empty() && n.bytes().all(|b| b.is_ascii_digit()))
}

fn part(name: String, source: Arc<dyn ByteSource>) -> Result<Member> {
    let size = source.size()?;
    Ok(member(name, size, Box::new(Source(source))))
}

/// The files directly in the one `.raw` folder that holds the data.
fn waters_members(folder: Folder) -> Result<Vec<Member>> {
    let roots: BTreeSet<String> = folder
        .files
        .iter()
        .filter(|(path, _)| is_waters_data(base(&path.to_ascii_lowercase())))
        .map(|(path, _)| path[..path.len() - base(path).len()].to_owned())
        .collect();
    let mut roots = roots.into_iter();
    let root = roots.next().unwrap_or_default();
    if roots.next().is_some() {
        return Err(format_error("this folder holds several runs; choose one .raw folder"));
    }
    let name = root.trim_end_matches('/').rsplit('/').next().filter(|n| !n.is_empty());
    let name = name.unwrap_or(&folder.name).to_owned();
    folder
        .files
        .into_iter()
        .filter_map(|(path, source)| {
            let inside = path.strip_prefix(&root)?;
            (!inside.contains('/')).then(|| part(format!("{name}/{inside}"), source))
        })
        .collect()
}

/// The one `.wiff` and its `.wiff.scan`.
fn sciex_members(folder: Folder) -> Result<Vec<Member>> {
    let ends = |path: &str, end: &str| path.to_ascii_lowercase().ends_with(end);
    let mut wiffs = folder.files.iter().filter(|(path, _)| ends(path, ".wiff"));
    let wiff = wiffs.next();
    if wiffs.next().is_some() {
        return Err(format_error(
            "there are several .wiff files; choose one run: a .wiff and its .wiff.scan",
        ));
    }
    let Some((wiff, source)) = wiff else {
        return Err(format_error(
            if folder.files.iter().any(|(path, _)| ends(path, ".wiff2")) {
                WIFF2
            } else {
                "a .wiff.scan file is read together with its .wiff file; choose or drop both"
            },
        ));
    };
    let partner = format!("{wiff}.scan");
    let Some((_, scan)) = folder
        .files
        .iter()
        .find(|(path, _)| path.eq_ignore_ascii_case(&partner))
    else {
        return Err(Error::Format(format!(
            "{} needs {} next to it, which holds the spectra; choose or drop both files together",
            base(wiff),
            base(&partner)
        )));
    };
    Ok(vec![
        part(base(wiff).to_owned(), source.clone())?,
        part(base(&partner).to_owned(), scan.clone())?,
    ])
}

const WIFF2: &str = "SCIEX .wiff2 files are encrypted and PASS does not read them; choose the .wiff and .wiff.scan of the run, or convert it with msconvert";

#[cfg(target_arch = "wasm32")]
fn limits() -> Limits {
    // The default of the site, 192 MB, would refuse ordinary `.lcd` files.
    Limits {
        byte: 1 << 30,
        ..Limits::sito()
    }
}

#[cfg(not(target_arch = "wasm32"))]
fn limits() -> Limits {
    Limits::desktop()
}

/// mzLab names its errors by keys that its own page translates.
fn failed(vendor: Vendor, error: &VendorError) -> Error {
    let detail = || {
        let values: Vec<&str> = error.params.iter().map(|(_, v)| v.as_str()).collect();
        format!("{} {}", error.key, values.join(", "))
    };
    let reason = match error.key {
        "err.file.cutShort" | "err.file.wiffTruncated" => {
            "it is cut short; copy it again from the instrument computer".to_owned()
        }
        "error.memoryBudget" => "it is too large to be read here".to_owned(),
        _ => detail(),
    };
    let hint = if vendor == Vendor::Shimadzu {
        ". If it is a SCIEX .wiff, choose or drop it together with its .wiff.scan"
    } else {
        ""
    };
    Error::Format(format!("this {} cannot be read: {reason}{hint}", vendor.file()))
}

/// Hands every spectrum on. Returns why some are missing, if any are.
fn spectra(vendor: Vendor, files: FileSet, output: &mut Output) -> Result<Option<String>> {
    let fail = |e: VendorError| failed(vendor, &e);
    let mut reader: Box<dyn Reader> = mzlab_lettori::open(files, &limits()).map_err(fail)?;
    let mut samples = 0;
    for c in 0..reader.samples().len() {
        // msconvert applies no lock-mass correction unless asked.
        if reader.leave_lock_mass(c).map_err(fail)? {
            output.notes.push(
                "The lock-mass correction of this run is not applied, as msconvert applies none by default.".to_owned(),
            );
        }
        let count = reader.index(c).map_err(fail)?.len();
        if count == 0 {
            continue;
        }
        samples += 1;
        if samples > 1 {
            return Err(format_error(
                "this .wiff holds several samples; convert it with msconvert, which writes one file per sample",
            ));
        }
        output.instrument = reader
            .mzml_header(c)
            .map_err(fail)?
            .and_then(|header| header.instrument)
            .map(|(_, name)| name);
        sample(vendor, reader.as_mut(), c, count, output)?;
        let losses = reader.losses(c).map_err(fail)?;
        if losses.lost() > 0 {
            return Ok(Some(format!(
                "this {} is damaged or cut off: {} of {} scans cannot be read",
                vendor.file(),
                losses.lost(),
                losses.declared
            )));
        }
    }
    if samples == 0 {
        return Err(Error::Format(format!(
            "this {} holds no mass spectra (chromatograms, such as those of MRM runs, are not read)",
            vendor.file()
        )));
    }
    Ok(None)
}

fn sample(vendor: Vendor, reader: &mut dyn Reader, c: usize, count: usize, output: &mut Output) -> Result<()> {
    let fail = |e: VendorError| failed(vendor, &e);
    let mut unselected = 0u32;
    // Waters functions read as MS1, without the lock-mass one, and whether any is MS2.
    let (mut surveys, mut fragments) = (BTreeSet::new(), false);
    for k in 0..count {
        let spectrum = reader.scan(c, k).map_err(fail)?;
        let ms_level = spectrum.level;
        if !matches!(ms_level, 1 | 2) {
            output.skip();
            continue;
        }
        let number = spectrum
            .id
            .split_ascii_whitespace()
            .find_map(|field| field.strip_prefix("scan=")?.parse().ok());
        if vendor == Vendor::Waters {
            let function = spectrum.id.split_ascii_whitespace().next().unwrap_or_default();
            if ms_level == 2 {
                fragments = true;
            } else if !spectrum.filter.ends_with("lock mass") && !surveys.contains(function) {
                surveys.insert(function.to_owned());
            }
        }
        let mut raw = RawSpectrum {
            index: k as u32,
            scan: number.unwrap_or(k as u32 + 1),
            ms_level,
            profile: spectrum.profile,
            rt_s: (spectrum.rt * 60.0) as f32,
            polarity: spectrum.polarity,
            tic: f32::NAN,
            bpi: f32::NAN,
            ..Default::default()
        };
        if ms_level == 2 {
            if let Some(precursor) = spectrum.precursor {
                let extra = reader.scan_extra(c, k, &spectrum);
                raw.precursor_mz = precursor as f32;
                raw.charge = extra
                    .charge
                    .and_then(|z| u8::try_from(z.unsigned_abs()).ok())
                    .unwrap_or(0);
                raw.isolation = extra
                    .iso_half
                    .map(|half| [(precursor - half) as f32, (precursor + half) as f32]);
            } else if vendor == Vendor::Waters {
                if unselected == 0 {
                    let header = reader.scan_header(c, k).map_err(fail)?;
                    if header
                        .iter()
                        .any(|f| f.name == "acquisition" && f.valore.starts_with("SONAR"))
                    {
                        return Err(format_error(
                            "Waters SONAR runs are not read correctly yet; convert the run with msconvert",
                        ));
                    }
                }
                unselected += 1;
            }
        }
        raw.mz = spectrum.mz;
        raw.intensity = spectrum.intensity;
        output.emit(raw)?;
    }
    if unselected > 0 {
        output.notes.push(format!(
            "{unselected} MS2 spectra have no precursor m/z (MSe high-energy scans fragment the whole mass range); msconvert writes the middle of the range instead."
        ));
    }
    if surveys.len() > 1 && !fragments {
        output.notes.push(
            "This run has several MS functions, all read as MS1; msconvert takes the second one of some such runs for MS2."
                .to_owned(),
        );
    }
    let instrument = output.instrument.as_deref().unwrap_or_default();
    match vendor {
        Vendor::Shimadzu if !["9030", "9050"].iter().any(|q| instrument.contains(q)) => output.notes.push(
            "PASS has checked its reading of Shimadzu files only on Q-TOF data (LCMS-9030); this file is from another kind of instrument.".to_owned(),
        ),
        Vendor::Sciex if instrument.contains("ZenoTOF") => output.notes.push(
            "The precursor charges of ZenoTOF runs are not read; msconvert gives them.".to_owned(),
        ),
        Vendor::Sciex if !instrument.contains("TripleTOF") => output.notes.push(
            "PASS has checked its reading of SCIEX files on TripleTOF and ZenoTOF data; this file is from another kind of instrument."
                .to_owned(),
        ),
        _ => {}
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use openreadout_core::source::MemSource;

    fn refusal(paths: &[&str]) -> String {
        let files = paths
            .iter()
            .map(|&path| {
                (
                    path.to_owned(),
                    Arc::new(MemSource::new(path, b"")) as Arc<dyn ByteSource>,
                )
            })
            .collect();
        let folder = Folder {
            name: "chosen".to_owned(),
            files,
        };
        assert!(claims(&folder));
        read_folder(folder, false, &mut |_| Ok(())).unwrap_err().to_string()
    }

    #[test]
    fn an_incomplete_or_ambiguous_run_is_refused() {
        assert!(refusal(&["x.wiff"]).contains("x.wiff.scan"));
        assert!(refusal(&["x.wiff.scan"]).contains("its .wiff file"));
        assert!(refusal(&["x.wiff2", "x.wiff.scan"]).contains("encrypted"));
        assert!(refusal(&["a.wiff", "b.wiff", "a.wiff.scan"]).contains("several .wiff"));
        assert!(refusal(&["a.raw/_FUNC001.DAT", "b.raw/_FUNC001.DAT"]).contains("several runs"));
    }
}
