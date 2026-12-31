//! The ion-mobility part of the Agilent reader: the files of the frames, taken from the folder for `ims.rs`.

use super::super::ims::{self, Ims};
use super::*;
use crate::readers::{Losses, AGILENT_DAMAGED, AGILENT_MASS_CAL};

/// The frames of the run.
pub(super) const FRAMES: &str = "AcqData/IMSFrame.bin";
pub(super) const FRAMES_XSD: &str = "AcqData/IMSFrame.xsd";
pub(super) const FRAME_METHODS: &str = "AcqData/IMSFrameMeth.xml";

fn lack(name: &str) -> Error {
    Error::new("err.file.agilent").with("detail", format!("{name} is missing"))
}

/// `MSScan.bin` of an ion-mobility run with its size, taken out of the folder: it holds a record for every drift bin and is not read whole.
pub(super) fn take_ims(fs: &mut FileSet) -> Option<(Box<dyn ReadAt>, u64)> {
    let x = find(fs, XSD).filter(|&x| fs.members[x].dim <= 1 << 20)?;
    let xsd = fs.testa(x, fs.members[x].dim as usize);
    let m = find(fs, SCAN).filter(|_| ims::is_ims(&xsd))?;
    let m = &mut fs.members[m];
    let len = std::mem::take(&mut m.dim);
    Some((
        std::mem::replace(&mut m.data, Box::new(Vec::<u8>::new())),
        len,
    ))
}

/// The run of the frames in `scan` (`take_ims`), with the small files of the folder that `get` has.
pub(super) fn open_run<'a>(
    name: &str,
    scan: (Box<dyn ReadAt>, u64),
    fs: &FileSet,
    get: impl Fn(&str) -> Option<&'a [u8]>,
    files: &Files,
) -> Result<(AgilentD, Ims)> {
    find(fs, PROFILE).ok_or_else(|| lack(PROFILE))?;
    let need = |n: &str| get(n).ok_or_else(|| lack(n));
    let own = ims::FrameFiles {
        xsd: need(XSD)?,
        frames: need(FRAMES)?,
        frames_xsd: need(FRAMES_XSD)?,
        methods: need(FRAME_METHODS)?,
    };
    Ims::open(name, scan, &own, files, files.ms_profile_len)
}

/// Gives every frame the mean calibration of the run. A copy that lost some of the records has another mean: the masses move by some ppm, so it is said.
pub(super) fn calibrate(d: &mut AgilentD) {
    let at = d.extra_names.iter().position(|n| n == "MassCalOffset");
    let of = |r: &ScanRec| at.and_then(|k| r.extra.get(k).copied()).unwrap_or(0.0);
    d.calibration.average(d.records.iter().map(of));
    let (lost, n) = (d.calibration.lost, d.records.len());
    // with none left each frame is an error of its own (`to_mz`)
    if lost > 0 && lost < n {
        d.notes.push(format!("MSMassCal.bin: the calibration of {lost} of {n} frames (all of them take the mean of the ones left)"));
    }
}

/// Names `MSPeak.bin` as not decoded: the peaks the maker's program found over the whole run.
pub(super) fn note_peaks(d: &mut AgilentD, fs: &FileSet) {
    let bytes = find(fs, PEAK).map_or(0, |i| fs.members[i].dim);
    if bytes > 0 {
        d.metadata.push(super::super::meta::Item {
            origin: PEAK.into(),
            name: "undecoded bytes".into(),
            value: bytes.to_string(),
        });
    }
}

/// The points of frame `i` with their drift time. A frame whose bins do not decode is written as its sum `s` and counted (`losses`).
#[cfg(feature = "mobility")]
pub(super) fn frame(
    ims: &mut Ims,
    d: &AgilentD,
    i: usize,
    data: &mut dyn ReadAt,
    s: &Spectrum,
) -> Option<crate::mzmlwrite::Frame> {
    ims.frame(d, i, data).unwrap_or_else(|_| {
        // one without its sum is already counted among the damaged spectra
        if !s.mz.is_empty() {
            ims.flat.insert(i);
        }
        None
    })
}

/// `l` with the frames that lost their drift times, and with the masses of a calibration that lost a part (`calibrate`).
pub(super) fn losses(ims: &Option<Ims>, d: &AgilentD, l: Losses) -> Losses {
    let l = match (d.calibration.lost, d.calibration.cut) {
        (0, false) => l,
        _ => l.with_other_mz(AGILENT_MASS_CAL),
    }
    .with_settings_cut(d.settings_cut);
    let flat = ims.as_ref().map_or(0, |i| i.flat.len());
    if flat == 0 {
        return l;
    }
    Losses::of(l.declared, l.read.saturating_sub(flat), AGILENT_DAMAGED)
}
