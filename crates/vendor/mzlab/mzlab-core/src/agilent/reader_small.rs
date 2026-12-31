//! The small files of an Agilent folder, read whole before its scans.

use super::*;

/// The small files of the folder, and the names of the ones that could not be read.
pub(super) type Small = (Vec<(&'static str, Vec<u8>)>, Vec<String>);

/// The folder has the list of its scans (`MSScan.bin`, or a ChemStation file).
pub(super) fn has_index(fs: &FileSet) -> bool {
    let mut any = [SCAN, DATA_MS].iter().chain(&MSD);
    any.any(|n| find(fs, n).is_some())
}

/// A run without mass spectra is known by the signals of its detectors, or by the traces of a MassHunter module (`.cd` with its `.cg`).
pub(super) fn only_detectors(fs: &mut FileSet) -> Fiducia {
    let signals = lc::detector_files(fs);
    if signals
        .iter()
        .any(|(i, _)| super::super::detector::known(&fs.testa(*i, 4)))
    {
        return Fiducia::Si;
    }
    let traces = [".cd", ".cg"].iter().all(|e| fs.find(e).is_some());
    match find(fs, DEVICES) {
        Some(_) if traces => Fiducia::Forse,
        _ => Fiducia::No,
    }
}

/// A run without the list of its scans is what its detectors measured. `points`: it has the points of scans, which cannot be found without that list.
pub(super) fn with_scans(mut d: AgilentD, scans: bool, points: bool) -> Result<AgilentD> {
    if scans {
        return Ok(d);
    }
    if d.traces.is_empty() {
        // a file of a detector that does not read is damaged; without one, it is the scans that are missing
        return Err(match d.notes.first().filter(|_| d.detectors_lost > 0) {
            Some(note) => Error::new("err.file.agilent").with("detail", note),
            None => Error::new("err.file.agilentNoScan").with("name", &d.name),
        });
    }
    if points {
        d.damaged = 1;
        d.notes.push(format!(
            "{SCAN} is missing: the spectra of {} are not read",
            d.data_file
        ));
    }
    Ok(d)
}

/// The members of `OTHERS` among them.
pub(super) fn others<'a>(small: &'a [(&'static str, Vec<u8>)]) -> Vec<(&'a str, &'a [u8])> {
    small
        .iter()
        .filter(|(k, _)| OTHERS.contains(k))
        .map(|(k, b)| (*k, b.as_slice()))
        .collect()
}

/// `scans`: whether the index of the scans is among them; the one of an ion-mobility run is not (`take_ims`).
pub(super) fn read_small(
    fs: &mut FileSet,
    left: &mut u64,
    limits: &Limits,
    scans: bool,
) -> Result<Small> {
    let (mut small, mut unread) = (Vec::new(), Vec::new());
    for n in RUN.into_iter().chain(OTHERS) {
        // the index, its layout and data.ms are the run; any other member that cannot be read is left out and named
        if let (Some(i), true) = (find(fs, n), [SCAN, XSD, DATA_MS, MSD[0]].contains(&n)) {
            small.push((n, lc::read_all(fs, i, left, limits)?));
        } else if let Some(b) = lc::side(fs, n, left, &mut unread, limits)? {
            small.push((n, b));
        }
    }
    let has = |n: &str| small.iter().any(|(k, _)| *k == n);
    let empty = small.iter().any(|(k, b)| *k == SCAN && b.is_empty());
    if scans && empty && !has(DATA_MS) && !MSD.iter().any(|n| has(n)) {
        return Err(
            Error::new("err.file.agilent").with("detail", "AcqData/MSScan.bin is empty (0 bytes)")
        );
    }
    Ok((small, unread))
}

/// The file with the points of the scans, `MSPeak.bin` unless it is empty (or a run with ion mobility has its own, `peaks` false) and there is `MSProfile.bin`: its place and its name.
pub(super) fn points_file(fs: &FileSet, peaks: bool) -> (Option<usize>, &'static str) {
    let peak = find(fs, PEAK);
    let profile = find(fs, PROFILE);
    let at = (peak.filter(|&i| fs.members[i].dim > 0 && peaks))
        .or(profile)
        .or(peak);
    let own = if at.is_some() && at == profile {
        PROFILE
    } else {
        PEAK
    };
    (at, own)
}

/// The bytes of the member `i`, which stays in the set without them.
pub(super) fn take_data(fs: &mut FileSet, i: usize) -> Box<dyn ReadAt> {
    std::mem::replace(&mut fs.members[i].data, Box::new(Vec::<u8>::new()))
}
