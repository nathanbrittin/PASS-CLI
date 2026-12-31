//! The name of an Agilent run, from the members it is given with: its `.D` folder, the folder that holds `data.ms`, or the file itself.
//! No byte of the files is read here.

use super::super::detector::is_detector;
use super::{find, FileSet, DATA_MS, LOOSE};

/// The name of the `.D` folder as the members say it (`run.D/AcqData/…`), else a neutral one. Outside any `.D`, the folder that holds
/// `data.ms`, or the name of a file given alone, without its extension.
pub(super) fn folder_name(fs: &FileSet) -> String {
    let folder = fs
        .members
        .iter()
        .flat_map(|m| m.name.split(['/', '\\']))
        .find(|p| p.to_ascii_lowercase().ends_with(".d") && p.len() > 2);
    folder
        .or_else(|| holder(fs))
        .or_else(|| loose_name(fs).and_then(|n| Some(n.rsplit_once('.')?.0)))
        .or_else(|| detectors_folder(fs))
        .unwrap_or("run.D")
        .to_string()
}

/// The folder that `data.ms` lies in (`S1/data.ms`).
fn holder(fs: &FileSet) -> Option<&str> {
    let mut path = fs.members[find(fs, DATA_MS)?].name.rsplit(['/', '\\']);
    let own = path.next()?.eq_ignore_ascii_case(DATA_MS);
    path.next().filter(|p| own && !p.is_empty())
}

/// The folder of the files of a run without mass spectra (`S1/FID1A.ch`).
fn detectors_folder(fs: &FileSet) -> Option<&str> {
    let (i, _) = *super::lc::detector_files(fs).first()?;
    let mut path = fs.members[i].name.rsplit(['/', '\\']).skip(1);
    path.next().filter(|p| !p.is_empty())
}

/// The name of a ChemStation file given with nothing beside it.
fn loose_name(fs: &FileSet) -> Option<&str> {
    let [m] = &fs.members[..] else { return None };
    let name = m.name.rsplit(['/', '\\']).next()?;
    let long = name.len() > LOOSE.len();
    (long && (name.to_ascii_lowercase().ends_with(LOOSE) || is_detector(name))).then_some(name)
}

/// The source file of a run given as one `.ms` file has the name of that file.
pub(super) fn own_source(fs: &FileSet, sources: &mut [(String, String)]) {
    if let (Some(own), Some((file, _))) = (loose_name(fs), sources.first_mut())
        && !file.eq_ignore_ascii_case(own)
    {
        *file = own.to_string();
    }
}
