//! Which reader opens a set of files. The folder of a run holds files of other programs too (a converted copy, a peak list, an HDF5 file): the run is read, never one of
//! those (docs/agenti/readers-module.md).
use mzlab_core::readers::{self, Fiducia, FileSet, ReaderEntry};
use mzlab_core::runfolder::holds_data;

/// Whether `v` reads an open format, which a converter may have written from a run.
fn converted(v: &ReaderEntry) -> bool {
    v.id.starts_with("mzml")
        || v.id.starts_with("mzxml")
        || ["mzdata", "imzml", "mz5", "mzpeak", "andi-ms"].contains(&v.id)
}

/// The readers of the runs that are a folder (`runfolder::holds_data`). A reader that is not here never takes the place of such a run.
const OF_FOLDERS: [&str; 14] = [
    "agilent-d",
    "bruker-tdf",
    "bruker-tsf",
    "bruker-baf",
    "bruker-yep",
    "bruker-flex",
    "bruker-mcf",
    "bruker-ftms",
    "bruker-lc",
    "waters-raw",
    "nu-tof",
    "agilent-icp",
    "varian-xms",
    "varian-sms",
];

/// How `v` ranks among the readers of several files, before how sure it is; `None` when it must not read them. In the folder of a run the maker's reader comes first,
/// then a converted copy such as Bruker's `analysis.mzXML`; any other file inside is of another program. Elsewhere the readers that take many programs' files by the
/// extension alone (a peak list, an HDF5 file) come last.
fn rank(v: &ReaderEntry, run: bool) -> Option<u8> {
    match run {
        true if OF_FOLDERS.contains(&v.id) => Some(2),
        true => converted(v).then_some(1),
        false => Some(u8::from(!["peak-text", "tofwerk-h5"].contains(&v.id))),
    }
}

/// Pick the most confident reader, breaking ties by registry order; among several files `rank` comes first.
pub fn riconosci(fs: &mut FileSet) -> Option<&'static ReaderEntry> {
    // only the app and the CLI have readers of different kinds in one build
    let several = cfg!(feature = "tutte") && fs.members.len() > 1;
    let run = several && holds_data(fs.members.iter().map(|m| (m.name.as_str(), m.dim)));
    let mut best: Option<((u8, Fiducia), &'static ReaderEntry)> = None;
    for v in crate::registry()
        .into_iter()
        .filter(|v| v.contratto == readers::CONTRATTO)
    {
        let place = if several { rank(v, run) } else { Some(0) };
        let Some(place) = place else { continue };
        let sure = (place, (v.riconosci)(fs));
        if sure.1 > Fiducia::No && best.is_none_or(|(b, _)| sure > b) {
            best = Some((sure, v));
        }
    }
    best.map(|(_, v)| v)
}
