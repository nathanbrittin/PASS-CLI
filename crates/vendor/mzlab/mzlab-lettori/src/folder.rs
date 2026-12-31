//! Which folders on the disk are one run: a name that ends in `.d` (Agilent, Bruker) or `.raw` (Waters), the main file of a run inside (`holds_run`), or a Bruker flex
//! sample, whose name says nothing (docs/agenti/bruker-flex.md). One rule for the CLI (also built for WASI) and the app; the page has no folders to read and its own rule in `agilent-d.js` (`BrukerFlex`).
#![cfg(not(all(target_arch = "wasm32", target_os = "unknown")))]

use mzlab_core::flexname::is_spot;
use mzlab_core::runfolder::{main_file, waters_data};
use mzlab_core::sortc::SortC as _;
use std::path::{Path, PathBuf};

/// The files of a flex spectrum that the reader takes; the others (`pdata`, methods) are results of the maker.
const FLEX_FILES: [&str; 3] = ["fid", "acqus", "acqu"];

fn lower(p: &Path) -> String {
    p.file_name()
        .map_or(String::new(), |n| n.to_string_lossy().to_lowercase())
}

/// Is `dir` one run and not a folder to look through?
pub fn is_run(dir: &Path) -> bool {
    dir.is_dir() && ((maker_name(dir) && !holds_runs(dir)) || holds_run(dir) || is_flex(dir))
}

/// The ends of a name that is a run of its own, a file or a folder.
const RUN_ENDS: [&str; 8] = [
    ".d", ".raw", ".cdf", ".mzml", ".mzxml", ".wiff", ".lcd", ".dx",
];

fn named_as_run(p: &Path) -> bool {
    let n = lower(p);
    !n.starts_with('.') && RUN_ENDS.iter().any(|x| n.ends_with(x))
}

/// A folder of runs under the name of a run (`batch.raw/S1.raw` and `batch.raw/S2.raw`, or the netCDF files MassLynx exports, one for each function): read as one it
/// would mix the files of its samples, or show the first and pass over the others.
pub fn holds_runs(dir: &Path) -> bool {
    let list = std::fs::read_dir(dir).into_iter().flatten().flatten();
    let runs = list.filter(|e| named_as_run(&e.path()));
    runs.take(2).count() == 2 && !holds_run(dir)
}

/// The first two runs of a folder that is no run itself, looked for a few folders deep; `None` when the folder can be read as one dataset.
pub fn runs_of(dir: &Path) -> Option<[PathBuf; 2]> {
    fn look(dir: &Path, depth: usize, out: &mut Vec<PathBuf>) {
        let list = std::fs::read_dir(dir).into_iter().flatten().flatten();
        let mut list: Vec<PathBuf> = list.map(|e| e.path()).collect();
        list.sortc();
        for p in list {
            if out.len() == 2 {
                return;
            } else if named_as_run(&p) || (p.is_dir() && holds_run(&p)) {
                out.push(p);
            } else if p.is_dir() && depth > 0 && lower(&p) != "__macosx" {
                look(&p, depth - 1, out);
            }
        }
    }
    let mut out = Vec::new();
    if dir.is_dir() && !is_run(dir) {
        look(dir, 3, &mut out);
    }
    out.try_into().ok()
}

/// A folder with the main file of a run (`runfolder::main_file`, or the index of a MassHunter one): the run, whatever the name. A folder of runs holds none itself.
pub fn holds_run(dir: &Path) -> bool {
    let list = std::fs::read_dir(dir).into_iter().flatten().flatten();
    list.into_iter().any(|e| {
        let (p, n) = (e.path(), e.file_name());
        let n = n.to_string_lossy();
        (main_file(&n) && p.is_file())
            || (n.eq_ignore_ascii_case("acqdata") && file_in(&p, "msscan.bin").is_some())
    })
}

/// What the name of the run in `dir` lost, as the page gives it back (`agBare` of `agilent-d.js`, `WatersRaw.locate`): the readers and the mzML take the name of a run from it.
pub fn lost_suffix(dir: &Path) -> Option<&'static str> {
    if maker_name(dir) || !holds_run(dir) {
        return None;
    }
    let mut files = std::fs::read_dir(dir).into_iter().flatten().flatten();
    let waters = files.any(|e| waters_data(&e.file_name().to_string_lossy()));
    Some(if waters { ".raw" } else { ".D" })
}

/// A folder of spots, one spot, or the folder of one spectrum.
pub fn is_flex(dir: &Path) -> bool {
    has_spots(dir) || (file_in(dir, "fid").is_some() && !maker_name(dir) && flex_spectrum(dir))
}

fn maker_name(dir: &Path) -> bool {
    let n = lower(dir);
    n.ends_with(".d") || n.ends_with(".raw")
}

/// A folder of spots or one spot, by the names alone.
pub fn has_spots(dir: &Path) -> bool {
    if maker_name(dir) {
        return false;
    }
    let spot = |p: &Path| {
        let named = p.file_name().is_some_and(|n| is_spot(&n.to_string_lossy()));
        named
            && folders(p)
                .iter()
                .any(|run| is_number(run) && holds_spectrum(run, 2))
    };
    spot(dir) || folders(dir).iter().any(|p| spot(p))
}

fn folders(dir: &Path) -> Vec<PathBuf> {
    let list = std::fs::read_dir(dir).into_iter().flatten().flatten();
    list.filter(|e| e.file_type().is_ok_and(|t| t.is_dir()))
        .map(|e| e.path())
        .collect()
}

/// The file `name` of `dir` in any case (a disk may tell `fid` from `FID`).
fn file_in(dir: &Path, name: &str) -> Option<PathBuf> {
    let exact = dir.join(name);
    if exact.is_file() {
        return Some(exact);
    }
    let list = std::fs::read_dir(dir).ok()?.flatten().map(|e| e.path());
    list.filter(|p| lower(p) == name).find(|p| p.is_file())
}

fn is_number(p: &Path) -> bool {
    let n = lower(p);
    !n.is_empty() && n.bytes().all(|b| b.is_ascii_digit())
}

/// A `fid` at most `depth` folders below `dir`.
fn holds_spectrum(dir: &Path, depth: usize) -> bool {
    file_in(dir, "fid").is_some()
        || (depth > 0 && folders(dir).iter().any(|p| holds_spectrum(p, depth - 1)))
}

/// Parameters in `dir` that name the flex series (an NMR experiment has the same two files).
fn flex_spectrum(dir: &Path) -> bool {
    let names = |file: &str| {
        let mut head = Vec::new();
        let read = std::fs::File::open(file_in(dir, file).unwrap_or_default())
            .and_then(|f| std::io::Read::read_to_end(&mut std::io::Read::take(f, 2048), &mut head));
        read.is_ok() && String::from_utf8_lossy(&head).contains("Bruker Flex")
    };
    names("acqus") || names("acqu")
}

/// Does the reader of a flex sample take the file `name` of its folder?
pub fn flex_takes(name: &str) -> bool {
    let file = name.rsplit(['/', '\\']).next().unwrap_or(name);
    FLEX_FILES.iter().any(|f| file.eq_ignore_ascii_case(f))
}

/// Lets this process hold open every file of a run: a flex sample has hundreds, the alignment of a Flow run holds one per sample, and macOS starts a process with
/// 256. Where the system refuses, the opening of the file says so.
pub fn allow_open_files() {
    #[cfg(unix)]
    {
        const WANTED: libc::rlim_t = 10_240;
        let mut l = libc::rlimit {
            rlim_cur: 0,
            rlim_max: 0,
        };
        // SAFETY: both calls only read or fill `l`, which lives for the whole block
        unsafe {
            if libc::getrlimit(libc::RLIMIT_NOFILE, &mut l) == 0 && l.rlim_cur < WANTED {
                l.rlim_cur = WANTED.min(l.rlim_max);
                libc::setrlimit(libc::RLIMIT_NOFILE, &l);
            }
        }
    }
}
