//! The files that make their folder one run whatever its name: a run whose `.d` or `.raw` was lost when the folder was renamed or packed. One list for the entries of
//! an archive (`zipread.rs`) and the folders on the disk (`folder.rs` of mzlab-lettori); the page has its own in `agilent-d.js` and `waters-raw.js`.

/// The main file of a ChemStation (GC/MS, LC/MS, ICP-MS), Bruker or Nu Instruments run. A MassHunter run is known by its `AcqData`, a Waters one by the data of any of its functions (`waters_data`).
const RUN_FILES: [&str; 9] = [
    "data.ms",
    "msd1.ms",
    "data01.icp",
    "analysis.tdf",
    "analysis.tsf",
    "analysis.baf",
    "analysis.yep",
    CONTAINERS,
    NU,
];

/// The other files of a Bruker run that its readers take.
const COMPANIONS: [&str; 8] = [
    "analysis.baf_idx",
    "analysis.tdf_bin",
    "analysis.tdf-wal",
    "analysis.tsf_bin",
    "analysis.tsf-wal",
    "calibrator.ami",
    "calibration.sqlite",
    "chromatography-data.sqlite",
];

/// How the names of the files of a Waters run start.
const WATERS: [&str; 6] = [
    "_func",
    "_chro",
    "_extern.inf",
    "_header.txt",
    "_inlet.inf",
    "_history.inf",
];

/// The index of the containers of a flexImaging run (docs/agenti/bruker-flex.md). Other Bruker runs have one beside their data, for the results.
pub const CONTAINERS: &str = "storage.mcf_idx";

/// The index of the spectra of a Nu Instruments run.
pub const NU: &str = "integrated.index";

/// A container or its index, by its name in lower case.
pub fn container(name: &str) -> bool {
    name.ends_with(".mcf") || name.ends_with(".mcf_idx")
}

/// A file of a Nu Instruments run that its reader takes (docs/agenti/rare.md), by its name in lower case; the others are raw samples and results.
pub fn nu(name: &str) -> bool {
    name == "run.info" || name == NU || name.ends_with(".integ")
}

/// `_FUNCnnn.DAT` of a MassLynx folder, whatever the function: a shared copy may have lost the first one.
pub fn waters_data(name: &str) -> bool {
    let l = name.to_ascii_lowercase();
    let number = l.strip_prefix("_func").and_then(|n| n.strip_suffix(".dat"));
    number.is_some_and(|n| !n.is_empty() && n.bytes().all(|b| b.is_ascii_digit()))
}

/// The main file of a run, by its name in any case.
pub fn main_file(name: &str) -> bool {
    RUN_FILES.iter().any(|f| name.eq_ignore_ascii_case(f)) || waters_data(name)
}

/// The `.baf` of a run whose data file has another name than `analysis.baf`, among the files `names`: the only one beside `analysis.baf_idx` when no `analysis.baf` is there.
/// `extension.baf` holds no spectra.
pub fn renamed_baf<S: AsRef<str>>(names: &[S]) -> Option<usize> {
    let split = |n: &S| {
        let l = n.as_ref().to_ascii_lowercase().replace('\\', "/");
        let at = l.rfind('/').map_or(0, |i| i + 1);
        (l[..at].to_string(), l[at..].to_string())
    };
    let all: Vec<(String, String)> = names.iter().map(split).collect();
    if all.iter().any(|(_, f)| f == "analysis.baf") {
        return None;
    }
    let (dir, _) = all.iter().find(|(_, f)| f == "analysis.baf_idx")?;
    let mut bafs = all.iter().enumerate().filter(|(_, (d, f))| {
        d == dir && f.ends_with(".baf") && f != "extension.baf" && !f.starts_with('.')
    });
    let (i, _) = bafs.next()?;
    bafs.next().is_none().then_some(i)
}

/// Where in the path of a file (its `parts`, in lower case) the folder of its run is, when the name of the folder does not say it: the one that holds `AcqData`, or
/// the one a file of a Bruker, Nu Instruments, Waters or ChemStation run lies in.
pub fn run_folder(parts: &[&str]) -> Option<usize> {
    let (file, dirs) = parts.split_last()?;
    let of_a_run = RUN_FILES.contains(file)
        || COMPANIONS.contains(file)
        || container(file)
        || nu(file)
        || WATERS.iter().any(|w| file.starts_with(w));
    let holds = dirs.iter().position(|d| *d == "acqdata");
    holds
        .or(of_a_run.then_some(dirs.len()))
        .and_then(|i| i.checked_sub(1))
}

/// Whether the files `names` (with their path and size) hold the data of a run: a main file that is not empty, the index of the scans of a MassHunter one, the
/// `.xms` or `.sms` of a Varian one, or the signal of a Bruker one with its method (FT-ICR) or its parameters (flex): `ser` and `fid` alone name files of other instruments too.
pub fn holds_data<'a>(names: impl IntoIterator<Item = (&'a str, u64)>) -> bool {
    let (mut signal, mut method, mut fid, mut acqu) = (false, false, false, false);
    names
        .into_iter()
        .filter(|(_, size)| *size > 0)
        .any(|(path, _)| {
            let mut parts = path.rsplit(['/', '\\']);
            let (file, dir) = (parts.next().unwrap_or(""), parts.next().unwrap_or(""));
            let is = |name: &str| file.eq_ignore_ascii_case(name);
            fid |= is("fid");
            acqu |= is("acqus") || is("acqu");
            signal |= is("ser") || fid;
            method |= is("apexAcquisition.method") && dir.to_ascii_lowercase().ends_with(".m");
            let scans = is("msscan.bin") && dir.eq_ignore_ascii_case("acqdata");
            let low = file.to_ascii_lowercase();
            let varian = low.ends_with(".xms") || low.ends_with(".sms");
            scans || varian || main_file(file) || (signal && method) || (fid && acqu)
        })
}
