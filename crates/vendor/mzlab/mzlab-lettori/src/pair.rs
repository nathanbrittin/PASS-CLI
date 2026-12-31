//! Which file is the companion of which in a run of two files: `X.wiff` goes with `X.wiff.scan` (SCIEX), `X.imzML` with `X.ibd` (imaging), same base name, case-insensitive.
//! ONE rule for the app (`opening.rs`), the CLI (`pair`, `convert`, `channels`) and the site (`wiff-pair.js`, proved equal by `tests/test_wiff_pair.py`; `imzml-pair.js` for an imzML).
//! Other runs have more files and follow the same rule through `others_in_dir`: an Axima instrument (`X.run`, `X.raw`, `X.cal`), a JEOL AccuTOF (`X.FFC`, `X.FFT`, `X.mzcal`), a Hiden MASsoft experiment (`X.dat`, `X.scn`, `X.exp`, `X.env`) and an OpenLab `X.dx` with a mass spectrometer (`X.MSScan.bin`, `X.MSPeak.bin`, `X.MSProfile.bin`).
//! The rule is on names only: nothing here reads a file, and the folder listing (`companion_in_dir`) reads names, never contents.

use mzlab_core::sortc::SortC as _;
/// A name that belongs to a pair, and which half it is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Half {
    Wiff,
    Scan,
    Imzml,
    Ibd,
}

impl Half {
    pub fn key(self) -> &'static str {
        match self {
            Half::Wiff => "wiff",
            Half::Scan => "scan",
            Half::Imzml => "imzml",
            Half::Ibd => "ibd",
        }
    }

    /// The half that leads the dataset: the other one is never a run of its own.
    pub fn leads(self) -> bool {
        matches!(self, Half::Wiff | Half::Imzml)
    }
}

const SCAN: &str = ".wiff.scan";
const WIFF: &str = ".wiff";
const IMZML: &str = ".imzml";
const IBD: &str = ".ibd";

/// The half of a pair that `name` is (`.wiff` or `.wiff.scan`, `.imzML` or `.ibd`, any case), or `None` (any other `.scan` is another maker's file).
pub fn half_of(name: &str) -> Option<Half> {
    let low = name.to_ascii_lowercase();
    if low.ends_with(SCAN) {
        Some(Half::Scan)
    } else if low.ends_with(WIFF) {
        Some(Half::Wiff)
    } else if low.ends_with(IMZML) {
        Some(Half::Imzml)
    } else if low.ends_with(IBD) {
        Some(Half::Ibd)
    } else {
        None
    }
}

/// The name the other half would have: `X.wiff` → `X.wiff.scan`, `X.wiff.scan` → `X.wiff` (the written case of `name` is kept), `X.imzML` → `X.ibd`, `X.ibd` → `X.imzML`.
pub fn companion_name(name: &str) -> Option<String> {
    match half_of(name)? {
        Half::Wiff => Some(format!("{name}.scan")),
        Half::Scan => Some(name[..name.len() - ".scan".len()].to_string()),
        Half::Imzml => Some(format!("{}{IBD}", &name[..name.len() - IMZML.len()])),
        Half::Ibd => Some(format!("{}.imzML", &name[..name.len() - IBD.len()])),
    }
}

/// The name among `names` that is the companion of `name`: the exact spelling wins, else, of those that equal it ignoring case, the first in byte order (so the answer never depends on the order the folder lists).
pub fn pick<'a>(name: &str, names: impl IntoIterator<Item = &'a str>) -> Option<&'a str> {
    let want = companion_name(name)?;
    let low = want.to_lowercase();
    let mut loose = None;
    for n in names {
        if n == want {
            return Some(n);
        }
        if n.to_lowercase() == low && loose.is_none_or(|l| n < l) {
            loose = Some(n);
        }
    }
    loose
}

/// A run of an Axima instrument is three files of one name: the `.run` leads, these two hold its counts and its calibration.
const RUN: &str = ".run";
const RUN_PARTS: [&str; 2] = [".raw", ".cal"];
/// A run of a FastFlight digitizer: the index leads, then the spectra and the calibration the user wrote.
const FFC: &str = ".ffc";
const FFC_PARTS: [&str; 2] = [".fft", ".mzcal"];
/// A MASsoft experiment: the `.dat` leads, beside it the list of scans, where each cycle starts and the instrument. Other makers write a `.dat` too: one of the first
/// two must be there.
const DAT: &str = ".dat";
const DAT_PARTS: [&str; 3] = [".scn", ".exp", ".env"];

fn ending<'a>(name: &str, ends: &[&'a str]) -> Option<&'a str> {
    let low = name.to_ascii_lowercase();
    ends.iter().copied().find(|e| low.ends_with(e))
}

/// The file `stem` + `end` in the folder of `path`, whatever the case of its name, spelled as the folder has it: on Windows and macOS another spelling opens the
/// same file, and a list that holds both would take it twice.
fn beside(path: &std::path::Path, stem: &str, end: &str) -> Option<std::path::PathBuf> {
    let exact = format!("{stem}{end}");
    let want = exact.to_lowercase();
    let dir = match path.parent() {
        Some(d) if !d.as_os_str().is_empty() => d,
        _ => std::path::Path::new("."),
    };
    let names = std::fs::read_dir(dir)
        .ok()?
        .flatten()
        .map(|e| e.file_name());
    let mut all: Vec<_> = names
        .filter(|n| n.to_string_lossy().to_lowercase() == want)
        .collect();
    all.sortc_by_key(|n| (n.to_string_lossy() != exact, n.clone()));
    all.into_iter()
        .map(|n| path.with_file_name(n))
        .find(|p| p.is_file())
}

/// Every other file of the run that `path` leads, or the other half of the pair it is in: what a program must take along with it.
pub fn others_in_dir(path: &std::path::Path) -> Vec<std::path::PathBuf> {
    let name = path.file_name().unwrap_or_default().to_string_lossy();
    let leads: [(&str, &[&str]); 4] = [
        (RUN, &RUN_PARTS),
        (FFC, &FFC_PARTS),
        (DAT, &DAT_PARTS),
        (DX, &DX_PARTS),
    ];
    for (lead, parts) in leads {
        if ending(&name, &[lead]).is_some() && path.is_file() {
            let stem = &name[..name.len() - lead.len()];
            let parts = parts.iter();
            let found: Vec<_> = parts.filter_map(|end| beside(path, stem, end)).collect();
            let only_env =
                found.len() == 1 && ending(&found[0].to_string_lossy(), &[".env"]).is_some();
            return if only_env { Vec::new() } else { found };
        }
    }
    companion_in_dir(path)
        .and_then(|c| c.found)
        .into_iter()
        .collect()
}

/// Is `path` a part of a run whose `.run` or `.FFC` or `.dat` lies beside it, and so no dataset of its own? A `.raw` with no `.run`, or a `.scn` with no `.dat`, is a file of another maker.
pub fn is_part_in_dir(path: &std::path::Path) -> bool {
    let name = path.file_name().unwrap_or_default().to_string_lossy();
    let of = |lead: &str, parts: &[&str]| {
        ending(&name, parts).is_some_and(|end| {
            path.is_file() && beside(path, &name[..name.len() - end.len()], lead).is_some()
        })
    };
    of(RUN, &RUN_PARTS) || of(FFC, &FFC_PARTS) || of(DAT, &DAT_PARTS)
}

/// Where the companion of a file stands, for the CLI and the tests: `found` has the file, `missing` the name that was looked for.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Companion {
    pub half: Half,
    pub wanted: String,
    pub found: Option<std::path::PathBuf>,
}

/// The companion of the file `path` in its own folder (names only, no file is opened); `None` when `path` is not a half of a pair.
pub fn companion_in_dir(path: &std::path::Path) -> Option<Companion> {
    let name = path.file_name()?.to_string_lossy().into_owned();
    let half = half_of(&name)?;
    let wanted = companion_name(&name)?;
    let dir = match path.parent() {
        Some(d) if !d.as_os_str().is_empty() => d,
        _ => std::path::Path::new("."),
    };
    let names: Vec<(String, std::path::PathBuf)> = std::fs::read_dir(dir)
        .into_iter()
        .flatten()
        .flatten()
        .filter(|e| e.path().is_file())
        .map(|e| (e.file_name().to_string_lossy().into_owned(), e.path()))
        .collect();
    let found = pick(&name, names.iter().map(|(n, _)| n.as_str()))
        .and_then(|n| names.iter().find(|(m, _)| m == n))
        .map(|(_, p)| p.clone());
    Some(Companion {
        half,
        wanted,
        found,
    })
}

/// The end of the files that hold the mass spectra of an OpenLab `.dx`, after the name of the run.
pub const DX_PARTS: [&str; 3] = [".msscan.bin", ".mspeak.bin", ".msprofile.bin"];
const DX: &str = ".dx";

/// Is `name` one of the files beside a `.dx`? It is never a run of its own, as a `.wiff.scan` is not.
pub fn is_dx_part(name: &str) -> bool {
    let low = name.to_ascii_lowercase();
    let own = low.rsplit(['/', '\\']).next().unwrap_or(&low);
    DX_PARTS
        .iter()
        .any(|e| own.len() > e.len() && own.ends_with(e))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn halves_and_companions_by_name() {
        assert_eq!(half_of("A.wiff"), Some(Half::Wiff));
        assert_eq!(half_of("A.WIFF.SCAN"), Some(Half::Scan));
        assert_eq!(half_of("A.scan"), None);
        assert_eq!(half_of("A.wiff2"), None);
        assert_eq!(
            companion_name("Run 1.wiff").as_deref(),
            Some("Run 1.wiff.scan")
        );
        assert_eq!(
            companion_name("Run 1.WIFF.SCAN").as_deref(),
            Some("Run 1.WIFF")
        );
        assert_eq!(companion_name("a.mzML"), None);
        assert_eq!(half_of("Tissue.imzML"), Some(Half::Imzml));
        assert_eq!(half_of("Tissue.IBD"), Some(Half::Ibd));
        assert_eq!(companion_name("T 1.imzML").as_deref(), Some("T 1.ibd"));
        assert_eq!(companion_name("T 1.ibd").as_deref(), Some("T 1.imzML"));
        assert_eq!(pick("T.ibd", ["T.imzml"]), Some("T.imzml"));
    }

    #[test]
    fn the_spectra_of_a_dx_are_beside_it() {
        assert!(is_dx_part("a/Run 1.MSScan.bin"));
        assert!(!is_dx_part("AcqData/MSScan.bin"));
        let dir = std::env::temp_dir().join(format!("dx_parts_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        for n in ["r.dx", "R.mspeak.bin", "r.MSScan.bin", "other.MSScan.bin"] {
            std::fs::write(dir.join(n), "").unwrap();
        }
        let found = others_in_dir(&dir.join("r.dx"));
        assert_eq!(found, [dir.join("r.MSScan.bin"), dir.join("R.mspeak.bin")]);
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn exact_spelling_wins_over_case_variants() {
        let names = ["x.WIFF.SCAN", "x.wiff.scan", "y.wiff.scan"];
        assert_eq!(pick("x.wiff", names), Some("x.wiff.scan"));
        assert_eq!(pick("X.wiff", names), Some("x.WIFF.SCAN"));
        assert_eq!(pick("z.wiff", names), None);
        assert_eq!(pick("x.wiff.scan", ["X.WIFF", "x.mzML"]), Some("X.WIFF"));
    }
}
