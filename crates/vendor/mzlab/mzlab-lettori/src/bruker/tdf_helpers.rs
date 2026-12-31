//! Small helpers of `tdf`: the folder of a member name, the sum of the points of a spectrum, the frames a cut copy of `*_bin` lacks, and the recognition of a folder.
use super::block::Peaks;
use super::spectra::stretches;
use mzlab_core::error::Error;
use mzlab_core::idxread::ReadAt;
use mzlab_core::readers::{Fiducia, FileSet, Member};

/// The folder part of a member name; both `/` and `\` separate (a folder picked on Windows names its members with `\`).
pub(super) fn cartella(name: &str) -> Option<&str> {
    name.rsplit_once(['/', '\\']).map(|x| x.0)
}

/// For each frame offset in `pos`, whether its block does not end inside the `*_bin` of `dim` bytes (a copy cut short). Blocks follow one another, so a block ends
/// where a later offset starts: only the last block that starts inside the file has its header read (TDF and TSF: its first `u32` is the length of the block, header included).
pub(super) fn cut_ones(pos: &[i64], bin: &mut dyn ReadAt, dim: u64) -> Vec<bool> {
    let inside = |p: i64| {
        u64::try_from(p)
            .ok()
            .filter(|&p| p.checked_add(8).is_some_and(|e| e <= dim))
    };
    let Some(last_one) = pos.iter().filter_map(|&p| inside(p)).max() else {
        return vec![true; pos.len()];
    };
    let mut h = [0u8; 4];
    // a header that cannot be read is left to the spectrum, which says why
    let last_cut = bin.read_at(last_one, &mut h).is_ok()
        && last_one + u64::from(u32::from_le_bytes(h)).max(8) > dim;
    pos.iter()
        .map(|&p| match inside(p) {
            None => true,
            Some(p) => p == last_one && last_cut,
        })
        .collect()
}

pub(super) fn bad_index(k: impl std::fmt::Display) -> Error {
    Error::new("error.badIndex").with("k", k)
}

/// The sum of the intensities of the points of `p` in the scan ranges `scan`: the counts are whole numbers, so the order of the sum does not matter.
pub(super) fn sum_scan(p: &Peaks, scan: &[(u32, u32)]) -> f64 {
    let t: u64 = stretches(p, scan)
        .into_iter()
        .flat_map(|r| p.int[r].iter().map(|&y| u64::from(y)))
        .sum();
    t as f64
}

const MAGIC: &[u8; 16] = b"SQLite format 3\0";

/// The key of a Bruker folder no reader of this module reads (no `analysis.tdf`, `.tsf`, `.baf` nor `.yep`): an FT-ICR `ser`/`fid`
/// directly inside a `.d` folder, or a `fid` beside its `acqu`/`acqus` that `crate::brukerflex` did not take (NMR). `None` for any other set of files.
pub(super) fn legacy_key(fs: &FileSet) -> Option<&'static str> {
    // the last two are of `crate::brukerbaf` and `crate::brukeryep`
    let read = [
        "analysis.tdf",
        "analysis.tsf",
        "analysis.baf",
        "analysis.yep",
    ];
    if read.iter().any(|n| fs.find(n).is_some()) {
        return None;
    }
    let names: Vec<String> = fs.members.iter().map(|m| m.name.to_lowercase()).collect();
    let base = |n: &str| n.rsplit('/').next().unwrap_or(n).to_string();
    // directly inside the `.d` folder, as the page groups the members of a `.d` (agilent-d.js `BrukerD`)
    let in_d = |n: &str| {
        n.split('/')
            .rev()
            .nth(1)
            .is_some_and(|p| p.len() > 2 && p.ends_with(".d"))
    };
    if names
        .iter()
        .any(|n| matches!(base(n).as_str(), "ser" | "fid") && in_d(n))
    {
        return Some("err.file.brukerFtms");
    }
    let acqu = names
        .iter()
        .any(|n| matches!(base(n).as_str(), "acqu" | "acqus"));
    (acqu && names.iter().any(|n| base(n) == "fid")).then_some("err.file.brukerFlex")
}

/// A folder is Bruker's when its database starts with the SQLite magic and the file of the peaks is beside it; an FT-ICR or NMR folder is
/// recognised to say why it does not open (`legacy_key`).
pub(super) fn recognize(fs: &mut FileSet, base: &str) -> Fiducia {
    let bin = fs.find(&format!("{base}_bin")).is_some();
    let Some(i) = fs.find(base) else {
        // a `*_bin` without its database is this reader's folder, refused by `open` with the file it lacks
        return if bin || legacy_key(fs).is_some() {
            Fiducia::Forse
        } else {
            Fiducia::No
        };
    };
    // a database without its `*_bin`, or one that is not SQLite (an empty or cut copy): `open` says which
    if fs.testa(i, 16) != MAGIC || !bin {
        return Fiducia::Forse;
    }
    Fiducia::Si
}

/// The error of a folder that lacks `file` (`analysis.tsf`, `analysis.tdf_bin`, ...); `name`: a member of the folder.
pub(super) fn absent(name: &str, file: &str) -> Error {
    Error::new("err.file.brukerNoBin")
        .with("name", cartella(name).unwrap_or(name))
        .with("file", file)
}

/// The error of a run whose frame `frame` names no usable `MzCalibration` row (missing, another model, non-finite constants): no m/z without it.
/// Leaves out of `desc` the spectra whose frame has no usable `MzCalibration` (their m/z cannot be computed) and gives how many; a run with none left is
/// refused with the first such frame.
pub(super) fn keep_calibrated(
    desc: &mut Vec<super::spectra::Desc>,
    data: &super::tables::Data,
) -> mzlab_core::error::Result<usize> {
    let calibrated = |d: &super::spectra::Desc| {
        let f = &data.frames[d.frame];
        data.cal.get(&f.cal).is_some_and(|c| c.validate())
    };
    let first = desc
        .iter()
        .find(|d| !calibrated(d))
        .map(|d| data.frames[d.frame].id);
    let read = desc.len();
    desc.retain(calibrated);
    match (desc.is_empty(), first) {
        (true, Some(f)) => Err(no_calibration(f)),
        _ => Ok(read - desc.len()),
    }
}

pub(super) fn no_calibration(frame: i64) -> Error {
    Error::new("err.file.brukerCalibration")
        .with("frame", frame.to_string())
        .with("detail", "no usable MzCalibration")
}

pub(super) fn take(fs: &mut FileSet, suffix: &str) -> Option<Member> {
    let i = fs.find(suffix)?;
    Some(fs.members.remove(i))
}

#[cfg(test)]
#[path = "tdf_helpers_tests.rs"]
mod tests;
