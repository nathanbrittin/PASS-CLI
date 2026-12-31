//! One file of a Hiden MASsoft experiment opened without the others. By its name a `.dat` goes to the module of EZChrom and a `.scn` to that of Isodat, which have no
//! reader of MASsoft: this is the little they need to name the missing files instead of calling the format unknown.
use mzlab_core::error::Error;
#[cfg(any(feature = "thermo", feature = "traces", feature = "tutte"))]
use mzlab_core::readers::FileSet;

/// Every file of an experiment but the `.exp` starts with it.
pub const MARK: &[u8; 5] = b"\x3a\x01\x01\0\0";

/// `name` is one file of an experiment, opened without `missing`.
pub fn incomplete(name: &str, missing: &str) -> Error {
    let name = name.rsplit(['/', '\\']).next().unwrap_or(name);
    Error::new("err.file.massoftSet")
        .with("name", name)
        .with("missing", missing)
}

/// The refusal for member `i` when MASsoft wrote it.
#[cfg(any(feature = "thermo", feature = "traces", feature = "tutte"))]
pub fn refusal(fs: &mut FileSet, i: usize) -> Option<Error> {
    let low = fs.members.get(i)?.name.to_ascii_lowercase();
    let missing = if low.ends_with(".dat") {
        ".scn"
    } else if low.ends_with(".scn") {
        ".dat"
    } else {
        return None;
    };
    (fs.testa(i, MARK.len()) == MARK).then(|| incomplete(&fs.members[i].name, missing))
}
