//! The counts (`.raw`) of a Shimadzu Axima opened without their `.run` and `.cal` (docs/agenti/axima-run.md). The `.raw` of a page goes to the module of
//! Thermo, which has no reader of Axima: this is the little it needs to name the missing files instead of calling the copy damaged.
use mzlab_core::error::Error;
#[cfg(any(feature = "thermo", feature = "tutte"))]
use mzlab_core::readers::Member;

/// With this bit a word says how many counts follow, without it how many points are at zero.
pub const VALUES: u32 = 1 << 31;
/// The points of the longest spectrum.
pub const LONGEST: usize = 1 << 26;

/// `name` is one file of a spectrum, opened without those `missing`.
pub fn incomplete(name: &str, missing: &[&str]) -> Error {
    Error::new("err.file.aximaSet")
        .with("name", name)
        .with("missing", missing.join(", "))
}

/// The bytes are counts of an Axima: groups that fill the file to its last word, a group of none.
#[cfg(any(feature = "thermo", feature = "tutte"))]
fn is_counts(b: &[u8]) -> bool {
    let (words, rest) = b.as_chunks::<4>();
    let word = |i: usize| words.get(i).map(|w| u32::from_le_bytes(*w));
    let (mut i, mut points) = (0, 0);
    while let Some(w) = word(i) {
        let n = (w & !VALUES) as usize;
        points += n;
        if w == 0 || points > LONGEST {
            return false;
        }
        i += if w & VALUES == 0 { 1 } else { 1 + n };
    }
    rest.is_empty() && points > 0 && i == words.len() && word(i - 1) == Some(VALUES)
}

/// The refusal for member `i` when it is the counts of an Axima; the last word is read first, so a file of another maker costs four bytes.
#[cfg(any(feature = "thermo", feature = "tutte"))]
pub fn refusal(members: &mut [Member], i: usize) -> Option<Error> {
    let has = |end: &str| {
        let ends = |m: &Member| m.name.to_ascii_lowercase().ends_with(end);
        members.iter().any(ends)
    };
    let missing: Vec<_> = [".run", ".cal"].into_iter().filter(|e| !has(e)).collect();
    let m = members.get_mut(i)?;
    if !m.name.to_ascii_lowercase().ends_with(".raw") {
        return None;
    }
    let mut last = [0; 4];
    m.data.read_at(m.dim.checked_sub(4)?, &mut last).ok()?;
    if u32::from_le_bytes(last) != VALUES || m.dim > 4 * LONGEST as u64 {
        return None;
    }
    let mut b = vec![0; m.dim as usize];
    m.data.read_at(0, &mut b).ok()?;
    let name = m.name.rsplit(['/', '\\']).next()?;
    is_counts(&b).then(|| incomplete(name, &missing))
}
