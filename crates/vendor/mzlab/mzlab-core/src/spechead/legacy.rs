//! The mzML drafts before 1.0 (0.93, 0.99): the elements and attributes that 1.1 renamed are read as their 1.1 forms, so an old file gives the same
//! header as its 1.1 twin (level, polarity from a param group, precursor).

use super::{Head, Term};

/// The 1.1 name of an element of a 0.9x draft (`spectrumDescription` holds what the 1.1 `scanList` holds).
pub(super) fn name(n: &str) -> &str {
    match n {
        "paramGroupRef" => "referenceableParamGroupRef",
        "ionSelection" => "selectedIon",
        "spectrumDescription" => "scanList",
        _ => n,
    }
}

/// The `msLevel` attribute of a 0.9x `<spectrum>` as the 1.1 `ms level` term (a term in the body, read later, does not replace it: the first wins).
pub(super) fn level(h: &mut Head, v: Option<&str>) {
    if let Some(v) = v
        .map(str::trim)
        .filter(|s| s.parse::<u8>().is_ok_and(|n| n > 0))
    {
        h.terms.0.push(Term {
            acc: "MS:1000511".into(),
            name: "ms level".into(),
            value: v.into(),
            ..Term::default()
        });
    }
}

/// The drafts 0.93 and 0.99.0 to 0.99.8 stored binary arrays in network order (big-endian); 0.99.9 and later, and 1.x, are little-endian.
pub(super) fn big_endian(version: Option<&str>) -> bool {
    let Some(v) = version.map(str::trim) else {
        return false;
    };
    v == "0.93"
        || v.strip_prefix("0.99.")
            .is_some_and(|n| n.parse::<u32>().is_ok_and(|n| n <= 8))
}
